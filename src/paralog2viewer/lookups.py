# SPDX-License-Identifier: GPL-3.0-or-later
"""Variant lookups in ClinVar, HGMD and Taiwan Biobank, each optional.

Every lookup uses tabix and matches on position and alleles (Taiwan
Biobank: exact position and REF). ClinVar is read from the NCBI VCF
(``clinvar.vcf.gz``) or from the legacy table of a data directory. A source
that is not given returns empty values.

Coordinates: all inputs are 1-based VCF-style (POS, REF, ALT). Table rows
written in ANNOVAR style (``-`` for an empty allele, start of the base before
an insertion) are converted to the same minimal form before comparison, so
VCF-style and ANNOVAR-style rows both match (:func:`minimal_allele`).

The legacy-table rules were validated against the baseline MViewer tables
(two samples, 9,901 rows; :meth:`AlleleFreqTable.query`). Column names are
found by candidate lists; a table whose header matches none raises
``LookupSchemaError`` rather than returning silent blanks.
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Callable, Iterable, Mapping, Sequence
from pathlib import Path

import pysam

from paralog2viewer.datalayout import bare_chrom
from paralog2viewer.sources import Sources

# Candidate header names (compared case-insensitively, first hit wins).
CLINVAR_COLUMNS: Mapping[str, Sequence[str]] = {
    "ref": ("ref", "reference", "reference_allele", "referenceallelevcf"),
    "alt": ("alt", "alternate", "alternate_allele", "alternateallelevcf"),
    "assembly": ("assembly", "genome_build", "build"),
    "clinvar": (
        "clinvar",
        "clnsig",
        "clinical_significance",
        "clinicalsignificance",
        "significance",
        "clinvar_sig",
    ),
    "clinvar_vid": (
        "clinvar_vid",
        "vid",
        "variationid",
        "variation_id",
        "variation id",
    ),
}
# The real table has one row per site, ``Chr Pos Ref Freq.``; ``Freq.`` is a
# space-separated list of ``allele:frequency`` pairs that includes the
# reference allele (alleles are VCF-style anchored; ``*`` may occur).
TAIWAN_BIOBANK_COLUMNS: Mapping[str, Sequence[str]] = {
    "ref": ("ref", "reference", "reference_allele"),
    "freqs": ("freq.", "freq", "allele_freqs"),
}
# Values of an ``assembly`` column that denote GRCh38 (lower case).
GRCH38_NAMES = frozenset({"grch38", "hg38"})
DEFAULT_TRANSCRIPT_RE = re.compile(r"\b((?:NM|NR|XM|XR)_\d+|ENST\d+)(?:\.\d+)?")
HGMD_CLASS_KEY = "CLASS"
# ClinVar class -> abbreviation in a conflict's submitter counts.
CLINVAR_SHORT: Mapping[str, str] = {
    "Pathogenic": "P",
    "Likely_pathogenic": "LP",
    "Uncertain_significance": "V",
    "Likely_benign": "LB",
    "Benign": "B",
}


class LookupSchemaError(ValueError):
    """A lookup table header does not contain the expected columns."""


def minimal_allele(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Return the minimal representation of an allele.

    Common trailing bases are removed first, then common leading bases (the
    position moves right by the number of leading bases removed). No left
    alignment is done. ANNOVAR-style ``-`` alleles are first converted: an
    empty REF (insertion) moves the position one base right, because ANNOVAR
    stores the base before the insertion.

    Args:
        pos: 1-based position of the first REF base.
        ref: Reference allele, or ``-``.
        alt: Alternate allele, or ``-``.

    Returns:
        Tuple of 1-based position, REF and ALT; REF or ALT may be empty.
    """
    if ref == "-":
        # ANNOVAR insertion: POS is the base before the inserted bases.
        return pos + 1, "", alt.upper()
    ref = ref.upper()
    alt = "" if alt == "-" else alt.upper()
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    shift = 0
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        shift += 1
    return pos + shift, ref, alt


def _fetch_first(fetch: Callable, chrom: str, start: int, end: int) -> list:
    """Return the rows of the first contig spelling the file knows.

    Tries ``chrom`` as given, without and with ``chr``; a spelling absent from
    the index raises ValueError and the next one is tried.
    """
    bare = bare_chrom(chrom)
    for contig in dict.fromkeys((chrom, bare, f"chr{bare}")):
        try:
            return list(fetch(contig, start, end))
        except ValueError:
            continue
    return []


def _find_columns(
    names: Sequence[str],
    wanted: Mapping[str, Sequence[str]],
    path: Path,
    optional: Iterable[str] = (),
) -> dict[str, int]:
    """Map logical names to column indexes by candidate header names."""
    lowered = [n.strip().lower() for n in names]
    found: dict[str, int] = {}
    for logical, candidates in wanted.items():
        for candidate in candidates:
            if candidate in lowered:
                found[logical] = lowered.index(candidate)
                break
        else:
            if logical not in optional:
                raise LookupSchemaError(
                    f"{path}: no column for {logical!r}; header is {names}"
                )
    return found


def _read_header(path: Path) -> list[str]:
    """Return the first line of a gzip text file split on tabs."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        line = handle.readline().rstrip("\n")
    return line.lstrip("#").split("\t")


class VariantTable:
    """A tabix-indexed TSV (header in line 1) queried by position/alleles.

    Attributes:
        path: The bgzip file; ``path + '.tbi'`` must exist.
    """

    def __init__(
        self, path: Path, columns: Mapping[str, Sequence[str]]
    ) -> None:
        """Open the table.

        Args:
            path: Bgzip TSV with chromosome in column 1, 1-based position in
                column 2 and a header line.
            columns: Logical name -> candidate header names; must include
                ``ref`` and ``alt``. Other names are returned as values,
                except the optional ``assembly``: if the table has that
                column, rows whose value is not GRCh38 are ignored.

        Raises:
            LookupSchemaError: If a column cannot be found.
        """
        self.path = path
        names = _read_header(path)
        self._index = _find_columns(names, columns, path, ("assembly",))
        self._tabix = pysam.TabixFile(str(path))

    def close(self) -> None:
        """Close the file."""
        self._tabix.close()

    def query(
        self, chrom: str, pos: int, ref: str, alt: str
    ) -> list[dict[str, str]]:
        """Return rows whose position and alleles equal the query.

        Args:
            chrom: Contig name; ``chr`` prefix is tried both ways.
            pos: 1-based VCF position.
            ref: VCF REF.
            alt: VCF ALT.

        Returns:
            One dict per matching row with the value columns as strings.
        """
        target = minimal_allele(pos, ref, alt)
        window = (max(0, pos - 2), pos + len(ref) + 2)
        index = self._index
        keep = [
            (name, idx)
            for name, idx in index.items()
            if name not in ("ref", "alt", "assembly")
        ]
        rows: list[dict[str, str]] = []
        for line in _fetch_first(self._tabix.fetch, chrom, *window):
            cells = line.split("\t")
            if "assembly" in index and (
                cells[index["assembly"]].strip().lower() not in GRCH38_NAMES
            ):
                continue
            row_alleles = minimal_allele(
                int(cells[1]), cells[index["ref"]], cells[index["alt"]]
            )
            if row_alleles == target:
                rows.append({name: cells[idx] for name, idx in keep})
        return rows


class AlleleFreqTable:
    """A tabix-indexed per-site allele-frequency TSV (Taiwan Biobank).

    Each row is one site (``Chr Pos Ref Freq.``) and ``Freq.`` lists
    ``allele:frequency`` pairs including the reference allele.
    """

    def __init__(
        self, path: Path, columns: Mapping[str, Sequence[str]]
    ) -> None:
        """Open the table.

        Args:
            path: Bgzip TSV with chromosome in column 1, 1-based position in
                column 2 and a header line.
            columns: Logical names ``ref`` and ``freqs`` -> candidate header
                names.

        Raises:
            LookupSchemaError: If a column cannot be found.
        """
        self.path = path
        self._index = _find_columns(_read_header(path), columns, path)
        self._tabix = pysam.TabixFile(str(path))

    def close(self) -> None:
        """Close the file."""
        self._tabix.close()

    def query(self, chrom: str, pos: int, ref: str, alt: str) -> str:
        """Return the Taiwan Biobank value the way MViewer reports it.

        The row must have the same position and the same REF as the query
        (no normalisation: against the baseline, a differently anchored row
        never matched). If the ALT is one of the row's alleles, the value is
        its frequency with five decimals (``0.0010`` becomes ``0.00100``).
        If the row exists but lacks the ALT, MViewer reports the row's whole
        ``Freq.`` text; this is kept so that the table equals the baseline.

        Args:
            chrom: Contig name; ``chr`` prefix is tried both ways.
            pos: 1-based VCF position.
            ref: VCF REF.
            alt: VCF ALT.

        Returns:
            The frequency, the whole ``Freq.`` text, or ``""`` without a row.
        """
        ref, alt = ref.upper(), alt.upper()
        for line in _fetch_first(self._tabix.fetch, chrom, pos - 1, pos):
            cells = line.split("\t")
            if int(cells[1]) != pos or cells[self._index["ref"]].upper() != ref:
                continue
            text = cells[self._index["freqs"]]
            for pair in text.split():
                allele, _, freq = pair.rpartition(":")
                if allele.upper() == alt:
                    return f"{float(freq):.5f}"
            return text
        return ""


def load_default_transcripts(path: Path) -> dict[str, set[str]]:
    """Read DefaultTranscript.tsv into gene -> unversioned accessions.

    The layout is not verified: the first tab-separated cell that is not an
    accession is taken as the gene symbol, and every NM_/NR_/XM_/XR_/ENST
    accession on the line is a default transcript for it. Lines without an
    accession (headers) are skipped.

    Args:
        path: The DefaultTranscript.tsv file.
    """
    out: dict[str, set[str]] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            accessions = {
                m.group(1) for m in DEFAULT_TRANSCRIPT_RE.finditer(line)
            }
            if not accessions:
                continue
            gene = next(
                (
                    c.strip()
                    for c in cells
                    if c.strip() and not DEFAULT_TRANSCRIPT_RE.search(c)
                ),
                "",
            )
            out.setdefault(gene, set()).update(accessions)
    return out


def clinvar_conflict_text(sig: str, conf: str) -> str:
    """Return the ClinVar text of a VCF record as the legacy table writes it.

    ``CLNSIG`` underscores become spaces and ``|`` becomes ``; `` (the
    ``variant_summary`` style). A conflict gets the submitter counts from
    ``CLNSIGCONF``, for example ``[V(1)|LB(1)]``; the summary page reads a
    ``P(`` or ``LP(`` count there as a note.

    Args:
        sig: ``CLNSIG`` value(s) joined by ``|``.
        conf: ``CLNSIGCONF`` value(s) joined by ``|``, or ``""``.
    """
    # Secondary values carry a leading underscore (``Pathogenic|_risk_factor``).
    text = "; ".join(
        v.strip("_").replace("_", " ") for v in sig.split("|") if v.strip("_")
    )
    if not conf or not text.startswith("Conflicting"):
        return text
    counts = []
    for item in conf.split("|"):
        name, _, count = item.partition("(")
        short = CLINVAR_SHORT.get(name, name.replace("_", " "))
        counts.append(f"{short}({count}" if count else short)
    return f"{text}[{'|'.join(counts)}]"


def _info_text(value: object) -> str:
    """Join a pysam INFO value (scalar or tuple) with ``|``."""
    if value is None:
        return ""
    if isinstance(value, tuple):
        return "|".join(str(v) for v in value)
    return str(value)


class ClinVarVcf:
    """The NCBI ClinVar VCF (``clinvar.vcf.gz`` with ``.tbi``)."""

    def __init__(self, path: Path) -> None:
        """Open the VCF.

        Args:
            path: Bgzip VCF with ``CLNSIG`` (contigs ``1``..``MT``).
        """
        self.path = path
        self._vcf = pysam.VariantFile(str(path))

    def close(self) -> None:
        """Close the file."""
        self._vcf.close()

    def query(
        self, chrom: str, pos: int, ref: str, alt: str
    ) -> list[dict[str, str]]:
        """Return ``clinvar`` and ``clinvar_vid`` of matching records.

        A record matches when its minimal allele equals the query's. Records
        without ``CLNSIG`` (for example oncogenicity-only ones) are skipped.
        """
        target = minimal_allele(pos, ref, alt)
        window = (max(0, pos - 2), pos + len(ref) + 2)
        rows = []
        for rec in _fetch_first(self._vcf.fetch, chrom, *window):
            sig = _info_text(rec.info.get("CLNSIG"))
            if not sig:
                continue
            for rec_alt in rec.alts or ():
                if minimal_allele(rec.pos, rec.ref, rec_alt) == target:
                    conf = _info_text(rec.info.get("CLNSIGCONF"))
                    rows.append(
                        {
                            "clinvar": clinvar_conflict_text(sig, conf),
                            "clinvar_vid": rec.id or "",
                        }
                    )
        return rows


def _open_clinvar(path: Path) -> ClinVarVcf | VariantTable:
    """Open ClinVar as a VCF (``.vcf.gz``) or as the legacy table."""
    if path.name.endswith((".vcf.gz", ".vcf.bgz")):
        return ClinVarVcf(path)
    return VariantTable(path, CLINVAR_COLUMNS)


class LookupTables:
    """The variant lookups of the given sources.

    Use as a context manager so the tabix files are closed. A source that is
    not given returns empty values.
    """

    def __init__(self, sources: Sources) -> None:
        """Open the tables of ``sources``.

        Args:
            sources: Run sources; ``clinvar``, ``hgmd``, ``taiwan_biobank``
                and ``default_transcripts`` are used when given.
        """
        self.clinvar = (
            _open_clinvar(sources.clinvar) if sources.clinvar else None
        )
        self.taiwan = (
            AlleleFreqTable(sources.taiwan_biobank, TAIWAN_BIOBANK_COLUMNS)
            if sources.taiwan_biobank
            else None
        )
        self.hgmd = (
            pysam.VariantFile(str(sources.hgmd)) if sources.hgmd else None
        )
        defaults = (
            load_default_transcripts(sources.default_transcripts)
            if sources.default_transcripts
            else {}
        )
        self.default_accessions: set[str] = set().union(*defaults.values())

    def __enter__(self) -> LookupTables:
        """Return self."""
        return self

    def __exit__(self, *exc: object) -> None:
        """Close the open files."""
        self.close()

    def close(self) -> None:
        """Close the tabix files."""
        for table in (self.clinvar, self.taiwan, self.hgmd):
            if table is not None:
                table.close()

    def hgmd_class(self, chrom: str, pos: int, ref: str, alt: str) -> str:
        """Return the HGMD variant class (``DM``, ``DM?``, ...) or ``""``.

        Matching is on position and alleles after minimal normalisation.
        """
        if self.hgmd is None:
            return ""
        target = minimal_allele(pos, ref, alt)
        window = (max(0, pos - 2), pos + len(ref) + 2)
        for rec in _fetch_first(self.hgmd.fetch, chrom, *window):
            for rec_alt in rec.alts or ():
                if minimal_allele(rec.pos, rec.ref, rec_alt) == target:
                    return _info_text(rec.info.get(HGMD_CLASS_KEY, "")).replace(
                        "|", ","
                    )
        return ""

    def variant_fields(
        self, chrom: str, pos: int, ref: str, alt: str
    ) -> dict[str, str]:
        """Return ClinVar, ClinVar_VID, Taiwan Biobank and HGMD values.

        The first matching row of each table is used; missing values and
        sources that are not given are empty strings.

        Returns:
            Dict with ``clinvar``, ``clinvar_vid``, ``taiwan_biobank`` and
            ``hgmd_class``.
        """
        clinvar = (
            self.clinvar.query(chrom, pos, ref, alt) if self.clinvar else []
        )
        taiwan = self.taiwan.query(chrom, pos, ref, alt) if self.taiwan else ""
        return {
            "clinvar": clinvar[0]["clinvar"] if clinvar else "",
            "clinvar_vid": clinvar[0]["clinvar_vid"] if clinvar else "",
            "taiwan_biobank": taiwan,
            "hgmd_class": self.hgmd_class(chrom, pos, ref, alt),
        }
