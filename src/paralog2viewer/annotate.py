# SPDX-License-Identifier: GPL-3.0-or-later
"""Annotation chain: one annotation record per unique allele.

Flow of :func:`annotate_alleles`:

1. :func:`sites_only_vcf` writes sites-only VCFs from the merged VCF, one
   line per unique allele with ``ID`` = ``datalayout.allele_key``. Explicit
   sequence alleles go to ``small.vcf``; symbolic and breakend alleles go to
   ``symbolic.vcf``.
2. A SQLite cache (:class:`RecordCache`) returns finished records keyed by
   (allele key, :meth:`Sources.fingerprint`, record schema version and
   paralog2viewer version). Only missing alleles continue.
3. With ``--vep-cache``, VEP annotates small variants (``--hgvs``) and then
   symbolic alleles. With ``--annovar`` and ``--intervar``, ANNOVAR runs on
   the small variants (only the databases InterVar reads, plus dbNSFP for
   REVEL and CADD) and InterVar gives the ACMG class. The two branches run
   at the same time in two threads.
4. ClinVar, HGMD and Taiwan Biobank are looked up by position and allele
   (:mod:`paralog2viewer.lookups`). ``W/annotation/records.jsonl.gz`` has one
   JSON object per allele in the order of first appearance in the merged VCF.

Record schema (``RECORD_FIELDS``; every key is always present; a source that
was not given leaves ``""``, ``None`` or ``[]``):

* ``allele_key``, ``chrom``, ``pos`` (1-based), ``ref``, ``alt``,
  ``symbolic`` (bool).
* ``vep_symbols``: distinct VEP gene symbols of transcript rows, in order.
* Chosen transcript (:func:`choose_transcript`): ``transcript_source``,
  ``consequence`` (VEP terms, ``;``-joined; symbolic alleles: the sorted union
  over all rows), ``gene`` (symbol), ``transcript``, ``hgvsc``, ``hgvsp``.
* ``max_af``: VEP ``MAX_AF`` (gnomAD v4.1 exome/genome and 1000 Genomes
  populations), or None.
* ``revel``, ``cadd_phred``: ANNOVAR dbNSFP ``REVEL_score`` and
  ``CADD_phred`` (``""`` without ANNOVAR); ``annovar_genes``: refGene and
  knownGene symbols; ``aachange_refgene``: ANNOVAR refGene amino-acid
  change, used when VEP gives none.
* ``intervar``: the InterVar summary string; ``intervar_class``:
  Pathogenic, Likely pathogenic, Uncertain significance, Likely benign,
  Benign, or ``""``.
* ``clinvar``, ``clinvar_vid``, ``taiwan_biobank``, ``hgmd_class``.

Coordinates are 1-based VCF coordinates of the normalized merged VCF.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import re
import sqlite3
from collections.abc import Iterator, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import pysam

from paralog2viewer import __version__, proc
from paralog2viewer.datalayout import allele_key, bare_chrom
from paralog2viewer.lookups import LookupTables
from paralog2viewer.sources import Sources

LOGGER = logging.getLogger("paralog2viewer")

RECORD_SCHEMA_VERSION = "4"
# Cache key part: a code upgrade never reuses records of another version.
CACHE_SCHEMA = f"{RECORD_SCHEMA_VERSION}+{__version__}"
RECORD_FIELDS: tuple[str, ...] = (
    "allele_key",
    "chrom",
    "pos",
    "ref",
    "alt",
    "symbolic",
    "vep_symbols",
    "transcript_source",
    "consequence",
    "gene",
    "transcript",
    "hgvsc",
    "hgvsp",
    "max_af",
    "revel",
    "cadd_phred",
    "annovar_genes",
    "aachange_refgene",
    "intervar",
    "intervar_class",
    "clinvar",
    "clinvar_vid",
    "taiwan_biobank",
    "hgmd_class",
)

# Column of the VEP tab output that holds the VCF ID; a constant so the
# join can be adapted if VEP names it differently.
VEP_KEY_COLUMN = "#Uploaded_variation"
VEP_ASSEMBLY = "GRCh38"
VEP_CACHE_VERSION = "116"
# Added to the earlier VEP options. --mane is needed for MANE_SELECT in the
# output; its name in VEP 116 is not verified.
VEP_ADDED_OPTIONS = ("--hgvs", "--mane")
VEP_SYMBOLIC_OPTIONS = ("--canonical", "--numbers", "--mane")
# Databases InterVar reads (its config.ini ``database_names``), in that
# order, with the ANNOVAR operation of each. dbNSFP also gives REVEL and
# CADD. A versioned name (clinvar, dbnsfp) uses the newest
# ``hg38_<name>*.txt`` found in humandb (:func:`annovar_protocol`).
ANNOVAR_DATABASES: tuple[tuple[str, str], ...] = (
    ("refGene", "g"),
    ("esp6500siv2_all", "f"),
    ("1000g2015aug_all", "f"),
    ("avsnp147", "f"),
    ("dbnsfp", "f"),
    ("clinvar_", "f"),
    ("gnomad_genome", "f"),
    ("dbscsnv11", "f"),
    ("rmsk", "r"),
    ("ensGene", "g"),
    ("knownGene", "g"),
)
# InterVar reads the ``avsnp147`` column by name, so that one is not
# versioned; dbnsfp and clinvar fields keep their names across versions.
_VERSIONED = ("dbnsfp", "clinvar_")
# Protocol name -> stem of its humandb file when the two differ.
ANNOVAR_FILE_STEMS = {"1000g2015aug_all": "ALL.sites.2015_08"}


def annovar_file(name: str) -> str:
    """Return the humandb file name of an ANNOVAR protocol name."""
    return f"hg38_{ANNOVAR_FILE_STEMS.get(name, name)}.txt"


# With -vcfinput -otherinfo, ANNOVAR writes zygosity, quality and depth as
# Otherinfo1-3, then the original VCF columns CHROM, POS, ID, REF, ALT, ...
OTHERINFO_VCF_START = 3
OTHERINFO_CHROM, OTHERINFO_POS, OTHERINFO_REF, OTHERINFO_ALT = 0, 1, 3, 4
INTERVAR_COLUMN_PREFIX = "InterVar and Evidence"
ENSEMBL_ID_RE = re.compile(r"ENS[A-Z]*[GT]\d")
INTERVAR_CLASS_RE = re.compile(r"InterVar:\s*(.*?)\s+PVS1=")
INTERVAR_CLASSES = (
    "Pathogenic",
    "Likely pathogenic",
    "Uncertain significance",
    "Likely benign",
    "Benign",
)
PLP_CLINVAR = frozenset(
    {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
)
PLP_INTERVAR = frozenset({"Pathogenic", "Likely pathogenic"})
HGMD_P = frozenset({"DM"})  # HGMD disease-causing mutation
HGMD_LP = frozenset({"DM?"})  # HGMD likely disease-causing mutation
SMALL_ALLELE_RE = re.compile(r"^[ACGTNacgtn]+$")
SYMBOLIC_INFO_KEYS = ("END", "SVTYPE", "SVLEN", "CIPOS", "CIEND", "MATEID")
REFSEQ_RE = re.compile(r"^(NM|NR|XM|XR)_")


# ANNOVAR ``-thread``: measured on one sample (4,111 alleles, one run each,
# whole step): 1 thread 49.9 s, 4 threads 52.0 s, 8 threads 69.9 s, 16
# threads 109.3 s. More threads were slower, and the multianno table is the
# same except the order of repeat names in the rmsk column, which varies from
# run to run.
ANNOVAR_THREADS = 1
# VEP ``--fork``. Larger values (16: 37 s, 32: 35 s against 41 s for 8) do not
# shorten the run because the ANNOVAR -> InterVar chain (about 65 s) is the
# longer branch, and they change a few VEP rows (HGNC ids differ between fork
# counts), so the value stays fixed whatever the budget.
VEP_FORK = 8


@dataclass(frozen=True)
class ToolPaths:
    """Executables of the annotators.

    Attributes:
        vep: VEP executable.
        perl: Perl executable used for ANNOVAR.
        python: Python executable used for InterVar.
    """

    vep: str = "vep"
    perl: str = "perl"
    python: str = "python3"


@dataclass(frozen=True)
class Allele:
    """One unique allele of the merged VCF (1-based POS)."""

    chrom: str
    pos: int
    ref: str
    alt: str
    symbolic: bool
    info: str = "."

    @property
    def key(self) -> str:
        """The allele key (``chrom:pos:ref:alt``)."""
        return allele_key(self.chrom, self.pos, self.ref, self.alt)


@dataclass
class SitesVcfs:
    """Result of :func:`sites_only_vcf`.

    Attributes:
        small: Sites-only VCF of explicit sequence alleles, or None if empty.
        symbolic: Sites-only VCF of symbolic/breakend alleles, or None.
        alleles: All written alleles in output order.
    """

    small: Path | None
    symbolic: Path | None
    alleles: list[Allele] = field(default_factory=list)


def _info_string(rec: pysam.VariantRecord) -> str:
    """Return the symbolic-allele INFO fields kept for VEP."""
    parts = []
    for key in SYMBOLIC_INFO_KEYS:
        if key not in rec.info or key == "END":
            continue
        value = rec.info[key]
        if isinstance(value, tuple):
            value = ",".join(str(v) for v in value)
        parts.append(f"{key}={value}")
    if rec.alts and any(a.startswith("<") for a in rec.alts):
        parts.insert(0, f"END={rec.stop}")
    return ";".join(parts) or "."


def read_alleles(merged_vcf: Path) -> tuple[list[str], list[Allele]]:
    """Read unique alleles from a merged VCF.

    Multi-allelic records give one allele per ALT. Alleles repeated in
    several records, or present in several haplotype columns, are listed
    once (first occurrence). ``*`` and ``.`` ALT values are skipped.

    Args:
        merged_vcf: VCF or VCF.gz, haplotypes as sample columns.

    Returns:
        Header lines without FORMAT lines and sample names, and the alleles.
    """
    alleles: dict[str, Allele] = {}
    with pysam.VariantFile(str(merged_vcf)) as vcf:
        header = [
            line
            for line in str(vcf.header).splitlines()
            if line.startswith("##") and not line.startswith("##FORMAT")
        ]
        for rec in vcf:
            for alt in rec.alts or ():
                if alt in ("*", "."):
                    continue
                small = bool(
                    SMALL_ALLELE_RE.match(alt)
                    and SMALL_ALLELE_RE.match(rec.ref)
                )
                allele = Allele(
                    rec.chrom,
                    rec.pos,
                    rec.ref,
                    alt,
                    not small,
                    "." if small else _info_string(rec),
                )
                previous = alleles.setdefault(allele.key, allele)
                if previous.info != allele.info:
                    LOGGER.warning(
                        "allele key %s: differing INFO (%s vs %s); first kept",
                        allele.key,
                        previous.info,
                        allele.info,
                    )
    return header, list(alleles.values())


def _write_sites(
    path: Path, header: Sequence[str], rows: Sequence[Allele]
) -> None:
    """Write a sites-only VCF."""
    have = "\n".join(header)
    lines = list(header)
    for key, number, kind, text in (
        ("END", "1", "Integer", "End position"),
        ("SVTYPE", "1", "String", "SV type"),
        ("SVLEN", ".", "Integer", "SV length"),
    ):
        if f"##INFO=<ID={key}," not in have:
            lines.append(
                f"##INFO=<ID={key},Number={number},Type={kind},"
                f'Description="{text}">'
            )
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    lines.extend(
        f"{a.chrom}\t{a.pos}\t{a.key}\t{a.ref}\t{a.alt}\t.\t.\t{a.info}"
        for a in rows
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def sites_only_vcf(
    merged_vcf: Path, out_dir: Path, only: set[str] | None = None
) -> SitesVcfs:
    """Write sites-only VCFs, one line per unique allele.

    Args:
        merged_vcf: The merged VCF (``W/merged.vcf.gz``).
        out_dir: Output directory; ``small.vcf`` and ``symbolic.vcf`` are
            written there when they have alleles.
        only: If given, write only alleles with these keys.

    Returns:
        The paths and the alleles written.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    header, alleles = read_alleles(merged_vcf)
    if only is not None:
        alleles = [a for a in alleles if a.key in only]
    small = [a for a in alleles if not a.symbolic]
    symbolic = [a for a in alleles if a.symbolic]
    result = SitesVcfs(None, None, alleles)
    if small:
        result.small = out_dir / "small.vcf"
        _write_sites(result.small, header, small)
    if symbolic:
        result.symbolic = out_dir / "symbolic.vcf"
        _write_sites(result.symbolic, header, symbolic)
    return result


# --- cache -----------------------------------------------------------------


class RecordCache:
    """SQLite cache of finished records.

    Keyed by (allele key, source fingerprint, schema version and tool
    version), so a source, schema or code change never returns stale
    records. The ``data_checksum`` column holds the source fingerprint.
    """

    def __init__(self, path: Path, data_checksum: str) -> None:
        """Open or create the cache file.

        Args:
            path: SQLite file.
            data_checksum: :meth:`Sources.fingerprint` of the run.
        """
        path.parent.mkdir(parents=True, exist_ok=True)
        self._checksum = data_checksum
        self._db = sqlite3.connect(path)
        self._db.execute(
            "CREATE TABLE IF NOT EXISTS records ("
            "allele_key TEXT NOT NULL, data_checksum TEXT NOT NULL, "
            "schema_version TEXT NOT NULL, record TEXT NOT NULL, "
            "PRIMARY KEY (allele_key, data_checksum, schema_version))"
        )
        self._db.commit()

    def close(self) -> None:
        """Close the database."""
        self._db.close()

    def get_many(self, keys: Sequence[str]) -> dict[str, dict]:
        """Return the cached records among ``keys``."""
        found: dict[str, dict] = {}
        for start in range(0, len(keys), 500):
            chunk = keys[start : start + 500]
            marks = ",".join("?" * len(chunk))
            rows = self._db.execute(
                "SELECT allele_key, record FROM records WHERE "
                "data_checksum=? AND schema_version=? "
                f"AND allele_key IN ({marks})",
                [self._checksum, CACHE_SCHEMA, *chunk],
            )
            found.update({k: json.loads(r) for k, r in rows})
        return found

    def put_many(self, records: Sequence[Mapping]) -> None:
        """Store records (replacing existing ones)."""
        self._db.executemany(
            "INSERT OR REPLACE INTO records VALUES (?, ?, ?, ?)",
            [
                (
                    r["allele_key"],
                    self._checksum,
                    CACHE_SCHEMA,
                    json.dumps(r),
                )
                for r in records
            ],
        )
        self._db.commit()


# --- annotator commands ----------------------------------------------------


def vep_command(
    cache: Path,
    reference: Path,
    vcf: Path,
    output: Path,
    threads: int,
    symbolic: bool,
    tools: ToolPaths = ToolPaths(),
) -> list[str]:
    """Return the VEP command line (offline, merged cache, tab output).

    Args:
        cache: VEP cache root (holds ``homo_sapiens_merged``).
        reference: Reference FASTA.
        vcf: Sites-only VCF.
        output: Output tab file.
        threads: VEP ``--fork`` (omitted when 1).
        symbolic: Use the short symbolic/breakend option set.
        tools: Executable locations.
    """
    cmd = [
        tools.vep,
        "--input_file", str(vcf),
        "--output_file", str(output),
        "--format", "vcf",
    ]  # fmt: skip
    if symbolic:
        cmd += ["--symbol", *VEP_SYMBOLIC_OPTIONS]
    else:
        cmd += [
            "--symbol", "--numbers", "--canonical", "--biotype",
            "--af_gnomad", "--af_1kg", "--max_af", "--variant_class",
            *VEP_ADDED_OPTIONS,
        ]  # fmt: skip
    cmd += ["--assembly", VEP_ASSEMBLY, "--force_overwrite"]
    if threads > 1:
        cmd += ["--fork", str(threads)]
    if not symbolic:
        cmd += ["--use_given_ref", "--buffer_size", "262144"]
    cmd += [
        "--dir", str(cache),
        "--offline",
        "--fasta", str(reference),
        "--merged",
        "--cache_version", VEP_CACHE_VERSION,
        "--tab",
    ]  # fmt: skip
    return cmd


def annovar_protocol(humandb: Path) -> tuple[str, str]:
    """Return ANNOVAR ``-protocol`` and ``-operation`` for InterVar.

    Every database of ``ANNOVAR_DATABASES`` found in ``humandb`` is used; a
    versioned one (``dbnsfp``, ``clinvar_``) takes the newest
    ``hg38_<name><version>.txt``. A run checks first that none is missing
    (:func:`missing_annovar_databases`), because InterVar then reads a wrong
    column; here a missing one is left out and logged.

    Args:
        humandb: ANNOVAR database directory.

    Returns:
        Comma-joined protocol and operation strings.
    """
    names, ops = [], []
    for name, op in ANNOVAR_DATABASES:
        if name in _VERSIONED:
            found = sorted(
                p.name.removeprefix("hg38_").removesuffix(".txt")
                for p in humandb.glob(f"hg38_{name}*.txt")
                if not p.name.endswith(("Mrna.fa", ".idx"))
            )
            found = [f for f in found if not f.endswith("Mrna")]
            if not found:
                LOGGER.warning("ANNOVAR database %s* not in %s", name, humandb)
                continue
            names.append(found[-1])
        elif (humandb / annovar_file(name)).is_file():
            names.append(name)
        else:
            LOGGER.warning("ANNOVAR database %s not in %s", name, humandb)
            continue
        ops.append(op)
    return ",".join(names), ",".join(ops)


def missing_annovar_databases(humandb: Path) -> list[str]:
    """Return the ``ANNOVAR_DATABASES`` names that ``humandb`` lacks."""
    missing = []
    for name, _ in ANNOVAR_DATABASES:
        if name in _VERSIONED:
            found = [
                p
                for p in humandb.glob(f"hg38_{name}*.txt")
                if not p.name.endswith("Mrna.txt")
            ]
        else:
            found = [humandb / annovar_file(name)]
        if not any(p.is_file() for p in found):
            missing.append(name)
    return missing


def annovar_command(
    sources: Sources,
    vcf: Path,
    out_prefix: Path,
    threads: int,
    tools: ToolPaths = ToolPaths(),
) -> list[str]:
    """Return the ANNOVAR ``table_annovar.pl`` command.

    ``-thread``/``--maxgenethread`` are kept from the Nextflow version and are
    not independently verified against the ANNOVAR documentation.
    """
    protocol, operation = annovar_protocol(sources.humandb)
    return [
        tools.perl, f"{sources.annovar}/table_annovar.pl", str(vcf),
        str(sources.humandb),
        "-buildver", "hg38", "-out", str(out_prefix),
        "-protocol", protocol,
        "-operation", operation,
        "-vcfinput", "-otherinfo",
        "-thread", str(threads), "--maxgenethread", str(threads),
        "-mingenelinecount", "1",
    ]  # fmt: skip


def intervar_command(
    sources: Sources,
    avinput: Path,
    out_prefix: Path,
    tools: ToolPaths = ToolPaths(),
) -> list[str]:
    """Return the InterVar command (``--skip_annovar``)."""
    d = sources.annovar
    return [
        tools.python, f"{sources.intervar}/Intervar.py",
        f"--input={avinput}", "--input_type=AVinput",
        f"--output={out_prefix}", "--buildver=hg38",
        f"--database_intervar={sources.intervar_db}",
        f"--table_annovar={d}/table_annovar.pl",
        f"--convert2annovar={d}/convert2annovar.pl",
        f"--annotate_variation={d}/annotate_variation.pl",
        f"--database_locat={sources.humandb}",
        "--skip_annovar",
    ]  # fmt: skip


# --- parsing and joining ---------------------------------------------------


# The fixed leading columns of VEP's tab output. VEP ``--tab`` writes every
# further field (SYMBOL, HGVSc, MANE_SELECT, MAX_AF, ...) as its own column;
# the default text format packs them into one ``Extra`` column instead.
VEP_FIXED_COLUMNS = frozenset(
    {
        VEP_KEY_COLUMN, "Location", "Allele", "Gene", "Feature",
        "Feature_type", "Consequence", "cDNA_position", "CDS_position",
        "Protein_position", "Amino_acids", "Codons", "Existing_variation",
        "Extra",
    }
)  # fmt: skip


def read_vep_tab(path: Path) -> list[dict[str, str]]:
    """Read a VEP ``--tab`` file into row dicts.

    Lines starting ``##`` are skipped; the line starting with ``#`` is the
    header. Every column after the fixed ones, and every ``KEY=VALUE`` pair
    of an ``Extra`` column if there is one, is stored under ``"_extra"`` (a
    dict); VEP's ``-`` placeholder is kept and read as empty later.
    """
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("##") or not line:
                continue
            if line.startswith("#"):
                header = line.split("\t")
                continue
            if header is None:
                raise ValueError(f"{path}: data before VEP header")
            row = dict(zip(header, line.split("\t"), strict=False))
            extra = {k: v for k, v in row.items() if k not in VEP_FIXED_COLUMNS}
            for item in row.get("Extra", "").split(";"):
                name, _, value = item.partition("=")
                if name:
                    extra[name] = value
            row["_extra"] = extra  # type: ignore[assignment]
            rows.append(row)
    return rows


def vep_location_allele(allele: Allele) -> tuple[str, int, int, str]:
    """Return how VEP reports an allele: (bare chrom, lo, hi, allele).

    VEP drops the first base when REF and ALT share it, writes ``-`` for an
    empty allele, and reports an insertion with start after end; ``lo`` and
    ``hi`` are sorted so the order does not matter.
    """
    ref, alt, start = allele.ref, allele.alt, allele.pos
    if ref[:1] == alt[:1]:
        ref, alt, start = ref[1:], alt[1:], start + 1
    end = start + len(ref) - 1
    lo, hi = sorted((start, end))
    return bare_chrom(allele.chrom), lo, hi, alt or "-"


def _row_location_allele(row: Mapping) -> tuple[str, int, int, str] | None:
    """Return (bare chrom, lo, hi, allele) of a VEP row, or None."""
    chrom, _, span = row.get("Location", "").partition(":")
    numbers = [int(n) for n in re.findall(r"\d+", span)]
    if not chrom or not numbers:
        return None
    return bare_chrom(chrom), min(numbers), max(numbers), row.get("Allele", "")


def group_vep_rows(
    rows: Sequence[dict], alleles: Sequence[Allele]
) -> dict[str, list[dict]]:
    """Assign VEP rows to allele keys.

    Primary join: ``#Uploaded_variation`` equals the allele key. Fallback
    for rows whose ID is not a known key: Location and Allele with VEP's
    indel trimming.
    """
    known = {a.key for a in alleles}
    by_loc: dict[tuple[str, int, int, str], list[str]] = {}
    for a in alleles:
        by_loc.setdefault(vep_location_allele(a), []).append(a.key)
    grouped: dict[str, list[dict]] = {}
    for row in rows:
        ident = row.get(VEP_KEY_COLUMN, "")
        if ident in known:
            grouped.setdefault(ident, []).append(row)
            continue
        loc = _row_location_allele(row)
        keys = by_loc.get(loc, []) if loc else []
        if len(keys) == 1:
            grouped.setdefault(keys[0], []).append(row)
        else:
            LOGGER.warning("VEP row not joined to an allele: %s", ident)
    return grouped


def _dash(value: str | None) -> str:
    """Map VEP's ``-`` placeholder to an empty string."""
    return "" if value in (None, "-") else str(value)


def vep_transcripts(rows: Sequence[Mapping]) -> list[dict]:
    """Convert VEP rows of one allele to transcript dicts (see module doc)."""
    out = []
    for row in rows:
        extra = row.get("_extra", {})
        out.append(
            {
                "feature": _dash(row.get("Feature")),
                "feature_type": _dash(row.get("Feature_type")),
                "gene_id": _dash(row.get("Gene")),
                "symbol": _dash(extra.get("SYMBOL")),
                "consequence": _dash(row.get("Consequence")),
                "impact": _dash(extra.get("IMPACT")),
                "biotype": _dash(extra.get("BIOTYPE")),
                "canonical": _dash(extra.get("CANONICAL")),
                "mane_select": _dash(extra.get("MANE_SELECT")),
                "mane_plus_clinical": _dash(extra.get("MANE_PLUS_CLINICAL")),
                "exon": _dash(extra.get("EXON")),
                "intron": _dash(extra.get("INTRON")),
                "hgvsc": _dash(extra.get("HGVSc")),
                "hgvsp": _dash(extra.get("HGVSp")),
                "cdna_position": _dash(row.get("cDNA_position")),
                "cds_position": _dash(row.get("CDS_position")),
                "protein_position": _dash(row.get("Protein_position")),
                "amino_acids": _dash(row.get("Amino_acids")),
                "codons": _dash(row.get("Codons")),
            }
        )
    return out


def vep_max_af(rows: Sequence[Mapping]) -> float | None:
    """Return the first numeric VEP ``MAX_AF`` over an allele's rows."""
    for row in rows:
        value = row.get("_extra", {}).get("MAX_AF", "")
        try:
            return float(value)
        except ValueError:
            continue
    return None


def _unversioned(accession: str) -> str:
    """Strip the version suffix from a transcript accession."""
    return accession.split(".")[0]


def choose_transcript(
    transcripts: Sequence[dict], default_accessions: set[str]
) -> tuple[dict | None, str]:
    """Pick the transcript whose fields fill the table.

    Order: a transcript listed in DefaultTranscript.tsv (version ignored);
    the MANE Select transcript (the row whose accession equals a row's
    ``MANE_SELECT`` value, else any row carrying that value); the canonical
    RefSeq transcript; any canonical transcript; the first transcript row;
    the first row of any kind.

    Returns:
        The chosen dict (or None without rows) and the source label.
    """
    rows = [t for t in transcripts if t["feature_type"] == "Transcript"]
    for t in rows:
        if _unversioned(t["feature"]) in default_accessions:
            return t, "default_transcript"
    mane = {_unversioned(t["mane_select"]) for t in rows if t["mane_select"]}
    for t in rows:
        if _unversioned(t["feature"]) in mane:
            return t, "mane_select"
    for t in rows:
        if t["mane_select"]:
            return t, "mane_select"
    for t in rows:
        if t["canonical"] == "YES" and REFSEQ_RE.match(t["feature"]):
            return t, "canonical_refseq"
    for t in rows:
        if t["canonical"] == "YES":
            return t, "canonical"
    if rows:
        return rows[0], "first_transcript"
    if transcripts:
        return transcripts[0], "first_row"
    return None, "none"


def read_multianno(path: Path) -> dict[str, dict[str, str]]:
    """Read ANNOVAR's multianno table keyed by the original VCF allele.

    The key is built from the VCF chrom, pos, ref and alt that
    ``-vcfinput -otherinfo`` keeps after the zygosity/quality/depth columns,
    because ANNOVAR rewrites indel coordinates in its own columns.

    Returns:
        Allele key -> column dict without ``Otherinfo*`` columns.
    """
    out: dict[str, dict[str, str]] = {}
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        first_other = next(
            (i for i, n in enumerate(header) if n.startswith("Otherinfo")),
            None,
        )
        if first_other is None:
            raise ValueError(f"{path}: no Otherinfo columns (-otherinfo)")
        start = first_other + OTHERINFO_VCF_START
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            if len(cells) <= start + OTHERINFO_ALT:
                raise ValueError(f"{path}: row lacks VCF columns: {line[:80]}")
            key = allele_key(
                cells[start + OTHERINFO_CHROM],
                int(cells[start + OTHERINFO_POS]),
                cells[start + OTHERINFO_REF],
                cells[start + OTHERINFO_ALT],
            )
            out[key] = dict(
                zip(header[:first_other], cells[:first_other], strict=True)
            )
    return out


def _annovar_id(cols: Mapping[str, str]) -> tuple[str, ...]:
    """Return the (Chr, Start, End, Ref, Alt) join key of a row."""
    return (
        bare_chrom(cols["Chr"]),
        cols["Start"],
        cols["End"],
        cols["Ref"],
        cols["Alt"],
    )


def read_intervar(path: Path) -> dict[tuple[str, ...], str]:
    """Read InterVar's ``.intervar`` file.

    InterVar writes one line per gene for an intergenic variant; the first
    line is kept, as in the baseline (verified on all 40 rows that differ).

    Returns:
        (bare Chr, Start, End, Ref, Alt) -> the raw ``InterVar and
        Evidence`` text.
    """
    out: dict[tuple[str, ...], str] = {}
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").lstrip("#").split("\t")
        column = next(
            (i for i, n in enumerate(header) if INTERVAR_COLUMN_PREFIX in n),
            None,
        )
        if column is None:
            raise ValueError(f"{path}: no {INTERVAR_COLUMN_PREFIX!r} column")
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            if len(cells) <= column:
                continue
            out.setdefault((bare_chrom(cells[0]), *cells[1:5]), cells[column])
    return out


def intervar_class(text: str) -> str:
    """Return the class in an InterVar summary string, or ``""``."""
    match = INTERVAR_CLASS_RE.search(text)
    if match and match.group(1) in INTERVAR_CLASSES:
        return match.group(1)
    return ""


def _annovar_genes(annovar: Mapping[str, str]) -> list[str]:
    """Return gene symbols from ANNOVAR's refGene and knownGene columns.

    This is the gene set the baseline Panel, Phenotypes and Inheritance
    lookups use (verified on all baseline rows): ``Gene.refGene`` then
    ``Gene.knownGene``, distance annotations removed, Ensembl transcript or
    gene IDs dropped, duplicates removed. ``Gene.ensGene`` is not used.
    """
    lower = {name.lower(): value for name, value in annovar.items()}
    symbols: list[str] = []
    for column in ("gene.refgene", "gene.knowngene"):
        text = re.sub(r"\([^)]*\)", "", lower.get(column, "."))
        symbols += [
            s
            for s in re.split(r"[;,]", text)
            if s and s != "." and not ENSEMBL_ID_RE.match(s)
        ]
    return list(dict.fromkeys(symbols))


def _vep_symbols(transcripts: Sequence[Mapping]) -> list[str]:
    """Return distinct VEP gene symbols of transcript rows, in order."""
    symbols = (
        t["symbol"]
        for t in transcripts
        if t["feature_type"] == "Transcript" and t["symbol"]
    )
    return list(dict.fromkeys(symbols))


def _aachange_refgene(annovar: Mapping[str, str]) -> str:
    """Return ANNOVAR's refGene amino-acid change text, or ``""``."""
    lower = {k.lower(): v for k, v in annovar.items()}
    for key in ("aachange.refgenewithver", "aachange.refgene"):
        if lower.get(key, ".") not in ("", "."):
            return lower[key]
    return ""


def build_record(
    allele: Allele,
    vep_rows: Sequence[Mapping],
    annovar: Mapping[str, str] | None,
    intervar: str,
    tables: LookupTables,
) -> dict:
    """Join all sources for one allele into a record.

    Args:
        allele: The allele.
        vep_rows: VEP rows of this allele (from :func:`read_vep_tab`).
        annovar: ANNOVAR columns, or None (no ANNOVAR, symbolic or dropped
            allele).
        intervar: Raw InterVar text, or ``""``.
        tables: Open lookup tables.
    """
    transcripts = vep_transcripts(vep_rows)
    chosen, source = choose_transcript(transcripts, tables.default_accessions)
    chosen = chosen or {}
    annovar = dict(annovar or {})
    lower = {k.lower(): v for k, v in annovar.items()}
    if allele.symbolic:
        terms = {
            term
            for t in transcripts
            for term in t["consequence"].split(",")
            if term
        }
        consequence = ";".join(sorted(terms))
    else:
        consequence = chosen.get("consequence", "").replace(",", ";")
    record = {
        "allele_key": allele.key,
        "chrom": allele.chrom,
        "pos": allele.pos,
        "ref": allele.ref,
        "alt": allele.alt,
        "symbolic": allele.symbolic,
        "vep_symbols": _vep_symbols(transcripts),
        "transcript_source": source,
        "consequence": consequence,
        "gene": chosen.get("symbol", ""),
        "transcript": chosen.get("feature", ""),
        "hgvsc": chosen.get("hgvsc", ""),
        "hgvsp": chosen.get("hgvsp", ""),
        "max_af": vep_max_af(vep_rows),
        "revel": lower.get("revel_score", ""),
        "cadd_phred": lower.get("cadd_phred", ""),
        "annovar_genes": _annovar_genes(annovar),
        "aachange_refgene": _aachange_refgene(annovar),
        "intervar": intervar,
        "intervar_class": intervar_class(intervar),
        **tables.variant_fields(
            allele.chrom, allele.pos, allele.ref, allele.alt
        ),
    }
    return {name: record[name] for name in RECORD_FIELDS}


# --- orchestration ---------------------------------------------------------


def _run_env(directory: Path) -> dict[str, str]:
    """Return HOME/cache variables that keep tool state in ``directory``."""
    return {"HOME": str(directory), "XDG_CACHE_HOME": str(directory / ".cache")}


def _vep_branch(
    sources: Sources,
    reference: Path,
    sites: SitesVcfs,
    ann_dir: Path,
    threads: int,
    tools: ToolPaths,
) -> None:
    """Run VEP on the small and then the symbolic sites-only VCF."""
    env = _run_env(ann_dir)
    for vcf, name, symbolic in (
        (sites.small, "small.vep.txt", False),
        (sites.symbolic, "symbolic.vep.txt", True),
    ):
        if vcf is not None:
            cmd = vep_command(
                sources.vep_cache,
                reference,
                vcf,
                ann_dir / name,
                threads,
                symbolic,
                tools,
            )
            proc.run(cmd, cwd=ann_dir, env=env)


def _annovar_branch(
    sources: Sources,
    sites: SitesVcfs,
    ann_dir: Path,
    tools: ToolPaths,
) -> None:
    """Run ANNOVAR then InterVar on the small-variant VCF."""
    if sites.small is None:
        return
    env = _run_env(ann_dir)
    prefix = ann_dir / "small"
    proc.run(
        annovar_command(sources, sites.small, prefix, ANNOVAR_THREADS, tools),
        cwd=ann_dir,
        env=env,
    )
    proc.run(
        intervar_command(sources, ann_dir / "small.avinput", prefix, tools),
        cwd=ann_dir,
        env=env,
    )
    if not (ann_dir / "small.hg38_multianno.txt.intervar").stat().st_size:
        raise proc.ToolError("InterVar wrote an empty output")


def run_annotators(
    sources: Sources,
    reference: Path,
    sites: SitesVcfs,
    ann_dir: Path,
    threads: int,
    tools: ToolPaths = ToolPaths(),
) -> None:
    """Run VEP and ANNOVAR->InterVar (each only if given) in two threads.

    Raises:
        ToolError: If any command fails.
    """
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = []
        if sources.vep_cache is not None:
            futures.append(
                pool.submit(
                    _vep_branch, sources, reference, sites, ann_dir, threads,
                    tools,
                )
            )  # fmt: skip
        if sources.acmg:
            futures.append(
                pool.submit(_annovar_branch, sources, sites, ann_dir, tools)
            )
        for future in futures:
            future.result()


def annotate_new_alleles(
    sources: Sources,
    reference: Path,
    merged_vcf: Path,
    keys: set[str],
    ann_dir: Path,
    threads: int,
    tools: ToolPaths = ToolPaths(),
) -> list[dict]:
    """Annotate the alleles in ``keys`` and return their records."""
    sites = sites_only_vcf(merged_vcf, ann_dir, only=keys)
    run_annotators(sources, reference, sites, ann_dir, threads, tools)
    vep_rows: list[dict] = []
    for name in ("small.vep.txt", "symbolic.vep.txt"):
        if (ann_dir / name).exists():
            vep_rows += read_vep_tab(ann_dir / name)
    grouped = group_vep_rows(vep_rows, sites.alleles)
    annovar: dict[str, dict[str, str]] = {}
    intervar: dict[tuple[str, ...], str] = {}
    if sites.small is not None and sources.acmg:
        annovar = read_multianno(ann_dir / "small.hg38_multianno.txt")
        intervar = read_intervar(ann_dir / "small.hg38_multianno.txt.intervar")
    records = []
    with LookupTables(sources) as tables:
        for allele in sites.alleles:
            cols = annovar.get(allele.key)
            text = intervar.get(_annovar_id(cols), "") if cols else ""
            records.append(
                build_record(
                    allele, grouped.get(allele.key, []), cols, text, tables
                )
            )
    return records


def _reference_identity(reference: Path) -> str:
    """Return path, size and modification time of the reference FASTA."""
    try:
        stat = reference.stat()
    except OSError:
        return str(reference)
    return f"{reference.resolve()}\t{stat.st_size}\t{int(stat.st_mtime)}"


def annotate_alleles(
    merged_vcf: Path,
    reference: Path,
    sources: Sources,
    work_dir: Path,
    cache_path: Path,
    threads: int,
    tools: ToolPaths = ToolPaths(),
) -> Path:
    """Annotate every unique allele of the merged VCF.

    Args:
        merged_vcf: ``W/merged.vcf.gz``.
        reference: Reference FASTA.
        sources: Annotation sources; their fingerprint keys the cache.
        work_dir: Run work directory ``W``; files go to ``W/annotation``.
        cache_path: SQLite cache file (may be shared across runs).
        threads: VEP ``--fork`` (ANNOVAR uses ``ANNOVAR_THREADS``).
        tools: Annotator locations.

    Returns:
        ``W/annotation/records.jsonl.gz``, one JSON record per allele.
    """
    ann_dir = work_dir / "annotation"
    ann_dir.mkdir(parents=True, exist_ok=True)
    _, alleles = read_alleles(merged_vcf)
    order = [a.key for a in alleles]
    # The reference sets VEP's HGVS, so it is part of the key.
    key = hashlib.sha256(
        f"{sources.fingerprint()}\t{_reference_identity(reference)}".encode()
    ).hexdigest()
    cache = RecordCache(cache_path, key)
    try:
        records = cache.get_many(order)
        missing = {k for k in order if k not in records}
        LOGGER.info(
            "annotation: %d alleles, %d cached, %d to annotate",
            len(order),
            len(records),
            len(missing),
        )
        if missing:
            fresh = annotate_new_alleles(
                sources,
                reference,
                merged_vcf,
                missing,
                ann_dir,
                threads,
                tools,
            )
            cache.put_many(fresh)
            records.update({r["allele_key"]: r for r in fresh})
    finally:
        cache.close()
    out = ann_dir / "records.jsonl.gz"
    with open(out, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            for key in order:
                line = json.dumps(records[key]) + "\n"
                gz.write(line.encode("utf-8"))
    return out


def read_records(path: Path) -> Iterator[dict]:
    """Yield records from ``records.jsonl.gz``."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            yield json.loads(line)


def is_pathogenic(record: Mapping) -> bool:
    """Return True if ClinVar, InterVar or HGMD says P/LP (HGMD: DM, DM?).

    A ClinVar "Conflicting classifications" entry is not Pathogenic. Exact
    match of the classification: the ClinVar value (spaces read as
    underscores) against {Pathogenic, Likely_pathogenic,
    Pathogenic/Likely_pathogenic}, and the InterVar class against
    {Pathogenic, Likely pathogenic}.
    """
    clinvar = record.get("clinvar", "").replace(" ", "_")
    if clinvar in PLP_CLINVAR:
        return True
    if record.get("hgmd_class", "") in HGMD_P | HGMD_LP:
        return True
    return record.get("intervar_class", "") in PLP_INTERVAR


def pathogenic_allele_keys(records_path: Path) -> set[str]:
    """Return keys of alleles classified Pathogenic or Likely pathogenic.

    Used for the white-diamond markers in the figures.
    """
    return {
        r["allele_key"] for r in read_records(records_path) if is_pathogenic(r)
    }
