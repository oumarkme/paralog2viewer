# SPDX-License-Identifier: GPL-3.0-or-later
"""Optional annotation sources of a run, one command-line option each.

Every source is optional. A missing source is reported as "not assessed" on
the summary page, so an empty cell is never read as a negative finding.

Each option takes the file or directory as it is distributed:

* ``--vep-cache``: Ensembl VEP cache root holding ``homo_sapiens_merged``
  (consequence, gene, HGVS, MANE, gnomAD and 1000 Genomes frequencies).
* ``--clinvar``: NCBI ``clinvar.vcf.gz`` (GRCh38) with its ``.tbi``.
* ``--hgmd``: HGMD Professional GRCh38 VCF with its ``.tbi`` (INFO
  ``CLASS``).
* ``--taiwan-biobank``: Taiwan Biobank allele-frequency table (bgzip,
  tabix-indexed).
* ``--annovar`` and ``--intervar``: both are needed for the ACMG class
  (InterVar reads ANNOVAR output; ANNOVAR also gives REVEL and CADD).
* ``--gene-models``: UCSC genePred table (``refGene.txt[.gz]``) for the
  exon track of the figures.
* ``--default-transcripts``: preferred transcript per gene.
* ``--clair3-model``: Clair3 ONT model directory.

``--data DIR`` (made by ``build-data``) fills every source the command line
leaves unset.
"""

from __future__ import annotations

import dataclasses
import gzip
import hashlib
import json
import re
from pathlib import Path

from paralog2viewer.datalayout import DataLayout

# Default locations inside the container; used only when present.
DEFAULT_ANNOVAR = Path("/opt/annovar")
DEFAULT_INTERVAR = Path("/opt/intervar")
DEFAULT_CLAIR3_MODEL = Path("/opt/clair3_model")

# File names that mark another genome build. The Taiwan Biobank hg19 file
# has no build tag in its name, so its name must say GRCh38 or hg38.
OTHER_BUILD = re.compile(r"hg19|hg18|grch37|hs37|b37", re.IGNORECASE)
GRCH38_NAME = re.compile(r"grch38|hg38", re.IGNORECASE)
# chr1 length of GRCh38 and of GRCh37, as VCF headers state them.
CHR1_GRCH38, CHR1_GRCH37 = 248956422, 249250621
# Header lines read when looking for the build of a VCF.
HEADER_LINES = 5000

# Report labels, in page order.
LABELS = {
    "vep_cache": "VEP (consequence, gnomAD/1000G frequency)",
    "clinvar": "ClinVar",
    "hgmd": "HGMD",
    "acmg": "ACMG (InterVar)",
    "taiwan_biobank": "Taiwan Biobank",
}


@dataclasses.dataclass(frozen=True)
class Sources:
    """Paths of the optional sources; None means not given.

    Attributes:
        vep_cache: VEP cache root (holds ``homo_sapiens_merged``).
        clinvar: ClinVar VCF (NCBI) or the legacy table of a data directory.
        hgmd: HGMD Professional VCF.
        taiwan_biobank: Taiwan Biobank allele-frequency table.
        annovar: ANNOVAR install directory (``table_annovar.pl``).
        annovar_humandb: ANNOVAR database directory; default
            ``<annovar>/humandb``.
        intervar: InterVar directory (``Intervar.py``).
        intervardb: InterVar database directory; default
            ``<intervar>/intervardb``.
        gene_models: UCSC genePred table for the figure exon track.
        default_transcripts: Preferred transcript per gene.
        clair3_model: Clair3 model directory.
        rccx_sites: Precomputed RCCX discriminating sites.
        data_version: ``data_version`` of a data directory, if one is used.
    """

    vep_cache: Path | None = None
    clinvar: Path | None = None
    hgmd: Path | None = None
    taiwan_biobank: Path | None = None
    annovar: Path | None = None
    annovar_humandb: Path | None = None
    intervar: Path | None = None
    intervardb: Path | None = None
    gene_models: Path | None = None
    default_transcripts: Path | None = None
    clair3_model: Path | None = None
    rccx_sites: Path | None = None
    data_version: str | None = None

    @property
    def humandb(self) -> Path | None:
        """ANNOVAR database directory, or None without ANNOVAR."""
        if self.annovar is None:
            return None
        return self.annovar_humandb or self.annovar / "humandb"

    @property
    def intervar_db(self) -> Path | None:
        """InterVar database directory, or None without InterVar."""
        if self.intervar is None:
            return None
        return self.intervardb or self.intervar / "intervardb"

    @property
    def acmg(self) -> bool:
        """True if the ACMG class can be computed (ANNOVAR and InterVar)."""
        return self.annovar is not None and self.intervar is not None

    def assessed(self) -> dict[str, bool]:
        """Report label -> whether the source was used, in page order."""
        given = {
            "vep_cache": self.vep_cache is not None,
            "clinvar": self.clinvar is not None,
            "hgmd": self.hgmd is not None,
            "acmg": self.acmg,
            "taiwan_biobank": self.taiwan_biobank is not None,
        }
        return {LABELS[k]: v for k, v in given.items()}

    def problems(self) -> list[str]:
        """Return one message per given source that is missing or incomplete.

        Indexed files need their ``.tbi``; ANNOVAR and InterVar need their
        scripts and databases. A half-given ACMG pair is a problem, so an
        ACMG class is never silently absent.
        """
        out: list[str] = []
        indexed = {
            "--clinvar": self.clinvar,
            "--hgmd": self.hgmd,
            "--taiwan-biobank": self.taiwan_biobank,
        }
        for option, path in indexed.items():
            if path is None:
                continue
            if not path.is_file():
                out.append(f"{option}: file not found: {path}")
            elif not Path(f"{path}.tbi").is_file():
                out.append(f"{option}: index not found: {path}.tbi")
            else:
                build = _other_build(path, option == "--taiwan-biobank")
                if build:
                    out.append(f"{option}: not GRCh38 ({build}): {path}")
        directories = {
            "--vep-cache": (self.vep_cache, "homo_sapiens_merged"),
            "--annovar": (self.annovar, "table_annovar.pl"),
            "--intervar": (self.intervar, "Intervar.py"),
            "--clair3-model": (self.clair3_model, "pileup.pt"),
        }
        for option, (path, inside) in directories.items():
            if path is not None and not (path / inside).exists():
                out.append(f"{option}: {inside} not found in {path}")
        for option, path in {
            "ANNOVAR humandb": self.humandb,
            "InterVar intervardb": self.intervar_db,
        }.items():
            if path is not None and not path.is_dir():
                out.append(f"{option} not found: {path}")
        if (self.annovar is None) != (self.intervar is None):
            out.append(
                "ACMG needs both --annovar and --intervar (only one was given)"
            )
        for option, path in {
            "--gene-models": self.gene_models,
            "--default-transcripts": self.default_transcripts,
        }.items():
            if path is not None and not path.is_file():
                out.append(f"{option}: file not found: {path}")
        return out

    def fingerprint(self) -> str:
        """Return a key that changes whenever an annotation source changes.

        Covers each annotation source's path, size and modification time
        (directories: their listed files), so a cached record is never reused
        with a different set of sources. The default transcripts choose the
        transcript of a record, so they count; gene models and the Clair3
        model are not part of annotation records. The caller adds the
        reference.
        """
        parts: dict[str, object] = {"data_version": self.data_version}
        names = (
            "vep_cache", "clinvar", "hgmd", "taiwan_biobank",
            "default_transcripts",
        )  # fmt: skip
        for name in names:
            parts[name] = _identity(getattr(self, name))
        parts["humandb"] = _identity(self.humandb)
        parts["intervar"] = _identity(self.intervar_db)
        parts["acmg"] = self.acmg
        text = json.dumps(parts, sort_keys=True, default=str)
        return hashlib.sha256(text.encode()).hexdigest()

    def with_data(self, data: Path | None) -> Sources:
        """Fill unset sources from a data directory and container defaults.

        Args:
            data: Directory made by ``build-data``, or None.

        Returns:
            A new Sources; values given on the command line are kept.
        """
        filled: dict[str, object] = {}
        if data is not None:
            layout = DataLayout(Path(data))
            refgene = layout.annovar_humandb / "hg38_refGene.txt"
            clinvar = (
                layout.clinvar_vcf
                if layout.clinvar_vcf.exists()
                else layout.clinvar
            )
            candidates = {
                "vep_cache": layout.vep_cache,
                "clinvar": clinvar,
                "hgmd": layout.hgmd,
                "taiwan_biobank": layout.taiwan_biobank,
                "annovar_humandb": layout.annovar_humandb,
                "intervardb": layout.intervardb,
                "gene_models": refgene,
                "default_transcripts": layout.default_transcript,
                "rccx_sites": layout.rccx_sites,
            }
            filled = {k: p for k, p in candidates.items() if p.exists()}
            if layout.manifest.is_file():
                manifest = layout.read_manifest()
                filled["data_version"] = manifest.get("data_version")
        defaults = {
            "annovar": DEFAULT_ANNOVAR / "table_annovar.pl",
            "intervar": DEFAULT_INTERVAR / "Intervar.py",
            "clair3_model": DEFAULT_CLAIR3_MODEL / "pileup.pt",
        }
        for name, marker in defaults.items():
            if marker.exists():
                filled[name] = marker.parent
        # A database directory without its program is no ACMG source, and a
        # program given on the command line brings its own databases.
        if self.annovar is not None or filled.get("annovar") is None:
            filled.pop("annovar_humandb", None)
        if self.intervar is not None or filled.get("intervar") is None:
            filled.pop("intervardb", None)
        given = {
            f.name: getattr(self, f.name)
            for f in dataclasses.fields(self)
            if getattr(self, f.name) is not None
        }
        return dataclasses.replace(self, **(filled | given))


def _identity(path: Path | None) -> object:
    """Return (path, size, mtime) of a file, or of each file in a directory.

    Directories list their files one level deep (VEP cache: ``info.txt`` of
    each cache version), which is enough to notice a replaced database.
    """
    if path is None or not path.exists():
        return None
    if path.is_file():
        stat = path.stat()
        return [str(path.resolve()), stat.st_size, int(stat.st_mtime)]
    entries = []
    for child in sorted(path.iterdir()):
        target = child
        if child.is_dir():
            info = next(iter(sorted(child.glob("*/info.txt"))), None)
            target = info or child
        stat = target.stat()
        entries.append([child.name, stat.st_size, int(stat.st_mtime)])
    return [str(path.resolve()), entries]


def _other_build(path: Path, need_tag: bool) -> str:
    """Return why ``path`` looks like another genome build, or ``""``.

    The file name must not name another build (``need_tag``: it must name
    GRCh38). A VCF header that states the chr1 length or a GRCh37
    ``##reference`` must agree with GRCh38.
    """
    if OTHER_BUILD.search(path.name):
        return "file name"
    if need_tag and not GRCH38_NAME.search(path.name):
        return "file name does not say GRCh38 or hg38"
    if not path.name.endswith((".vcf.gz", ".vcf.bgz")):
        return ""
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for _, line in zip(range(HEADER_LINES), fh, strict=False):
                if not line.startswith("##"):
                    break
                low = line.lower()
                if low.startswith("##reference=") and OTHER_BUILD.search(low):
                    return line.strip()
                match = re.match(r"##contig=<ID=(?:chr)?1,length=(\d+)", line)
                if match and int(match.group(1)) == CHR1_GRCH37:
                    return "chr1 length of GRCh37"
    except OSError:
        return ""
    return ""
