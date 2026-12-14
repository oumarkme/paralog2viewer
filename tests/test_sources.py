# SPDX-License-Identifier: GPL-3.0-or-later
"""Tests for paralog2viewer.sources (checks, cache key, data defaults)."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pysam

from paralog2viewer import annotate, summary
from paralog2viewer.sources import Sources

VCF = """\
##fileformat=VCFv4.1
##contig=<ID=1,length={length}>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t100\t1\tG\tA\t.\t.\tCLNSIG=Benign
"""


def _vcf(path: Path, length: int) -> Path:
    path.write_text(VCF.format(length=length))
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return Path(f"{path}.gz")


def test_problems_reject_other_builds(tmp_path: Path) -> None:
    good = _vcf(tmp_path / "clinvar.vcf", 248956422)
    assert Sources(clinvar=good).problems() == []
    (tmp_path / "old").mkdir()
    old = _vcf(tmp_path / "old" / "clinvar.vcf", 249250621)
    assert "chr1 length of GRCh37" in Sources(clinvar=old).problems()[0]
    named = _vcf(tmp_path / "HGMD_Pro_hg19.vcf", 248956422)
    assert "not GRCh38" in Sources(hgmd=named).problems()[0]
    # The Taiwan Biobank name must say GRCh38 (its hg19 file has no tag).
    twb = tmp_path / "TB_population.tsv.gz"
    twb.write_bytes(b"")
    Path(f"{twb}.tbi").write_bytes(b"")
    assert "GRCh38" in Sources(taiwan_biobank=twb).problems()[0]


def test_missing_annovar_database_is_listed(tmp_path: Path) -> None:
    for name, _ in annotate.ANNOVAR_DATABASES:
        stem = name + ("47a" if name == "dbnsfp" else "")
        stem += "20240611" if name == "clinvar_" else ""
        (tmp_path / annotate.annovar_file(stem)).write_text("")
    assert annotate.missing_annovar_databases(tmp_path) == []
    (tmp_path / "hg38_gnomad_genome.txt").unlink()
    (tmp_path / "hg38_dbnsfp47a.txt").unlink()
    assert annotate.missing_annovar_databases(tmp_path) == [
        "dbnsfp",
        "gnomad_genome",
    ]


def test_fingerprint_follows_sources_and_default_transcripts(
    tmp_path: Path,
) -> None:
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    a.write_text("A\tNM_1\n")
    b.write_text("A\tNM_2\n")
    keys = {
        Sources().fingerprint(),
        Sources(default_transcripts=a).fingerprint(),
        Sources(default_transcripts=b).fingerprint(),
        Sources(clinvar=a).fingerprint(),
    }
    assert len(keys) == 4
    assert Sources(default_transcripts=a).fingerprint() == (
        Sources(default_transcripts=a).fingerprint()
    )
    os.utime(a, (1, 1))
    assert Sources(default_transcripts=a).fingerprint() not in keys


def test_with_data_fills_unset_sources_and_keeps_given_ones(
    tmp_path: Path,
) -> None:
    data = tmp_path / "data"
    for rel in ("profile/HGMD_Pro_hg38.vcf.gz", "profile/clinvar.vcf.gz",
                "annovar_humandb/hg38_refGene.txt",
                "intervardb/mim2gene.txt"):  # fmt: skip
        (data / rel).parent.mkdir(parents=True, exist_ok=True)
        (data / rel).write_text("")
    (data / "manifest.json").write_text(json.dumps({"data_version": "v1"}))
    mine = tmp_path / "mine.vcf.gz"
    filled = Sources(clinvar=mine).with_data(data)
    assert filled.clinvar == mine
    assert filled.hgmd == data / "profile" / "HGMD_Pro_hg38.vcf.gz"
    assert filled.gene_models == data / "annovar_humandb" / "hg38_refGene.txt"
    assert filled.data_version == "v1"
    # Without the ANNOVAR program the data humandb is no ACMG source; a
    # program given on the command line brings its own databases.
    assert filled.annovar_humandb is None or Path("/opt/annovar").exists()
    own = Sources(annovar=tmp_path / "annovar").with_data(data)
    assert own.humandb == tmp_path / "annovar" / "humandb"


def test_assessed_labels_and_af_not_assessed_reason() -> None:
    assert Sources().assessed() == dict.fromkeys(
        (
            "VEP (consequence, gnomAD/1000G frequency)",
            "ClinVar",
            "HGMD",
            "ACMG (InterVar)",
            "Taiwan Biobank",
        ),
        False,
    )
    row = {
        "InterVar": " InterVar: Uncertain significance PVS1=0",
        "REVEL_score": "0.8",
        "Max Allele Freq": "",
    }
    assert summary.flag_reasons(row) == ["VUS REVEL 0.8; AF not assessed"]
    row["Max Allele Freq"] = "0"
    assert summary.flag_reasons(row) == ["VUS REVEL 0.8; AF 0"]
