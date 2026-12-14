# SPDX-License-Identifier: GPL-3.0-or-later
"""Tests for paralog2viewer.report_rows with a tiny merged VCF."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pysam
import pytest

from paralog2viewer import annotate, report_rows

MERGED = """\
##fileformat=VCFv4.2
##contig=<ID=chr6,length=1000>
##contig=<ID=chrX,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA_hap10\tA_hap2
chr6\t100\t.\tG\tA,T\t.\tPASS\t.\tGT\t1\t2
chr6\t150\t.\tC\t*\t.\tPASS\t.\tGT\t1\t.
chrX\t5\t.\tCT\tC\t.\tPASS\t.\tGT\t0\t1
"""


def _record(key: str, **fields: object) -> dict:
    chrom, pos, ref, alt = key.split(":")
    base = dict.fromkeys(annotate.RECORD_FIELDS, "")
    base.update(
        allele_key=key, chrom=chrom, pos=int(pos), ref=ref, alt=alt,
        symbolic=False, vep_symbols=[], annovar_genes=[], max_af=None,
    )  # fmt: skip
    base.update(fields)
    return base


def _write(tmp_path: Path, records: list[dict]) -> tuple[Path, Path]:
    vcf = tmp_path / "merged.vcf"
    vcf.write_text(MERGED)
    pysam.tabix_index(str(vcf), preset="vcf", force=True)
    path = tmp_path / "records.jsonl.gz"
    with gzip.open(path, "wt") as handle:
        for record in records:
            handle.write(json.dumps(record) + "\n")
    return path, Path(f"{vcf}.gz")


def test_rows_per_haplotype_sorted_and_star_skipped(tmp_path: Path) -> None:
    records = [
        _record(
            "chr6:100:G:A",
            vep_symbols=["CYP21A2"],
            hgvsc="NM_000500.9:c.1A%3EG",
            hgvsp="NP_000491.4:p.Ala1Val",
            max_af=3.086e-05,
            taiwan_biobank="0.001",
            clinvar="Pathogenic",
            intervar=" InterVar: Likely pathogenic PVS1=0",
        ),
        _record("chr6:100:G:T", gene="", annovar_genes=["TNXB"]),
        _record("chrX:5:CT:C", aachange_refgene="F8:NM_1:exon1:c.1del:p.X1fs"),
    ]
    rows = report_rows.report_rows(*_write(tmp_path, records))
    got = [(r["Chr"], r["Start"], r["Alt"], r["Genotype"]) for r in rows]
    # Haplotypes sort naturally (hap2 before hap10); chrX after chr6; the
    # spanning-deletion allele (*) has no row of its own.
    assert got == [
        ("6", "100", "T", "A_hap2"),
        ("6", "100", "A", "A_hap10"),
        ("X", "5", "C", "A_hap2"),
    ]
    snv = rows[1]
    assert snv["Gene"] == "CYP21A2"
    assert snv["AAChange"] == "c.1A>G:p.Ala1Val"
    # The higher of VEP MAX_AF and Taiwan Biobank.
    assert snv["Max Allele Freq"] == "0.001"
    assert snv["ClinVar"] == "Pathogenic"
    assert rows[0]["Gene"] == "TNXB" and rows[0]["Max Allele Freq"] == "0"
    assert rows[2]["AAChange"] == "F8:NM_1:exon1:c.1del:p.X1fs"
    assert tuple(snv) == report_rows.ROW_FIELDS


def test_missing_record_is_an_error(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="no annotation record"):
        report_rows.report_rows(*_write(tmp_path, []))


def test_af_text_and_chrom_order() -> None:
    assert report_rows.af_text(3.086e-05) == "3.086E-05"
    assert report_rows.af_text(1.0) == "1"
    keys = sorted(["chrM", "chr10", "chrX", "chr2", "chrUn_x"],
                  key=report_rows.chrom_key)  # fmt: skip
    assert keys == ["chr2", "chr10", "chrX", "chrM", "chrUn_x"]
