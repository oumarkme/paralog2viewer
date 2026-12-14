# SPDX-License-Identifier: GPL-3.0-or-later
"""Tests for paralog2viewer.lookups with tiny synthetic tables."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from paralog2viewer.lookups import (
    CLINVAR_COLUMNS,
    ClinVarVcf,
    LookupSchemaError,
    LookupTables,
    VariantTable,
    clinvar_conflict_text,
    load_default_transcripts,
    minimal_allele,
)
from paralog2viewer.sources import Sources

CLINVAR = """\
Chr\tPos\tRef\tAlt\tClinVar\tClinVar_VID
6\t100\tG\tA\tPathogenic\t111
6\t200\tCT\tC\tLikely pathogenic\t222
6\t301\tT\t-\tBenign\t333
6\t400\t-\tGG\tUncertain significance\t444
"""
TAIWAN = """\
Chr\tPos\tRef\tFreq.
chr6\t100\tG\tG:0.9925 A:0.0075 *:0.0010
chr6\t200\tCT\tCT:0.9000 C:0.1000
chr6\t300\tA\tA:0.9990 *:0.0010
chr6\t400\tAG\tAG:0.5 A:0.5
"""
HGMD = """\
##fileformat=VCFv4.2
##contig=<ID=chr6>
##INFO=<ID=CLASS,Number=1,Type=String,Description="Class">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr6\t100\tCM1\tG\tA\t.\t.\tCLASS=DM
chr6\t200\tCM2\tCT\tC\t.\t.\tCLASS=DM?
"""
CLINVAR_VCF = """\
##fileformat=VCFv4.1
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="sig">
##INFO=<ID=CLNSIGCONF,Number=.,Type=String,Description="conf">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
6\t100\t111\tG\tA\t.\t.\tCLNSIG=Pathogenic/Likely_pathogenic
6\t200\t222\tCT\tC\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Uncertain_significance(1)|Likely_benign(2)
6\t300\t333\tA\tT\t.\t.\t.
"""
DEFAULTS = """\
Gene\tTranscript
CYP21A2\tNM_000500.9
TNXB\tNM_019105.8\tENST00000375244.7
"""


def _index(path: Path, **kwargs: object) -> None:
    """Compress and tabix-index a plain-text table (writes path + .gz)."""
    pysam.tabix_index(str(path), force=True, **kwargs)  # type: ignore[arg-type]


def make_sources(root: Path) -> Sources:
    """Write the synthetic tables into ``root``; return them as sources."""
    root.mkdir(parents=True)
    tsv = {"seq_col": 0, "start_col": 1, "end_col": 1, "line_skip": 1}
    (root / "ClinVar.tsv").write_text(CLINVAR)
    _index(root / "ClinVar.tsv", **tsv)
    (root / "TaiwanBioBank_GRCh38.tsv").write_text(TAIWAN)
    _index(root / "TaiwanBioBank_GRCh38.tsv", **tsv)
    (root / "HGMD_Pro_hg38.vcf").write_text(HGMD)
    _index(root / "HGMD_Pro_hg38.vcf", preset="vcf")
    (root / "DefaultTranscript.tsv").write_text(DEFAULTS)
    return Sources(
        clinvar=root / "ClinVar.tsv.gz",
        taiwan_biobank=root / "TaiwanBioBank_GRCh38.tsv.gz",
        hgmd=root / "HGMD_Pro_hg38.vcf.gz",
        default_transcripts=root / "DefaultTranscript.tsv",
    )


@pytest.fixture
def tables(tmp_path: Path):
    """Open lookup tables on the synthetic sources."""
    with LookupTables(make_sources(tmp_path / "src")) as opened:
        yield opened


def test_minimal_allele_vcf_and_annovar_forms_agree() -> None:
    assert minimal_allele(300, "AT", "A") == minimal_allele(301, "T", "-")
    assert minimal_allele(400, "A", "AGG") == minimal_allele(400, "-", "GG")
    assert minimal_allele(100, "G", "A") == (100, "G", "A")
    assert minimal_allele(10, "ACGT", "AGGT") == (11, "C", "G")


def test_variant_fields_snv_all_tables(tables: LookupTables) -> None:
    got = tables.variant_fields("chr6", 100, "G", "A")
    assert got == {
        "clinvar": "Pathogenic",
        "clinvar_vid": "111",
        "taiwan_biobank": "0.00750",
        "hgmd_class": "DM",
    }


def test_variant_fields_vcf_and_annovar_style_indels(
    tables: LookupTables,
) -> None:
    assert tables.variant_fields("chr6", 200, "CT", "C")["clinvar"] == (
        "Likely pathogenic"
    )
    assert tables.variant_fields("chr6", 300, "AT", "A")["clinvar_vid"] == "333"
    assert (
        tables.variant_fields("chr6", 400, "A", "AGG")["clinvar_vid"] == "444"
    )
    assert tables.variant_fields("chr6", 200, "CT", "C")["hgmd_class"] == "DM?"


def test_taiwan_biobank_exact_site_rule(tables: LookupTables) -> None:
    taiwan = tables.taiwan
    assert taiwan.query("chr6", 200, "CT", "C") == "0.10000"
    # ALT absent from an existing row: the whole Freq. text, as in the
    # baseline.
    assert taiwan.query("chr6", 100, "G", "T") == "G:0.9925 A:0.0075 *:0.0010"
    # The star allele is plain text of the row; a REF mismatch finds no row.
    assert taiwan.query("chr6", 300, "A", "T") == "A:0.9990 *:0.0010"
    assert taiwan.query("chr6", 400, "A", "T") == ""
    # Differently anchored query (ANNOVAR-style deletion): no normalisation,
    # so no match; the VCF-style query matches.
    assert taiwan.query("chr6", 401, "G", "-") == ""
    assert taiwan.query("chr6", 400, "AG", "A") == "0.50000"


def test_variant_fields_same_position_other_allele_is_empty(
    tables: LookupTables,
) -> None:
    got = tables.variant_fields("chr6", 100, "G", "T")
    assert got["clinvar"] == got["clinvar_vid"] == got["hgmd_class"] == ""
    # Taiwan Biobank reports the whole Freq. text for an absent ALT.
    assert got["taiwan_biobank"].startswith("G:0.9925")


def test_variant_fields_unknown_contig_is_empty(tables: LookupTables) -> None:
    assert set(tables.variant_fields("chr9", 100, "G", "A").values()) == {""}


def test_clinvar_ignores_non_grch38_rows(tmp_path: Path) -> None:
    table = tmp_path / "ClinVar.tsv"
    table.write_text(
        "Chromosome\tPositionVCF\tReferenceAlleleVCF\tAlternateAlleleVCF"
        "\tClinicalSignificance\tAssembly\tVariationID\n"
        "6\t100\tG\tA\tBenign\tGRCh37\t1\n"
        "6\t100\tG\tA\tPathogenic\tGRCh38\t2\n"
        "6\t500\tG\tA\tBenign\tGRCh37\t3\n"
    )
    _index(table, seq_col=0, start_col=1, end_col=1, line_skip=1)
    clinvar = VariantTable(tmp_path / "ClinVar.tsv.gz", CLINVAR_COLUMNS)
    assert clinvar.query("chr6", 100, "G", "A") == [
        {"clinvar": "Pathogenic", "clinvar_vid": "2"}
    ]
    assert clinvar.query("chr6", 500, "G", "A") == []
    clinvar.close()


def test_clinvar_vcf_text_and_conflict_counts(tmp_path: Path) -> None:
    (tmp_path / "clinvar.vcf").write_text(CLINVAR_VCF)
    _index(tmp_path / "clinvar.vcf", preset="vcf")
    sources = Sources(clinvar=tmp_path / "clinvar.vcf.gz")
    with LookupTables(sources) as tables:
        assert isinstance(tables.clinvar, ClinVarVcf)
        got = tables.variant_fields("chr6", 100, "G", "A")
        assert got["clinvar"] == "Pathogenic/Likely pathogenic"
        assert got["clinvar_vid"] == "111"
        assert tables.variant_fields("chr6", 200, "CT", "C")["clinvar"] == (
            "Conflicting classifications of pathogenicity[V(1)|LB(2)]"
        )
        # A record without CLNSIG is not a ClinVar classification.
        assert tables.variant_fields("chr6", 300, "A", "T")["clinvar"] == ""


def test_clinvar_conflict_text_secondary_values() -> None:
    assert clinvar_conflict_text("Pathogenic|_risk_factor", "") == (
        "Pathogenic; risk factor"
    )
    assert clinvar_conflict_text("Benign", "Benign(3)") == "Benign"


def test_missing_sources_give_empty_values(tmp_path: Path) -> None:
    with LookupTables(Sources()) as tables:
        assert set(tables.variant_fields("chr6", 100, "G", "A").values()) == {
            ""
        }
        assert tables.default_accessions == set()


def test_default_transcripts_ignore_version_and_header(
    tmp_path: Path,
) -> None:
    path = tmp_path / "d.tsv"
    path.write_text(DEFAULTS)
    assert load_default_transcripts(path) == {
        "CYP21A2": {"NM_000500"},
        "TNXB": {"NM_019105", "ENST00000375244"},
    }


def test_schema_error_when_alleles_missing(tmp_path: Path) -> None:
    plain = tmp_path / "bad.tsv"
    plain.write_text("Chr\tPos\tValue\n1\t5\tx\n")
    _index(plain, seq_col=0, start_col=1, end_col=1, line_skip=1)
    with pytest.raises(LookupSchemaError):
        VariantTable(
            tmp_path / "bad.tsv.gz", {"ref": ("ref",), "alt": ("alt",)}
        )


def test_bare_chrom_strips_only_a_chr_prefix() -> None:
    from paralog2viewer.datalayout import bare_chrom

    assert [bare_chrom(c) for c in ("chr1", "1", "chrX", "chr", "MT")] == [
        "1",
        "1",
        "X",
        "chr",
        "MT",
    ]
