# SPDX-License-Identifier: GPL-3.0-or-later
"""Tests for paralog2viewer.annotate with mocked VEP, ANNOVAR and InterVar."""

from __future__ import annotations

import dataclasses
import os
import threading
from pathlib import Path

import pysam
import pytest

from paralog2viewer import annotate, proc
from paralog2viewer.sources import Sources
from test_lookups import make_sources

MERGED = """\
##fileformat=VCFv4.2
##contig=<ID=chr6,length=170805979>
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHP1\tHP2
chr6\t100\t.\tG\tA,T\t.\tPASS\t.\tGT\t1\t2
chr6\t100\t.\tG\tA\t.\tPASS\t.\tGT\t1\t0
chr6\t200\t.\tCT\tC\t.\tPASS\t.\tGT\t0\t1
chr6\t500\t.\tA\t<DEL>\t.\tPASS\tEND=600;SVTYPE=DEL;SVLEN=-100\tGT\t1\t.
chr6\t700\t.\tC\tC[chr6:900[\t.\tPASS\tSVTYPE=BND\tGT\t1\t.
"""
KEY_SNV = "chr6:100:G:A"
KEY_SNV2 = "chr6:100:G:T"
KEY_DEL = "chr6:200:CT:C"
KEY_SYM = "chr6:500:A:<DEL>"
KEY_BND = "chr6:700:C:C[chr6:900["
ALL_KEYS = [KEY_SNV, KEY_SNV2, KEY_DEL, KEY_SYM, KEY_BND]
# VEP --tab writes one column per field (no Extra column).
VEP_FIELDS = ("IMPACT", "VARIANT_CLASS", "SYMBOL", "CANONICAL", "MANE_SELECT",
              "EXON", "HGVSc", "HGVSp", "gnomADe_AF", "MAX_AF")  # fmt: skip
VEP_HEADER = (
    "#Uploaded_variation\tLocation\tAllele\tGene\tFeature\tFeature_type\t"
    "Consequence\tcDNA_position\tCDS_position\tProtein_position\t"
    "Amino_acids\tCodons\tExisting_variation\t" + "\t".join(VEP_FIELDS)
)


def _fields(**values: str) -> str:
    return "\t".join(values.get(name, "-") for name in VEP_FIELDS)


def write_merged(path: Path, text: str = MERGED) -> Path:
    """Write and index a merged VCF; return the .vcf.gz path."""
    path.write_text(text)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return Path(str(path) + ".gz")


def vcf_ids(path: Path) -> list[str]:
    """Return the ID column of a plain VCF."""
    return [
        line.split("\t")[2]
        for line in path.read_text().splitlines()
        if not line.startswith("#")
    ]


class FakeAnnotators:
    """Replacement for proc.run that writes plausible tool outputs."""

    def __init__(self, echo_id: bool = True, fail: str = "") -> None:
        self.echo_id = echo_id
        self.fail = fail
        self.calls: list[list[str]] = []
        self.order: list[str] = []
        # Set to a Barrier(2) to check VEP and ANNOVAR run concurrently.
        self.barrier: threading.Barrier | None = None

    def _wait(self) -> None:
        if self.barrier is not None:
            self.barrier.wait()

    def __call__(self, cmd, *, cwd=None, env=None, stdout=None, stderr=None):
        argv = [str(c) for c in cmd]
        self.calls.append(argv)
        if argv[0] == "vep":
            self._vep(argv)
        elif argv[0] == "perl":
            self._annovar(argv)
        elif argv[0] == "python3":
            self._intervar(argv)
        else:  # pragma: no cover
            raise AssertionError(argv)

    @staticmethod
    def _sites(path: str) -> list[list[str]]:
        return [
            line.split("\t")
            for line in Path(path).read_text().splitlines()
            if not line.startswith("#")
        ]

    def _vep(self, argv: list[str]) -> None:
        src = argv[argv.index("--input_file") + 1]
        dst = Path(argv[argv.index("--output_file") + 1])
        small = Path(src).name == "small.vcf"
        if small:
            self.order.append("vep_small")
            self._wait()
        lines = ["## fake VEP", VEP_HEADER]
        for _chrom, pos, ident, ref, alt, *_ in self._sites(src):
            shown = ident if self.echo_id else "."
            start = int(pos)
            vep_alt = alt
            if small and ref[0] == alt[0]:
                ref, vep_alt, start = ref[1:], alt[1:], start + 1
            loc = (
                f"6:{start}"
                if len(ref) <= 1
                else f"6:{start}-{start + len(ref) - 1}"
            )
            if small and not ref:
                loc = f"6:{start}-{start - 1}"
            vep_alt = vep_alt or "-"
            if not small:
                lines.append(
                    f"{shown}\t{loc}\t{alt}\t-\t-\t-\tintergenic_variant"
                    "\t-\t-\t-\t-\t-\t-\t" + _fields(IMPACT="MODIFIER")
                )
                continue
            common = {"SYMBOL": "CYP21A2", "IMPACT": "MODERATE",
                      "EXON": "2/10", "MANE_SELECT": "NM_000500.9",
                      "VARIANT_CLASS": "SNV", "gnomADe_AF": "0.01",
                      "MAX_AF": "0.02"}  # fmt: skip
            lines.append(
                f"{shown}\t{loc}\t{vep_alt}\tENSG1\tENST00000000001\tTranscript"
                f"\tmissense_variant\t1\t1\t1\tA/V\tGcc/Gtc\trs1\t"
                + _fields(
                    **common,
                    CANONICAL="YES",
                    HGVSc="ENST00000000001.1:c.1A>G",
                )  # fmt: skip
            )
            lines.append(
                f"{shown}\t{loc}\t{vep_alt}\tENSG1\tNM_000500.9\tTranscript"
                f"\tmissense_variant\t1\t1\t1\tA/V\tGcc/Gtc\trs1\t"
                + _fields(
                    **common,
                    HGVSc="NM_000500.9:c.1A>G",
                    HGVSp="NP_1.1:p.Ala1Val",
                )  # fmt: skip
            )
        dst.write_text("\n".join(lines) + "\n")

    def _annovar(self, argv: list[str]) -> None:
        self.order.append("annovar")
        self._wait()
        if self.fail == "annovar":
            raise proc.ToolError("annovar failed")
        prefix = argv[argv.index("-out") + 1]
        header = ["Chr", "Start", "End", "Ref", "Alt", "Func.refGene",
                  "Gene.refGene", "AAChange.refGene", "REVEL_score",
                  "CADD_phred"]  # fmt: skip
        header += [f"Otherinfo{i}" for i in range(1, 12)]
        rows, avin = ["\t".join(header)], []
        for chrom, pos, ident, ref, alt, qual, flt, info in self._sites(
            argv[2]
        ):
            start, a_ref, a_alt = int(pos), ref, alt
            if ref[0] == alt[0]:
                a_ref, a_alt, start = ref[1:] or "-", alt[1:] or "-", start + 1
            cells = ["6", str(start), str(start + len(a_ref) - 1), a_ref,
                     a_alt, "exonic", "CYP21A2(dist=0);TNXB",
                     "CYP21A2:NM_000500:exon2:c.A1G:p.A1V", "0.7", "25.1",
                     "het", "30", "10", chrom, pos, ident, ref, alt, qual,
                     flt, info]  # fmt: skip
            rows.append("\t".join(cells))
            avin.append("\t".join(cells[:5]))
        Path(prefix + ".hg38_multianno.txt").write_text("\n".join(rows) + "\n")
        Path(prefix + ".avinput").write_text("\n".join(avin) + "\n")

    def _intervar(self, argv: list[str]) -> None:
        assert "annovar" in self.order, "InterVar must run after ANNOVAR"
        self.order.append("intervar")
        out = next(a for a in argv if a.startswith("--output=")).split("=")[1]
        multianno = Path(out + ".hg38_multianno.txt").read_text().splitlines()
        header = "#Chr\tStart\tEnd\tRef\tAlt\tRef.Gene"
        lines = [header + "\t InterVar: InterVar and Evidence "]
        for row in multianno[1:]:
            c = row.split("\t")
            verdict = "Likely pathogenic" if c[4] == "A" else "Benign"
            lines.append(
                "\t".join(c[:5])
                + f"\tCYP21A2\t InterVar: {verdict} PVS1=0 PS=[0, 0]"
            )
        Path(out + ".hg38_multianno.txt.intervar").write_text(
            "\n".join(lines) + "\n"
        )


@pytest.fixture
def sources(tmp_path: Path) -> Sources:
    """Every source: VEP, the lookup tables, ANNOVAR and InterVar."""
    tables = make_sources(tmp_path / "src")
    tools = {}
    for name, script in (("annovar", "table_annovar.pl"),
                         ("intervar", "Intervar.py")):  # fmt: skip
        tools[name] = tmp_path / name
        tools[name].mkdir()
        (tools[name] / script).write_text("")
    (tmp_path / "annovar" / "humandb").mkdir()
    (tmp_path / "intervar" / "intervardb").mkdir()
    (tmp_path / "vep" / "homo_sapiens_merged").mkdir(parents=True)
    return dataclasses.replace(
        tables,
        vep_cache=tmp_path / "vep",
        annovar=tools["annovar"],
        intervar=tools["intervar"],
    )


@pytest.fixture
def fake(monkeypatch: pytest.MonkeyPatch) -> FakeAnnotators:
    """Patch proc.run with the fake annotators."""
    tools = FakeAnnotators()
    monkeypatch.setattr(proc, "run", tools)
    return tools


def run_all(
    tmp_path: Path,
    sources: Sources,
    name: str = "w",
    merged: Path | None = None,
) -> tuple[Path, Path]:
    """Run annotate_alleles; return the records path and the merged VCF."""
    merged = merged or write_merged(tmp_path / "merged.vcf")
    out = annotate.annotate_alleles(
        merged,
        tmp_path / "ref.fa",
        sources,
        tmp_path / name,
        tmp_path / "cache" / "annot.sqlite",
        threads=2,
    )
    return out, merged


def records_of(path: Path) -> dict[str, dict]:
    return {r["allele_key"]: r for r in annotate.read_records(path)}


def test_sites_only_vcf_splits_small_and_symbolic(tmp_path: Path) -> None:
    merged = write_merged(tmp_path / "merged.vcf")
    sites = annotate.sites_only_vcf(merged, tmp_path / "s")
    assert vcf_ids(sites.small) == [KEY_SNV, KEY_SNV2, KEY_DEL]
    assert vcf_ids(sites.symbolic) == [KEY_SYM, KEY_BND]
    text = sites.symbolic.read_text()
    assert "##FORMAT" not in text and "HP1" not in text
    assert "\tEND=600;SVTYPE=DEL;SVLEN=-100" in text
    only = annotate.sites_only_vcf(merged, tmp_path / "o", only={KEY_DEL})
    assert vcf_ids(only.small) == [KEY_DEL] and only.symbolic is None


def test_annotate_alleles_end_to_end(
    tmp_path: Path, sources: Sources, fake: FakeAnnotators
) -> None:
    out, _ = run_all(tmp_path, sources)
    records = records_of(out)
    assert list(records) == ALL_KEYS
    assert all(tuple(r) == annotate.RECORD_FIELDS for r in records.values())

    snv = records[KEY_SNV]
    assert snv["intervar_class"] == "Likely pathogenic"
    assert snv["intervar"].startswith(" InterVar: Likely pathogenic PVS1=0")
    assert (snv["clinvar"], snv["clinvar_vid"]) == ("Pathogenic", "111")
    assert snv["taiwan_biobank"] == "0.00750" and snv["hgmd_class"] == "DM"
    # DefaultTranscript.tsv names NM_000500, so the RefSeq row wins over
    # the canonical Ensembl row.
    assert snv["transcript_source"] == "default_transcript"
    assert snv["transcript"] == "NM_000500.9"
    assert snv["hgvsc"] == "NM_000500.9:c.1A>G"
    assert snv["hgvsp"] == "NP_1.1:p.Ala1Val"
    assert snv["gene"] == "CYP21A2" and snv["consequence"] == "missense_variant"
    assert snv["max_af"] == 0.02 and snv["vep_symbols"] == ["CYP21A2"]
    assert (snv["revel"], snv["cadd_phred"]) == ("0.7", "25.1")
    assert snv["aachange_refgene"] == "CYP21A2:NM_000500:exon2:c.A1G:p.A1V"
    assert snv["annovar_genes"] == ["CYP21A2", "TNXB"]

    # Indel: joined through the original VCF columns despite ANNOVAR's
    # rewritten coordinates, and through the VEP trimming of the allele.
    assert records[KEY_DEL]["revel"] == "0.7"
    assert records[KEY_DEL]["clinvar"] == "Likely pathogenic"
    assert records[KEY_DEL]["transcript"] == "NM_000500.9"

    sym = records[KEY_SYM]
    assert sym["intervar"] == "" and sym["annovar_genes"] == []
    assert sym["symbolic"] is True
    assert sym["consequence"] == "intergenic_variant"
    assert sym["transcript_source"] == "first_row" and sym["gene"] == ""

    assert annotate.pathogenic_allele_keys(out) == {KEY_SNV, KEY_DEL}


def test_without_sources_records_are_empty_and_no_tool_runs(
    tmp_path: Path, fake: FakeAnnotators
) -> None:
    out, _ = run_all(tmp_path, Sources())
    assert not fake.calls
    snv = records_of(out)[KEY_SNV]
    assert snv["consequence"] == snv["clinvar"] == snv["intervar"] == ""
    assert snv["max_af"] is None and snv["transcript_source"] == "none"
    assert annotate.pathogenic_allele_keys(out) == set()


def test_vep_only_runs_no_annovar(
    tmp_path: Path, sources: Sources, fake: FakeAnnotators
) -> None:
    vep_only = Sources(vep_cache=sources.vep_cache)
    out, _ = run_all(tmp_path, vep_only)
    assert {c[0] for c in fake.calls} == {"vep"}
    snv = records_of(out)[KEY_SNV]
    assert snv["gene"] == "CYP21A2" and snv["intervar_class"] == ""
    # Without the default-transcript table, MANE Select picks the row.
    assert snv["transcript_source"] == "mane_select"


def test_commands_use_source_paths_and_run_concurrently(
    tmp_path: Path, sources: Sources, fake: FakeAnnotators
) -> None:
    fake.barrier = threading.Barrier(2, timeout=20)
    run_all(tmp_path, sources)  # the barrier fails if VEP/ANNOVAR are serial
    vep = next(c for c in fake.calls if c[0] == "vep" and "--hgvs" in c)
    joined = " ".join(vep)
    for option in ("--merged", "--use_given_ref", "--offline", "--tab",
                   "--cache_version 116", "--fork 2", "--max_af",
                   f"--dir {sources.vep_cache}"):  # fmt: skip
        assert option in joined
    assert "--plugin" not in joined
    annovar = next(c for c in fake.calls if c[0] == "perl")
    assert annovar[1] == f"{sources.annovar}/table_annovar.pl"
    assert str(sources.humandb) in annovar and "-vcfinput" in annovar
    intervar = next(c for c in fake.calls if c[0] == "python3")
    assert f"--database_intervar={sources.intervar_db}" in intervar
    assert "--skip_annovar" in intervar
    symbolic = [c for c in fake.calls if c[0] == "vep" and "--hgvs" not in c]
    assert len(symbolic) == 1 and "--symbol" in symbolic[0]
    assert fake.order.index("annovar") < fake.order.index("intervar")


def test_annovar_protocol_takes_newest_version_and_skips_missing(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    for name in ("refGene", "dbnsfp42a", "dbnsfp47a", "dbnsfp47aMrna",
                 "avsnp150", "ALL.sites.2015_08", "rmsk"):  # fmt: skip
        (tmp_path / f"hg38_{name}.txt").write_text("")
    (tmp_path / "hg38_clinvar_20210501.txt.gz").write_text("")
    with caplog.at_level("WARNING", logger="paralog2viewer"):
        protocol, operation = annotate.annovar_protocol(tmp_path)
    assert protocol == "refGene,1000g2015aug_all,dbnsfp47a,rmsk"
    assert operation == "g,f,f,r"
    # InterVar reads the avsnp147 column by name; avsnp150 is not used.
    assert "avsnp147 not in" in caplog.text


def test_join_falls_back_to_location_and_allele(
    tmp_path: Path, sources: Sources, fake: FakeAnnotators
) -> None:
    fake.echo_id = False
    out, _ = run_all(tmp_path, sources)
    records = records_of(out)
    assert records[KEY_SNV]["transcript"] == "NM_000500.9"
    assert records[KEY_DEL]["transcript"] == "NM_000500.9"
    assert records[KEY_SYM]["consequence"] == "intergenic_variant"


def test_cache_hits_skip_annotators_and_source_change_invalidates(
    tmp_path: Path, sources: Sources, fake: FakeAnnotators
) -> None:
    first, merged = run_all(tmp_path, sources, "w1")
    assert fake.calls
    fake.calls.clear()
    second, _ = run_all(tmp_path, sources, "w2")
    assert not fake.calls
    assert list(annotate.read_records(first)) == list(
        annotate.read_records(second)
    )

    # One new allele: only it reaches the annotators.
    new = "chr6\t300\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\n"
    extra = MERGED.replace("chr6\t500", new + "chr6\t500")
    grown = write_merged(tmp_path / "grown.vcf", extra)
    run_all(tmp_path, sources, "w3", merged=grown)
    assert vcf_ids(tmp_path / "w3" / "annotation" / "small.vcf") == [
        "chr6:300:A:G"
    ]

    # Dropping a source, or a changed source file, gives new records.
    fake.calls.clear()
    out, _ = run_all(tmp_path, dataclasses.replace(sources, hgmd=None), "w4")
    assert fake.calls and records_of(out)[KEY_SNV]["hgmd_class"] == ""
    fake.calls.clear()
    sources.clinvar.write_bytes(sources.clinvar.read_bytes() + b"")
    os.utime(sources.clinvar, (1, 1))
    run_all(tmp_path, sources, "w5")
    assert fake.calls


def test_tool_failure_raises_and_nothing_is_cached(
    tmp_path: Path, sources: Sources, fake: FakeAnnotators
) -> None:
    fake.fail = "annovar"
    with pytest.raises(proc.ToolError):
        run_all(tmp_path, sources)
    cache = annotate.RecordCache(
        tmp_path / "cache" / "annot.sqlite", sources.fingerprint()
    )
    assert cache.get_many(ALL_KEYS) == {}


def _row(ident: str, location: str, allele: str) -> dict:
    return {
        annotate.VEP_KEY_COLUMN: ident,
        "Location": location,
        "Allele": allele,
        "_extra": {},
    }


def test_group_vep_rows_by_id_and_by_trimmed_location() -> None:
    alleles = [
        annotate.Allele("chr6", 100, "G", "A", False),
        annotate.Allele("chr6", 200, "CT", "C", False),
        annotate.Allele("chr6", 300, "A", "AGG", False),
    ]
    rows = [
        _row(alleles[0].key, "6:100", "A"),
        _row(".", "6:201", "-"),
        _row("x", "6:301-300", "GG"),  # insertion, start after end
    ]
    got = annotate.group_vep_rows(rows, alleles)
    assert [len(got[a.key]) for a in alleles] == [1, 1, 1]
    flipped = annotate.group_vep_rows([_row("x", "6:300-301", "GG")], alleles)
    assert list(flipped) == [alleles[2].key]
    assert annotate.group_vep_rows([_row("x", "6:999", "A")], alleles) == {}


def _tx(feature: str, **kwargs: str) -> dict:
    base = {"feature": feature, "feature_type": "Transcript", "mane_select": "",
            "canonical": ""}  # fmt: skip
    return base | kwargs


def test_choose_transcript_order() -> None:
    default = {"NM_2"}
    regulatory = {"feature": "ENSR1", "feature_type": "RegulatoryFeature",
                  "mane_select": "", "canonical": ""}  # fmt: skip
    rows = [
        regulatory,
        _tx("ENST1", canonical="YES"),
        _tx("NM_1.3", mane_select="NM_1.3"),
        _tx("NM_2.1"),
    ]
    assert annotate.choose_transcript(rows, default)[0]["feature"] == "NM_2.1"
    pick, source = annotate.choose_transcript(rows, set())
    assert (pick["feature"], source) == ("NM_1.3", "mane_select")
    pick, source = annotate.choose_transcript(
        [_tx("ENST1", canonical="YES"), _tx("NM_5.1", canonical="YES")], set()
    )
    assert (pick["feature"], source) == ("NM_5.1", "canonical_refseq")
    pick, source = annotate.choose_transcript(
        [_tx("ENST9"), _tx("ENST1", canonical="YES")], set()
    )
    assert (pick["feature"], source) == ("ENST1", "canonical")
    assert annotate.choose_transcript([_tx("ENST9")], set())[1] == (
        "first_transcript"
    )
    assert annotate.choose_transcript([regulatory], set())[1] == "first_row"
    assert annotate.choose_transcript([], set()) == (None, "none")


def test_annovar_genes_use_refgene_and_knowngene_only() -> None:
    annovar = {
        "Gene.refGene": "GENEA(dist=5),GENEB;GENEA",
        "Gene.ensGene": "ENSG00000000001;GENEE",
        "Gene.knownGene": "ENST00000000001.2;GENEK;GENEB",
    }
    assert annotate._annovar_genes(annovar) == ["GENEA", "GENEB", "GENEK"]
    assert annotate._annovar_genes({"Gene.refGene": "."}) == []
    assert annotate._annovar_genes({}) == []


def test_read_intervar_keeps_first_gene_line(tmp_path: Path) -> None:
    path = tmp_path / "x.intervar"
    path.write_text(
        "#Chr\tStart\tEnd\tRef\tAlt\tRef.Gene\t InterVar: InterVar and"
        " Evidence \n"
        "1\t5\t5\t-\tTT\tGENEA\t first\n"
        "1\t5\t5\t-\tTT\tGENEB\t second\n"
    )
    assert annotate.read_intervar(path) == {
        ("1", "5", "5", "-", "TT"): " first"
    }


def test_read_multianno_requires_otherinfo(tmp_path: Path) -> None:
    path = tmp_path / "m.txt"
    path.write_text("Chr\tStart\n6\t1\n")
    with pytest.raises(ValueError, match="Otherinfo"):
        annotate.read_multianno(path)


def test_is_pathogenic_is_exact() -> None:
    def record(table: str = "", iv: str = "", hgmd: str = "") -> dict:
        return {"clinvar": table, "intervar_class": iv, "hgmd_class": hgmd}

    assert annotate.is_pathogenic(record(table="Likely pathogenic"))
    assert annotate.is_pathogenic(record(table="Pathogenic/Likely pathogenic"))
    assert annotate.is_pathogenic(record(iv="Pathogenic"))
    assert annotate.is_pathogenic(record(hgmd="DM"))
    assert annotate.is_pathogenic(record(hgmd="DM?"))
    assert not annotate.is_pathogenic(record(hgmd="DP"))
    conflict = "Conflicting classifications of pathogenicity[P(27)|LP(2)]"
    assert not annotate.is_pathogenic(record(table=conflict))
    assert annotate.is_pathogenic(
        record(table=conflict, iv="Likely pathogenic")
    )
    assert not annotate.is_pathogenic(
        record(table="Benign", iv="Likely benign")
    )
    assert not annotate.is_pathogenic(record(iv="Uncertain significance"))
    assert not annotate.is_pathogenic({})


def test_cache_is_not_reused_across_tool_versions(
    tmp_path, monkeypatch
) -> None:
    cache = annotate.RecordCache(tmp_path / "c.sqlite", "sum")
    cache.put_many([{"allele_key": "chr1:1:A:C"}])
    assert set(cache.get_many(["chr1:1:A:C"])) == {"chr1:1:A:C"}
    monkeypatch.setattr(annotate, "CACHE_SCHEMA", "2+99.0.0")
    assert cache.get_many(["chr1:1:A:C"]) == {}
    cache.close()
