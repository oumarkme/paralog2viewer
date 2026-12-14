# SPDX-License-Identifier: GPL-3.0-or-later
"""Runner tests with every heavy step replaced by a logging fake.

Workers are forked, so fakes log to a file instead of changing memory.
"""

import json
from pathlib import Path

import pysam
import pytest

from paralog2viewer import (
    annotate,
    call,
    cli,
    config,
    dataprep,
    merge,
    plot,
    rccx,
    realign,
    report_rows,
    runner,
    scheduler,
    split,
)
from paralog2viewer.sources import Sources

HAPS = {"H1": "geneA", "H2": "geneA", "H3": "geneB"}


def _touch(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


class Env:
    """Input files and the call log of one test."""

    def __init__(self, root: Path, *, rccx_region: bool = True):
        self.root = root
        self.log = root / "calls.log"
        self.bam = root / "in" / "S1.paraphase.bam"
        self.bam.parent.mkdir()
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
        with pysam.AlignmentFile(str(self.bam), "wb", header=header):
            pass
        pysam.index(str(self.bam))
        genes = {"geneA": {"sample_sex": "female"}}
        if rccx_region:
            genes["rccx"] = {
                "sample_sex": "female",
                "haplotype_details": {"rccx_hap1": {}},
            }
        self.json = self.bam.with_suffix(".json")
        self.json.write_text(json.dumps(genes))
        self.ref = root / "ref.fa"
        self.ref.write_text(">chr1\n" + "A" * 1000 + "\n")
        pysam.faidx(str(self.ref))
        self.data = root / "data"
        self.data.mkdir()
        self.pseudo = _touch(root / "pseudo.tsv")
        self.model = root / "clair3_model"
        for name in call.CLAIR3_MODEL_FILES:
            _touch(self.model / name, name)
        self.sites = _touch(root / "rccx_sites.tsv")
        self.out = root / "out"
        self.tmp = root / "scratch"
        self.tmp.mkdir()
        _touch(self.tmp / "other-project" / "keep.txt")

    def steps(self) -> list[str]:
        if not self.log.exists():
            return []
        return [
            line.split(" ", 1)[0]
            for line in self.log.read_text().split("\n")
            if line
        ]

    def lines(self, step: str) -> list[str]:
        return [
            line
            for line in self.log.read_text().split("\n")
            if line.startswith(step + " ")
        ]

    def settings(self, **kwargs) -> config.RunSettings:
        values = {
            "bam": self.bam,
            "reference": self.ref,
            "data": self.data,
            "outdir": self.out,
            "threads": 4,
            "memory_gb": 800.0,
            "pseudogene_tsv": self.pseudo,
            "sources": Sources(clair3_model=self.model, rccx_sites=self.sites),
        }
        values.update(kwargs)
        return config.RunSettings(**values)


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return Env(tmp_path)


def test_missing_clair3_model_stops_run(env):
    gone = Sources(clair3_model=env.root / "no_model")
    with pytest.raises(runner.PipelineError, match="Clair3 model file"):
        runner.check_inputs(env.settings(sources=gone))
    with pytest.raises(runner.PipelineError, match="--clair3-model"):
        runner.check_inputs(env.settings(sources=Sources()))


def test_unknown_clair3_model_warns(env, caplog):
    sums = call.model_checksums(str(env.model))
    assert set(sums) == set(call.CLAIR3_MODEL_FILES)
    assert "not the validated" in caplog.text


def install_fakes(monkeypatch, env: Env, *, fail_prepare: str | None = None):
    """Replaces every heavy step by a fake that logs its name."""

    def log(step, *info):
        with open(env.log, "a", encoding="utf-8") as handle:
            handle.write(" ".join([step, *map(str, info)]) + "\n")

    def fake_split(bam, js, ref, work, threads, *, sample=""):
        log("split", sample)
        jobs = []
        for hp, region in HAPS.items():
            src = _touch(work / "hap" / hp / "source_reads.bam")
            jobs.append(
                split.HaplotypeJob(region, hp, "chr1", 0, 100, 500, src, sample)
            )
        return jobs

    def fake_prepare(job, ref, work, threads, max_flank=None):
        log("prepare", job.hp)
        if job.hp == fail_prepare:
            raise RuntimeError("minimap2 exploded")
        d = work / "hap" / job.hp
        return realign.PreparedHaplotype(
            job.region,
            job.hp,
            "chr1",
            _touch(d / "reads.bam"),
            _touch(d / "region.bed", "chr1\t0\t100\n"),
            _touch(d / "expected_cn.bed"),
            _touch(d / "alignment_audit.json"),
            0,
            100,
        )

    def fake_call(hap_dir, ref, *, threads=1, model_path=""):
        log("call", hap_dir.name, threads)
        return _touch(hap_dir / "calls.vcf.gz")

    def fake_merge(hap_dirs, ref, work):
        log("merge", len(hap_dirs))
        return _touch(work / "merged.vcf.gz")

    def fake_verify(data, calling_bed=None, *, checksums=True):
        if calling_bed is not None:
            log("verify_regions", len(calling_bed))
        return []

    def fake_annotate(merged, ref, layout, work, cache, threads, tools=None):
        log("annotate", cache.name)
        return _touch(work / "annotation" / "records.jsonl.gz")

    def fake_plot(merged, hap_dirs, keys, pseudo, ref, out, **kwargs):
        log(
            "figures",
            ",".join(sorted(hap_dirs)),
            json.dumps(kwargs["region_of"], sort_keys=True),
        )
        return [_touch(out / "geneA.jpeg")]

    def fake_classify(js, merged, sites, **kwargs):
        log("rccx")
        return [{"hap": "H1"}]

    def fake_plot_rccx(rows, out_path, **kwargs):
        log("rccx_plot")
        return _touch(out_path)

    def fake_sites(reference, genes, out_tsv, *, threads=1):
        log("rccx_sites", out_tsv.name)
        _touch(out_tsv)
        return 1

    monkeypatch.setattr(dataprep, "verify_data", fake_verify)
    monkeypatch.setattr(split, "split_haplotypes", fake_split)
    monkeypatch.setattr(realign, "prepare_haplotype", fake_prepare)
    monkeypatch.setattr(call, "call_haplotype", fake_call)
    monkeypatch.setattr(merge, "merge_haplotype_calls", fake_merge)
    monkeypatch.setattr(annotate, "annotate_alleles", fake_annotate)
    monkeypatch.setattr(annotate, "pathogenic_allele_keys", lambda path: set())
    monkeypatch.setattr(rccx, "build_rccx_sites", fake_sites)
    monkeypatch.setattr(plot, "plot_regions", fake_plot)
    monkeypatch.setattr(rccx, "classify_rccx", fake_classify)
    monkeypatch.setattr(
        rccx, "write_rccx_table", lambda rows, path: _touch(path)
    )
    monkeypatch.setattr(rccx, "plot_rccx_module", fake_plot_rccx)


def test_stale_figures_of_an_earlier_run_are_replaced(env, monkeypatch):
    install_fakes(monkeypatch, env)
    stale = env.out / "S1" / "figures" / "old_region.jpeg"
    stale.parent.mkdir(parents=True)
    stale.write_text("stale")
    result = runner.run_pipeline(env.settings(tmp=env.tmp))
    assert result.ok
    figures = env.out / "S1" / "figures"
    assert not stale.exists()
    assert (figures / "geneA.jpeg").exists()
    assert not (env.out / "S1" / "figures.tmp").exists()
    assert all(p.exists() for p in result.outputs)


def test_full_run_order_names_and_tmp_cleanup(env, monkeypatch):
    install_fakes(monkeypatch, env)
    result = runner.run_pipeline(env.settings(tmp=env.tmp))
    assert result.ok and result.work_removed
    steps = env.steps()
    assert steps[0] == "split"
    assert steps.index("prepare") < steps.index("call")
    assert steps.count("prepare") == steps.count("call") == len(HAPS)
    last_call = max(i for i, s in enumerate(steps) if s == "call")
    assert steps.index("merge") > last_call
    assert steps.index("verify_regions") > steps.index("merge")
    assert steps.index("annotate") > steps.index("verify_regions")
    assert steps.index("figures") > steps.index("annotate")
    assert steps.index("rccx_plot") > steps.index("rccx") > steps.index("merge")
    # The data directory's RCCX sites are used, not rebuilt.
    assert "rccx_sites" not in steps
    # One thread per haplotype call; the per-run cache sits in the data dir.
    assert all(line.endswith("1") for line in env.lines("call"))
    assert env.lines("annotate") == ["annotate annotation_cache.sqlite"]
    sample_dir = env.out / "S1"
    # The fake inputs give no page, so the figures are kept as files.
    assert (sample_dir / "figures" / "geneA.jpeg").exists()
    assert (sample_dir / "figures" / "RCCX_module.jpeg").exists()
    assert not (sample_dir / "timings.tsv").exists()
    assert not list(sample_dir.glob("*.gz"))
    # region_of maps each HP to its split region.
    assert json.loads(env.lines("figures")[0].split(" ", 2)[2]) == HAPS
    # Only the run's own scratch subdirectory was removed.
    assert [p.name for p in env.tmp.iterdir()] == ["other-project"]
    assert (env.tmp / "other-project" / "keep.txt").exists()
    assert not any(p.is_symlink() for p in env.root.rglob("*"))


def test_without_data_directory_sites_are_built_once(env, monkeypatch):
    install_fakes(monkeypatch, env)
    bare = Sources(clair3_model=env.model)
    result = runner.run_pipeline(env.settings(data=None, sources=bare))
    assert result.ok
    steps = env.steps()
    assert "verify_regions" not in steps
    assert env.lines("rccx_sites") == ["rccx_sites rccx_sites.tsv.part"]
    assert steps.index("rccx") > steps.index("rccx_sites")
    assert steps.index("figures") > steps.index("rccx_sites")
    assert (Path("work/S1") / runner.CACHE_NAME).parent.is_dir()


def test_haplotype_failure_continues_and_exits_nonzero(
    env, monkeypatch, capsys
):
    install_fakes(monkeypatch, env, fail_prepare="H2")
    result = runner.run_pipeline(env.settings(tmp=env.tmp))
    assert not result.ok and not result.work_removed
    assert "haplotype H2" in result.failures
    assert "minimap2 exploded" in result.failures["haplotype H2"]
    assert result.work_dir.exists()
    assert env.lines("merge") == ["merge 2"]
    assert env.lines("figures")[0].split(" ")[1] == "H1,H3"
    assert (env.out / "S1" / "figures" / "geneA.jpeg").exists()
    rows = (result.work_dir / "timings.tsv").read_text()
    assert "prepare:H2\tH2\tfailed" in rows and "call:H2\tH2\tcancelled" in rows
    code = cli.main(
        [
            "run",
            "--bam",
            str(env.bam),
            "--reference",
            str(env.ref),
            "--data",
            str(env.data),
            "--outdir",
            str(env.out),
            "--pseudogene-tsv",
            str(env.pseudo),
            "--clair3-model",
            str(env.model),
            "--threads",
            "4",
            "--no-resume",
        ]
    )
    err = capsys.readouterr().err
    assert code == 1 and "H2" in err


def test_all_haplotypes_failing_is_an_error(env, monkeypatch):
    install_fakes(monkeypatch, env)
    monkeypatch.setattr(
        realign,
        "prepare_haplotype",
        lambda *a: (_ for _ in ()).throw(RuntimeError("bad")),
    )
    with pytest.raises(runner.PipelineError, match="no haplotype produced"):
        runner.run_pipeline(env.settings())
    assert Path("work/S1/timings.tsv").exists()


def test_global_step_failure_raises(env, monkeypatch):
    install_fakes(monkeypatch, env)
    monkeypatch.setattr(
        split,
        "split_haplotypes",
        lambda *a, **k: (_ for _ in ()).throw(ValueError("dict mismatch")),
    )
    with pytest.raises(runner.PipelineError, match="dict mismatch"):
        runner.run_pipeline(env.settings(tmp=env.tmp))
    # work directory kept for inspection after a failure
    assert len(list(env.tmp.glob("paralog2viewer.*"))) == 1


def test_dry_run_prints_plan_and_creates_nothing(env, monkeypatch, capsys):
    install_fakes(monkeypatch, env)
    result = runner.run_pipeline(env.settings(dry_run=True, tmp=env.tmp))
    text = capsys.readouterr().out
    assert result.dry_run and env.steps() == []
    for token in (
        "[1] split_haplotypes",
        "[2-4]",
        "[5]",
        "[6]",
        "ClinVar: not assessed",
        "plot_rccx_module",
        "paralog2viewer_summary.html",
        "sex female",
    ):
        assert token in text
    assert not env.out.exists()
    assert [p.name for p in env.tmp.iterdir()] == ["other-project"]


def test_resume_skips_finished_steps(env, monkeypatch, caplog):
    install_fakes(monkeypatch, env)
    runner.run_pipeline(env.settings())
    first = env.steps()
    first_rows = Path("work/S1/timings.tsv").read_text().splitlines()
    first_split = next(r for r in first_rows if r.startswith("split\t"))
    assert "\tdone\t" in first_split
    env.log.unlink()
    with caplog.at_level("INFO"):
        result = runner.run_pipeline(env.settings())
    assert result.ok and env.steps() == []
    assert len(first) > 8
    rows = Path("work/S1/timings.tsv").read_text()
    resumed = next(r for r in rows.splitlines() if r.startswith("split\t"))
    assert "\tcached\t" in resumed and "skipped" not in rows
    # Stored values and finish time survive the resume.
    assert resumed.split("\t")[4:] == first_split.split("\t")[4:]
    assert "# total_wall_s\t" in rows and "# cpu_s_cached\t" in rows
    assert "run summary: wall" in caplog.text
    # A changed input BAM index reruns everything that depends on it.
    with open(f"{env.bam}.bai", "ab") as handle:
        handle.write(b"0")
    runner.run_pipeline(env.settings())
    assert env.steps()[0] == "split"


def test_work_directory_lock(env, monkeypatch):
    install_fakes(monkeypatch, env)
    with scheduler.work_lock(Path("work") / "S1"):
        with pytest.raises(runner.PipelineError, match="in use"):
            runner.run_pipeline(env.settings())
    assert env.steps() == []


def test_calling_bed_outside_data_regions_stops_run(env, monkeypatch):
    install_fakes(monkeypatch, env)
    monkeypatch.setattr(
        dataprep,
        "verify_data",
        lambda data, calling_bed=None, *, checksums=True: (
            ["outside regions: chr1:0-100"] if calling_bed else []
        ),
    )
    with pytest.raises(runner.PipelineError, match="outside"):
        runner.run_pipeline(env.settings())
    assert "annotate" not in env.steps()


@pytest.mark.parametrize(
    "mutate, message",
    [
        ("bai", "BAM index not found"),
        ("noref", "reference not found.*pass --reference"),
        ("sex", "inconsistent sample sex"),
        ("dict", "dictionary does not match"),
        ("name", "unsafe sample name"),
        ("data", "data directory"),
        ("source", "--clinvar: file not found"),
        ("acmg", "needs both --annovar and --intervar"),
        ("suffix", "Paraphase .paraphase.bam"),
    ],
)
def test_input_checks(env, monkeypatch, mutate, message):
    install_fakes(monkeypatch, env)
    settings = env.settings()
    if mutate == "bai":
        Path(f"{env.bam}.bai").unlink()
    elif mutate == "noref":
        settings = env.settings(reference=env.data / "reference/genome.fa")
    elif mutate == "sex":
        env.json.write_text(
            json.dumps(
                {"a": {"sample_sex": "male"}, "b": {"sample_sex": "female"}}
            )
        )
    elif mutate == "dict":
        env.ref.write_text(">chr1\n" + "A" * 999 + "\n")
        pysam.faidx(str(env.ref))
    elif mutate == "name":
        settings = env.settings(sample="bad name")
    elif mutate == "data":
        monkeypatch.setattr(
            dataprep, "verify_data", lambda *a, **k: ["manifest missing: x"]
        )
    elif mutate == "source":
        settings = env.settings(
            sources=Sources(
                clair3_model=env.model, clinvar=env.root / "no.vcf.gz"
            )
        )
    elif mutate == "acmg":
        annovar = env.root / "annovar"
        _touch(annovar / "table_annovar.pl")
        (annovar / "humandb").mkdir()
        settings = env.settings(
            sources=Sources(clair3_model=env.model, annovar=annovar)
        )
    elif mutate == "suffix":
        plain = env.bam.with_name("S1.bam")
        plain.write_bytes(env.bam.read_bytes())
        settings = env.settings(bam=plain)
    with pytest.raises(runner.PipelineError, match=message):
        runner.check_inputs(settings)


def test_data_problems_ignore_cache_file(monkeypatch):
    monkeypatch.setattr(
        dataprep,
        "verify_data",
        lambda *a, **k: [
            "unlisted file: annotation_cache.sqlite-wal",
            "unlisted file: other.txt",
        ],
    )
    assert runner.data_problems(Path("d")) == ["unlisted file: other.txt"]


def test_sample_override_is_used_in_names(env, monkeypatch):
    install_fakes(monkeypatch, env)
    runner.run_pipeline(env.settings(sample="X_9", figures=False))
    assert env.lines("split") == ["split X_9"]
    assert (env.out / "X_9").is_dir()


def test_work_dir_option_is_reused_and_kept(env, tmp_path, monkeypatch):
    install_fakes(monkeypatch, env)
    scratch = tmp_path / "scratch_wd"
    scratch.mkdir()
    work = tmp_path / "kept_work"
    result = runner.run_pipeline(
        env.settings(
            sample="X_9",
            tmp=scratch,
            work_dir=work,
            figures=False,
        )
    )
    assert result.work_dir == work and work.exists()
    assert not result.work_removed
    assert list(scratch.iterdir()) == []


def test_remove_work_dir_guard(tmp_path):
    tmp = tmp_path / "scratch"
    tmp.mkdir()
    own = Path(tempfile_mkdtemp(tmp))
    other = tmp / "someone-else"
    other.mkdir()
    assert not runner.remove_work_dir(other, tmp, other)
    assert not runner.remove_work_dir(own, tmp, tmp / "paralog2viewer.zzz")
    assert not runner.remove_work_dir(own, tmp_path, own)
    assert other.exists() and own.exists()
    assert runner.remove_work_dir(own, tmp, own)
    assert not own.exists() and other.exists()


def tempfile_mkdtemp(parent: Path) -> str:
    import tempfile

    return tempfile.mkdtemp(prefix=runner.WORK_PREFIX, dir=str(parent))


def test_cache_falls_back_when_not_writable(tmp_path, monkeypatch, caplog):
    data = tmp_path / "data"
    data.mkdir()
    work = tmp_path / "work"
    assert runner.resolve_cache_path(None, data, work) == (
        data / runner.CACHE_NAME
    )
    custom = tmp_path / "mine.sqlite"
    assert runner.resolve_cache_path(custom, data, work) == custom
    # Without a data directory the cache is per run.
    assert runner.resolve_cache_path(None, None, work) == (
        work / runner.CACHE_NAME
    )
    monkeypatch.setattr("os.access", lambda *a, **k: False)
    with caplog.at_level("WARNING"):
        assert runner.resolve_cache_path(None, data, work) == (
            work / runner.CACHE_NAME
        )
    assert "not writable" in caplog.text


def test_publish_figures_updates_existing_dir_in_place(tmp_path):
    stage = tmp_path / "work" / "figures"
    stage.mkdir(parents=True)
    (stage / "geneA.jpeg").write_bytes(b"new")
    final = tmp_path / "out" / "figures"
    final.mkdir(parents=True)
    (final / "geneA.jpeg").write_bytes(b"old")
    (final / "stale.jpeg").write_bytes(b"old")
    leftover = tmp_path / "out" / "figures.tmp"
    leftover.mkdir()
    (leftover / "x.jpeg").write_bytes(b"x")
    assert runner._publish_figures(stage, final)
    assert sorted(p.name for p in final.iterdir()) == ["geneA.jpeg"]
    assert (final / "geneA.jpeg").read_bytes() == b"new"
    assert not leftover.exists()


def test_summary_is_written_and_a_summary_error_never_fails_the_run(
    env, monkeypatch
):
    install_fakes(monkeypatch, env)
    # Fake inputs are not real files, so the summary cannot be built.
    result = runner.run_pipeline(env.settings(tmp=env.tmp))
    assert result.ok
    assert not (env.out / "S1" / "paralog2viewer_summary.html").exists()
    # No page: the figures are kept as files instead of being lost.
    assert (env.out / "S1" / "figures" / "geneA.jpeg").exists()
    # With working inputs the page is written and listed as an output.
    seen = {}

    def fake_summary(out_path, **kwargs):
        seen.update(kwargs)
        return _touch(Path(out_path))

    monkeypatch.setattr(runner.summary, "write_summary", fake_summary)
    monkeypatch.setattr(report_rows, "report_rows", lambda *a, **k: [])
    monkeypatch.setattr(plot, "read_alleles", lambda *a, **k: [])
    monkeypatch.setattr(plot, "read_known", lambda path: [])
    result = runner.run_pipeline(env.settings(tmp=env.tmp, resume=False))
    page = env.out / "S1" / "paralog2viewer_summary.html"
    assert result.ok and page in result.outputs
    # The page embeds the figures: no figures/ folder, and a stale one of
    # an earlier run is gone. The page reads them from the work directory.
    assert not (env.out / "S1" / "figures").exists()
    assert seen["figures_dir"].name == "figures"
    assert env.out not in seen["figures_dir"].parents
    assert seen["sample"] == "S1" and seen["known_hits"] == []
    assert seen["rows"] == [] and seen["assessed"]["ClinVar"] is False


def test_stale_page_is_removed_and_an_aborted_run_still_gets_a_page(
    env, monkeypatch
):
    install_fakes(monkeypatch, env)
    stale = env.out / "S1" / "paralog2viewer_summary.html"
    stale.parent.mkdir(parents=True)
    stale.write_text("stale")
    # The fake inputs cannot be summarised: the old page must still go.
    runner.run_pipeline(env.settings(tmp=env.tmp))
    assert not stale.exists()
    # Abort after the split: the summary is written from what exists.
    monkeypatch.setattr(split, "split_haplotypes", lambda *a, **k: [])
    seen = {}

    def fake_summary(out_path, **kwargs):
        seen.update(kwargs)
        return _touch(Path(out_path))

    monkeypatch.setattr(runner.summary, "write_summary", fake_summary)
    with pytest.raises(runner.PipelineError):
        runner.run_pipeline(env.settings(tmp=env.tmp, resume=False))
    assert "no haplotype with confident reads" in seen["failures"]["run"]
    assert stale.exists()


def test_read_sex_accepts_a_json_without_sex_and_rejects_conflicts():
    assert runner.read_sex({"a": {"sample_sex": "male"}, "b": {}}) == "male"
    assert runner.read_sex({"a": {"sample_sex": None}, "b": {}}) == "unknown"
    with pytest.raises(runner.PipelineError, match="inconsistent"):
        runner.read_sex(
            {"a": {"sample_sex": "male"}, "b": {"sample_sex": "female"}}
        )
    with pytest.raises(runner.PipelineError, match="inconsistent"):
        runner.read_sex({"a": {"sample_sex": "other"}})


def test_empty_rccx_region_is_not_an_rccx_sample(tmp_path):
    empty = {
        "rccx": {
            "total_cn": None,
            "haplotype_details": None,
            "hap_variants": None,
            "sample_sex": "female",
        }
    }
    path = tmp_path / "s.json"
    path.write_text(json.dumps(empty))
    assert rccx.cyp21_symbols(path) == {}
    assert (
        rccx.classify_tnx_haplotypes(path, path, path, region_key="rccx") == {}
    )
    info = runner.Inputs("s", "female", path, ("rccx",))
    assert not info.has_rccx
    assert runner.Inputs("s", "female", path, ("rccx",), True).has_rccx


def test_calling_region_is_cut_to_the_data_padding():
    cut = realign.clamp_report
    assert cut(100, 900, 400, 500, None) == (100, 900)
    assert cut(100, 900, 400, 500, 50) == (350, 550)
    assert cut(380, 520, 400, 500, 50) == (380, 520)


def test_json_without_phase_region_is_rejected_up_front(env):
    data = json.loads(env.json.read_text())
    data["geneA"]["final_haplotypes"] = {"a": "geneA_hap1"}
    data["geneA"]["haplotype_details"] = {"geneA_hap1": {}}
    env.json.write_text(json.dumps(data))
    with pytest.raises(runner.PipelineError, match="phase_region"):
        runner.check_inputs(env.settings())


def test_record_without_details_or_region_is_not_stale(env):
    # Paraphase on WGS data: CFHclust names haplotypes, all else null.
    data = json.loads(env.json.read_text())
    data["CFHclust"] = {
        "final_haplotypes": {"a": "CFHclust_hap1"},
        "phase_region": None,
        "haplotype_details": None,
    }
    env.json.write_text(json.dumps(data))
    # The fixture has no data manifest; the JSON check must pass first.
    with pytest.raises(runner.PipelineError, match="data directory"):
        runner.check_inputs(env.settings())


def test_failed_rccx_site_build_is_retried_on_resume(env, monkeypatch):
    install_fakes(monkeypatch, env)

    def broken(reference, genes, out_tsv, *, threads=1):
        with open(env.log, "a", encoding="utf-8") as handle:
            handle.write("rccx_sites failed\n")
        raise RuntimeError("blastn missing")

    monkeypatch.setattr(rccx, "build_rccx_sites", broken)
    bare = Sources(clair3_model=env.model)
    runner.run_pipeline(env.settings(data=None, sources=bare))
    assert env.lines("rccx_sites") == ["rccx_sites failed"]
    assert "rccx_plot" not in env.steps()
    env.log.unlink()
    install_fakes(monkeypatch, env)
    runner.run_pipeline(env.settings(data=None, sources=bare))
    assert env.lines("rccx_sites") == ["rccx_sites rccx_sites.tsv.part"]
    assert "rccx_plot" in env.steps()
