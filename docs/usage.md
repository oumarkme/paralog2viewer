# paralog2viewer usage

Reference for paralog2viewer v1.3.3. Install and the minimum run are in the [README](../README.md).

## Input files and where to get them

Every file must be on GRCh38. Links were checked on 2026-12-14.

### GRCh38 FASTA (required)

Use the FASTA the Paraphase BAM was aligned to; the run stops if the BAM contigs differ. A common choice is the NCBI analysis set [GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz). Decompress it, then make the indexes with `samtools faidx GRCh38.fa` and `samtools dict GRCh38.fa -o GRCh38.dict`.

### Clair3 model (required)

See the README, Install.

### `--vep-cache`

Ensembl VEP cache, release 116, merged (Ensembl and RefSeq) GRCh38: [homo_sapiens_merged_vep_116_GRCh38.tar.gz](https://ftp.ensembl.org/pub/release-116/variation/indexed_vep_cache/homo_sapiens_merged_vep_116_GRCh38.tar.gz) (Ensembl FTP site). Unpack it with `tar -xzf` into a directory and give that directory; it then holds `homo_sapiens_merged/116_GRCh38/`. The cache release must be 116, the VEP release in the image.

### `--clinvar`

NCBI ClinVar weekly VCF: [clinvar.vcf.gz](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz) and [clinvar.vcf.gz.tbi](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi) from the ClinVar FTP site, `vcf_GRCh38/`. Use the files as downloaded.

### `--hgmd`

HGMD Professional is licensed by [QIAGEN](https://www.qiagen.com/us/products/discovery-and-translational-research/next-generation-sequencing/informatics-and-data/interpretation-content-databases/hgmd); the [public HGMD site](https://www.hgmd.cf.ac.uk/) has no download. Licensed users download the GRCh38 VCF (for example `HGMD_Pro_<release>_hg38.vcf.gz`) and index it with `tabix -p vcf` if no `.tbi` came with it. The tool reads the `CLASS` INFO field.

### `--annovar`

Register on the [ANNOVAR download page](https://annovar.openbioinformatics.org/en/latest/user-guide/download/) to receive the program. Then download the 11 databases that InterVar reads into `annovar/humandb/`:

```bash
cd annovar
for db in refGene ensGene knownGene avsnp147 dbnsfp47a clinvar_20240611 \
          gnomad_genome esp6500siv2_all 1000g2015aug dbscsnv11; do
  perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar "$db" humandb/
done
perl annotate_variation.pl -buildver hg38 -downdb rmsk humandb/   # from UCSC
```

Keep the name `avsnp147`, because InterVar reads that column by name. For dbNSFP and ClinVar, a newer version (for example `dbnsfp42a` or a later `clinvar_<date>`) also works; the newest one found in `humandb/` is used.

### `--intervar`

[InterVar on GitHub](https://github.com/WGLab/InterVar) (tested with v2.2.1): download a release and give its directory, which holds `Intervar.py` and `intervardb/`.

### `--taiwan-biobank`

Taiwan Biobank allele frequencies can be browsed at [TaiwanView](https://taiwanview.twbiobank.org.tw/). We have not found a public bulk download; ask Taiwan Biobank for the file. The tool reads a tab-separated table with a header line, bgzip-compressed with a tabix index (`tabix -s 1 -b 2 -e 2 -S 1`). Columns: chromosome, 1-based position, `Ref`, and `Freq.`, which lists `allele:frequency` pairs separated by spaces, the reference allele included (for example `A:0.9871 G:0.0129`). The file name must say GRCh38 or hg38.

### `--gene-models`

UCSC RefSeq gene table for hg38: [refGene.txt.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz). The ANNOVAR file `humandb/hg38_refGene.txt` has the same layout and also works.

### `--default-transcripts`

No public file exists; write your own when your lab reports on transcripts other than MANE Select. The table is tab-separated, one gene per line, with the gene symbol and one or more RefSeq (`NM_`, `NR_`) or Ensembl (`ENST`) accessions; the version suffix is ignored, and a header line is skipped. Without it, the tool uses the MANE Select transcript, which VEP reports.

## Options of `run`

| Option | Default | Meaning |
|---|---|---|
| `--bam` | required | Paraphase BAM; `.bai` and `.json` must be next to it |
| `--reference` | copy in `--data` | GRCh38 FASTA with `.fai` and `.dict`; required without `--data` |
| `--clair3-model` | `/opt/clair3_model` if present | Clair3 model directory (`pileup.pt`, `full_alignment.pt`) |
| source options | none | See the README table: `--vep-cache`, `--clinvar`, `--hgmd`, `--annovar` with `--intervar`, `--taiwan-biobank`, `--gene-models`, `--default-transcripts` |
| `--data` | `$PARALOG2VIEWER_DATA` | Data directory from `build-data`; fills every source the command line leaves unset |
| `--outdir` | `results` | Output directory; the page goes to `<outdir>/<SAMPLE_ID>/` |
| `--sample` | from BAM name | Sample ID; without it the BAM must end in `.paraphase.bam` |
| `--tmp` | none | Scratch directory. The tool makes its own subdirectory, uses only that, and removes it after a successful run. Without `--tmp`, task files stay in `./work/<sample>` |
| `--work-dir` | none | Reuse this work directory to resume a run (never deleted) |
| `--resume`, `--no-resume` | resume on | Skip steps with a valid done-marker |
| `--cache` | `<data>/annotation_cache.sqlite`, else in the work directory | Annotation cache, keyed by allele, source files, and reference |
| `--figures`, `--no-figures` | figures on | Draw figures |
| `--pseudogene-tsv` | table shipped with the package | Known gene-to-pseudogene allele table |
| `--threads` | all CPUs the process may use | Maximum CPU threads; the tool splits them across steps. Pin CPUs with `taskset -c 0-19 paralog2viewer run ...` |
| `--memory` | 80% of available memory | Maximum memory in GB (cgroup limit or `MemAvailable`, whichever is smaller) |
| `--verify-checksums` | sizes only | Hash every data file at the start (slow) |
| `--dry-run` | off | Check inputs, print the planned steps and the sources used, exit |

`paralog2viewer check` lists the tools found in the image; `check --data DIR` also checks a data directory.

## Shared data directory

For many samples, `build-data` copies the given sources into one directory with a checksum manifest. The tables are cut to the Paraphase loci plus padding (default 50 kb); the VEP cache is copied for the chromosomes that hold a locus. With every source, our data directory is 29 GB, 22 GB of it the VEP cache.

```bash
paralog2viewer build-data --out /path/to/data --reference /path/to/GRCh38.fa \
  --regions /path/to/*.paraphase.json \
  [--vep-cache DIR] [--clinvar clinvar.vcf.gz] [--hgmd FILE] \
  [--taiwan-biobank FILE] [--annovar-db annovar/humandb] \
  [--intervar-db InterVar/intervardb] [--default-transcripts FILE]
```

`run --data DIR` then reads these copies. A source given on the command line takes precedence over the data directory. `--regions` takes one BED file or one or more Paraphase JSON files; a sample whose calling regions lie outside the copies is rejected, so rebuild with its JSON or a larger `--padding`.

## Summary page

`<outdir>/<SAMPLE_ID>/paralog2viewer_summary.html` is one self-contained file that works offline.

- The top bar shows the flag tags, for example `17 P / 19 LP / 84 note`, counted per haplotype. A click lists those variants. When ClinVar, HGMD, and ACMG are all missing, a bar says P/LP was not assessed.
- The gene table is sorted by P, LP, and note count, then gene name. CN compares resolved haplotypes (two-copy haplotypes counted twice) with Paraphase `total_cn`; a mismatch is a note (yellow oval). PROBLEM marks a failed or aborted step. Genes without haplotypes are listed in one fold.
- A click on a gene opens its flagged variants, one row per variant with its haplotypes joined, grouped by the locus role of the haplotype (gene, paralog, pseudogene, unresolved). ClinVar, HGMD, and ACMG are separate columns, each "not assessed" when its source was not given. The panel also holds the figures, each with a Download link.
- The footer lists the thresholds, the sources used, and the sources not assessed.

`figures/` is written only when the page could not be written: one JPEG per region (`<region>.jpeg`), or one per locus (`<region>_<SYMBOL>.jpeg`) when a region's haplotypes map to different loci, plus the RCCX module figure. A summary error is logged and never fails the run. The work directory keeps `timings.tsv` (wall time, CPU time, and peak memory per step).

## Flag rules

Thresholds are constants in `summary.py` and are printed in the page footer.

| Tier | Rule |
|---|---|
| P | ClinVar Pathogenic, InterVar Pathogenic, or HGMD DM |
| LP | ClinVar Likely pathogenic, InterVar Likely pathogenic, or HGMD DM? (when no source says P) |
| note | Known gene-to-pseudogene allele (same chrom, pos, REF, and ALT) on a haplotype with the functional gene's role |
| note | Frameshift, stop gained, start lost, or splice donor or acceptor variant with max allele frequency < 0.01 |
| note | VUS with REVEL > 0.7 or CADD phred > 25 and max allele frequency < 0.01 |
| note | ClinVar "Conflicting classifications", unless InterVar or HGMD gives P or LP |

Counts are per haplotype: a variant on three haplotypes counts three times, under the locus role of each carrying haplotype. A missing frequency reads "AF not assessed" in the reasons, never as a rare allele.

## Variant rows

- One row per allele and per haplotype that carries it. `Genotype` is the exact `HP` tag value; positions and alleles are VCF-style. A haplotype carries an allele when its own call has `GT` 1.
- Transcript: a `--default-transcripts` transcript is used when VEP reports it for the allele (accession version ignored). Otherwise MANE Select, then the canonical RefSeq transcript, then any canonical transcript, then the first VEP row.
- AAChange shows the HGVS c. and p. notation of that transcript.
- Max allele frequency is the higher of VEP `MAX_AF` (every gnomAD and 1000 Genomes population of the VEP 116 cache) and Taiwan Biobank.
- Symbolic and breakend alleles from Sawfish keep their ALT and coordinates; their consequence lists every VEP term, and ANNOVAR values are empty.

## Differences from v1.2

v1.3.0 writes only the summary page. The VCF and the 365-column table of v1.2 are gone. On the same data, these values may differ from v1.2:

- Max allele frequency comes from VEP and Taiwan Biobank only, without ExAC and ESP6500.
- ClinVar comes only from the file given with `--clinvar`.
- AAChange shows c. and p. notation on the chosen transcript.
- Positions are VCF-style for indels (v1.2 used ANNOVAR style).
- OMIM and gene-panel columns and the AlphaMissense and MaxEntScan plugins were dropped.

## Example figures

From the HG002 run linked in the README.

### SMN1 and SMN2

Paraphase assigns each haplotype to SMN1 or SMN2, and each copy is drawn at its own locus. From top to bottom, a figure shows gene models with numbered exons, then the alleles that differ between the haplotypes shown. Below them, each haplotype has one band with its gene and role, read depth, and up to 40 reads, with a tick at each allele a read carries. Colored dots mark alleles that some haplotypes carry and others do not; white diamonds mark P/LP alleles; black squares mark known pseudogene alleles. Site A is SMN1 c.840C>T, the base that tells SMN1 from SMN2.

![HG002 SMN1 haplotypes](images/smn1_SMN1.jpeg)

![HG002 SMN2 haplotype](images/smn1_SMN2.jpeg)

### RCCX module

One box per gene (RP, C4, CYP21, TNX) for each allele. In HG002, allele 1 is bimodular and allele 2 is monomodular. These calls have not been checked against published HG002 assemblies.

![HG002 RCCX module figure](images/rccx_module.jpeg)

## RCCX notes

- Variants come from the same Clair3 and Sawfish path as every other gene.
- The module call (C4A or C4B, TNXA or TNXB, WHR1 or WHR1B by a vote over BLAST-placed sites; CYP21A2 or CYP21A1P from Paraphase marker hits) depends on Paraphase phasing. The sites are built once per run from the reference with BLAST+; a failed build is retried on resume.
- A haplotype that Paraphase left unlinked goes to the allele that lacks a distal (CYP21A2) end, so a 2 + 3 module sample reads bimodular + trimodular. Modules are ordered 5' to 3' by type. Order inside a same-type pair is not resolved, because junction reads are not used yet. A haplotype that cannot be placed stays `unassigned`.
- Haplotypes of the Paraphase TNXB region are called TNXB (gene) or TNXA (pseudogene) with the TNX sites; that call sets their locus role. A chimeric or undetermined haplotype stays "unresolved".
- A JSON whose RCCX region has no haplotypes runs without the RCCX module; other genes are unaffected.

## Resources and run time

- Give the tool the CPUs and memory it may use (`--threads`, `--memory`); it schedules the rest. On a shared machine, set both below the machine total.
- Each haplotype's Clair3 and Sawfish calls run on one thread, so up to `--threads` haplotypes run at once, largest first. Annotation then uses the whole budget, with VEP and ANNOVAR/InterVar side by side.
- With `--threads 40` and all sources, one targeted sample (about 100 haplotypes) took 3.4 to 4.7 min with v1.1, and one whole-genome sample took 15.5 min with v1.3.0, on a shared server. Clair3 start-up per haplotype and annotation take most of the time.
- A finished step leaves a done-marker keyed by an input hash; a rerun with the same `--work-dir` skips it. The annotation cache speeds up later samples.

## Troubleshooting

| Message or symptom | Action |
|---|---|
| `haplotypes without phase_region` | The JSON comes from an older Paraphase version (12 of 251 JSONs we tested); it is not supported. |
| A source option is rejected | The message names the option and the reason: missing `.tbi`, wrong directory layout, another genome build, or only one of `--annovar` and `--intervar`. |
| `ANNOVAR database <name> not in <humandb>` | Download the named databases into `humandb/` with `annotate_variation.pl -downdb -webfrom annovar -buildver hg38`. |
| Data manifest mismatch | Rebuild with `build-data`, or run `check --data DIR` to see which file differs. |
| Calling regions lie outside the data subsets | Rebuild the data directory with this sample's JSON in `--regions`, or a larger `--padding`. |
| Reference or dictionary missing | Give `--reference` a FASTA with `.fai` and `.dict` next to it; its contigs must match the BAM header. |
| Clair3 model not found | Download the model (README, Install) and pass `--clair3-model DIR`. |
| Run failed | The work directory is kept. Start again with `--work-dir <same directory>` to resume. |
| Page says "Paraphase record incomplete, skipped" | Paraphase listed haplotypes without details for that region (seen for CFHclust in whole-genome data). Other regions are unaffected. |
| JSON without sample sex | The run continues with sex "Unknown" and logs a warning. |

## Development

```bash
pip install -e '.[dev]'
pytest -q tests
ruff check && ruff format --check
```

The version lives in `VERSION` only. Run the tests above before a push; CI does not run them. On a push to `main` or a `v*` tag, GitHub Actions (`.github/workflows/ci.yml`) builds the image from `docker/Dockerfile` and pushes it to `ghcr.io/oumarkme/paralog2viewer`. A tag must equal `v` plus the content of `VERSION`.

## Third-party licenses

The image contains Clair3, Sawfish, minimap2, samtools, bcftools, longphase, VEP, and BLAST+. It does not contain the Clair3 model, Paraphase, ANNOVAR, InterVar, or any annotation data. License terms were looked up on 2026-11-13 and 2026-11-16; check upstream before redistributing.

| Tool | Role | License |
|---|---|---|
| [Paraphase](https://github.com/PacificBiosciences/paraphase) | Haplotype phasing (input) | PacBio Software License Agreement (not OSI) |
| [Clair3](https://github.com/HKU-BAL/Clair3) | SNV and indel calling | BSD-3-Clause |
| Clair3 ONT model r1041_e82_400bps_sup_v520 | Clair3 model, from [Rerio](https://github.com/nanoporetech/rerio) | Oxford Nanopore Public License 1.0, research use only |
| [Sawfish](https://github.com/PacificBiosciences/sawfish) | SV calling | PacBio Software License Agreement (not OSI; binary redistribution allowed) |
| [longphase](https://github.com/twolinin/longphase) | Installed with Clair3 | GPL-3.0 |
| [minimap2](https://github.com/lh3/minimap2) | Alignment | MIT |
| [samtools, bcftools](https://github.com/samtools) | BAM and VCF tools | MIT |
| [VEP](https://www.ensembl.org/info/docs/tools/vep/) | Consequence annotation | Apache-2.0 |
| [ANNOVAR](https://annovar.openbioinformatics.org/) | Annotation (user-supplied) | Not verified; check the ANNOVAR site |
| [InterVar](https://github.com/WGLab/InterVar) | ACMG classification (user-supplied) | Free for non-commercial use |
| BLAST+ | RCCX site placement | Public domain (NCBI) |
