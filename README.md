# paralog2viewer

[![version](https://img.shields.io/badge/version-1.3.0-0072B2?style=flat)](https://github.com/oumarkme/paralog2viewer/pkgs/container/paralog2viewer)
[![license](https://img.shields.io/badge/license-GPL--3.0--or--later-009E73)](https://www.gnu.org/licenses/gpl-3.0.html)
[![genome](https://img.shields.io/badge/genome-GRCh38-CC79A7)](https://www.ncbi.nlm.nih.gov/grc/human)

Per-haplotype variant calls, annotation, and read-pileup figures for paralogous genes, from an Oxford Nanopore (ONT) Paraphase result.

Paraphase phases the reads of genes with close paralogs or pseudogenes (*SMN1*/*SMN2*, *PMS2*, *CYP21A2*, *GBA1*, and about 160 more) into haplotypes, but it does not call or annotate small variants per haplotype. paralog2viewer calls the variants of each Paraphase haplotype, annotates them with the sources you choose, and writes one self-contained HTML page per sample: a gene table, the flagged variants, and a read figure per region. The audience is clinical-lab bioinformaticians and geneticists who review these genes.

Status: v1.3.0, under active development. License GPL-3.0-or-later. Research use only; not a clinical diagnostic.

## Install

Requirements: Linux (x86-64), Apptainer or Docker, a GRCh38 FASTA with `.fai` and `.dict`, and the Clair3 ONT model. The image holds the software (Clair3 2.0.3, Sawfish 2.2.1, minimap2 2.31, samtools and bcftools 1.24, VEP 116.1, BLAST+ 2.17.0). You supply the model and any annotation data.

```bash
apptainer pull paralog2viewer.sif docker://ghcr.io/oumarkme/paralog2viewer:1.3.0

# Clair3 model r1041_e82_400bps_sup_v520 (20 MB; research-only license, so not in the image)
mkdir clair3_model && cd clair3_model
url=https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_v520
curl -fL -O "$url/pileup.pt" -O "$url/full_alignment.pt"
sha256sum -c - <<'SUMS'
ec73e7fd3d955d8d64efbab29ba81f45c6129774a6c18beecc67c5829611fb4b  pileup.pt
3d45d34401613df5c4dcd31f3c444e13338a5cb0c8beb395d4f6ab71682f25d3  full_alignment.pt
SUMS
```

If the HKU server is unreachable, copy the same two files out of the official Clair3 image: `apptainer exec docker://hkubal/clair3:v2.0.3 cp /opt/models/r1041_e82_400bps_sup_v520/pileup.pt /opt/models/r1041_e82_400bps_sup_v520/full_alignment.pt .`

## Quick start

Input is an existing Paraphase BAM with its `.bai` and `.json` next to it; Paraphase is not rerun. The minimum run needs the BAM, the FASTA, and the model:

```bash
apptainer exec -B /data paralog2viewer.sif paralog2viewer run \
  --bam /data/SAMPLE.paraphase.bam \
  --reference /data/GRCh38.fa \
  --clair3-model /data/clair3_model \
  --outdir /data/results --threads 16 --memory 64
```

Output: `/data/results/SAMPLE/paralog2viewer_summary.html`, one file that opens offline in a browser. Without annotation sources the page still shows every haplotype, figure, and variant, and the annotation columns read "not assessed". Add `--dry-run` to check the inputs and print the planned steps. With Docker, replace `apptainer exec -B /data paralog2viewer.sif` by `docker run --rm -u "$(id -u):$(id -g)" -v /data:/data ghcr.io/oumarkme/paralog2viewer:1.3.0`.

Example output: the [HG002 summary page](docs/examples/hg002_summary.html), from an ONT run of the Genome in a Bottle reference sample HG002 (open it on the project website).

## Annotation sources

Each source is optional. One option turns it on and takes the file as its provider distributes it. Bind each directory into the container (`-B`).

| Option | Give | Adds to the page |
|---|---|---|
| `--vep-cache DIR` | Ensembl VEP 116 cache (`homo_sapiens_merged_vep_116_GRCh38.tar.gz`, unpacked) | Consequence, gene, HGVS on the MANE Select transcript, gnomAD and 1000 Genomes allele frequency |
| `--clinvar FILE` | NCBI `clinvar.vcf.gz` (GRCh38) with `.tbi` | ClinVar column and P/LP tier |
| `--hgmd FILE` | HGMD Professional GRCh38 VCF with `.tbi` (licensed) | HGMD column (DM is P, DM? is LP) |
| `--annovar DIR --intervar DIR` | ANNOVAR with `humandb/` and InterVar with `intervardb/` (give both) | ACMG class from InterVar; REVEL and CADD from dbNSFP |
| `--taiwan-biobank FILE` | Taiwan Biobank GRCh38 allele-frequency table, bgzip with `.tbi` | Max allele frequency, together with VEP |
| `--gene-models FILE` | UCSC `refGene.txt.gz` (hg38) | Exon track in the figures |
| `--default-transcripts FILE` | Table of gene symbol and preferred transcript accession | Transcript shown per variant (default MANE Select) |

A file from another genome build is rejected at the start. InterVar reads 11 ANNOVAR databases (refGene, avsnp147, dbnsfp, clinvar, gnomad_genome, esp6500siv2_all, 1000g2015aug, dbscsnv11, rmsk, ensGene, knownGene), and the run stops if one is missing. For many samples, `paralog2viewer build-data` copies the sources, cut to the Paraphase loci, into one directory that `run --data DIR` reads ([docs/usage.md](docs/usage.md#shared-data-directory)).

## Methodology

```mermaid
flowchart LR
    IN["Paraphase BAM + JSON<br/>GRCh38 FASTA"] --> SPLIT["split reads<br/>by haplotype"]
    SPLIT --> HAP["per haplotype:<br/>minimap2, Clair3,<br/>Sawfish, bcftools norm"]
    HAP --> MERGE["merge"]
    MERGE --> ANN["annotate<br/>(optional sources)"]
    MERGE --> RCCX["RCCX modules"]
    ANN --> PAGE["summary page<br/>with figures"]
    RCCX --> PAGE
```

1. **Check.** The BAM sequence dictionary must match the FASTA; each source must exist, be indexed, and be GRCh38; `HP` values must be unique per region.
2. **Split.** Primary reads with a confident Paraphase assignment (`RN`, `HP`, and `YC` tags) are written per haplotype. A region that Paraphase lists without haplotype details is skipped and named on the page.
3. **Realign.** Each haplotype's reads are realigned from their raw sequence with minimap2 2.31 (`-x map-ont -Y --secondary=no`) to a window around the target locus.
4. **Call.** Clair3 2.0.3 (`--platform=ont --haploid_precise --snp_min_af=0.10 --indel_min_af=0.13`) calls SNVs and indels. Sawfish 2.2.1 (`discover`, then `joint-call --treat-single-copy-as-haploid`) calls structural variants.
5. **Normalize and merge.** bcftools 1.24 `norm -m -any` against the reference; one VCF with one haploid sample per haplotype.
6. **Annotate.** Each unique allele is annotated once by the given sources: VEP 116.1 with `--max_af` and no plugins; ANNOVAR, then InterVar 2.2.1, for the ACMG class; ClinVar, HGMD, and Taiwan Biobank by exact allele match. Results go to an SQLite cache keyed by allele, source files, and reference.
7. **Flag.** A variant row is P (pathogenic) or LP (likely pathogenic) by the highest class of ClinVar, InterVar (ACMG/AMP criteria), and HGMD. A note marks a known gene-to-pseudogene allele, a high-impact consequence with max allele frequency < 1%, or a variant of uncertain significance (VUS) with REVEL > 0.7 or CADD > 25 and frequency < 1%. A ClinVar conflict is a note.
8. **RCCX.** Modules of the RP-C4-CYP21-TNX region (mono-, bi-, or trimodular) are called from the Paraphase haplotypes and BLAST-placed discriminating sites.
9. **Figures.** One read-pileup figure per region (JPEG, 150 dpi, 180 mm wide, Okabe-Ito colors), embedded in the page.

Validation: v1.2 ran on 31 of 251 available clinical ONT samples without error. On one whole-genome sample, v1.3.0 gave the same 67,282 variant rows and the same P and LP rows (17 P, 19 LP) as v1.2.1. The expected differences from v1.2 are listed in [docs/usage.md](docs/usage.md#differences-from-v12).

Limits:

- GRCh38 and ONT reads only; the Paraphase JSON must come from a version that writes `phase_region`.
- RCCX module thresholds were set on two samples, and the RP call rests on three sites. No clinical geneticist has reviewed a known *CYP21A2* chimera with this tool.
- ClinVar entries with a secondary term (for example "Pathogenic; low penetrance") are not counted as P.
- The HGMD and Taiwan Biobank match rules were inferred from earlier output tables, not from vendor documentation.

[docs/usage.md](docs/usage.md) covers every option, the page layout and flag rules, variant rows, RCCX notes, run time, troubleshooting, and development.

## Test

```bash
pip install -e '.[dev]'
pytest -q tests
ruff check && ruff format --check
```

## Citation

No paper describes paralog2viewer yet. If you publish results, cite the tools it runs:

- Paraphase: Chen, X., et al. (2025). *Nature Communications*, 16, 2340. <https://doi.org/10.1038/s41467-025-57505-2>
- Clair3: Zheng, Z., et al. (2022). *Nature Computational Science*, 2(12), 797–803. <https://doi.org/10.1038/s43588-022-00387-x>
- Sawfish: Saunders, C. T., et al. (2025). *Bioinformatics*, 41(4), btaf136. <https://doi.org/10.1093/bioinformatics/btaf136>
- minimap2: Li, H. (2018). *Bioinformatics*, 34(18), 3094–3100. <https://doi.org/10.1093/bioinformatics/bty191>
- samtools and bcftools: Danecek, P., et al. (2021). *GigaScience*, 10(2), giab008. <https://doi.org/10.1093/gigascience/giab008>
- VEP: McLaren, W., et al. (2016). *Genome Biology*, 17, 122. <https://doi.org/10.1186/s13059-016-0974-4>
- ANNOVAR: Wang, K., Li, M., & Hakonarson, H. (2010). *Nucleic Acids Research*, 38(16), e164. <https://doi.org/10.1093/nar/gkq603>
- InterVar: Li, Q., & Wang, K. (2017). *American Journal of Human Genetics*, 100(2), 267–280. <https://doi.org/10.1016/j.ajhg.2017.01.004>

## License and contact

paralog2viewer is GPL-3.0-or-later (`LICENSE`). Bundled tools keep their own licenses: Paraphase and Sawfish use the PacBio Software License Agreement, and Oxford Nanopore licenses the Clair3 ONT model for research use only. ANNOVAR, InterVar, and HGMD are not in the image and need their own licenses ([docs/usage.md](docs/usage.md#third-party-licenses)).

Questions and bug reports: GitHub issues. Maintainer: Jen-Hsiang Ou, Ph.D., Department of Medical Genetics, National Taiwan University Hospital.
