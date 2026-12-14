# SPDX-License-Identifier: GPL-3.0-or-later
"""Variant rows of the summary page: one row per allele and haplotype.

A row exists for every haplotype (sample column of the merged VCF, named by
its exact ``HP`` value) whose genotype carries the allele. Its fields are the
ones the summary page reads (:data:`ROW_FIELDS`); coordinates are 1-based
VCF-style (``Chr`` without ``chr``, ``Start`` = POS, ``Ref``/``Alt`` = VCF
alleles of the normalized merged VCF).
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping
from pathlib import Path
from urllib.parse import unquote

import pysam

from paralog2viewer.annotate import read_records
from paralog2viewer.datalayout import allele_key

ROW_FIELDS: tuple[str, ...] = (
    "Chr",
    "Start",
    "Ref",
    "Alt",
    "Genotype",
    "Gene",
    "Consequence",
    "AAChange",
    "Max Allele Freq",
    "REVEL_score",
    "CADD_phred",
    "ClinVar",
    "HGMD Variant Class",
    "InterVar",
)
_DIGITS = re.compile(r"(\d+)")
_CHROM_RANK = {"X": 23, "Y": 24, "M": 25, "MT": 25}


def natural_key(text: str) -> tuple:
    """Sort key that orders embedded numbers numerically (hap2 < hap10)."""
    return tuple(
        int(part) if part.isdigit() else part
        for part in _DIGITS.split(text)
        if part
    )


def chrom_key(chrom: str) -> tuple:
    """Return the sort key chr1..chr22, chrX, chrY, chrM, others after."""
    name = chrom.removeprefix("chr")
    if name.isdigit() and 1 <= int(name) <= 22:
        return (int(name), ())
    if name.upper() in _CHROM_RANK:
        return (_CHROM_RANK[name.upper()], ())
    return (26, natural_key(name))


def af_text(value: float) -> str:
    """Format a frequency: ``3.086e-05`` -> ``3.086E-05``, ``1.0`` -> ``1``."""
    return repr(value).upper().removesuffix(".0")


def _number(text: object) -> float | None:
    """Return a float, or None for blanks, ``.`` and non-numeric text."""
    try:
        return float(text)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def max_allele_freq(record: Mapping) -> str:
    """Return the highest of VEP ``MAX_AF`` and Taiwan Biobank, or ``0``."""
    values = [
        v
        for v in (record["max_af"], _number(record["taiwan_biobank"]))
        if v is not None
    ]
    top = max(values, default=0.0)
    return "0" if top == 0 else af_text(top)


def _after_colon(text: str) -> str:
    """Return the part of a HGVS string after the transcript prefix."""
    return unquote(text.split(":", 1)[1]) if ":" in text else unquote(text)


def gene_text(record: Mapping) -> str:
    """Return the gene symbols of a record (VEP, else ANNOVAR), ``;``-joined."""
    symbols = record["vep_symbols"]
    if not symbols:
        symbols = (
            [record["gene"]] if record["gene"] else record["annovar_genes"]
        )
    return ";".join(symbols)


def aa_change(record: Mapping) -> str:
    """Return ``c.`` and ``p.`` of the chosen transcript, ``:``-joined.

    Falls back to ANNOVAR's refGene text when VEP gives no HGVS.
    """
    parts = [_after_colon(record[k]) for k in ("hgvsc", "hgvsp") if record[k]]
    return ":".join(parts) or record["aachange_refgene"]


def row(record: Mapping, hap: str, af_assessed: bool = True) -> dict[str, str]:
    """Build the summary row of one allele on one haplotype.

    Without a frequency source (``af_assessed`` False) the frequency is
    empty instead of ``0``.
    """
    return {
        "Chr": record["chrom"].removeprefix("chr"),
        "Start": str(record["pos"]),
        "Ref": record["ref"],
        "Alt": record["alt"],
        "Genotype": hap,
        "Gene": gene_text(record),
        "Consequence": record["consequence"],
        "AAChange": aa_change(record),
        "Max Allele Freq": max_allele_freq(record) if af_assessed else "",
        "REVEL_score": record["revel"],
        "CADD_phred": record["cadd_phred"],
        "ClinVar": record["clinvar"],
        "HGMD Variant Class": record["hgmd_class"],
        "InterVar": record["intervar"],
    }


def haplotype_calls(
    merged_vcf: Path,
) -> Iterable[tuple[str, int, str, str, str]]:
    """Yield (chrom, pos, ref, alt, HP) for every allele a haplotype carries."""
    with pysam.VariantFile(str(merged_vcf)) as vcf:
        samples = list(vcf.header.samples)
        for rec in vcf:
            alts = rec.alts or ()
            for name in samples:
                gt = rec.samples[name]["GT"]
                if not gt or None in gt:
                    continue
                for index in sorted({g for g in gt if g > 0}):
                    alt = alts[index - 1]
                    # A spanning deletion (*) is shown at its own record.
                    if alt not in ("*", "."):
                        yield rec.chrom, rec.pos, rec.ref, alt, name


def report_rows(
    records_path: Path, merged_vcf: Path, af_assessed: bool = True
) -> list[dict[str, str]]:
    """Return the summary rows of a run, sorted by locus then haplotype.

    Args:
        records_path: ``records.jsonl.gz`` from the annotation step.
        merged_vcf: Merged VCF; haplotypes are sample columns named by HP.
        af_assessed: False when neither VEP nor Taiwan Biobank was given.

    Raises:
        ValueError: If a carried allele has no annotation record.
    """
    records = {r["allele_key"]: r for r in read_records(Path(records_path))}
    keyed = []
    for chrom, pos, ref, alt, hap in haplotype_calls(Path(merged_vcf)):
        key = allele_key(chrom, pos, ref, alt)
        if key not in records:
            raise ValueError(f"no annotation record for {key}")
        sort_key = (chrom_key(chrom), pos, natural_key(hap), ref, alt)
        keyed.append((sort_key, row(records[key], hap, af_assessed)))
    keyed.sort(key=lambda item: item[0])
    return [r for _, r in keyed]
