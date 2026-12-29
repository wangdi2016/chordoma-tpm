#!/usr/bin/env python3
"""Estimate TPM for the Baluszek tumors using exact IDs and GRCh38.p7 exon lengths.

Run from the project root with python3 -B scripts/convert_public_tpm_grch38.py.
Only the gene lengths and the set of genes in the denominator change. The
published counts remain those of the original study. No reads are quantified.
"""
import csv
import json
import math
import re
import socket
import tempfile
from collections import defaultdict
from pathlib import Path

from convert_public_tpm import (
    ROOT, DATA, FULL, META, checked_inputs, convert, read_counts, sha256, union_bp, write_tsv,
)
from rnaseq.bio_helpers import login_host, open_text

REF = DATA / "public_tpm_GRCh38/ensembl87"
GTF = REF / "Homo_sapiens.GRCh38.87.chr_patch_hapl_scaff.gtf.gz"
URL = "https://ftp.ensembl.org/pub/release-87/gtf/homo_sapiens/" + GTF.name
OUT = ROOT / "results/public_tpm_GRCh38"
MATRIX = "chordoma32_GRCh38_estimated_tpm.tsv"
REFERENCE = "Ensembl release 87, GRCh38.p7, full GTF including patches, haplotypes and scaffolds"
ATTRS = re.compile(r'(?:^|; )((?:gene|transcript)_id) "([^"]+)"')


def annotation_lengths(path, genes):
    """Count each exonic base once per gene across all annotated isoforms."""
    intervals, transcripts = defaultdict(set), defaultdict(set)
    loci = {}
    with open_text(path) as f:
        if f.readline().strip() != "#!genome-build GRCh38.p7":
            raise ValueError("Unexpected assembly in annotation header")
        for line in f:
            if line.startswith("#") or "\texon\t" not in line:
                continue
            chrom, _, feature, start, end, _, strand, _, attrs = line.split("\t")
            if feature != "exon":
                continue
            ids = dict(ATTRS.findall(attrs))
            gene, tx = ids["gene_id"], ids["transcript_id"]
            if gene not in genes:
                continue
            if strand not in ("+", "-") or loci.setdefault(gene, (chrom, strand)) != (chrom, strand):
                raise ValueError(f"Conflicting or ambiguous locus for {gene}")
            intervals[gene].add((int(start), int(end)))
            transcripts[gene].add(tx)
    lengths = {g: union_bp(intervals[g]) for g in genes if g in intervals}
    if not lengths or min(lengths.values()) <= 0:
        raise ValueError("Missing or invalid lengths")
    return lengths, {g: len(transcripts[g]) for g in lengths}


def add_coverage(stage, qc, samples, counts, keep):
    """Report exactly what is missing from the GRCh38 normalization denominator."""
    lost = [g for g in counts if g not in keep]
    write_tsv(stage / "excluded_genes.tsv", ["gene", "positive_tumors", "count_sum", "reason"],
              ((g, sum(x > 0 for x in counts[g]), math.fsum(counts[g]),
                "No exact gene ID with exons in GRCh38 release 87") for g in lost))
    path = stage / "sample_qc.tsv"
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    full_totals, fractions, new_rows = [], [], []
    for i, (sample, row) in enumerate(zip(samples, rows, strict=True)):
        if row["sample"] != sample:
            raise ValueError("QC samples out of order")
        total = math.fsum(v[i] for v in counts.values())
        excluded = math.fsum(counts[g][i] for g in lost)
        retained = float(row["input_count_sum"])
        if not math.isclose(total, retained + excluded, rel_tol=1e-13):
            raise ValueError(f"Count conservation check failed for {sample}")
        pct = 100.0 * (retained / total)
        full_totals.append(total)
        fractions.append(pct)
        new_rows.append((sample, total, retained, excluded, pct, row["positive_genes"],
                         row["sum_counts_per_kb"], row["tpm_sum"]))
    write_tsv(path, ["sample", "input_count_sum", "retained_count_sum", "excluded_count_sum",
                     "retained_count_pct", "positive_genes", "sum_counts_per_kb", "tpm_sum"], new_rows)
    qc.update(
        input_genes=len(counts), excluded_genes=len(lost),
        excluded_genes_nonzero=sum(any(counts[g]) for g in lost),
        retained_count_pct_range=[min(fractions), max(fractions)],
        total_retained_count_pct=100.0 * math.fsum(r[2] for r in new_rows) / math.fsum(full_totals),
        matching="Exact unversioned Ensembl gene IDs. No symbol substitutions or length imputation.",
        denominator="All matched genes only. Genes without a GRCh38 exon match are listed separately.",
        interpretation="Estimates from published gene counts with GRCh38 lengths. Reads were not reprocessed.",
        gtf_url=URL,
    )


def main():
    if login_host(socket.gethostname()):
        raise SystemExit("Do not run this conversion on a cluster login node.")
    checksums = checked_inputs(FULL, META, GTF)
    samples, counts = read_counts()
    lengths, transcripts = annotation_lengths(GTF, counts)
    retained = {g: counts[g] for g in lengths}
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        stage = Path(tmp)
        qc = convert(stage, samples, retained, lengths, transcripts, matrix=MATRIX,
                     reference=REFERENCE, transcript_column="transcripts")
        add_coverage(stage, qc, samples, counts, retained)
        qc["input_sha256"] = {str(p.relative_to(ROOT)): d for p, d in checksums.items()}
        qc["output_sha256"] = {p.name: sha256(p) for p in sorted(stage.iterdir())}
        (stage / "validation.json").write_text(json.dumps(qc, indent=2, allow_nan=False) + "\n")
        for name in [*qc["output_sha256"], "validation.json"]:
            (stage / name).replace(OUT / name)
    print(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
