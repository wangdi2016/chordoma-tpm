#!/usr/bin/env python3
"""Estimate gene TPM for the 32 Baluszek tumors from unrounded gene counts.

Run locally with python3 -B scripts/convert_public_tpm.py. No packages required.
The fixed exon-union lengths are a proxy for missing sample-specific lengths.
"""
import csv
import hashlib
import json
import math
import socket
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from rnaseq.bio_helpers import fasta_records, login_host, open_text, parse_attributes

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "results/public_tpm_GRCh37"
FULL = DATA / "count_table.csv"
COUNTS = DATA / "count_table_chordoma_only.csv"
META = DATA / "spl_clust.csv"
CONFIG = ROOT / "scripts/public_inputs.json"
MATRIX = "chordoma32_GRCh37_estimated_tpm.tsv"


def sha256(path):
    with path.open("rb") as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1048576), b""):
            digest.update(block)
        return digest.hexdigest()


def checked_inputs(*paths):
    """Check the pinned public files and record the derived subset for provenance."""
    manifest = json.loads(CONFIG.read_text())
    digests = {p: sha256(p) for p in (*paths, COUNTS, CONFIG)}
    for p in paths:
        if digests[p] != manifest[p.relative_to(ROOT).as_posix()]["sha256"]:
            raise ValueError(f"Unexpected input checksum for {p}")
    return digests


def read_counts():
    """Confirm that the subset corresponds exactly to the original tumor columns."""
    with META.open(newline="") as f:
        metadata = list(csv.DictReader(f))
    sources = {r["sample"]: r["source"] for r in metadata}
    if len(sources) != len(metadata):
        raise ValueError("Duplicate sample in public metadata")
    with FULL.open(newline="") as original, COUNTS.open(newline="") as subset:
        all_rows, rows = csv.reader(original), csv.reader(subset)
        header = next(all_rows)
        tumors = [s for s in header[1:] if sources[s] == "chordoma"]
        if len(tumors) != 32 or len(set(tumors)) != 32 or next(rows) != ["gene", *tumors]:
            raise ValueError("Unexpected tumor sample selection or order")
        indices = [0] + [header.index(s) for s in tumors]
        counts = {}
        for original_row, row in zip(all_rows, rows, strict=True):
            if row != [original_row[i] for i in indices]:
                raise ValueError(f"Count subset disagrees with original at {original_row[0]}")
            gene, *values = row
            vals = [float(v) for v in values]
            if not gene or gene in counts or any(v < 0 or not math.isfinite(v) for v in vals):
                raise ValueError(f"Invalid gene or count in row {gene!r}")
            counts[gene] = vals
    if len(counts) != 39293:
        raise ValueError("Unexpected gene count")
    return tumors, counts


def union_bp(intervals):
    """Count distinct positions in 1-based, closed GTF exon intervals."""
    total = right = 0
    for start, end in sorted(intervals):
        if start < 1 or end < start:
            raise ValueError("Invalid exon coordinates")
        total += max(0, end - max(start - 1, right))
        right = max(right, end)
    return total


def gene_lengths(gtf, cdna):
    """Match versioned cDNA identifiers to exons before taking each gene's union."""
    targets = dict(fasta_records(cdna))
    exons, locus, seen = defaultdict(set), {}, set()
    with open_text(gtf) as f:
        for line in f:
            if line.startswith("#") or "\texon\t" not in line:
                continue
            chrom, _, feature, start, end, _, strand, _, attributes = line.split("\t")
            if feature != "exon":
                continue
            a = parse_attributes(attributes)
            tx = a["transcript_id"] + "." + a["transcript_version"]
            if tx not in targets:
                continue
            gene = a["gene_id"]
            if targets[tx] != gene + "." + a["gene_version"]:
                raise ValueError(f"cDNA and GTF disagree on the gene for {tx}")
            if locus.setdefault(gene, (chrom, strand)) != (chrom, strand):
                raise ValueError(f"Multiple contigs or strands for {gene}")
            exons[gene].add((int(start), int(end)))
            seen.add(tx)
    if seen != targets.keys():
        raise ValueError(f"Missing GTF exons for {len(targets.keys() - seen)} cDNA targets")
    return {g: union_bp(v) for g, v in exons.items()}, Counter(t.split(".")[0] for t in targets.values())


def write_tsv(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def convert(directory, samples, counts, lengths, n_tx, *, matrix=MATRIX,
            reference="Ensembl GRCh37 release 87, complete GTF restricted to cDNA targets",
            transcript_column="cdna_transcripts"):
    if counts.keys() != lengths.keys() or min(lengths.values()) <= 0:
        raise ValueError("Need one positive exonic length for every public gene")
    rates = {g: [v / (lengths[g] / 1000) for v in row] for g, row in counts.items()}
    denominators = [math.fsum(col) for col in zip(*rates.values())]
    if any(d <= 0 or not math.isfinite(d) for d in denominators):
        raise ValueError("Invalid total length-adjusted count")
    for row in rates.values():
        row[:] = [v / d * 1e6 for v, d in zip(row, denominators, strict=True)]
    totals = [math.fsum(col) for col in zip(*rates.values())]
    if max(abs(v - 1e6) for v in totals) > 1e-6:
        raise ValueError("Unexpected TPM column sum")
    if any(not math.isfinite(t) or t < 0 or (t == 0) != (c == 0)
           for g in counts for t, c in zip(rates[g], counts[g])):
        raise ValueError("Invalid TPM or changed zero pattern")
    write_tsv(directory / matrix, ["gene", *samples],
              ([g, *("0" if v == 0 else repr(v) for v in row)] for g, row in rates.items()))
    write_tsv(directory / "gene_lengths.tsv", ["gene", "exon_union_bp", transcript_column],
              ((g, lengths[g], n_tx[g]) for g in counts))
    write_tsv(directory / "sample_qc.tsv",
              ["sample", "input_count_sum", "positive_genes", "sum_counts_per_kb", "tpm_sum"],
              ((s, math.fsum(col), sum(v > 0 for v in col), denominators[i], totals[i])
               for i, (s, col) in enumerate(zip(samples, zip(*counts.values()), strict=True))))
    return {
        "status": "passed", "matrix": matrix, "genes": len(counts), "samples": len(samples),
        "selection": "Baluszek et al. samples with source == chordoma, in original order",
        "reference": reference,
        "length": "Fixed union of exons per gene, counting each exonic base once",
        "method": "For each sample, divide counts by length in kb and scale the rates to sum to 1e6.",
        "assumption": "Fractional values are treated as estimated counts without prior length scaling.",
        "limitation": "Original export settings and sample-specific effective lengths are unavailable. TPM is approximate.",
        "matched_genes": len(lengths), "mapped_transcripts": sum(n_tx.values()),
        "length_bp_range": [min(lengths.values()), max(lengths.values())],
        "fractional_counts": sum(not v.is_integer() for row in counts.values() for v in row),
        "zero_count_entries": sum(v == 0 for row in counts.values() for v in row),
        "all_zero_genes": sum(not any(row) for row in counts.values()),
        "max_absolute_tpm_sum_error": max(abs(v - 1e6) for v in totals),
    }


def main():
    if login_host(socket.gethostname()):
        raise SystemExit("Do not run this conversion on a cluster login node.")
    reference = {
        "gtf": DATA / "rnaseq/reference_audit/Homo_sapiens.GRCh37.87.chr_patch_hapl_scaff.gtf.gz",
        "cdna": DATA / "rnaseq/reference_audit/Homo_sapiens.GRCh37.cdna.all.fa.gz",
    }
    checksums = checked_inputs(FULL, META, *reference.values())
    samples, counts = read_counts()
    lengths, n_tx = gene_lengths(**reference)
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        stage = Path(tmp)
        qc = convert(stage, samples, counts, lengths, n_tx)
        qc["input_sha256"] = {str(p.relative_to(ROOT)): h for p, h in checksums.items()}
        qc["output_sha256"] = {p.name: sha256(p) for p in sorted(stage.iterdir())}
        (stage / "validation.json").write_text(json.dumps(qc, indent=2, allow_nan=False) + "\n")
        for filename in [*qc["output_sha256"], "validation.json"]:
            (stage / filename).replace(OUT / filename)
    print(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
