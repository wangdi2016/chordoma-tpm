#!/usr/bin/env python3
"""Paired comparison of the two public Baluszek TPM conversions. Python, pandas, numpy."""
import csv
import gzip
import hashlib
import json
import re
import socket
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from rnaseq.bio_helpers import login_host

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "public_tpm_comparison"
DIRS = {"37": RESULTS / "public_tpm_GRCh37", "38": RESULTS / "public_tpm_GRCh38"}
GTF = ROOT / "data/public_tpm_GRCh38/ensembl87/Homo_sapiens.GRCh38.87.chr_patch_hapl_scaff.gtf.gz"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(folder, provenance):
    check = json.loads((folder / "validation.json").read_text())
    require(check["status"] == "passed", "Input conversion did not pass validation")
    files = [check["matrix"], "gene_lengths.tsv", "sample_qc.tsv"]
    for filename in files:
        path = folder / filename
        actual = digest(path)
        require(actual == check["output_sha256"][filename], f"Checksum mismatch for {filename}")
        provenance[str(path.relative_to(ROOT))] = actual
    with (folder / files[0]).open() as f:
        names = next(csv.reader(f, delimiter="\t"))
        require(len(names) == len(set(names)) and names[0] == "gene", "Duplicate sample or missing gene field")
    tpm, bp, qc = [pd.read_csv(folder / name, sep="\t", index_col=0, float_precision="round_trip")
                   for name in files]
    require(tpm.index.is_unique and bp.index.is_unique and qc.index.is_unique, "Duplicate IDs")
    require(set(tpm.index) == set(bp.index) and set(tpm.columns) == set(qc.index), "ID mismatch")
    require(np.isfinite(tpm.values).all() and tpm.values.min() >= 0, "Invalid TPM")
    require((bp.exon_union_bp > 0).all(), "Invalid lengths")
    require(np.max(np.abs(tpm.sum(axis=0) - 1e6)) < 1e-6, "Invalid TPM totals")
    return tpm, bp.exon_union_bp, qc.sum_counts_per_kb, check


def symbols():
    # Labels only. Gene identity is always the exact Ensembl ID.
    names = {}
    fields = re.compile(r'\b(gene_id|gene_name) "([^"]+)"')
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if "\tgene\t" in line:
                info = dict(fields.findall(line.split("\t", 8)[8]))
                names[info["gene_id"]] = info.get("gene_name", "")
    return names


def ratio(a, b):
    return np.divide(a, b, out=np.full_like(a, np.nan, dtype=float), where=b > 0)


def correlations(x, y, axis):
    a, b = x - x.mean(axis, keepdims=True), y - y.mean(axis, keepdims=True)
    values = ratio((a * b).sum(axis), np.sqrt((a*a).sum(axis) * (b*b).sum(axis)))
    return np.clip(values, -1, 1)


def spearman(x, y, axis):
    return correlations(*(pd.DataFrame(z).rank(axis=axis, method="average").values for z in (x, y)), axis)


def count(mask):
    return int(np.count_nonzero(mask))


def describe(v):
    return dict(zip(("min", "median", "max"), np.quantile(v, [0, .5, 1]).tolist()))


def bands(r, mask):
    v = r[mask]
    n = len(v)
    higher, lower = count(v >= 2), count(v <= .5)
    within = count((v >= .9) & (v <= 1.1))
    return dict(genes=n, within_10pct=within, within_10pct_percent=100*within/n,
                at_least_double=higher, at_most_half=lower, twofold_either=higher+lower,
                twofold_percent=100*(higher+lower)/n, median_ratio=float(np.median(v)))


def tsv(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.12g")


def analyze(stage):
    sources = {}
    (a, la, da, v37), (b, lb, db, v38) = [load(p, sources) for p in DIRS.values()]
    raw = "data/count_table_chordoma_only.csv"
    require(v37["input_sha256"][raw] == v38["input_sha256"][raw] == digest(ROOT/raw),
            "Matrices are not from the same counts")
    sources[raw] = v37["input_sha256"][raw]
    gtf = str(GTF.relative_to(ROOT))
    sources[gtf] = digest(GTF)
    require(v38["input_sha256"][gtf] == sources[gtf], "Wrong source for gene symbols")
    ids = a.index.intersection(b.index, sort=False)
    samples = a.columns
    require(set(samples) == set(b.columns) and len(samples) == 32, "Different tumor sets")
    require(len(ids) == len(b) == 35323 and len(a) == 39293, "Unexpected reference coverage")
    x, y = a.loc[ids, samples].to_numpy(), b.loc[ids, samples].to_numpy()
    l37, l38 = la.loc[ids].to_numpy(), lb.loc[ids].to_numpy()
    same = l37 == l38
    require(np.array_equal(x == 0, y == 0), "Zero patterns differ")
    # Since rates are count / kb, TPM38 = TPM37 * (L37/L38) * (D37/D38).
    factor = (da.loc[samples] / db.loc[samples]).to_numpy()
    expected = x * (l37/l38)[:, None] * factor
    err = np.max(np.abs(expected[y>0] / y[y>0] - 1))
    require(err < 1e-11, "TPM change cannot be explained by lengths and totals")
    totals = x.sum(axis=0)
    multiplier = 1e6/totals
    xs = x*multiplier
    require(np.max(np.abs(xs.sum(0)-1e6)) < 1e-6, "Shared-gene scaling failed")
    lx, ly = np.log2(1+x), np.log2(1+y)
    mask = x > 0
    means, means38, means_shared = x.mean(1), y.mean(1), xs.mean(1)
    r, rs = ratio(means38, means), ratio(means38, means_shared)
    expressed = means > 0
    flag = (r >= 2) | (r <= .5)
    require(not (flag & same).any(), "Unexpected twofold changes for unchanged lengths")
    sample = pd.DataFrame({
        "sample": samples, "positive_pairs": mask.sum(0),
        "pearson_tpm": correlations(x, y, 0),
        "pearson_log2p1": correlations(lx, ly, 0), "spearman": spearman(x, y, 0),
        "spearman_positive": [spearman(u[u>0], v[u>0], 0).item() for u, v in zip(x.T, y.T)],
        "mean_absolute_tpm_difference": np.mean(abs(y-x), axis=0),
        "median_absolute_log2p1_difference": np.median(abs(ly-lx), axis=0),
        "twofold_positive_pairs": ((y >= 2*x) & mask | (y <= .5*x) & mask).sum(0),
        "shared_sum_tpm37": totals, "shared_sum_tpm38": y.sum(axis=0),
        "excluded_tpm37_pct": (1e6-totals)/1e4,
        "equal_length_shift_pct": 100*(factor-1),
        "shared_only_multiplier37": multiplier,
        "shared_only_equal_length_shift_pct": 100*(factor/multiplier-1),
        "shared_only_pearson_log2p1": correlations(np.log2(1+xs), ly, 0),
    })
    names = symbols()
    require(all(g in names for g in ids), "Missing GTF gene records")
    per_gene = pd.DataFrame({
        "gene": ids, "symbol_ensembl87": [names[g] for g in ids],
        "length37_bp": l37, "length38_bp": l38, "length_changed": ~same,
        "positive_tumors": mask.sum(axis=1), "mean_tpm37": means, "mean_tpm38": means38,
        "delta_mean_tpm_38_minus_37": means38-means, "ratio_of_means_38_over_37": r,
        "log2_ratio_of_means": np.log2(r), "percent_change": (r-1)*100,
        "twofold_direction": np.select([~expressed, r >= 2, r <= .5],
                                       ["both_zero", "higher_in_38", "lower_in_38"], default="under_twofold"),
        "median_tpm37": np.median(x,axis=1), "median_tpm38": np.median(y,axis=1),
        "mean_absolute_tpm_difference": np.mean(abs(y-x), axis=1),
        "max_absolute_tpm_difference": np.max(abs(y-x), axis=1),
        "pearson_across_tumors_log2p1": correlations(lx, ly, 1),
        "spearman_across_tumors": spearman(x, y, 1),
        "shared_only_mean_tpm37": means_shared, "shared_only_ratio_of_means_38_over_37": rs,
    })
    tsv(sample, stage / "per_sample.tsv")
    tsv(per_gene, stage / "per_gene.tsv")
    hits = per_gene[flag].sort_values("mean_absolute_tpm_difference", ascending=False)
    tsv(hits, stage / "twofold_genes.tsv")
    # Gene-major wide format. The 32 sample IDs are identical to the source names.
    paired = pd.DataFrame({"gene": ids, "symbol_ensembl87": per_gene.symbol_ensembl87})
    for j, name in enumerate(samples):
        paired[name+"_GRCh37"] = x[:, j]
        paired[name+"_GRCh38"] = y[:, j]
    with gzip.GzipFile(filename=stage / "paired_tpm.tsv.gz", mode="wb", compresslevel=3, mtime=0) as zipped:
        paired.to_csv(zipped, index=False, sep="\t")
    summary = {
        "cohort": "Baluszek et al. 32 chordoma tumors, fixed gene lengths, Ensembl release 87",
        "baseline": "GRCh37.p13", "comparison": "GRCh38.p7", "samples": len(samples),
        "shared_genes": len(ids), "only_grch37": len(a)-len(ids), "only_grch38": len(b)-len(ids),
        "compared_pairs": x.size, "positive_pairs": count(mask),
        "zero_in_all_tumors": count(~expressed), "same_length": count(same),
        "changed_length": count(~same), "longer_in_38": count(l38>l37), "shorter_in_38": count(l38<l37),
        "max_relative_residual": float(err),
        "per_tumor": {k:describe(sample[k]) for k in sample if k!="sample"},
        "as_saved": {"ever_positive": bands(r, expressed), "both_means_ge1": bands(r,(means>=1)&(means38>=1)),
                     "same_length_positive": bands(r, same & expressed),
                     "changed_length_positive": bands(r, ~same & expressed)},
        "shared_only": {"ever_positive": bands(rs, expressed),
                        "both_means_ge1":bands(rs, (means_shared>=1)&(means38>=1))},
        "per_gene_correlations": {k:describe(per_gene[k].dropna()) for k in
                                  ["pearson_across_tumors_log2p1", "spearman_across_tumors"]},
        "input_sha256": sources, "software": {"numpy": np.__version__, "pandas": pd.__version__},
        "output_sha256": {path.name:digest(path) for path in sorted(stage.iterdir())},
    }
    (stage / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    print(json.dumps(summary, indent=2))
    print(hits.iloc[:10, :10].to_string(index=False))
    print(per_gene[per_gene.symbol_ensembl87.isin(["T","B2M","KRT19","KRT8","KRT18","EPCAM","CD274","TBXT","MKI67"])].iloc[:,:10].to_string(index=False))


if __name__ == "__main__":
    if login_host(socket.gethostname()):
        raise SystemExit("Do not run this analysis on a cluster login node.")
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        folder = Path(temp)
        analyze(folder)
        for f in sorted(folder.iterdir(), key=lambda f:f.name=="summary.json"):
            f.replace(OUT / f.name)
