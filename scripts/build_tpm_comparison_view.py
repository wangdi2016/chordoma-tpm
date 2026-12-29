#!/usr/bin/env python3
"""Create a self-contained local comparison of the 32 tumor TPM profiles."""
import csv
import gzip
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
src = root / 'results/public_tpm_comparison'
summary = json.loads((src/'summary.json').read_text())
for name, digest in summary['output_sha256'].items():
    if hashlib.sha256((src/name).read_bytes()).hexdigest() != digest:
        raise ValueError(f'Changed comparison input {name}')
with (src/'per_sample.tsv').open() as f:
    sample_rows = list(csv.DictReader(f, delimiter='\t'))
samples = [r['sample'] for r in sample_rows]
scale = [float(r['shared_only_multiplier37']) for r in sample_rows]
out = root / 'report/public_tpm_comparison.html'
out.parent.mkdir(parents=True, exist_ok=True)
template = (root/'scripts/tpm_comparison_view.html').read_text()
before, after = template.split('<!--COMPARISON_DATA-->')
with (src/'per_gene.tsv').open() as g, gzip.open(src/'paired_tpm.tsv.gz', 'rt') as m, out.open('w') as html:
    gene_rows = csv.DictReader(g, delimiter='\t')
    pairs = csv.reader(m, delimiter='\t')
    header = next(pairs)
    if header[2:] != [s+'_'+build for s in samples for build in ['GRCh37', 'GRCh38']]:
        raise ValueError('Sample order changed')
    html.write(before)
    html.write('{"samples":'+json.dumps(samples)+',"scale":'+json.dumps(scale)+',"genes":[')
    for i, (row, paired) in enumerate(zip(gene_rows, pairs, strict=True)):
        if row['gene'] != paired[0]:
            raise ValueError('Gene order changed')
        key = [row['gene'],row['symbol_ensembl87'],int(row['length37_bp']),int(row['length38_bp']),
               int(row['positive_tumors']),float(row['mean_tpm37']),float(row['mean_tpm38']),
               float(row['shared_only_mean_tpm37'])]
        # Keep the original numeric strings for individual TPM values.
        line = json.dumps(key, ensure_ascii=True, separators=(',',':'))[:-1] + ',' + ','.join('0' if v=='0.0' else v for v in paired[2:]) + ']'
        html.write((',' if i else '') + line.replace('<',r'\u003c')+'\n')
    html.write(']}')
    html.write(after)
print(out)
