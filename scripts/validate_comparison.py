"""Validate the comparison exports against both source matrices and R results."""
from pathlib import Path
import json, re, hashlib, subprocess
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit('Run without -O to enable the validation checks.')
out=root/'results/public_tpm_comparison'
check=root/'env/public_tpm_compare_check'
summary=json.loads((out/'summary.json').read_text())
for key,path in [('output_sha256',out),('input_sha256',root)]:
    for f,h in summary[key].items():assert hashlib.sha256((path/f).read_bytes()).hexdigest()==h
def read(f):return pd.read_csv(f,sep='\t',float_precision='round_trip',index_col=0,keep_default_na=False)
rows=read(out/'per_gene.tsv')
samples=read(out/'per_sample.tsv')
pairs=read(out/'paired_tpm.tsv.gz')
assert pairs.index.equals(rows.index) and pairs.index.is_unique
assert len(rows)==35323 and len(samples)==32
vals=[]
for ref,folder in [('GRCh37','public_tpm_GRCh37'),('GRCh38','public_tpm_GRCh38')]:
    path=root/'results'/folder
    saved=read(path/json.loads((path/'validation.json').read_text())['matrix']).loc[pairs.index,samples.index]
    raw=pairs[[s+'_'+ref for s in samples.index]]
    assert np.array_equal(saved.values,raw.values)
    vals.append(saved.values)
print('Re-read and checked all 1,130,336 TPM pairs against both original input matrices.')
a,b=vals
sel=(a.sum(1)>0)
means=a.mean(1),b.mean(1)
for mean,k in zip(means,['mean_tpm37','mean_tpm38']):np.testing.assert_allclose(mean,rows[k],rtol=1e-10)
assert (rows.loc[~sel,'ratio_of_means_38_over_37']=='NA').all()
ratios=means[1][sel]/means[0][sel]
assert set(rows.index[sel][(ratios>=2)|(ratios<=.5)])==set(read(out/'twofold_genes.tsv').index)
assert len(rows.index[sel])==32313
other=pd.read_csv(check/'tumors.tsv',sep='\t')
ref=other[other['mode']=='as_saved'].set_index('tumor').loc[samples.index]
for k in ['pearson_tpm','pearson_log2p1','spearman','spearman_positive']:
    np.testing.assert_allclose(samples[k],ref[k],atol=2e-7,rtol=0)
for k,r in [('equal_length_shift_pct','same_length_pct_change'),('excluded_tpm37_pct','missing_37_pct')]:
    np.testing.assert_allclose(samples[k],ref[r],rtol=1e-9)
for z in pd.read_csv(check/'ratios.tsv',sep='\t').itertuples():
    mode='as_saved' if z.mode=='as_saved' else 'shared_only'
    c=z.condition.replace('both_mean_ge1','both_means_ge1').replace('length_ever_positive','length_positive')
    if c not in summary[mode]:continue
    counts=summary[mode][c]
    assert (counts['genes'],counts['at_least_double'],counts['at_most_half'],counts['within_10pct'])==(z.n,z.ge2,z.le_half,z.within_10pct)
print('Ratios, both scaling methods and per-sample correlations agree with base R.')
html=(root/'report/public_tpm_comparison.html').read_text()
code=html.split('<script>')[1].split('</script>')[0]
assert set(re.findall(r"el\('([^']+)'\)",code))<=set(re.findall(' id="([^"]+)"',html))
subprocess.run(['node','--check'],input=code,text=True,check=True)
data=json.loads(html.split('id="data">',1)[1].split('</script>')[0])
assert data['samples']==samples.index.tolist()
assert [r[0] for r in data['genes']]==rows.index.tolist()
assert [r[1] for r in data['genes']]==rows.symbol_ensembl87.tolist()
payload=np.array([r[2:] for r in data['genes']])
np.testing.assert_array_equal(payload[:,6::2],a)
np.testing.assert_array_equal(payload[:,7::2],b)
np.testing.assert_allclose(payload[:,3],means[0],rtol=1e-10)
np.testing.assert_allclose(payload[:,4],means[1],rtol=1e-10)
np.testing.assert_allclose(payload[:,5],(a*np.array(data['scale'])).mean(1),rtol=1e-10)
print('Checked HTML embedded data for all samples, identifiers, labels, TPM values, mean views, selectors and JavaScript syntax.')
