# Chordoma gene TPM

Estimate gene-level TPM for 32 chordoma tumors from the [Baluszek et al. public count table](https://github.com/SBaluszek/chordoma_RNA_met/tree/0f8a42a9f0ceaad25acba344c5d5ffc9ba19ed1b). Compare the same counts using GRCh37.p13 and GRCh38.p7 exon lengths from Ensembl release 87.

**Use GRCh37 as the baseline.** The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10337070/pdf/#page=3) describe kallisto quantification against GRCh37.p13 cDNA. The GRCh38 calculation tests how the gene annotation and scaling affect the estimates. It does not realign reads.

## Run both conversions

Use Python 3.11–3.13 from the repository root. The preparation and conversion scripts use only the standard library. The commands below work on macOS and Linux.

```sh
python3 -B scripts/prepare_public_chordoma.py
python3 -B scripts/convert_public_tpm.py
python3 -B scripts/convert_public_tpm_grch38.py
```

Preparation downloads the public count table, sample metadata, two GTF files and GRCh37 cDNA FASTA. It verifies [pinned SHA-256 checksums](scripts/public_inputs.json) before using them. It keeps the 32 columns labeled `source == chordoma` in the original order and preserves the fractional counts. It excludes four nucleus pulposus controls.

To work offline, put the inputs at the paths in the manifest or run `python3 -B scripts/prepare_public_chordoma.py --from-dir /path/to/project` with a directory containing that same `data/` structure. Existing files with unexpected checksums stop the run.

| Reference | Genes | Output matrix |
| --- | ---: | --- |
| GRCh37.p13 | 39,293 | `results/public_tpm_GRCh37/chordoma32_GRCh37_estimated_tpm.tsv` |
| GRCh38.p7 | 35,323 | `results/public_tpm_GRCh38/chordoma32_GRCh38_estimated_tpm.tsv` |

Each tab-separated matrix has a `gene` column of Ensembl IDs and one TPM column per tumor. Each output folder also contains `gene_lengths.tsv`, `sample_qc.tsv` and `validation.json`. The GRCh38 folder lists 3,970 unmatched IDs in `excluded_genes.tsv`.

## Compare the assemblies

NumPy and pandas are needed for the comparison. A virtual environment keeps them separate from other projects.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B scripts/compare_public_tpm.py
python -B scripts/build_tpm_comparison_view.py
```

Open `report/public_tpm_comparison.html` locally. The viewer starts with ITM2B and lets you search by symbol or Ensembl ID, select a tumor or the cohort mean, and switch between the original gene sets and shared-gene scaling. Each generated HTML file contains all paired TPM values.

The comparison writes paired values, per-gene and per-sample statistics, a table of at least twofold differences, and summary checksums to `results/public_tpm_comparison/`. The primary analysis uses the original scaling for each assembly. The sensitivity analysis rescales GRCh37 over the same 35,323 genes as GRCh38. Ratios use the untransformed arithmetic means, with no pseudocount. Genes with zero counts in every tumor have no defined ratio.

## How to interpret the estimates

1. For GRCh37, match versioned cDNA transcripts to their annotated exons. For GRCh38, match exact gene IDs to annotated exons and exclude unmatched genes from the denominator.
2. Count each exonic base once per gene, including overlapping exons across transcripts. Divide each count by this length in kilobases.
3. For each tumor, divide each rate by the sum of all retained rates and multiply by one million. Verify column totals and the original pattern of zeroes.

These are approximate TPM values. The [published analysis code](https://github.com/SBaluszek/chordoma_RNA_met/blob/0f8a42a9f0ceaad25acba344c5d5ffc9ba19ed1b/Figure2.Rmd#L52-L98) references kallisto and tximport. The count export settings and sample-specific effective lengths are unavailable. If the published counts already included length adjustment, this calculation would apply it twice.

## Tests and independent checks

Run the synthetic tests without any downloaded files or third-party packages.

```sh
python3 -B -m unittest discover -s tests -v
```

After building both matrices and the viewer, the optional checks below use base R, Node.js and the Python comparison environment. The plot needs R with Cairo PNG and PDF support. The checks compare all 1,130,336 paired measurements with the original matrices, independently calculate summary statistics in R, and verify the embedded viewer data.

```sh
mkdir -p env/public_tpm_compare_check/tmp
export TMPDIR="$PWD/env/public_tpm_compare_check/tmp"
Rscript --vanilla scripts/plot_public_tpm_comparison.R
Rscript --vanilla scripts/check_comparison.R
python -B scripts/validate_comparison.py
```

Input files and generated outputs stay local. Git ignores `data/`, `results/`, `report/`, `env/` and the virtual environment.
