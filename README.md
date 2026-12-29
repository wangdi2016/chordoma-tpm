# Chordoma gene TPM

Estimate gene-level TPM for 32 chordoma tumors from the [Baluszek et al. public count table](https://github.com/SBaluszek/chordoma_RNA_met/tree/0f8a42a9f0ceaad25acba344c5d5ffc9ba19ed1b). Compare the same counts using GRCh37.p13 and GRCh38.p7 exon lengths from Ensembl release 87.

**Use GRCh37 as the baseline.** The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10337070/pdf/#page=3) describe kallisto quantification against GRCh37.p13 cDNA. The GRCh38 calculation tests how the gene annotation and scaling affect the estimates. It does not realign reads.

## Interactive plot and reports

**[Open the interactive GRCh37 and GRCh38 plot](https://wangdi2016.github.io/chordoma-tpm/)**

The plot opens in your browser with **ITM2B** selected. Search by gene symbol or Ensembl ID, choose a tumor or the cohort mean, and switch between the original gene sets and shared-gene scaling. An [offline HTML copy](report/public_tpm_comparison.html) is also available.

| Report | PowerPoint | Word |
| --- | --- | --- |
| GRCh37 versus GRCh38, including the ITM2B example on slide 3 | [Slides](report/public_tpm_comparison.pptx) | [Report](report/public_tpm_comparison.docx) |
| GRCh37 conversion | [Slides](report/public_gene_tpm_GRCh37.pptx) | [Report](report/public_gene_tpm_GRCh37.docx) |
| GRCh38 conversion | [Slides](report/public_gene_tpm_GRCh38.pptx) | [Report](report/public_gene_tpm_GRCh38.docx) |

Clone the repository or extract the full repository ZIP to keep the Word reports’ links to the data working. The comparison report links to [results by gene](results/public_tpm_comparison/per_gene.tsv), [results by tumor](results/public_tpm_comparison/per_sample.tsv) and [genes with at least a twofold difference](results/public_tpm_comparison/twofold_genes.tsv).

The [public input manifest](scripts/public_inputs.json) lists the reference files and checksums cited in the slide notes. The [independent checks](#tests-and-independent-checks) regenerate the supporting R tables.

## Study paper

[Read the published PDF](papers/Baluszek_et_al_2023.pdf) (20 pages, 43 MB) · [Publisher](https://doi.org/10.1186/s40478-023-01610-0) · [PubMed Central](https://pmc.ncbi.nlm.nih.gov/articles/PMC10337070/)

Szymon Baluszek, Paulina Kober, Natalia Rusetska, Michał Wągrodzki, Tomasz Mandat, Jacek Kunicki and Mateusz Bujko. *DNA methylation, combined with RNA sequencing, provide novel insight into molecular classification of chordomas and their microenvironment*. Acta Neuropathologica Communications **11**, 113 (2023). DOI [10.1186/s40478-023-01610-0](https://doi.org/10.1186/s40478-023-01610-0).

© The Author(s) 2023. This repository includes the [original PDF from PubMed Central](https://pmc-oa-opendata.s3.amazonaws.com/PMC10337070.1/PMC10337070.1.pdf) without changes under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/).

## Public dataset

Baluszek et al. deposited the study’s DNA methylation array data in [NCBI GEO series GSE230168](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230168). Both TPM calculations use the [RNA-seq counts published on the authors’ GitHub](https://github.com/SBaluszek/chordoma_RNA_met/blob/0f8a42a9f0ceaad25acba344c5d5ffc9ba19ed1b/count_table.csv).

These files are ready to use after cloning. The full count table includes 32 tumors and four nucleus pulposus controls. All three tumor matrices retain the original order of the 32 tumor columns.

| File | Genes | Samples | Contents |
| --- | ---: | ---: | --- |
| [Published counts](data/count_table.csv) | 39,293 | 36 | Unchanged Baluszek et al. table, including controls |
| [Sample key](data/sample_metadata.tsv) | — | 36 | Tissue source, published subtype and TPM inclusion in count-column order |
| [Tumor counts](data/count_table_chordoma_only.csv) | 39,293 | 32 | Original fractional counts for the tumors |
| [GRCh37.p13 estimated TPM](results/public_tpm_GRCh37/chordoma32_GRCh37_estimated_tpm.tsv) | 39,293 | 32 | Baseline estimates |
| [GRCh38.p7 estimated TPM](results/public_tpm_GRCh38/chordoma32_GRCh38_estimated_tpm.tsv) | 35,323 | 32 | Estimates for genes with matching exon lengths |

The first column in each expression matrix contains Ensembl gene IDs. The [GRCh37](results/public_tpm_GRCh37/) and [GRCh38](results/public_tpm_GRCh38/) folders include gene lengths, per-sample quality checks and validation records with SHA-256 checksums. The [GRCh38 exclusion table](results/public_tpm_GRCh38/excluded_genes.tsv) lists the 3,970 genes without an exact match.

The sample key uses only the columns needed to identify and group samples. It omits clinical fields, source file paths and one metadata row without a corresponding count column. The authors provide the [original metadata](https://github.com/SBaluszek/chordoma_RNA_met/blob/0f8a42a9f0ceaad25acba344c5d5ffc9ba19ed1b/spl_clust.csv) alongside the [original counts](https://github.com/SBaluszek/chordoma_RNA_met/blob/0f8a42a9f0ceaad25acba344c5d5ffc9ba19ed1b/count_table.csv). Please cite [Baluszek et al. (2023)](https://doi.org/10.1186/s40478-023-01610-0) when using the data.

## Reproduce both conversions

Use Python 3.11–3.13 from the repository root. The preparation and conversion scripts use only the standard library. The commands below work on macOS and Linux.

```sh
python3 -B scripts/prepare_public_chordoma.py
python3 -B scripts/convert_public_tpm.py
python3 -B scripts/convert_public_tpm_grch38.py
```

Preparation verifies [pinned SHA-256 checksums](scripts/public_inputs.json) and downloads missing source files, including the full metadata, two GTF files and GRCh37 cDNA FASTA. It rebuilds the sample key and selects columns with `source == chordoma` for the tumor count table. Selection uses the tissue source even if the published subtype is missing.

To work offline, put the inputs at the paths in the manifest or run `python3 -B scripts/prepare_public_chordoma.py --from-dir /path/to/project` with a directory containing that same `data/` structure. Existing files with unexpected checksums stop the run.

## Compare the assemblies

Run the preparation step above to obtain the GRCh38 gene annotations before comparing the included matrices. NumPy and pandas are needed for the comparison. A virtual environment keeps them separate from other projects.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B scripts/compare_public_tpm.py
python -B scripts/build_tpm_comparison_view.py
```

The viewer script rebuilds `report/public_tpm_comparison.html` with all paired TPM values embedded. The [Pages workflow](.github/workflows/pages.yml) publishes that file as the site’s home page whenever it changes on `main`.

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

Git tracks the public dataset, selected comparison tables, reports and interactive plot listed above. The full source metadata, reference annotations, working files and software environments stay local.
