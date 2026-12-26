# Alzheimer's Disease: Computational Genomics

A reproducible, laptop-based bioinformatics project that explores published human GWAS associations for Alzheimer's disease, annotates selected variants, prioritises candidate genes, and investigates enriched biological pathways.

> **Scientific scope:** This is a public-data research exercise, not a clinical test. GWAS associations are statistical evidence, not proof of causality, and a nearby gene is not automatically the causal gene.

## Research question

Which genetic variants are reported in published Alzheimer's disease GWAS, what genes or genomic features do selected variants overlap or lie near, and which biological functions are enriched among the resulting candidate genes?

## Workflow

```text
GWAS Catalog API v2
        |
        v
GWAS association table (p <= 5e-8)
        |
        v
Ensembl VEP (variant consequence annotation)
        |
        v
Evidence-labelled candidate genes
        |
        v
g:Profiler (GO / Reactome / KEGG enrichment)
        |
        v
Summary tables + charts + research report
```

## Repository structure

```text
alzheimers-computational-genomics/
├── data/
│   ├── raw/                 # Original, unmodified database exports
│   ├── processed/            # Filtered and harmonised tables
│   └── example/              # Small illustrative input only (not study results)
├── results/
│   ├── tables/
│   ├── figures/
│   └── logs/
├── reports/
│   ├── report_template.md
│   └── final_report.md       # Generated after running the workflow
├── src/
│   ├── 01_fetch_gwas.py
│   ├── 02_annotate_vep.py
│   ├── 03_prioritise_genes.py
│   ├── 04_pathway_enrichment.py
│   ├── 05_make_figures.py
│   └── run_pipeline.py
├── config.yaml
├── requirements.txt
├── LICENSE
└── .gitignore
```

## Quick start

### 1. Requirements

- Python 3.10 or newer
- Internet connection
- GWAS Catalog, Ensembl and g:Profiler services
- Optional: spreadsheet software for reviewing CSV outputs

### 2. Install

```bash
git clone https://github.com/YOUR-USERNAME/alzheimers-computational-genomics.git
cd alzheimers-computational-genomics

python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS/Linux:
source .venv/bin/activate

pip install -r requirements.txt
```

### 3. Configure

Review `config.yaml`. The default threshold is genome-wide significance (`p <= 5e-8`), with a maximum of 30 unique rsIDs to keep the first analysis manageable.

### 4. Run the full workflow

```bash
python src/run_pipeline.py
```

Or run each stage separately:

```bash
python src/01_fetch_gwas.py
python src/02_annotate_vep.py
python src/03_prioritise_genes.py
python src/04_pathway_enrichment.py
python src/05_make_figures.py
```

The GWAS Catalog API is paginated and may change its response structure. The fetch script records the API response and reports errors rather than silently fabricating results. If the API returns no usable associations, download the association table from the GWAS Catalog website and save it as `data/raw/gwas_associations_manual.csv`, then rerun the pipeline.

## Outputs

After a successful run, look for:

- `data/raw/gwas_associations_api.json` — original API response pages
- `data/processed/gwas_variants.csv` — filtered, deduplicated variant table
- `data/processed/vep_annotations.csv` — Ensembl VEP transcript consequences
- `data/processed/candidate_genes.csv` — evidence-labelled candidate genes
- `data/processed/candidate_gene_symbols.txt` — unique gene list for enrichment
- `results/tables/pathway_enrichment.csv` — g:Profiler results
- `results/figures/` — PNG charts
- `reports/final_report.md` — generated results summary

## Methods and decision rules

1. Search the GWAS Catalog for Alzheimer's disease associations. Broader dementia, cognitive performance and proxy phenotypes should not be mixed without explicit labelling.
2. Retain genome-wide significant associations (`p <= 5 × 10^-8`).
3. Select up to 30 distinct rsIDs, prioritising the smallest p-values. Repeated rsIDs are not counted as independent discoveries.
4. Annotate selected rsIDs using Ensembl VEP for *Homo sapiens*. Record the annotation release/date and genome assembly returned by the service where available.
5. Candidate genes are labelled by evidence source: Catalog-mapped gene, VEP-overlapping gene, or nearby/hypothesis-only gene. These labels are project evidence categories, not clinical classifications.
6. Submit unique human gene symbols to g:Profiler. Use Benjamini–Hochberg FDR and interpret terms with adjusted p-value below 0.05 cautiously.
7. Report missing data, API failures, ancestry limitations, linkage disequilibrium, non-coding variants, gene-mapping uncertainty and lack of experimental validation.

## Important interpretation notes

- A GWAS hit can tag a causal variant through linkage disequilibrium.
- Non-coding variants may influence gene regulation over distance.
- VEP consequences are computational predictions, not experimental proof.
- Enrichment means a gene set is statistically over-represented relative to a background; it does not prove a pathway is activated, disrupted or causal.
- A small candidate list can produce unstable enrichment results. If no term passes FDR < 0.05, report that honestly.

## Data sources

- [GWAS Catalog](https://www.ebi.ac.uk/gwas/)
- [GWAS Catalog REST API v2 documentation](https://www.ebi.ac.uk/gwas/rest/api/v2/docs)
- [Ensembl Variant Effect Predictor](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [Ensembl REST API documentation](https://rest.ensembl.org/documentation/)
- [g:Profiler](https://biit.cs.ut.ee/gprofiler/gost)
- [g:Profiler API documentation](https://biit.cs.ut.ee/gprofiler/page/apis)

## Reproducibility

Record the date of each database query, exact trait search, filters, assembly, API response, software versions and parameters. Keep raw exports unchanged. Do not commit personal information, access tokens or private data.

## Author

Add your name, university/programme, supervisor (if applicable), and project date here.
