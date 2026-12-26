# Alzheimer's Disease Computational Genomics: Research Report

**Author:** [Name]  
**Programme / Institution:** [Details]  
**Analysis date:** [YYYY-MM-DD]

## Abstract
[100–150 words: research question, databases, number of variants and genes, principal enrichment result, and one key limitation. Complete only after running the analysis.]

## 1. Introduction
Alzheimer's disease is a complex neurodegenerative condition with contributions from genetic and non-genetic factors. Genome-wide association studies (GWAS) identify statistical associations between genetic markers and traits across populations. This project uses publicly available GWAS Catalog associations to explore selected variants, their genomic annotations, candidate genes and enriched biological functions.

## 2. Aim and objectives
**Aim:** To explore published Alzheimer's disease GWAS associations through variant annotation, candidate-gene prioritisation and functional enrichment.

**Objectives:**
1. Retrieve curated Alzheimer's disease GWAS associations.
2. Select variants meeting the stated significance threshold.
3. Annotate selected variants using Ensembl VEP.
4. Prioritise candidate genes using transparent evidence categories.
5. Explore enriched biological functions using g:Profiler.
6. Communicate results with tables, figures and a reproducible workflow.

## 3. Methods
### 3.1 GWAS Catalog search
Report exact trait term, access date, API version, inclusion/exclusion criteria, number of studies and associations retrieved.

### 3.2 Variant selection
State the genome-wide significance threshold (default: p ≤ 5 × 10⁻⁸), deduplication rule and maximum variant count.

### 3.3 Variant annotation
Report Ensembl VEP endpoint, species, assembly/release where returned, date and consequence categories.

### 3.4 Candidate-gene prioritisation
Explain Catalog-mapped and VEP-overlapping evidence. Separate nearby-only genes as hypotheses. Do not claim causal genes based only on proximity.

### 3.5 Functional enrichment
Report g:Profiler organism, sources, multiple-testing method, FDR threshold, recognised genes and database date.

## 4. Results
### 4.1 GWAS variants
[Insert counts and summary table from data/processed/gwas_variants.csv.]

### 4.2 Variant consequences
[Insert VEP consequence summary and figure.]

### 4.3 Candidate genes
[Insert candidate-gene table, evidence categories and figure.]

### 4.4 Pathway enrichment
[Report terms, adjusted p-values, term sizes and overlapping genes. If no terms pass the selected threshold, state this explicitly.]

## 5. Discussion
Interpret only what the data support. Discuss possible biological relevance, overlap with published research and alternative explanations. Enrichment does not demonstrate pathway activation or causality.

## 6. Limitations
Consider ancestry representation, sample size, linkage disequilibrium, non-coding variants, gene-mapping uncertainty, transcript choice, small gene lists, pathway database coverage and lack of experimental validation.

## 7. Conclusion
[Answer the research question cautiously and identify one justified follow-up analysis.]

## References
1. Buniello, A., et al. (2019). The NHGRI-EBI GWAS Catalog of published genome-wide association studies, targeted arrays and summary statistics 2019. *Nucleic Acids Research, 47*(D1), D1005–D1012. https://doi.org/10.1093/nar/gky1120
2. McLaren, W., et al. (2016). The Ensembl Variant Effect Predictor. *Genome Biology, 17*, 122. https://doi.org/10.1186/s13059-016-0974-4
3. Raudvere, U., et al. (2019). g:Profiler: a web server for functional enrichment analysis and conversions of gene lists (2019 update). *Nucleic Acids Research, 47*(W1), W191–W198. https://doi.org/10.1093/nar/gkz369
4. GWAS Catalog. https://www.ebi.ac.uk/gwas/
5. Ensembl VEP. https://www.ensembl.org/info/docs/tools/vep/index.html
6. g:Profiler. https://biit.cs.ut.ee/gprofiler/gost
