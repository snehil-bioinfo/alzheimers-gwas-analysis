"""Create reproducible summary charts from the generated tables."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from common import ROOT, ensure_dirs, output_path

def main():
    ensure_dirs()
    vep_path = ROOT / "data/processed/vep_annotations.csv"
    gene_path = ROOT / "data/processed/candidate_genes.csv"
    enrich_path = ROOT / "results/tables/pathway_enrichment.csv"
    if vep_path.exists():
        vep = pd.read_csv(vep_path)
        if "consequence" in vep and not vep.empty:
            counts = (vep["consequence"].fillna("not_available")
                      .str.split(",").explode().str.strip().value_counts().head(12))
            if len(counts):
                ax = counts.sort_values().plot(kind="barh", figsize=(9, 5))
                ax.set_title("Most frequent VEP consequence terms")
                ax.set_xlabel("Transcript consequence rows")
                ax.set_ylabel("VEP consequence")
                plt.tight_layout()
                plt.savefig(output_path("results/figures/vep_consequence_counts.png"), dpi=300)
                plt.close()
    if gene_path.exists():
        genes = pd.read_csv(gene_path)
        if "evidence_category" in genes and not genes.empty:
            counts = genes["evidence_category"].fillna("Not recorded").value_counts()
            ax = counts.plot(kind="bar", figsize=(8, 5))
            ax.set_title("Candidate genes by evidence category")
            ax.set_ylabel("Number of genes")
            ax.set_xlabel("Evidence category")
            plt.xticks(rotation=25, ha="right")
            plt.tight_layout()
            plt.savefig(output_path("results/figures/candidate_gene_evidence.png"), dpi=300)
            plt.close()
    if enrich_path.exists():
        enrich = pd.read_csv(enrich_path)
        pcol = "adjusted_p_value" if "adjusted_p_value" in enrich else "p_value"
        if pcol in enrich and not enrich.empty:
            enrich[pcol] = pd.to_numeric(enrich[pcol], errors="coerce")
            top = enrich.dropna(subset=[pcol]).sort_values(pcol).head(10).copy()
            if not top.empty:
                top["minus_log10_fdr"] = -np.log10(top[pcol].clip(lower=1e-300))
                label = top.get("term_name", top.get("name", pd.Series(["term"]*len(top))))
                ax = top.assign(label=label).sort_values("minus_log10_fdr").plot(
                    x="label", y="minus_log10_fdr", kind="barh", legend=False, figsize=(10, 6))
                ax.set_title("Top enriched terms by adjusted significance")
                ax.set_xlabel("-log10 adjusted p-value")
                ax.set_ylabel("Functional term")
                plt.tight_layout()
                plt.savefig(output_path("results/figures/top_pathway_terms.png"), dpi=300)
                plt.close()
    print("Charts saved where corresponding analysis tables were available.")

if __name__ == "__main__":
    main()
