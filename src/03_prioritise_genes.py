"""Create transparent evidence-labelled candidate gene lists."""
import pandas as pd
from common import ROOT, ensure_dirs, output_path

def split_genes(value):
    if pd.isna(value) or not str(value).strip():
        return []
    return [x.strip() for x in str(value).replace("|", ",").replace(";", ",").split(",") if x.strip()]

def main():
    ensure_dirs()
    gwas_path = ROOT / "data/processed/gwas_variants.csv"
    vep_path = ROOT / "data/processed/vep_annotations.csv"
    if not gwas_path.exists():
        raise SystemExit("Missing GWAS variants. Run the first stage.")
    gwas = pd.read_csv(gwas_path)
    vep = pd.read_csv(vep_path) if vep_path.exists() else pd.DataFrame()
    records = {}
    for _, row in gwas.iterrows():
        rsid = str(row.get("rsid", ""))
        for gene in split_genes(row.get("mapped_gene", "")):
            rec = records.setdefault(gene, {"gene_symbol": gene, "supporting_variants": set(),
                                              "evidence_categories": set(), "reasons": set()})
            rec["supporting_variants"].add(rsid)
            rec["evidence_categories"].add("GWAS Catalog mapped gene")
            rec["reasons"].add("Mapped gene reported by GWAS Catalog; not proof of causality")
    if not vep.empty and "gene_symbol" in vep:
        for _, row in vep.dropna(subset=["gene_symbol"]).iterrows():
            gene = str(row["gene_symbol"]).strip()
            if not gene: continue
            rec = records.setdefault(gene, {"gene_symbol": gene, "supporting_variants": set(),
                                              "evidence_categories": set(), "reasons": set()})
            rec["supporting_variants"].add(str(row.get("rsid", "")))
            rec["evidence_categories"].add("VEP transcript overlap")
            rec["reasons"].add("Gene appears in Ensembl VEP transcript consequence output")
    rows = []
    for gene, rec in sorted(records.items()):
        cats = sorted(rec["evidence_categories"])
        tier = "Higher support" if len(cats) > 1 else "Provisional"
        rows.append({"gene_symbol": gene,
                     "supporting_variants": ";".join(sorted(x for x in rec["supporting_variants"] if x)),
                     "evidence_category": "; ".join(cats),
                     "reason_selected": "; ".join(sorted(rec["reasons"])),
                     "confidence_tier": tier})
    out = pd.DataFrame(rows)
    out.to_csv(output_path("data/processed/candidate_genes.csv"), index=False)
    symbols = sorted(out["gene_symbol"].dropna().unique()) if not out.empty else []
    output_path("data/processed/candidate_gene_symbols.txt").write_text("\n".join(symbols), encoding="utf-8")
    strict = out[out["evidence_category"].str.contains("VEP transcript overlap", na=False)] if not out.empty else out
    strict[["gene_symbol"]].drop_duplicates().to_csv(output_path("data/processed/strict_candidate_genes.csv"), index=False)
    print(f"Prioritised {len(out)} unique genes. Review evidence categories before enrichment.")

if __name__ == "__main__":
    main()
