"""Run g:Profiler functional enrichment on unique candidate human gene symbols."""
import json
from datetime import datetime, timezone
import pandas as pd
import requests
from common import ROOT, load_config, ensure_dirs, output_path

def main():
    ensure_dirs()
    cfg = load_config()
    gene_file = ROOT / "data/processed/candidate_gene_symbols.txt"
    if not gene_file.exists():
        raise SystemExit("Run 03_prioritise_genes.py first.")
    genes = [x.strip() for x in gene_file.read_text(encoding="utf-8").splitlines() if x.strip()]
    if not genes:
        raise SystemExit("No candidate genes available; enrichment skipped.")
    payload = {"organism": cfg["project"]["species"], "query": genes,
               "sources": ["GO:BP", "GO:MF", "GO:CC", "REAC", "KEGG", "WP"],
               "user_threshold": float(cfg["analysis"]["fdr_threshold"]),
               "significance_threshold_method": "g_SCS",
               "all_results": True, "no_evidences": False}
    response = requests.post(cfg["api"]["gprofiler_base"], json=payload,
                             headers={"Content-Type": "application/json"}, timeout=120)
    response.raise_for_status()
    result = response.json()
    output_path("data/raw/gprofiler_response.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    rows = result.get("result", [])
    df = pd.DataFrame(rows)
    if not df.empty:
        # g:Profiler returns p_value as the adjusted/significance value for the chosen method.
        rename = {"p_value": "adjusted_p_value", "term_id": "term_id",
                  "name": "term_name", "source": "source_database",
                  "intersection_size": "intersection_size", "term_size": "term_size",
                  "intersection": "overlapping_genes"}
        df = df.rename(columns=rename)
        if "intersection" in df:
            df["overlapping_genes"] = df["intersection"].apply(lambda x: ";".join(x) if isinstance(x, list) else x)
        df["analysis_utc"] = datetime.now(timezone.utc).isoformat()
        df.to_csv(output_path("results/tables/pathway_enrichment.csv"), index=False)
    else:
        pd.DataFrame(columns=["source_database","term_id","term_name","adjusted_p_value",
                              "term_size","intersection_size","overlapping_genes"]).to_csv(
                                  output_path("results/tables/pathway_enrichment.csv"), index=False)
    print(f"g:Profiler returned {len(df)} terms. Interpret adjusted p-values and gene intersections.")

if __name__ == "__main__":
    main()
