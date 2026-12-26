"""Annotate selected rsIDs with Ensembl Variant Effect Predictor REST API."""
import json, time
import pandas as pd
import requests
from common import ROOT, load_config, ensure_dirs, output_path

def main():
    ensure_dirs()
    cfg = load_config()
    infile = ROOT / "data/processed/gwas_variants.csv"
    if not infile.exists():
        raise SystemExit("Run 01_fetch_gwas.py first.")
    variants = pd.read_csv(infile)
    ids = variants["rsid"].dropna().astype(str).unique().tolist()
    if not ids:
        raise SystemExit("No rsIDs available for VEP.")
    base = cfg["api"]["ensembl_base"].rstrip("/")
    headers = {"Content-Type": "application/json", "Accept": "application/json",
               "User-Agent": "AlzheimersComputationalGenomicsStudentProject/1.0"}
    results = []
    # Ensembl accepts batches; modest batches are used to avoid request-size issues.
    for start in range(0, len(ids), 200):
        batch = ids[start:start+200]
        response = requests.post(f"{base}/vep/human/id", headers=headers,
                                 json={"ids": batch}, timeout=120)
        response.raise_for_status()
        results.extend(response.json())
        time.sleep(0.2)
    output_path("data/raw/vep_response.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    rows = []
    for item in results:
        input_id = item.get("input")
        coloc = item.get("colocated_variants") or []
        transcripts = item.get("transcript_consequences") or []
        if not transcripts:
            rows.append({"rsid": input_id, "location": item.get("seq_region_name"),
                         "start": item.get("start"), "end": item.get("end"),
                         "allele": None, "gene_symbol": None, "ensembl_gene_id": None,
                         "transcript_id": None, "consequence": ";".join(item.get("most_severe_consequence", []) if isinstance(item.get("most_severe_consequence"), list) else [str(item.get("most_severe_consequence", ""))]),
                         "impact": None, "assembly": item.get("assembly_name")})
        for tx in transcripts:
            rows.append({"rsid": input_id, "location": item.get("seq_region_name"),
                         "start": item.get("start"), "end": item.get("end"),
                         "allele": tx.get("variant_allele"),
                         "gene_symbol": tx.get("gene_symbol"),
                         "ensembl_gene_id": tx.get("gene_id"),
                         "transcript_id": tx.get("transcript_id"),
                         "consequence": ",".join(tx.get("consequence_terms", [])),
                         "impact": tx.get("impact"), "assembly": item.get("assembly_name")})
    pd.DataFrame(rows).to_csv(output_path("data/processed/vep_annotations.csv"), index=False)
    print(f"Saved {len(rows)} VEP transcript/variant annotation rows for {len(ids)} rsIDs.")

if __name__ == "__main__":
    main()
