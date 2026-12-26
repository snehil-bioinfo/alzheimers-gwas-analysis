"""Retrieve curated Alzheimer's disease associations from GWAS Catalog REST API v2."""
import json, sys, time
from datetime import datetime, timezone
from urllib.parse import urljoin
import requests
import pandas as pd
from common import ROOT, load_config, ensure_dirs, output_path

HEADERS = {"Accept": "application/json",
           "User-Agent": "AlzheimersComputationalGenomicsStudentProject/1.0"}

def get_items(payload):
    """Handle common v2 list response shapes without assuming one fixed schema."""
    if isinstance(payload, list):
        return payload
    if not isinstance(payload, dict):
        return []
    for key in ("associations", "results", "data", "content"):
        if isinstance(payload.get(key), list):
            return payload[key]
    embedded = payload.get("_embedded", {})
    if isinstance(embedded, dict):
        for value in embedded.values():
            if isinstance(value, list):
                return value
    return []

def first(d, *keys):
    for key in keys:
        value = d.get(key)
        if value not in (None, "", [], {}):
            return value
    return None

def normalise(record):
    study = record.get("study", {}) or {}
    variant = record.get("variant", {}) or {}
    trait = record.get("trait", {}) or {}
    return {
        "rsid": first(record, "rs_id", "rsid", "variant_id") or first(variant, "rs_id", "rsid", "id"),
        "trait": first(record, "trait_name", "efo_trait", "trait") if not isinstance(record.get("trait"), dict) else first(trait, "trait", "label", "name"),
        "p_value": first(record, "p_value", "pvalue", "pvalue_mantissa"),
        "risk_allele": first(record, "risk_allele", "effect_allele"),
        "odds_ratio": first(record, "odds_ratio", "or_value", "or_per_copy_num"),
        "beta": first(record, "beta", "beta_num"),
        "chromosome": first(record, "chromosome", "chr") or first(variant, "chromosome"),
        "position": first(record, "position", "base_pair_location", "bp_location") or first(variant, "position", "bp_location"),
        "mapped_gene": first(record, "mapped_gene", "mapped_genes"),
        "study_accession": first(record, "accession_id", "study_accession") or first(study, "accession_id", "accession"),
        "publication": first(record, "publication_title", "first_author") or first(study, "publication_title", "first_author"),
        "year": first(record, "publication_year", "year") or first(study, "publication_year", "publication_date"),
        "source_url": first(record, "url", "association_url")
    }

def main():
    ensure_dirs()
    cfg = load_config()
    api = cfg["api"]
    base = api["gwas_base"].rstrip("/")
    params = {"efo_trait": cfg["project"]["trait_search"],
              "size": api.get("gwas_page_size", 100),
              "show_child_traits": str(cfg["analysis"].get("include_child_traits", False)).lower()}
    all_records, raw_pages = [], []
    url = base + "/associations"
    for page in range(api.get("gwas_max_pages", 30)):
        try:
            response = requests.get(url, params=params if page == 0 else None,
                                    headers=HEADERS, timeout=60)
            response.raise_for_status()
            payload = response.json()
        except Exception as exc:
            print(f"GWAS Catalog request failed on page {page + 1}: {exc}")
            break
        raw_pages.append(payload)
        items = get_items(payload)
        all_records.extend(items)
        # v2 may provide a next URL or page metadata. Stop safely if none.
        next_url = None
        if isinstance(payload, dict):
            next_url = payload.get("next") or payload.get("next_page")
            links = payload.get("_links", {})
            if isinstance(links, dict) and isinstance(links.get("next"), dict):
                next_url = links["next"].get("href")
        if not next_url:
            page_info = payload.get("page", {}) if isinstance(payload, dict) else {}
            total_pages = page_info.get("totalPages") if isinstance(page_info, dict) else None
            if total_pages and page + 1 < total_pages:
                params = {**params, "page": page + 1}
                time.sleep(0.15)
                continue
            break
        url = urljoin(base + "/", next_url)
        params = None
        time.sleep(0.15)

    raw_file = output_path("data/raw/gwas_associations_api.json")
    raw_file.write_text(json.dumps({"retrieved_utc": datetime.now(timezone.utc).isoformat(),
                                    "query": cfg["project"]["trait_search"],
                                    "pages": raw_pages}, indent=2), encoding="utf-8")
    if not all_records:
        manual = ROOT / "data/raw/gwas_associations_manual.csv"
        if manual.exists():
            df = pd.read_csv(manual)
            print("Using user-provided manual GWAS Catalog export.")
        else:
            print("No associations parsed. Check API response in data/raw/gwas_associations_api.json.")
            print("You may download the association export from GWAS Catalog and save it as data/raw/gwas_associations_manual.csv.")
            return
    else:
        df = pd.DataFrame([normalise(x) for x in all_records])

    # Harmonise common column variants from manual exports.
    aliases = {"SNPS": "rsid", "CHR_ID": "chromosome", "CHR_POS": "position",
               "P-VALUE": "p_value", "MAPPED_GENE": "mapped_gene",
               "DISEASE/TRAIT": "trait", "FIRST AUTHOR": "publication",
               "PUBMEDID": "study_accession"}
    df = df.rename(columns={k: v for k, v in aliases.items() if k in df.columns})
    if "p_value" not in df.columns or "rsid" not in df.columns:
        print("Required columns rsid and p_value were not found. Inspect the raw export and update column mapping.")
        return
    df["p_value"] = pd.to_numeric(df["p_value"], errors="coerce")
    threshold = float(cfg["project"]["p_value_threshold"])
    df = df[df["p_value"] <= threshold].copy()
    df["rsid"] = df["rsid"].astype(str).str.extract(r"(rs\d+)", expand=False)
    df = df.dropna(subset=["rsid"]).sort_values("p_value")
    df = df.drop_duplicates(subset=["rsid"], keep="first").head(int(cfg["project"]["max_variants"]))
    if "mapped_gene" not in df: df["mapped_gene"] = ""
    df["accessed_utc"] = datetime.now(timezone.utc).isoformat()
    df.to_csv(output_path("data/processed/gwas_variants.csv"), index=False)
    print(f"Saved {len(df)} unique genome-wide significant variants.")

if __name__ == "__main__":
    main()
