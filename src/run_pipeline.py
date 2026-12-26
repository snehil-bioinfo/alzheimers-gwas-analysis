"""Run all project stages in order."""
import subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
STAGES = ["01_fetch_gwas.py", "02_annotate_vep.py", "03_prioritise_genes.py",
          "04_pathway_enrichment.py", "05_make_figures.py"]
for stage in STAGES:
    print(f"\n{'='*12} {stage} {'='*12}", flush=True)
    result = subprocess.run([sys.executable, str(HERE / stage)], cwd=HERE.parent)
    if result.returncode != 0:
        raise SystemExit(f"Pipeline stopped at {stage} (exit code {result.returncode}).")
print("\nPipeline completed. Review all tables and generated report before publishing.")
