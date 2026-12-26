from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]

def load_config():
    with open(ROOT / "config.yaml", encoding="utf-8") as handle:
        return yaml.safe_load(handle)

def ensure_dirs():
    for path in ["data/raw", "data/processed", "results/tables",
                 "results/figures", "results/logs", "reports"]:
        (ROOT / path).mkdir(parents=True, exist_ok=True)

def output_path(relative):
    path = ROOT / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    return path
