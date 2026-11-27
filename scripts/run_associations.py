"""Run the exploratory association stage with progress reporting."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.aml_associations import run_analysis

if __name__ == "__main__":
    run_analysis(ROOT)
