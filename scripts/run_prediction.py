"""Execute internal validation and bootstrap stability with progress output."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.aml_prediction import run_prediction

if __name__ == "__main__":
    run_prediction(ROOT)
