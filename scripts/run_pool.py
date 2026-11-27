"""Run the pooled exploratory German analysis."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from threadpoolctl import threadpool_limits
from src.aml_pool import run

if __name__ == '__main__':
    with threadpool_limits(limits=1):
        run(ROOT)
