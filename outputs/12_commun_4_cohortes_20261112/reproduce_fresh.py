"""Explicit full reproduction into a new directory; never overwrites archived results."""
import shutil
from pathlib import Path
import run_common
from threadpoolctl import threadpool_limits
dest=Path(__file__).parent/'results_reproduction'
if dest.exists():raise RuntimeError('results_reproduction exists; select a new name explicitly in this script')
dest.mkdir()
for name in ['common_prepared.joblib','sources.json']:
 shutil.copy2(run_common.OUT/name,dest/name)
run_common.OUT=dest
with threadpool_limits(limits=2):run_common.main()
