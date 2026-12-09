#!/usr/bin/env bash
#SBATCH --account=default
#SBATCH --partition=levante
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=23:30:00
#SBATCH --output=slurm-ninecell-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
export QLG_ENV_FILE="$PWD/configs/infn.env"
source scripts/infn_fivecell_env.sh
export TMPDIR="$SCRATCH_LOCAL"
run="$PWD/runs/ninecell"
mkdir -p "$run"
exec 9>"$run/k3-l8.lock"
flock -n 9 || { echo "Another nine-cell job holds this run directory"; exit 1; }
python - <<'PY'
from pathlib import Path
import os,json,hashlib
lib=Path(os.environ['SL2CFOAM_LIBRARY'])
meta=json.loads((lib.parent.parent/'build-info.json').read_text())
if meta['rho_convention']!='gamma*(j+1)' or meta['files_sha256']['lib/libsl2cfoam.so']!=hashlib.sha256(lib.read_bytes()).hexdigest():
    raise SystemExit('Check the backend build and rho convention before running.')
PY
# Smoke test in a separate process before the long calculation.
python -u -m benchmarks.ninecell_local "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" \
    "$run/smoke.json" --two-k 1 --dl 0
python - "$run/smoke.json" <<'PY'
import sys,json,numpy as np
smoke=json.load(open(sys.argv[1]))['runs'][0]
ref=next(r for r in json.load(open('benchmarks/results/ninecell-local-pilot.json'))['runs'] if r['K']==0.5 and r['L']==0)
for name in ('one','five','nine'):
    a=np.asarray(smoke['levels'][name]['entries'])
    b=np.asarray(ref['levels'][name]['entries'])
    if a.shape!=(32,) or not np.isfinite(a).all() or np.max(abs(a-b))>1e-8*np.max(abs(b)):
        raise SystemExit(f'Smoke test failed at {name}')
print('Small-cutoff signed vectors match. Starting K=3/2 L=8.')
PY
out="$run/ninecell-k3-l8.json"
python -u -m benchmarks.ninecell_local "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" \
    "$out.partial" --two-k 3 --dl 8 --checkpoints "$run/blocks"
python - "$out.partial" <<'PY'
import sys,json,math
def shift(path,L):
    data=json.load(open(path))
    r,=data['runs']
    if (data['gamma'],data['selected_child'],r['K'],r['L'],r['contexts'],r['assignments'])!=(.1,0,1.5,L,367,56738207):
        raise SystemExit('Wrong run parameters or counts')
    for v in r['levels'].values():
        if len(v['entries'])!=32 or not all(map(math.isfinite,v['entries'])) or not math.isclose(v['channels'][1]/v['channels'][0],v['ratio'],rel_tol=1e-12):
            raise SystemExit('Invalid boundary data')
    return 100*(abs(r['levels']['nine']['ratio']/r['levels']['five']['ratio'])-1)
before=shift('benchmarks/results/ninecell-k3-l4.json',4)
after=shift(sys.argv[1],8)
print(f'5 to 9, local L=4: {before:+.4f}%, Levante L=8: {after:+.4f}%, difference {after-before:+.4f} percentage points')
PY
mv "$out.partial" "$out"
echo "Complete: $out"
