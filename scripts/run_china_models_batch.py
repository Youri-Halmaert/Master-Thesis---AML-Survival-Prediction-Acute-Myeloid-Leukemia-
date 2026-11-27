"""Resume independent endpoint/fold jobs, retaining per-job logs."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import subprocess,sys,os,json
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/09_chine_modeles'

def launch(job):
    ep,rep,fold=job
    log=OUT/f'run_{ep}_{rep}_{fold}.log'
    env={**os.environ,'PYTHONUTF8':'1','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
    with log.open('w',encoding='utf8') as stream:
        result=subprocess.run([sys.executable,str(ROOT/'scripts/run_china_models.py'),'--endpoint',ep,'--repeat',str(rep),'--fold',str(fold)],cwd=ROOT,env=env,stdout=stream,stderr=subprocess.STDOUT)
    print(ep,rep,fold,'exit',result.returncode,flush=True)
    return {'endpoint':ep,'repeat':rep,'fold':fold,'exit_code':result.returncode}

if __name__=='__main__':
    # First folds are running as the initial end-to-end checks.
    jobs=[(ep,r,f) for r in [2,3,1] for f in range(1,6) for ep in ['OS','EFS'] if (r,f)!=(1,1)]
    with ThreadPoolExecutor(max_workers=4) as executor:
        results=[future.result() for future in as_completed([executor.submit(launch,j) for j in jobs])]
    (OUT/'batch_status.json').write_text(json.dumps(results,indent=2),encoding='utf8')
    if any(r['exit_code'] for r in results): sys.exit(1)
