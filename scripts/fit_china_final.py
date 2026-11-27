"""Fit final models independently of outer-fold evaluation, using the frozen rule."""
import argparse
import joblib
from threadpoolctl import threadpool_limits
import run_china_validation as run

def main():
    parser=argparse.ArgumentParser();parser.add_argument('endpoint',choices=['OS','EFS']);args=parser.parse_args()
    core=run.core;out=run.OUT/args.endpoint;out.mkdir(exist_ok=True)
    path=out/'final_models.joblib'
    if path.exists():print('Final model already exists');return
    raw,p=joblib.load(run.OUT/'parallel_inputs.joblib');c=run.clinical(raw,args.endpoint)
    with threadpool_limits(limits=2):
        print(args.endpoint,'final-only tuning started',flush=True)
        choices,tuning=run.tune(p,c,run.CONFIG['seed']+100);bundle=run.fit(p,c,choices)
    if path.exists():print('Final model saved by primary runner; no overwrite');return
    temporary=path.with_suffix('.tmp');joblib.dump(bundle,temporary);temporary.replace(path)
    core.jsave(out/'tuning_final.json',tuning)
    core.csv(out/'coefficients_finaux.csv',run.coefficients(bundle))
    core.csv(out/'scaling_final.csv',{'protein':bundle['pre'].genes,'mean':bundle['pre'].ps.mean_,'sd':bundle['pre'].ps.scale_})
    core.jsave(out/'model_lock.json',{'created_utc':core.stamp(),'protocol_sha256':core.digest(run.OUT/'protocol.json'),
                                   'model_sha256':core.digest(path),'choices':choices,'n':len(c),'external_validated':False})
    core.jsave(out/'final_execution.json',{'driver_sha256':core.digest(__file__),
                                        'note':'Same final tuning rule, executed independently of held-out fold scores.'})
    print(args.endpoint,'final models saved',flush=True)

if __name__=='__main__':main()
