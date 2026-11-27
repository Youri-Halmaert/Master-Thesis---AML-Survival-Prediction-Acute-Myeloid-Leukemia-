"""Execute independent frozen CV folds concurrently, without changing the analysis."""
import os
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse
import run_china_validation as run
from sklearn.model_selection import StratifiedKFold
from threadpoolctl import threadpool_limits
import joblib
core=run.core

def worker(endpoint,fold):
    raw,p=joblib.load(run.OUT/'parallel_inputs.joblib')
    c=run.clinical(raw,endpoint);out=run.OUT/endpoint;out.mkdir(exist_ok=True)
    ph=core.digest(run.OUT/'protocol.json')
    path=out/f'fold_{fold}.joblib'
    if path.exists():
        assert joblib.load(path)['protocol_hash']==ph
        return endpoint,fold,'existing'
    splits=list(StratifiedKFold(5,shuffle=True,random_state=run.CONFIG['seed']).split(p,c['Death Event']))
    a,b=splits[fold-1]
    with threadpool_limits(limits=2):
        print(endpoint,'fold',fold,'started',flush=True)
        choices,tuning=run.tune(p.iloc[a],c.iloc[a],run.CONFIG['seed']+fold)
        bundle=run.fit(p.iloc[a],c.iloc[a],choices)
        pred=run.predict(bundle,p.iloc[b],c.iloc[b]);metrics=[]
        for kind in core.KINDS+['null']:
            sp=pred[pred.model.eq(kind)].set_index('ID').loc[c.index[b]]
            metrics.append({'fold':fold,'model':kind,'n':len(b),'events':int(c.iloc[b]['Death Event'].sum()),
                            **core.survival_metrics(bundle['y_train'],c.iloc[b],sp)})
        result={'protocol_hash':ph,'train_ids':list(c.index[a]),'test_ids':list(c.index[b]),'predictions':pred,
                'metrics':metrics,'tuning':tuning,'bundle':bundle,'coefficients':run.coefficients(bundle)}
        temp=path.with_suffix('.tmp');joblib.dump(result,temp);temp.replace(path)
    return endpoint,fold,'saved'

def finalize(endpoint):
    raw,p=joblib.load(run.OUT/'parallel_inputs.joblib')
    with threadpool_limits(limits=2):run.run_endpoint(raw,p,endpoint)
    return endpoint,'finalized'

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    raw,p=run.prepare();joblib.dump((raw,p),run.OUT/'parallel_inputs.joblib')
    core.jsave(run.OUT/'execution_parallel.json',{'started_utc':core.stamp(),'driver_sha256':core.digest(__file__),
                'workers':args.workers,'protocol_sha256':core.digest(run.OUT/'protocol.json'),
                'note':'Execution scheduling only; same split seeds, functions and frozen hyperparameters as serial runner.'})
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(worker,ep,f) for ep in ['OS','EFS'] for f in range(1,6)]
        for future in as_completed(futures):print(future.result(),flush=True)
        futures=[pool.submit(finalize,ep) for ep in ['OS','EFS']]
        for future in as_completed(futures):print(future.result(),flush=True)

if __name__=='__main__':main()
