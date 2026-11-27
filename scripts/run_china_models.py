from pathlib import Path
import sys,argparse,os,time
if __name__=='__main__' and not sys.flags.utf8_mode:
    os.execv(sys.executable,[sys.executable,'-X','utf8',*sys.argv])
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from threadpoolctl import threadpool_limits
from src.aml_china_models import run

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--endpoint',choices=['OS','EFS'],required=True)
    p.add_argument('--fold',type=int);p.add_argument('--repeat',type=int)
    a=p.parse_args()
    # Lock targeted jobs so separate batch launchers never compute the same fold.
    lock=None
    try:
        if a.fold and a.repeat:
            import msvcrt
            folder=ROOT/'outputs/09_chine_modeles/locks';folder.mkdir(parents=True,exist_ok=True)
            lock=(folder/f'{a.endpoint}_{a.repeat}_{a.fold}.lock').open('a+b')
            if lock.tell()==0: lock.write(b'0');lock.flush()
            while True:
                try:
                    lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1);break
                except OSError: time.sleep(1)
        with threadpool_limits(limits=1): run(ROOT,a.endpoint,a.fold,a.repeat)
    finally:
        if lock is not None: lock.close()
