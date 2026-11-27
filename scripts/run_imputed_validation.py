from pathlib import Path
import argparse,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.aml_imputed_validation import run
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['prepare','internal','external'])
    stage=parser.parse_args().stage
    out=ROOT/'outputs/04_impute_sexe_remission_validation'
    if stage=='external' and (out/'prediction_lock.json').exists() and not (out/'external_receipt.json').exists():
        from resume_external_scoring import main
        main()
    else:
        try:
            run(ROOT,stage)
        except KeyError as error:
            # Preserve the locked core code and recover only the documented
            # index-label export error, using already frozen predictions.
            if (stage=='external' and "['ID'] not in index" in str(error)
                    and (out/'prediction_lock.json').exists()
                    and (out/'remission_validation_metriques.csv').exists()
                    and not (out/'external_receipt.json').exists()):
                from resume_external_scoring import main
                main()
            else:
                raise
