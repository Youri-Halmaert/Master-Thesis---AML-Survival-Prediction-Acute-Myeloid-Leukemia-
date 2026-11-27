from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'classes_confusions_par_pli.csv')
d=d.groupby(['cohorte','modele','repeat','observed','predicted'],as_index=False).n.sum().groupby(['cohorte','modele','observed','predicted'],as_index=False).n.mean()
d.to_csv(p/'classes_confusions.csv',index=False,encoding='utf-8-sig')
(p/'confusions.json').write_text(d.to_json(orient='records',force_ascii=False),encoding='utf-8')
