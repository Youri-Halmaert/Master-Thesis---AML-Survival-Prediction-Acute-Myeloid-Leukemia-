from pathlib import Path
import joblib,numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
H=Path(__file__).parent;O=H/'results';F=O/'figures';F.mkdir(exist_ok=True)
def main():
 data=joblib.load(O/'common_prepared.joblib');p=pd.concat([p for p,c in data.values()]);c=pd.concat([c for p,c in data.values()]).loc[p.index]
 x=p.copy();z=p.copy();stats=[]
 for platform in c.platform.unique():
  mask=c.platform.eq(platform);v=p.loc[mask];filled=v.fillna(v.median());x.loc[mask]=filled;z.loc[mask]=StandardScaler().fit_transform(filled)
  stats.append({'platform':platform,'n':int(mask.sum()),'median_all_abundances':float(np.nanmedian(v.to_numpy())),'median_sample_median':float(v.median(axis=1).median()),'missing_pct':float(v.isna().to_numpy().mean()*100)})
 pd.DataFrame(stats).to_csv(O/'echelles_par_plateforme.csv',index=False,encoding='utf-8-sig')
 fig,axes=plt.subplots(1,2,figsize=(13,5));colors={'Allemagne':'#466b94','Chine':'#33947e','BeatAML':'#d38a39','CPTAC':'#a65675'}
 for ax,v,title in zip(axes,[x,z],['Valeurs fournies : échelles différentes','Après z-score descriptif par plateforme']):
  pc=PCA(n_components=2,svd_solver='randomized',random_state=20261112);coords=pc.fit_transform(v)
  for group in colors:
   m=c.cohort.eq(group).to_numpy();ax.scatter(coords[m,0],coords[m,1],s=12,alpha=.6,label=group,color=colors[group])
  ax.set(title=title,xlabel=f'PC1 ({pc.explained_variance_ratio_[0]:.1%})',ylabel=f'PC2 ({pc.explained_variance_ratio_[1]:.1%})');ax.legend(fontsize=8)
 fig.suptitle('Panel commun : exploration des échelles, sans utilisation dans les modèles évalués',fontsize=12);fig.tight_layout();fig.savefig(F/'echelles_avant_apres.png',dpi=150);plt.close(fig)
if __name__=='__main__':
 with threadpool_limits(limits=2):main()
