"""Optional refit from the user-supplied 148 x 324 unlogged MAS5 matrix."""
from check_scores import *
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
x0=d('intensity.tsv').set_index('gsm');assert x0.shape==(148,324) and list(x0.columns)==P('probes324.txt').read_text().splitlines() and x0.index.is_unique
assert set(x0.index)==set(e.gsm) and np.isfinite(x0.values).all() and (x0.values>0).all()
import warnings
warnings.filterwarnings('ignore',category=FutureWarning)
def fit(u,v,y,h):
 sc=StandardScaler().fit(u)
 clf=LogisticRegression(solver='liblinear',C=h,class_weight='balanced',max_iter=2000,random_state=20261114).fit(sc.transform(u),y)
 assert clf.n_iter_[0]<2000
 return clf.predict_proba(sc.transform(v))[:,1]
grid=[.01,.1,1.,10.]
for (seed,task),g in internal[internal.panel.str.startswith('shared')].groupby(['seed','task']):
 x=np.log2(x0.loc[g.gsm].values);y=g.y.values
 oof=np.zeros(len(y));fl=np.zeros(len(y))
 for j,(a,b) in enumerate(StratifiedKFold(5,shuffle=True,random_state=int(seed)).split(x,y),1):
  z=np.zeros((4,len(a)))
  for u,v in StratifiedKFold(4,shuffle=True,random_state=int(seed)+j).split(x[a],y[a]):
   for h,C in enumerate(grid):z[h,v]=fit(x[a[u]],x[a[v]],y[a[u]],C)
  best=grid[np.argmax([auc(y[a],q) for q in z])]
  oof[b]=fit(x[a],x[b],y[a],best);fl[b]=j
 ck('Refit '+str(seed)+' '+task,np.c_[fl,oof],g[['fold','molecular']].values,'v422 148 × 324 → new nested refits',1e-7)
L=d('lodo_pred.tsv')
rg=d('perm.tsv')
stats=[]
for pan,g in L.groupby('panel'):
 x=np.log2(x0.loc[g.gsm].values);y=g.y.values;day=g.scanner_date.values;p=g.prediction.values
 ds=sorted(set(day));by=[];rec=np.zeros(len(g))
 for q in ds:
  tr=day!=q;te=~tr
  by.append(auc(y[te],p[te]))
  if pan.startswith('shared'):
   h=[]
   for val in ds:
    if val==q:continue
    u=tr&(day!=val);v=day==val
    h.append([auc(y[v],fit(x[u],x[v],y[u],c)) for c in grid])
   rec[te]=fit(x[tr],x[te],y[tr],grid[np.mean(h,axis=0).argmax()])
 if pan.startswith('shared'):ck('Refit LODO 2009',rec,p,'v422 148 × 324 → held out 5 dates',1e-7)

assert all(row[3]=='OK' and np.isfinite(row[2]) for row in log)
print('PASS | primary panel refit')
