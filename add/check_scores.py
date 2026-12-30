"""Recalculate the fixed-score comparisons and optionally refit the primary panel."""
import os,sys
from pathlib import Path as P
import numpy as np
import pandas as pd
from scipy.stats import rankdata
os.chdir(P(__file__).resolve().parent)
if not __debug__: raise RuntimeError("Run without -O")
def d(p):return pd.read_csv(p,sep=',' if str(p).endswith('csv') else '\t',keep_default_na=False,float_precision='round_trip')
def auc(y,x):
 y=np.asarray(y,bool);return (rankdata(x)[y].sum()-y.sum()*(y.sum()+1)/2)/(y.sum()*(~y).sum())
def kn(y,x):
 y=np.asarray(y,bool);x=np.array(x);a=x[y,None]-x[None,~y];return (a>0)+.5*(a==0)
def weights(rng,n,b=20000):return rng.multinomial(n,np.full(n,1/n),size=b).astype(float)
def boot(a,k,b):return (a@k*b).sum(axis=1)/(a.sum(1)*b.sum(1))
def ci(x):return np.quantile(x,[.025,.975])
def triple(x,b):return [x,*ci(b)]
log=[]
def ck(what,obs,ref,src,eps=1e-9):
 x=np.array(obs,float).flatten();z=np.array(ref,float).flatten()
 assert x.size==z.size,(what,x.size,z.size)
 err=np.max(np.abs(x-z)) if x.size else float("inf")
 if err>eps or not np.isfinite(err):print('FAIL',what,err,x[:7],z[:7])
 log.append([what,len(x),err,'OK' if err<=eps else 'CHECK',src])
def metrics(y,x):
 p=x>=0;y=np.asarray(y,bool);a,b,c,e=(sum(p&y),sum(~p&y),sum(~p&~y),sum(p&~y));return np.array([auc(y,x),.5*(a/(a+b)+c/(c+e)),a,b,c,e])
def fin(name,v,x):ck(name,v,x,'sample.tsv → date/overview.tsv')
internal=d('sample.tsv');over=d('../data/date/overview.tsv');tab2=d('../data/date/Table2_Brier.tsv')
def comp(g):
 z=g.sort_values('gsm');y=z.y.to_numpy(bool);return y,z.molecular.values,z.date_only.values,z.date.values,z.fold.values
for it,task in enumerate(over.task.unique()):
 rr=over[over.task==task]
 for r in rr.itertuples():
  g=internal[(internal.task==task)&(internal.panel==r.panel)&(internal.seed==20261114)]
  y=g.y.values.astype(bool);x=g.molecular.values;dt=g.date_only.values;date=g.date.values;fold=g.fold.values
  tr=(fold[:,None]!=fold);day=tr&(date[:,None]==date);train=(tr@y.astype(int))/tr.sum(1)
  fin('date '+task+' '+r.panel,(day@y.astype(int)+5*train)/(day.sum(1)+5),dt)
  fin('prevalence '+task+' '+r.panel,train,g.prior)
  rng=np.random.default_rng(20261228+it)
  u,v=weights(rng,sum(y)),weights(rng,sum(~y))
  p,q=boot(u,kn(y,x),v),boot(u,kn(y,dt),v)
  ds=sorted(set(date[y])&set(date[~y]));rng=np.random.default_rng(20261228)
  a=np.zeros(20000);N=W=0
  for day in ds:
   ix=date==day;k=kn(y[ix],x[ix]);b,c=k.shape
   a+=boot(weights(rng,b),k,weights(rng,c))*k.size;N+=k.size;W+=k.sum()
  fin('OOF '+task+' '+r.panel,[*triple(auc(y,x),p),*triple(auc(y,dt),q),*triple(auc(y,x)-auc(y,dt),p-q),np.isin(date,ds).sum(),len(ds),N,*triple(W/N,a/N)],r[4:])
  if r.panel.startswith('shared'):
   a=tab2[tab2.task==task].iloc[0]
   ck('Table 2 Brier '+task,[((y-x)**2).mean(),((y-train)**2).mean(),y.mean()*(1-y.mean())],a[['model','training_fold_reference','observed_reference']],'sample.tsv, train indices → Table2_Brier')
   ix=np.random.default_rng(20261114+11).choice(np.argsort(g.gsm.values),size=(1000,len(g)),replace=True)
   cnt=np.array([np.bincount(i,minlength=len(g)) for i in ix],float)
   arc=ci(boot(cnt[:,y],kn(y,x),cnt[:,~y]))
   print('T2',task,auc(y,x),metrics(y,x-.5)[1],arc)

   saved=d('table2.csv').set_index('task').loc[task]
   ck('Table 2 '+task,[auc(y,x),*arc,metrics(y,x-.5)[1]],saved[['auc','auc_ci_lower','auc_ci_upper','balanced_accuracy']],'reference')
L=d('lodo_pred.tsv')
rg=d('perm.tsv')
stats=[]
for pan,g in L.groupby('panel'):

 y=g.y.values;day=g.scanner_date.values;p=g.prediction.values
 by=[auc(y[day==val],p[day==val]) for val in sorted(set(day))]
 a=d('../data/date/LODO_summary.tsv').set_index('panel').loc[pan]
 ck('LODO '+pan,[np.mean(by),auc(y,p)],a[['macro_auc','pooled_auc']],'LODO predictions')
 stats.append([np.mean(by),auc(y,p)])
assert len(rg)==597 and rg['index'].nunique()==199 and set(rg.panel)==set(L.panel)
assert rg.groupby('index').panel.nunique().eq(3).all()
assert rg.groupby('index').label_sha.nunique().eq(1).all()
assert rg.groupby('index').seed.nunique().eq(1).all() and rg.seed.nunique()==199
assert np.isfinite(rg[['pooled','macro_date']]).all().all()
for i,col in enumerate(['macro_date','pooled']):
 n=(rg.groupby('index')[col].max()>=np.max(stats,axis=0)[i]).sum()
 print(col,n,(1+n)/200)
 ck('maxT '+col,[n,(n+1)/200],d('../data/date/global_tests.tsv').set_index('endpoint').loc[col][['ge','add_one_p']],'199 × 3 synchronized permutations')
e=d('external.tsv');Y=e.group.eq('ENDO').values;un=e.exact_partner.eq('-').values
v=d('votes.tsv')
assert len(e)==148 and e.gsm.is_unique and e.group.value_counts().to_dict()=={'ENDO':77,'NUPP':34,'OTHER':37}
assert len(v)==4*5*148 and not v.duplicated(['training','seed','gsm']).any()
assert set(v.gsm)==set(e.gsm) and v.vote.between(0,1).all()
assert set(v.seed)=={1234567,112358,314159,271828,161803}
assert v.training.map({'full':59,'drop_exact':33,'drop_possible':32,'drop_internal':30}).eq(v.n).all()
assert v.method.eq('batch_only').all()
mask={'all':np.ones(148,bool),'unmatched':un,'conservative':un&e.possible_cross.eq(0).values,'matched':~un}
rng=np.random.default_rng(20261228)
report=[]
for k,ix in mask.items():
 yy=Y[ix];U,V=weights(rng,yy.sum(),10000),weights(rng,(~yy).sum(),10000)
 ar={}
 for n in [59,33,32,30]:
  h=v[(v.n==n)&(v.method=='batch_only')].pivot(index='gsm',columns='seed',values='vote').loc[e.gsm[ix]]
  ar[n]=kn(yy,h[1234567].values)
  r=ar[n]-ar[59]
  report.append([k,len(yy),n,*triple(ar[n].mean(),boot(U,ar[n],V)),*triple(r.mean(),boot(U,r,V)),h.apply(lambda p:auc(yy,p)).min(),h.apply(lambda p:auc(yy,p)).max()])
r=pd.DataFrame(report,columns='test test_n train auc auc_low auc_high delta_vs59 delta_low delta_high min_seed max_seed'.split())

ref=d('../data/forest/deposited_strict.csv')
assert ref.shape==r.shape and list(ref.columns)==list(r.columns)
for i,row in ref.iterrows():
 assert row.test==r.iloc[i].test and row.train==r.iloc[i].train
 ck('Huang '+str(i),r.iloc[i,1:],row.iloc[1:],'deposited_strict.csv')
if P('deposited_predictions.tsv').exists():
 fresh=d('deposited_predictions.tsv')
 fresh=fresh[fresh.omit.eq('none')].rename(columns={'split':'training'})
 key=['training','seed','gsm']
 assert len(fresh)==len(v) and not fresh.duplicated(key).any()
 assert fresh.sort_values(key)[key].reset_index(drop=True).equals(v.sort_values(key)[key].reset_index(drop=True)), 'R rerun sample/seed keys do not match'
 assert fresh.vote.between(0,1).all()
 ck('R rerun votes',fresh.sort_values(key).vote,v.sort_values(key).vote,'votes')
assert all(row[3]=='OK' and np.isfinite(row[2]) for row in log)
print('PASS | fixed-score comparisons',len(log))
