"""New single-array comparator. Called by run.py after single.R and mas_standard.R."""
import csv,hashlib,os,sys,warnings,collections
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[key]='1'
import numpy as np,sklearn,scipy
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score,balanced_accuracy_score
from sklearn.exceptions import ConvergenceWarning
def tab(f):return list(csv.DictReader(open(f),delimiter='\t'))
def save(f,h,x):
 with open(f+'.tsv','w') as out:
  w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(x)
print('Versions',sys.version.split()[0],np.__version__,scipy.__version__,sklearn.__version__)
assert sklearn.__version__=='1.5.2' and np.__version__=='1.26.4'
ids=Path('roster.txt').read_text().splitlines();probes=Path('fast/probes.txt').read_text().splitlines()
assert len(probes)==len(set(probes))==54675
def chip(g):return np.fromfile('fast/'+g+'.bin',dtype='<f8')
refs=[]
for g in ['GSM109814','GSM150197','GSM1256653','GSM742055']:
 a={q['probe']:float(q['value']) for q in tab('reference/'+g+'.tsv')};assert len(a)==len(probes)
 z=np.array([a[p] for p in probes]);s=chip(g)
 diff=max(abs(np.log2(z)-np.log2(s)));print(g,'max MAS5 log2 difference',diff)
 assert diff<1e-8
 refs.append([g,len(z),max(abs(s-z)),diff])
save('MAS5_controls','gsm probe_count max_abs_signal_error max_abs_log2_error',refs)
ann=Path(sys.argv[1])/'ann.tsv';assert hashlib.sha256(ann.read_bytes()).hexdigest()=='2406a099e6c8d325223738e6d20d780ba18dd5d4de413066970742e2a16e0dba'
by=collections.defaultdict(list)
for r in tab(ann):
 sym=r['hgnc_symbol'].strip();k=r['affy_hg_u133_plus_2'].strip().rstrip('_at')
 if k and sym and sym not in ('NA','NaN','nan','N/A','NULL'):by[k].append(sym)
idx=collections.defaultdict(list)
for j,p in enumerate(probes):
 for sym in by[p.rstrip('_at')]:idx[sym].append(j)
assert sum(map(len,idx.values()))==44341 and len(idx)==22337
genes=[r['symbol'] for r in tab('mapping.tsv') if r['mapped']=='1']
core=[r['symbol'] for r in tab('mapping.tsv') if r['core']=='1']
assert len(genes)==990 and len(core)==270 and set(core)<=set(genes)<=set(idx)
assert sum(len(idx[i]) for i in core)==541
save('probe_mapping','gene core probe_ids',[[k,int(k in core),';'.join(probes[j] for j in idx[k])] for k in genes])
# Each row after this point is computed from one CEL, with no label or cohort summary.
def transform(g):
 z=chip(g);assert len(z)==54675 and np.isfinite(z).all() and min(z)>0
 v=np.log2(z)
 return np.array([v[idx[k]].mean() for k in genes])
x={i:transform(i) for i in ids}
meta={r['GSM']:r for r in tab('metadata_254.tsv') if r['GSM'] in x}
train=sorted(g for g in x if meta[g]['Cook_split']=='TRAIN179');test=sorted(set(x)-set(train))
assert len(train)==179 and len(test)==37 and all(meta[i]['Cook_split']=='TEST37' for i in test)
pairs=tab('matches_48.tsv');seen=set();matched=set();files=set()
for r in pairs:
 a,b=r['A'],r['B'];assert max(abs(x[a]-x[b]))<1e-9
 if a in test:a,b=b,a
 if b in test:
  assert a in train
  matched.add(a);seen.add(b)
  if r['evidence']=='identical_file':files.add(a)
assert len(pairs)==48 and len(matched)==41 and len(files)==26 and len(seen)==34
sets={179:set(train),153:set(train)-files,138:set(train)-matched}
sets[133]=sets[138]-{'GSM1256746','GSM742069','GSM742079','GSM742070','GSM742080'}
assert all(len(t)==n for n,t in sets.items())
for n in [138,133]:
 assert not ({meta[i]['mean_vector_sha256'] for i in sets[n]}&{meta[i]['mean_vector_sha256'] for i in test})
 assert all(meta[i]['mean_vector_sha256'] for i in sets[n]|set(test))
saved=[];summ=[];controls=[];params=[]
def fit_predict(training,features,labels,incoming,opts):
 tr=sorted(training);xx=np.array([features[i] for i in tr]);yy=np.array([labels[i] for i in tr]);assert xx.shape[0]==len(training)
 sc=StandardScaler().fit(xx)
 m=LogisticRegression(C=opts[0],l1_ratio=opts[1],solver='saga',penalty='elasticnet',random_state=42,max_iter=30000,tol=1e-4)
 with warnings.catch_warnings():
  warnings.simplefilter('error',ConvergenceWarning)
  m.fit(sc.transform(xx),yy)
 assert m.n_iter_[0]<30000 and list(m.classes_)==[0,1]
 def score(v):return float(m.decision_function(sc.transform(v[None,:]))[0])
 return {g:score(v) for g,v in incoming.items()},m,sc
for panel,syms in [('core270',core),('all990',genes)]:
 J=[genes.index(i) for i in syms];incoming={i:x[i][J] for i in test}
 for n,training in sets.items():
  fx={i:x[i][J] for i in training}
  labels={i:int(meta[i]['Cook_case']) for i in training}
  for config,opt in [('transferred',(.6552218193440044,.0675608348364084)),('fixed',(1.,.5))]:
   pred,m,sc=fit_predict(training,fx,labels,incoming,opt)
   frozen=lambda v:float(m.decision_function(sc.transform(v[None,:]))[0])
   for j,k in enumerate(syms):params.append([n,panel,config,k,sc.mean_[j],sc.scale_[j],m.coef_[0,j],m.intercept_[0]])
   if n in [138,133]:
    # A second fit receives deliberately inverted held-out labels, a reversed test order
    # and a different companion profile. The prediction function cannot consume these labels.
    mutated={**labels,**{i:1-int(meta[i]['Cook_case']) for i in test}}
    inp=dict(reversed(list(incoming.items())));inp['dummy']=np.zeros(len(J))
    q,mm,ss=fit_predict(training,fx,mutated,inp,opt)
    drift=max(abs(q[i]-pred[i]) for i in test)
    bat=m.decision_function(sc.transform(np.array(list(incoming.values()))))
    shift=max(abs(bat-np.array(list(pred.values()))))
    assert drift==0 and shift<1e-10 and np.array_equal(m.coef_,mm.coef_) and np.array_equal(m.intercept_,mm.intercept_)
    controls.append([n,panel,config,drift,shift])
   y=[int(meta[i]['Cook_case']) for i in test];v=np.array([pred[i] for i in test]);truth=np.array(y)==1
   assert np.isfinite(v).all() and sum(y)==21
   tp=int(sum((v>=0)&truth));tn=int(sum((v<0)&~truth))
   a=roc_auc_score(y,v);ba=balanced_accuracy_score(y,v>=0)
   summ.append([n,panel,config,sum(labels.values()),int(m.n_iter_[0]),tp,21-tp,tn,16-tn,ba,a])
   saved.extend([[n,panel,config,i,y[j],v[j]] for j,i in enumerate(test)])
   print(*summ[-1],flush=True)
save('single_scores','train panel config gsm truth score',saved)
save('single_models','train panel config train_cases iterations TP FN TN FP BA AUC',summ)
save('isolation','train panel config flip_and_reorder_maxerr batch_single_maxerr',controls)
save('frozen_coefficients','train panel config gene mean sd weight intercept',params)
