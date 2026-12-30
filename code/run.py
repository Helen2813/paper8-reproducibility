#!/usr/bin/env python3
"""Paper 8, R2.7. Recompute from local GEO inputs. No installation or networking."""
import os,sys,io,csv,re,subprocess,shutil,json,hashlib,collections,zipfile,datetime,platform
import secrets,math,importlib.util,tarfile,gzip,traceback,warnings,argparse,fcntl
from pathlib import Path
PKG=Path(__file__).resolve().parent
HOME=Path.home()
NAME='endometriosis_replay'
frozen={}
SERIES={1:'GSE4888',2:'GSE6364',3:'GSE51981',4:'GSE29981'}
TOL=1e-6
def say(*args):print(*args,flush=True)
def chk(ok,msg):
    if not ok:raise ValueError(msg)
def tab(path):
    with path.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def geo_module():
    spec=importlib.util.spec_from_file_location('geo_check',PKG/'geo_check.py')
    geo=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(geo)
    return geo
def scrub(t):
    for key in [str(PKG),str(WORK),str(HOME),str(ARGS.geo),str(ARGS.annotation or ''),str(ARGS.rscript or ''),os.environ.get('TMPDIR','')]:
        if key:t=t.replace(key,'[local]')
    t=re.sub(r'/(?:Users|home)/[^/\s]+','[user]',t)
    return re.sub(r'/private/var/folders/\S+','[temp]',t)
def invoke(cmd,cwd,env):
    r=subprocess.run([str(x) for x in cmd],cwd=cwd,env=env,capture_output=True,text=True,errors='replace')
    log=scrub(r.stdout+'\n'+r.stderr)
    if r.returncode:raise RuntimeError('process exit '+str(r.returncode)+' '+log[-1800:])
    return log
def rrun(script,cwd,*args):
    # Stream the local script to Rscript.
    data=(PKG/script).read_bytes()
    r=subprocess.run([str(x) for x in [R,'--vanilla','-',*args]],cwd=cwd,env=RENV,
                     input=data,capture_output=True)
    log=scrub((r.stdout+b'\n'+r.stderr).decode('utf-8','replace'))
    if r.returncode:raise RuntimeError(script+' exit '+str(r.returncode)+' '+log[-1800:])
    return log
def environment():
    global np,R,RENV
    import numpy as np,scipy,sklearn,importlib.metadata
    versions={'python':platform.python_version(),'OS':platform.system(),'macOS':platform.mac_ver()[0],
              'arch':platform.machine(),'numpy':np.__version__,'sklearn':sklearn.__version__,'scipy':scipy.__version__}
    STATE['runtime']=versions
    (OUT/'python_packages.tsv').write_text(geo.tsv('package version',[(n,importlib.metadata.version(n)) for n in ['numpy','scipy','scikit-learn','threadpoolctl','joblib']]))
    chk((np.__version__,sklearn.__version__)==('1.26.4','1.5.2'),'Need NumPy 1.26.4 and scikit-learn 1.5.2')
    choices=[ARGS.rscript]
    errs=[]
    for R in dict.fromkeys(choices):
        if not R.is_file():continue
        R=R.absolute()
        RENV={k:v for k,v in os.environ.items() if not k.startswith(('R_','DYLD_','CONDA_')) and k!='SDKROOT'}
        RENV.update(PATH=str(R.parent)+os.pathsep+os.environ.get('PATH',''),R_LIBS_USER=str(WORK/'empty_lib'),
                    R_LIBS_SITE=str(WORK/'empty_site'),R_THREADS='1',P8_WORKERS='2',TMPDIR=str(WORK/'tmp'))
        if (R.parent.parent/'conda-meta').is_dir():RENV['CONDA_PREFIX']=str(R.parent.parent)
        try:
            log=rrun('runtime.R',WORK)
            (OUT/'session_R.txt').write_text(log)
            STATE['Rscript_sha256']=digest(R)
            return
        except Exception as ex:errs.append(str(ex))
    raise RuntimeError('R 4.4.3 environment unavailable. '+' '.join(errs)[:2300])
def annotation():
    sha=tab(PKG/'input_manifest.tsv')[-1]['sha256']
    p=ARGS.annotation
    chk(p.is_file() and digest(p)==sha,'Missing or incorrect annotation')
    geo.atom(WORK/'ann.tsv',p.read_bytes())
    chk(digest(WORK/'ann.tsv')==sha,'probe map copy')
    STATE['annotation_sha256']=sha
def split(obs,out):
    global C,trains,test
    meta=tab(PKG/'samples.tsv')
    data={r['GSM']:r for r in obs}
    chk(len(obs)==len(meta)==len(data)==254,'sample counts')
    C={}
    for r in meta:
        g=r['GSM']
        chk(all(r[k]==data[g][k] for k in ('series','CEL_sha256','intensity_sha256')),'crosswalk '+g)
        if r['batch']:
            C[g]=[int(r['batch']),int(r['Cook_case']),r['Cook_split']]
            chk(SERIES[C[g][0]]==r['series'],'batch')
    test=sorted(g for g in C if C[g][2]=='TEST37')
    tr={g for g in C if C[g][2]=='TRAIN179'}
    trains={179:tr}
    for n,k in [(153,'CEL_sha256'),(138,'intensity_sha256')]:
        seen={data[g][k] for g in test}
        trains[n]={g for g in tr if data[g][k] not in seen}
    chk(len(C)==216 and len(test)==37 and sum(C[g][1] for g in test)==21 and all(len(t)==n for n,t in trains.items()),'splits')
    out.write_text(geo.tsv('gsm batch truth split train179 train153 train138',([g,*C[g],*(int(g in t) for t in trains.values())] for g in sorted(C))))
def check_inputs():
    geo.process_geo(ARGS.geo,WORK/'geo')
    for f in ['recomputed_254.tsv','recomputed_pairs.tsv','geo.json']:shutil.copyfile(WORK/'geo'/f,OUT/f)
    split(tab(OUT/'recomputed_254.tsv'),OUT/'membership.tsv')
    STATE['GEO']=json.loads((OUT/'geo.json').read_text())
def extract():
    todo={}
    for s in SERIES.values():
        base=WORK/'raw'/s
        base.mkdir(parents=True,exist_ok=True)
        todo[s]={}
        for g,(ss,h,_) in geo.CEL.items():
            if s!=ss:continue
            path=base/(g+'.CEL')
            if not path.is_file() or digest(path)!=h:todo[s][g]=path
    chk(shutil.disk_usage(WORK).free>int(2.5e9+sum(map(len,todo.values()))*19e6),'Insufficient free space for CEL and RMA')
    for s,pending in todo.items():
        if not pending:continue
        say('Preparing',s,len(pending))
        with tarfile.open(ARGS.geo/(s+'_RAW.tar'),'r:') as tar:
            for e in tar:
                if not e.isfile() or not re.search(r'\.cel(?:\.gz)?$',e.name,re.I):continue
                g=re.search('GSM[0-9]+',Path(e.name).name.upper())[0]
                if g not in pending:continue
                with tar.extractfile(e) as f:b=f.read()
                if e.name.lower().endswith('.gz'):b=gzip.decompress(b)
                chk(geo.sha(b)==geo.CEL[g][1],'CEL changed '+g)
                geo.atom(pending.pop(g),b)
        chk(not pending,'missing '+s)
def parse_sub(buf):
    f=io.BytesIO(buf)
    header=f.readline().decode('utf-8-sig').rstrip('\r\n').split('\t')
    ids=[re.search(r'GSM\d+',g)[0] for g in header[1:]]
    chk(len(set(ids))==len(ids),'duplicate sample')
    n=buf.count(b'\n')-int(buf.endswith(b'\n'))
    chk(n in [270,44341,54675],'row count')
    x=np.empty((n,len(ids)));keys=[]
    for ix,line in enumerate(f):
        a,_,b=line.partition(b'\t');keys.append(a.decode().strip().strip('"'))
        arr=np.fromstring(b.strip().replace(b'"',b''),sep='\t')
        chk(len(arr)==len(ids),'submatrix width');x[ix]=arr
    chk(np.isfinite(x).all(),'submatrix invalid')
    return keys,ids,x
def panel_index(sy,panel):
    by=collections.defaultdict(list)
    for i,k in enumerate(sy):by[k].append(i)
    chk(len(set(panel))==270 and all(k in by for k in panel),'panel mismatch')
    return [by[k] for k in panel]
def aggregate(x,idx):
    return np.stack([x[t].mean(axis=0) for t in idx])
def estimate(x,ids,train,config,freeze_as=None):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.exceptions import ConvergenceWarning
    tr=sorted(train); te=sorted(g for g in C if C[g][2]=='TEST37')
    loc={g:i for i,g in enumerate(ids)}
    t=x[:,[loc[g] for g in tr]].T
    scale=StandardScaler().fit(t)
    fit=LogisticRegression(penalty='elasticnet',solver='saga',C=config[0],l1_ratio=config[1],random_state=42,tol=1e-4,max_iter=5000)
    with warnings.catch_warnings():
        warnings.simplefilter('error',ConvergenceWarning)
        warnings.simplefilter('ignore',FutureWarning)
        fit.fit(scale.transform(t),[C[g][1] for g in tr])
    s=fit.decision_function(scale.transform(x[:,[loc[g] for g in te]].T))
    if freeze_as is not None:frozen[freeze_as]=(fit,scale,dict(zip(te,s)))
    y=np.array([C[g][1] for g in te])
    pred=s>=0
    tp=int(sum(pred & (y==1)));tn=int(sum(~pred & (y==0)))
    return [tp,21-tp,tn,16-tn,(tp/21+tn/16)/2,int(fit.n_iter_[0])],s

def rma():
    ann=collections.defaultdict(list)
    for r in tab(WORK/'ann.tsv'):
        label=r['hgnc_symbol'].strip()
        key=r['affy_hg_u133_plus_2'].strip().rstrip('_at')
        if key and label and label not in ('NA','NaN','nan','N/A','NULL'):ann[key].append(label)
    mats=[];order=[];checks=[]
    expected={r['series']:r['input'].split('_')[-1] for r in tab(PKG/'expected_series.tsv')}
    for j,s in SERIES.items():
        base=WORK/'raw'/s
        required={g for g,x in geo.CEL.items() if x[0]==s}
        chk({p.name for p in base.iterdir() if p.name.lower().endswith(('.cel','.cel.gz'))}=={g+'.CEL' for g in required},'extra CEL '+s)
        path=CACHE/(s+'.tsv')
        proof=path.with_suffix('.sha256')
        reuse=proof.is_file() and path.is_file() and digest(path)==proof.read_text()
        say('RMA',s,'verified cache' if reuse else 'computing')
        if not reuse:
            rrun('rma.R',CACHE,base,path)
        k,ids,x=parse_sub(path.read_bytes())
        chk(len(k)==54675 and set(ids)==required,'RMA inputs '+s)
        h=digest(path)
        proof.write_text(h)
        checks.append([s,h,expected[s],int(h==expected[s]),int(reuse)])
        g=sorted(a for a in C if C[a][0]==j)
        rows=[(i,lab) for i,p in enumerate(k) for lab in ann[p.rstrip('_at')]]
        sy=[lab for i,lab in rows]
        chk((len(sy),len(set(sy)))==(44341,22337),'annotation count')
        if mats:chk(sy==symbols,'symbol order')
        else:symbols=sy
        mats.append(x[[i for i,lab in rows]][:,[ids.index(a) for a in g]])
        order.extend(g)
        del x
        (OUT/'rma_hashes.tsv').write_text(geo.tsv('series observed expected exact cached',checks))
    x=np.concatenate(mats,axis=1)
    with (CACHE/'pre.tsv').open('w',encoding='utf-8') as f:
        f.write('hgnc_symbol\t'+'\t'.join(order)+'\n')
        for sym,row in zip(symbols,x):f.write(sym+'\t'+'\t'.join(map(str,row))+'\n')
    h=digest(CACHE/'pre.tsv')
    STATE['pre_sha256']=h
    STATE['same_as_rebuilt_R1C1_09']=h=='ff4655648ebbf190e15d4cbafe90120cec7f0d13d8fefad7ee0a7f4e06dd8494'
    idx=panel_index(symbols,(PKG/'panel.txt').read_text().splitlines())
    chk(sum(map(len,idx))==541,'panel rows')
    return order,aggregate(x,idx)
def criterion(method,actual,out):
    from sklearn.metrics import roc_auc_score,balanced_accuracy_score
    cook=method=='cook'
    fields=('train_n','arm','ref_batch','configuration') if cook else ('train','panel','config')
    score='decision' if cook else 'score'
    def keyed(lines):
        d={}
        for r in lines:
            k=tuple(r[a] for a in fields)+ (r['gsm'],)
            chk(k not in d,'duplicate score')
            y,v=int(r['truth']),float(r[score])
            chk(y==C[k[-1]][1] and math.isfinite(v),'invalid truth/score')
            if cook:chk(int(r['prediction'])==int(v>=0),'prediction inconsistent')
            d[k]=(y,v)
        return d
    a=keyed(tab(actual))
    b=keyed(tab(PKG/('expected_'+method+'.tsv')))
    chk(set(a)==set(b) and len(a)==(1406 if cook else 592),'GSM coverage '+method)
    stats=[];err=[];good=True
    for k in sorted({r[:-1] for r in b}):
        y=[];v=[];u=[]
        for g in test:
            i=k+(g,)
            y.append(a[i][0]);v.append(a[i][1]);u.append(b[i][1])
            err.append([*i,u[-1],v[-1],abs(v[-1]-u[-1]),int((v[-1]>=0)!=(u[-1]>=0))])
        mx=max(abs(x-z) for x,z in zip(v,u))
        flips=sum((x>=0)!=(z>=0) for x,z in zip(v,u))
        auc,auc0=[roc_auc_score(y,z) for z in (v,u)]
        ba,ba0=[balanced_accuracy_score(y,[int(x>=0) for x in z]) for z in (v,u)]
        ok=mx<=TOL and flips==0 and abs(auc-auc0)<1e-10 and abs(ba-ba0)<1e-10
        stats.append([*k,len(y),mx,flips,auc0,auc,ba0,ba,'PASS' if ok else 'REVIEW'])
        good=good and ok
    (out/(method+'_comparison.tsv')).write_text(geo.tsv(' '.join(fields)+' n max_abs_error changed_calls expected_AUC AUC expected_BA BA status',stats))
    (out/(method+'_errors.tsv')).write_text(geo.tsv(' '.join(fields)+' gsm expected observed abs_error changed',err))
    STATE[method]={'models':len(stats),'scores':len(err),'max_abs_error':max(r[-2] for r in err),'changed_calls':sum(r[-1] for r in err)}
    chk(good,'Score or metric difference in '+method)
def scales(q):
    ref={(r['plan'],r['row'],r['symbol']):r['multiplier'] for r in tab(PKG/'expected_scales.tsv')}
    chk(len(ref)==len(q)==16*541,'scale count')
    dist=[]
    for k,v in q.items():
        z=ref[k]
        if v==z=='NA':continue
        e=abs(float(v)-float(z))
        chk(math.isfinite(e),'invalid ComBat multiplier')
        dist.append(e)
    STATE['multiplier_max_error']=max(dist)
    chk(max(dist)<=TOL,'ComBat multiplier difference')
def cook():
    order,raw=rma()
    preds=[];iters=[];mult={}
    def fit(x,ids,n,arm,ref):
        chk(x.shape==(270,len(ids)) and np.isfinite(x).all(),'model input')
        for name,cfg in [('archived',(0.6552218193440044,0.0675608348364084)),('sensitivity',(3.,.8))]:
            tag=str(n)+'_'+str(ref)
            keep=name=='archived' and arm=='OUTCOME' and tag in ('179_1','153_1','153_3','138_3')
            res,scores=estimate(x,ids,trains[n],cfg,tag if keep else None)
            iters.append([n,arm,ref,name,*res])
            for g,v in zip(test,scores):preds.append([n,arm,ref,name,g,C[g][1],v,int(v>=0)])
        (OUT/'cook_scores.tsv').write_text(geo.tsv('train_n arm ref_batch configuration gsm truth decision prediction',preds))
        (OUT/'cook_models.tsv').write_text(geo.tsv('train_n arm ref_batch configuration TP FN TN FP BA iterations',iters))
    for n in trains:fit(raw,order,n,'RMA',0)
    for n,ref in [(179,1),(153,1),(179,3),(153,3),(138,3),(179,'none'),(153,'none'),(138,'none')]:
        ids=[g for g in order if g in trains[n] or g in test]
        for arm in ('NO_OUTCOME','OUTCOME'):
            tag='%s_%s_%s'%(n,ref,arm)
            say('ComBat',tag)
            base=CACHE/tag
            base.mkdir(exist_ok=True)
            meta=base/'meta.tsv'
            meta.write_text(geo.tsv('gsm batch truth',([g,C[g][0],C[g][1] if arm=='OUTCOME' else ''] for g in ids)))
            v=base/'avg.bin';sc=base/'scales.tsv';proof=base/'checksum'
            def stamp():return STATE['pre_sha256']+digest(meta)+digest(v)+digest(sc)
            if not (proof.is_file() and v.is_file() and sc.is_file() and stamp()==proof.read_text()):
                rrun('combat.R',base,CACHE/'pre.tsv',meta,PKG/'panel.txt',arm,ref,v,sc)
                proof.write_text(stamp())
            for r in tab(sc):mult[tag,r['row'],r['symbol']]=r['multiplier']
            fit(np.fromfile(v,dtype='<f8').reshape((270,len(ids)),order='F'),ids,n,arm,ref)
    (OUT/'multipliers.tsv').write_text(geo.tsv('plan row symbol multiplier',([*k,v] for k,v in mult.items())))
    criterion('cook',OUT/'cook_scores.tsv',OUT)
    scales(mult)
def interventions():
    allrows=[]
    for layout in ['179_1','153_1','153_3','138_3']:
        say('Single-label interventions',layout)
        base=CACHE/(layout+'_OUTCOME')
        meta=base/'meta.tsv'
        ids=[r['gsm'] for r in tab(meta) if r['batch']=='2']
        chk(set(ids)==set(test) and len(ids)==37,'intervention roster')
        fit,scale,scores=frozen[layout]
        folder=base/'interventions'
        folder.mkdir(exist_ok=True)
        proof=folder/'proof.json'
        try:previous=json.loads(proof.read_text())
        except (OSError,ValueError):previous={}
        source=STATE['pre_sha256']+digest(meta)+digest(base/'avg.bin')
        files={g:folder/(g+'.bin') for g in test}
        todo=[g for g,p in files.items() if not (p.is_file() and previous.get(g)==source+digest(p))]
        if todo:
            target=folder/'todo.txt'
            target.write_text('\n'.join(todo)+'\n')
            rrun('flip.R',folder,CACHE/'pre.tsv',meta,PKG/'panel.txt',layout.split('_')[1],target)
        for g,p in files.items():
            x=np.fromfile(p,dtype='<f8').reshape((270,37),order='F')
            chk(np.isfinite(x).all(),'flip matrix')
            after=fit.decision_function(scale.transform(x.T))
            for j,y in zip(ids,after):allrows.append([layout,g,j,scores[j],float(y)])
        geo.atom(proof,json.dumps({g:source+digest(p) for g,p in files.items()}).encode())
        (OUT/'interventions.tsv').write_text(geo.tsv('layout target affected baseline after',allrows))
    STATE['intervention_comparisons']=len(allrows)
def independent_check():
    log=invoke([sys.executable,'-I','-B',PKG/'verify.py',OUT],OUT,os.environ.copy())
    (OUT/'independent_check.txt').write_text(log)
    say(log)
def mas():
    base=CACHE/'mas'
    for sub in ('cel','reference','fast'):(base/sub).mkdir(exist_ok=True,parents=True)
    for f in ('roster.txt','mapping.tsv'):shutil.copyfile(PKG/f,base/f)
    for g in C:
        p=base/'cel'/(g+'.CEL')
        src=WORK/'raw'/SERIES[C[g][0]]/p.name
        if not p.exists():p.symlink_to(src)
        chk(p.samefile(src),'MAS input '+g)
    obs=tab(OUT/'recomputed_254.tsv')
    (base/'metadata_254.tsv').write_text(geo.tsv('GSM series Cook_split Cook_case mean_vector_sha256',([r['GSM'],r['series'],C[r['GSM']][2] if r['GSM'] in C else 'outside_S2',C[r['GSM']][1] if r['GSM'] in C else '',r['intensity_sha256']] for r in obs)))
    (base/'matches_48.tsv').write_text(geo.tsv('A B evidence',([r['GSM_A'],r['GSM_B'],r['evidence']] for r in tab(OUT/'recomputed_pairs.tsv'))))
    proof=base/'signal_hashes.json'
    chips={g:base/'fast'/(g+'.bin') for g in C}
    try:old=json.loads(proof.read_text())
    except (OSError,ValueError):old={}
    reused=set()
    for g,p in chips.items():
        if p.is_file() and p.stat().st_size==8*54675 and digest(p)==old.get(g):reused.add(g)
        elif p.exists() or p.is_symlink():p.unlink()
    STATE['signals_cached']=len(reused)
    say('MAS5 signals to process:',len(chips)-len(reused))
    try:rrun('single.R',base)
    finally:
        hashes={g:digest(p) for g,p in chips.items() if p.is_file() and p.stat().st_size==8*54675}
        geo.atom(proof,json.dumps(hashes,sort_keys=True).encode())
        (OUT/'MAS5_signal_manifest.tsv').write_text(geo.tsv('gsm source sha256',([g,'resumed' if g in reused else 'computed',h] for g,h in sorted(hashes.items()))))
    chk(len(hashes)==216,'incomplete signals')
    for p in (base/'reference').glob('GSM*.tsv'):p.unlink()
    say('MAS5 reference checks and fits')
    rrun('mas_standard.R',base)
    chk(len(list((base/'reference').glob('GSM*.tsv')))==4,'missing MAS5 standard controls')
    (OUT/'mas_fit.log').write_text(invoke([sys.executable,'-I','-B',PKG/'fit.py',WORK],base,os.environ.copy()))
    for file in ['single_scores.tsv','single_models.tsv','MAS5_controls.tsv','isolation.tsv','probe_mapping.tsv']:
        shutil.copyfile(base/file,OUT/file)
    chk(len(tab(OUT/'MAS5_controls.tsv'))==4 and len(tab(OUT/'isolation.tsv'))==8,'MAS5 controls incomplete')
    criterion('mas',OUT/'single_scores.tsv',OUT)
def start():
    global ARGS,STATE,WORK,CACHE,OUT,geo,PKG
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geo',type=Path,required=True)
    parser.add_argument('--rscript',type=Path,required=True)
    parser.add_argument('--annotation',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    ARGS=parser.parse_args()
    for key in ('geo','rscript','annotation','work','output'):
        setattr(ARGS,key,getattr(ARGS,key).expanduser().absolute())
    for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[k]='1'
    os.umask(0o077)
    WORK=ARGS.work
    for p in [WORK,ARGS.output]:
        chk(not p.resolve().is_relative_to(PKG.resolve()) and not p.resolve().is_relative_to(ARGS.geo.resolve()),'Use separate output and work directories')
    marker=WORK/'replay_id'
    if WORK.exists() and any(WORK.iterdir()):
        chk(marker.is_file() and marker.read_text()==digest(PKG/'SHA256SUMS'),'Use a new empty work directory for this release')
    WORK.mkdir(parents=True,exist_ok=True)
    marker.write_text(digest(PKG/'SHA256SUMS'))
    lock=(WORK/'lock').open('a')
    try:fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:raise SystemExit('A replay is already running.')
    (WORK/'tmp').mkdir(exist_ok=True)
    rid=datetime.datetime.now().strftime('%Y%m%d_%H%M%S_')+secrets.token_hex(4)
    OUT=WORK/'reports'/rid
    OUT.mkdir(parents=True)
    dest=ARGS.output/(NAME+'_RESULT_'+rid+'.zip')
    dest.parent.mkdir(exist_ok=True,parents=True)
    STATE={'program':NAME,'started_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'HOLD',
           'scope':'RMA, ComBat, MAS5, single-label interventions','new_work':not (WORK/'raw').exists(),'stages':{},'score_tolerance':TOL}
    def stage(name,fn):
        say('Starting',name)
        try:
            fn()
            STATE['stages'][name]='PASS'
            say(name,'PASS')
            return True
        except Exception:
            (OUT/(name+'_error.txt')).write_text(scrub(traceback.format_exc())[-3500:])
            STATE['stages'][name]='REVIEW'
            say(name,'REVIEW')
            return False
    try:
        # Run from a verified snapshot.
        staged=WORK/'programs'/rid
        staged.mkdir(parents=True)
        manifest=(PKG/'SHA256SUMS').read_bytes()
        for row in manifest.decode('ascii').splitlines():
            h,n=row.split('  ')
            chk(Path(n).name==n,'Package file name')
            b=(PKG/n).read_bytes()
            chk(hashlib.sha256(b).hexdigest()==h,'Package mismatch '+n)
            (staged/n).write_bytes(b)
            chk(digest(staged/n)==h,'Staging mismatch '+n)
        (staged/'SHA256SUMS').write_bytes(manifest)
        PKG=staged
        shutil.copyfile(PKG/'SHA256SUMS',OUT/'package.sha256')
        STATE['manifest']=digest(PKG/'SHA256SUMS')
        geo=geo_module()
        ok=stage('environment',environment)
        ann=stage('annotation',annotation)
        if ok and ann and stage('GEO_check',check_inputs) and stage('prepare_CEL',extract):
            key=geo.sha((STATE['manifest']+json.dumps(STATE['runtime'])+STATE['Rscript_sha256']+digest(OUT/'session_R.txt')).encode())[:20]
            CACHE=WORK/('cache_'+key)
            CACHE.mkdir(exist_ok=True)
            first=stage('Cook_refits',cook)
            second=stage('MAS5_refits',mas)
            third=first and stage('label_interventions',interventions)
            checked=third and second and stage('independent_checks',independent_check)
            STATE['status']='PASS' if checked else 'REVIEW'
    except KeyboardInterrupt:
        STATE['status']='INTERRUPTED'
    except Exception:
        (OUT/'startup_error.txt').write_text(scrub(traceback.format_exc())[-2500:])
    STATE['finished_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    (OUT/'summary.json').write_text(json.dumps(STATE,indent=2))
    (OUT/'report.sha256').write_text(''.join(digest(p)+'  '+p.name+'\n' for p in sorted(OUT.iterdir())))
    with zipfile.ZipFile(dest,'x',compression=8) as z:
        for f in sorted(OUT.iterdir()):z.write(f,f.name)
    say('Replay',STATE['status'])
    say('RESULT:',dest)
    return int(STATE['status']!='PASS')
if __name__=='__main__':sys.exit(start())
