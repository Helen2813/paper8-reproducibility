"""Independent offline numerical checks of reference tables or observed results."""
import csv,hashlib,itertools,math,sys,statistics,collections
from pathlib import Path
HERE=Path(__file__).resolve().parent
def check(ok,name):
    if not ok:raise ValueError(name)
def read(p):
    with p.open(encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))
def index(rr,keys):
    a={tuple(r[k] for k in keys.split()):r for r in rr}
    check(len(rr)==len(a),'duplicate '+keys)
    return a
def checksum():
    for s in (HERE/'SHA256SUMS').read_text().splitlines():
        h,n=s.split('  ')
        check(hashlib.sha256((HERE/n).read_bytes()).hexdigest()==h,n)
def audit(out=None):
    checksum()
    samples={i[0]:v for i,v in index(read(HERE/'samples.tsv'),'GSM').items()}
    case={i:int(x['Cook_case']) for i,x in samples.items() if x['Cook_split']=='TEST37'}
    tr={i for i,x in samples.items() if x['Cook_split']=='TRAIN179'}
    check(len(samples)==254 and len(case)==37 and sum(case.values())==21 and len(tr)==179,'roles')
    for key,n,m in [('CEL_sha256',26,26),('intensity_sha256',41,34)]:
        def shared(a,b):return {i for i in a if any(samples[i][key]==samples[j][key] for j in b)}
        check(len(shared(tr,case))==n and len(shared(case,tr))==m,key)
    pairs={(i,j) for i,j in itertools.combinations(sorted(samples),2) if samples[i]['intensity_sha256']==samples[j]['intensity_sha256']}
    observed=read(out/'recomputed_pairs.tsv' if out else HERE/'pairs.tsv')
    check(len(pairs)==len(observed)==48 and pairs=={tuple(sorted((x['GSM_A'],x['GSM_B']))) for x in observed},'pairs')
    for x in observed:
        a,b=samples[x['GSM_A']],samples[x['GSM_B']]
        check((x['evidence']=='identical_file')==(a['CEL_sha256']==b['CEL_sha256']),'pair evidence')
    check(sum(n==3 for n in collections.Counter(s['intensity_sha256'] for s in samples.values()).values())==7,'triples')
    summary=index(read(HERE/'expected_metrics.tsv'),'method train panel arm reference config')
    check(len(summary)==54,'metrics count')
    baseline={}
    for method,group,val,n in [('cook','train_n arm ref_batch configuration','decision',38),('mas','train panel config','score',16)]:
        expect=index(read(HERE/('expected_'+method+'.tsv')),group+' gsm')
        source=out/('cook_scores.tsv' if method=='cook' else 'single_scores.tsv') if out else None
        data=index(read(source),group+' gsm') if source else expect
        keys={i[:-1] for i in data}
        check(len(keys)==n and set(data)==set(expect)=={k+(g,) for k in keys for g in case},method+' coverage')
        for k in keys:
            p=[];neg=[]
            for g,y in case.items():
                x=data[k+(g,)];s=float(x[val]);t=float(expect[k+(g,)][val])
                check(int(x['truth'])==y and abs(s-t)<=1e-6 and (s>=0)==(t>=0),'prediction '+g)
                (p if y else neg).append(s)
                if method=='cook' and k[1]=='OUTCOME' and k[3]=='archived':baseline[k[0]+'_'+k[2],g]=s
            tp=sum(s>=0 for s in p);tn=sum(s<0 for s in neg)
            auc=sum((i>j)+0.5*(i==j) for i in p for j in neg)/336
            ba=(tp/21+tn/16)/2
            spec=(method,k[0],'core270',*k[1:]) if method=='cook' else (method,k[0],k[1],'MAS5','NA',k[2])
            ref=summary[spec]
            check([int(ref[x]) for x in ('TP','FN','TN','FP')]==[tp,21-tp,tn,16-tn] and abs(auc-float(ref['AUC']))<1e-10 and abs(ba-float(ref['BA']))<1e-10,str(spec))
    if out:
        rows=read(out/'isolation.tsv')
        check(set(index(rows,'train panel config'))==set(itertools.product(['138','133'],['core270','all990'],['transferred','fixed'])),'isolation roster')
        check(all(float(r['flip_and_reorder_maxerr'])==0 and float(r['batch_single_maxerr'])<1e-10 for r in rows),'isolation')
        controls=read(out/'MAS5_controls.tsv')
        check(len(controls)==4 and all(int(i['probe_count'])==54675 and float(i['max_abs_log2_error'])<1e-8 for i in controls),'MAS5 controls')
    ref=index(read(HERE/'expected_interventions.tsv'),'layout target affected')
    attempts=index(read(out/'interventions.tsv'),'layout target affected') if out else ref
    layouts=['179_1','153_1','153_3','138_3']
    check(set(attempts)==set(ref)==set(itertools.product(layouts,case,case)),'flip coverage')
    report=[]
    for layout in layouts:
        toward=switched=other=0
        shifts=[];mx=0
        sd=statistics.stdev(baseline[layout,g] for g in case)
        for i,j in itertools.product(case,case):
            k=(layout,i,j);a=attempts[k];b=ref[k]
            for key in ('baseline','after'):
                v,w=float(a[key]),float(b[key])
                check(abs(v-w)<=1e-6 and (v>=0)==(w>=0),'flip '+str(k))
                mx=max(mx,abs(v-w))
            before=float(a['baseline']);after=float(a['after'])
            check(abs(before-baseline[layout,j])<=1e-6,'baseline agreement '+str(k))
            changed=(before>=0)!=(after>=0)
            if i==j:
                val=(1-2*case[i])*(after-before)/sd
                toward+=val>0;switched+=changed;shifts.append(val)
            else:other+=changed
        report.append((layout,toward,switched,other,statistics.median(shifts),mx))
    print('layout, toward substituted label, target switches, other switches, median directed SD, max error')
    for x in report:print(*x)
    print('PASS:', 'computed outputs' if out else 'bundled reference tables only', '| 48 pairs, 54 fits, 1998 scores, 5476 intervention comparisons')
if __name__=='__main__':audit(Path(sys.argv[1]) if len(sys.argv)==2 else None)
