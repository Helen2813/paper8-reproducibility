#!/usr/bin/env python3
"""Paper 8. Recompute CEL checksums, ordered intensity digests and pair crosswalk from five local GEO downloads."""
import os,re,sys,tarfile,io,hashlib,gzip,collections,struct,json,secrets,csv,platform
from pathlib import Path
def sha(b):return hashlib.sha256(b).hexdigest()
ROOT=Path(__file__).resolve().parent
def records(filename):
    with (ROOT/filename).open() as f:return list(csv.DictReader(f,delimiter='\t'))
samples=records('samples.tsv')
CEL={r['GSM']:[r['series'],r['CEL_sha256'],r['intensity_sha256']] for r in samples}
FORMATS={r['GSM']:r['CEL_format'] for r in samples}
GEO={r['filename']:r['sha256'] for r in records('input_manifest.tsv') if r['filename'].startswith('GSE')}
def text_cel(b):
    start=b.index(b'[INTENSITY]')
    fields={}
    for k in (b'Rows',b'Cols'):
        hit=re.search(rb'(?im)^'+k+rb'\s*=\s*(\d+)',b[:start])
        fields[k]=int(hit[1])
    nr,nc=fields[b'Rows'],fields[b'Cols']
    a=b.index(b'CellHeader=',start)
    j=b.index(b'\n',a)
    check(b[a:j].split(b'=',1)[1].upper().split()==[b'X',b'Y',b'MEAN',b'STDV',b'NPIXELS'],'text columns')
    k=b.find(b'[',j)
    raw=b[j:k if k>=0 else len(b)].strip()
    t=np.fromstring(raw,sep=' ',dtype='float64').reshape((-1,5))
    check(t.shape[0]==nr*nc,'text cell count')
    x=t[:,0].astype('int64'); y=t[:,1].astype('int64')
    check(((t[:,0]==x)&(t[:,1]==y)&(x>=0)&(x<nc)&(y>=0)&(y<nr)).all(),'text coordinates')
    seq=y*nc+x
    check((np.bincount(seq,minlength=nr*nc)==1).all(),'text cell coverage')
    v=np.empty(nr*nc,'<f4')
    v[seq]=t[:,2]
    return v,''
def xda_cel(b):
    magic,version,nr,nc,n=struct.unpack_from('<5i',b)
    check((magic,version)==(64,4) and nr*nc==n,'XDA dimensions')
    at=20
    for _ in range(3):
        size=struct.unpack_from('<i',b,at)[0]
        check(0<=size<=len(b)-at-4,'XDA string')
        at+=4+size
    margin,outliers,masked,sub=struct.unpack_from('<iIIi',b,at)
    at+=16
    check(at+n*10+4*(outliers+masked)<=len(b),'XDA truncated')
    t=np.frombuffer(b,dtype=[('intensity','<f4'),('sd','<f4'),('pixels','<i2')],count=n,offset=at)
    return t['intensity'].copy(),''
def calvin_cel(b):
    f=io.BytesIO(b)
    def u():
        return struct.unpack('>I',f.read(4))[0]
    def bounded(n):
        check(n<1000000,'Calvin header size')
        return n
    def wide():
        return f.read(2*bounded(u())).decode('utf-16-be').rstrip('\x00')
    def blob():
        return f.read(bounded(u()))
    dat=set()
    def params():
        for _ in range(bounded(u())):
            key=wide().lower()
            val=blob()
            kind=wide().lower()
            if key=='affymetrix-dat-header':
                enc='utf-16-be' if kind=='text/plain' else 'ascii'
                try:
                    v=val.decode(enc).rstrip('\x00').strip().encode('ascii')
                    if len(v)>20:
                        dat.add(sha(v))
                except UnicodeError:
                    pass
    def generic(level):
        check(level<20,'Calvin parent nesting')
        blob(); blob(); wide(); wide(); params()
        for _ in range(bounded(u())):
            generic(level+1)
    check(f.read(2)==b'\x3b\x01','Calvin magic')
    groups=bounded(u()); group=u()
    try:
        generic(0)
    except Exception:
        dat.clear()
    hit=[]
    for _ in range(groups):
        f.seek(group)
        group=u(); nxt=u(); count=bounded(u()); wide()
        for _ in range(count):
            f.seek(nxt)
            offset=u(); nxt=u(); name=wide()
            params()
            cols=[(wide(),f.read(1)[0],u()) for k in range(bounded(u()))]
            n=u()
            if name.lower()=='intensity':
                check(len(cols)==1 and cols[0][1:]==(6,4),'Calvin intensity layout')
                hit.append(np.frombuffer(b,dtype='>f4',count=n,offset=offset).astype('<f4'))
    check(len(hit)==1,'Calvin missing or multiple intensity sets')
    return hit[0],next(iter(dat)) if len(dat)==1 else ''
def check(ok,msg):
    if not ok:raise ValueError(msg)
def fp(p):
    with open(p,'rb') as f:
        d=hashlib.sha256()
        for b in iter(lambda:f.read(1024**2),b''):d.update(b)
    return d.hexdigest()
def atom(p,b):
    part=p.with_name(p.name+'.tmp.'+secrets.token_hex(4))
    with part.open('xb') as f:f.write(b)
    part.replace(p)
def process_geo(source,out):
    import numpy
    global np
    np=numpy
    import itertools
    out.mkdir(parents=True,exist_ok=True)
    cache=out/'verified'
    cache.mkdir(exist_ok=True)
    obs={};ver=fp(Path(__file__))
    for name,h in sorted(GEO.items()):
        p=source/name
        check(not p.is_symlink() and p.is_file() and fp(p)==h,'GEO input missing or changed '+name)
        if not name.endswith('_RAW.tar'):continue
        series=name.split('_')[0]
        needed={g for g in CEL if CEL[g][0]==series}
        seen=set()
        print('CEL',series,len(needed),flush=True)
        with tarfile.open(p,'r:') as a:
            for item in a:
                if not item.isfile() or not re.search(r'\.cel(?:\.gz)?$',item.name,re.I):continue
                ids=re.findall('GSM[0-9]+',Path(item.name).name.upper())
                check(len(ids)==1 and ids[0] in needed and ids[0] not in seen,'GSM set')
                g=ids[0];seen.add(g)
                rec=cache/(g+'.json')
                if rec.is_file():
                    try:
                        row=json.loads(rec.read_text())
                        if row[:6]==[ver,np.__version__,h,g,CEL[g][1],CEL[g][2]]:
                            obs[g]=row[4:6];continue
                    except Exception:pass
                check(0<item.size<160*1024**2,'CEL size')
                with a.extractfile(item) as fi:raw=fi.read()
                if item.name.lower().endswith('.gz'):raw=gzip.decompress(raw)
                ch=sha(raw)
                check(ch==CEL[g][1],'CEL checksum '+g)
                v,_={'text':text_cel,'XDA':xda_cel,'Calvin':calvin_cel}[FORMATS[g]](raw)
                check(len(v)==(732**2 if series=='GSE25628' else 1164**2) and np.isfinite(v).all() and v.max()>v.min()>=0,'CEL dimensions '+g)
                vh=sha(v.astype('<f4',copy=False).tobytes())
                check(vh==CEL[g][2],'CEL intensities '+g)
                obs[g]=[ch,vh]
                atom(rec,json.dumps([ver,np.__version__,h,g,ch,vh]).encode())
                del raw,v
        check(needed==seen,'GSM roster '+series)
    check(set(obs)==set(CEL),'coverage')
    pairs=[];groups=collections.defaultdict(list)
    for g in sorted(obs):groups[obs[g][1]].append(g)
    for vh,ids in groups.items():
        for i,j in itertools.combinations(ids,2):
            pairs.append([i,CEL[i][0],j,CEL[j][0],obs[i][0],obs[j][0],vh,'identical_file' if obs[i][0]==obs[j][0] else 'identical_intensities'])
    cases={i for r in pairs for i in (r[0],r[2]) if CEL[i][0]=='GSE6364'}
    check((len(obs),len(pairs),sum(t[-1]=='identical_file' for t in pairs),sum(len(v)==3 for v in groups.values()),len(cases))==(254,48,26,7,34),'pair counts')
    atom(out/'recomputed_pairs.tsv',tsv('GSM_A series_A GSM_B series_B SHA256_A SHA256_B intensity_sha256 evidence',pairs).encode())
    atom(out/'recomputed_254.tsv',tsv('GSM series CEL_sha256 intensity_sha256',[(g,CEL[g][0],*obs[g]) for g in sorted(obs)]).encode())
    atom(out/'geo.json',json.dumps(dict(status='PASS',python=platform.python_version(),numpy=np.__version__,arrays=len(obs),pairs=len(pairs),file_pairs=26,triplets=7,covered_tests=len(cases)),indent=2).encode())
def tsv(cols,rows):
    s=io.StringIO();w=csv.writer(s,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(rows);return s.getvalue()
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('Usage: python3 geo_check.py <GEO_directory> <new_output_directory>')
    process_geo(Path(sys.argv[1]),Path(sys.argv[2]))
