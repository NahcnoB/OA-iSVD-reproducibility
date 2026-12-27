"""Run in a fresh working directory with prepared inputs and references."""
from pathlib import Path
import csv,datetime as dt,gzip,hashlib,io,math,os,random,subprocess as sp,time,json,sys
here=Path(__file__).resolve().parent
os.chdir(here)
def timestamp():return dt.datetime.now().astimezone().isoformat(timespec='milliseconds')
def event(*args):
    line=timestamp()+' '+' '.join(map(str,args))
    print(line,flush=True)
    with open('events.log','a')as f:print(line,file=f)
def read(p):
    with open(p,newline='')as f:return list(csv.DictReader(f))
def record(path,rows):
    a=Path(path)
    with a.open('a',newline='')as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        if f.tell()==0:w.writeheader()
        w.writerows(rows)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
assert not any(Path(x).exists() for x in ('times.csv','attempts.csv','raw','events.log','orders.csv','accuracy.csv'))
Path('raw').mkdir()
event('Preflight')
methods=['plain','qr']
pairs=[methods,methods[::-1]]*10
random.Random(2612262333).shuffle(pairs)
record('orders.csv',[dict(rep=i,first=x[0],second=x[1]) for i,x in enumerate(pairs,1)])
periods=[1,2,4,3,2,3,1,4]
emit=[32+j for j in range(1,481) if ((j-1)%60+1)%periods[(j-1)//60]==0]
assert len(emit)==250 and emit[-1]==512
cross=Path('../../cross')
assert digest(cross/'inputs/P.bin')=='029689a4e906d2661f69d5ae9211f38c06a5ba4741d7374eaf5cf5a9ed17ac92'
assert (cross/'inputs/P.bin').stat().st_size==4260*512*8
for n in emit:assert (cross/f'refs/P/{n}.bin').stat().st_size==(n+6*4260)*8
original={int(r['n']):r for r in read(Path('../../paper/verification/cross_audit.csv')) if r['case']=='P1' and r['key']=='plain'}
limits={'x':1.e-12,'u':1.e-11,'v':1.e-11,'s':1.e-10,'top':1.e-11}
assert list(original)==emit
assert all(0<=float(r[k])<=v for r in original.values() for k,v in limits.items())
def signature(r):return [(x['j'],x['n'],x['q'],x['emit'],x['path'],x['probe'])for x in r]
expected={}
def run(key,mode,rep,pos):
    for trial in range(1,201):
        label=f'{mode}_{rep:02d}_{key}_{trial:03d}'
        t=timestamp()
        p=sp.run(['./bench',key,mode],stdout=sp.PIPE,stderr=sp.PIPE,text=True)
        t1=timestamp()
        (Path('raw')/(label+'.csv.gz')).write_bytes(gzip.compress(p.stdout.encode(),compresslevel=2,mtime=0))
        if p.returncode not in (0,76):raise RuntimeError((label,p.returncode,p.stderr))
        hdr='pid qos user user_P system system_P instructions instructions_P cycles cycles_P'.split()
        nums=list(map(int,p.stderr.strip().split(',')));assert len(nums)==10
        pc=nums[2::2]==nums[3::2]
        assert nums[2]>0 and nums[6]>0 and nums[8]>0
        r=list(csv.DictReader(io.StringIO(p.stdout)))
        assert len(r)==(80 if mode=='warm' else 480)
        assert all((x['pcore']=='1')==pc and x['key']==key and int(x['j'])==j and int(x['n'])==32+j and int(x['q'])==periods[(j-1)//60] and int(x['emit'])==(j+32 in emit) for j,x in enumerate(r,1))
        assert abs(math.fsum(float(x['step'])for x in r)-float(r[0]['wall']))<1e-9
        if mode!='audit':assert signature(r)==expected[key][:len(r)]
        a=dict(label=label,mode=mode,rep=rep,position=pos,key=key,trial=trial,rc=p.returncode,pcore=int(pc),wall=r[0]['wall'],cpu=r[0]['cpu'],**dict(zip(hdr[1:],nums[1:])))
        record('attempts.csv',[a])
        if mode!='audit':
            assert pc==(p.returncode==0)
            if not pc:continue
        return a,r
    raise RuntimeError('P-counter gate repeatedly failed')
for key in methods:
    a,r=run(key,'audit',0,0)
    expected[key]=signature(r)
    requests=[x for x in r if x['emit']=='1']
    assert [int(x['n'])for x in requests]==emit
    assert all(0<=float(x[k])<=v for x in requests for k,v in limits.items())
    if key=='plain':
        assert all((x['path'],x['probe'])==(original[int(x['n'])]['path'],original[int(x['n'])]['probe']) for x in requests)
        assert all(float(x[k])==float(original[int(x['n'])][k]) for x in requests for k in limits)
    record('accuracy.csv',[{k:x[k] for k in ['key','j','n','q','path','probe',*limits]}for x in requests])
    event('Audit pass',key,len(requests),{k:max(float(x[k])for x in requests) for k in limits})
for key in methods:run(key,'warm',0,0)
event('Both warm-ups completed. Start timed pairs.')
for rep,order in enumerate(pairs,1):
    for pos,key in enumerate(order,1):
        a,r=run(key,'time',rep,pos)
        record('times.csv',[a])
        event('Accepted',rep,key,a['wall'],'attempt',a['trial'])
event('Finished 20 pairs')
