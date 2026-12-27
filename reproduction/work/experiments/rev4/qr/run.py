from pathlib import Path
import csv,datetime as dt,gzip,hashlib,io,math,os,random,subprocess as sp,time,json,sys,itertools
os.chdir(Path(__file__).resolve().parent)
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

assert not Path("raw").exists()
Path("raw").mkdir()
limits={'x':1.e-12,'u':1.e-11,'v':1.e-11,'s':1.e-10,'top':1.e-11}
methods=['plain','qr','monitor']
orders=[(q,p)for q in (4,60) for p in itertools.permutations(methods)for _ in range(4)]
random.Random(2612270834).shuffle(orders)
record('orders.csv',[dict(q=q,i=i,first=x,second=y,third=z)for i,(q,(x,y,z))in enumerate(orders,1)])
def setup(q):
 global periods,emit
 os.environ['PERIOD']=str(q)
 periods=[q]*8
 emit=[32+j for j in range(1,481) if j%q==0]
track={}
for q in (4,60):
 setup(q)
 def signature(r):return [(x['j'],x['n'],x['q'],x['emit'],x['path'],x['probe'])for x in r]
 expected={}
 def run(key,mode,rep,pos):
     for trial in range(1,201):
         label=f'q{q}_{mode}_{rep:02d}_{key}_{trial:03d}'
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
         a=dict(q=q,label=label,mode=mode,rep=rep,position=pos,key=key,trial=trial,started=t,finished=t1,rc=p.returncode,pcore=int(pc),wall=r[0]['wall'],cpu=r[0]['cpu'],**dict(zip(hdr,nums)))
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

     if key!='qr':assert max(float(x['s'])for x in r)<=1e-10
     record('audit.csv',r)
     event('Audit pass',q,key,len(requests),max(float(x['s'])for x in r))
 track[q]=expected
for key in methods:run(key,'warm',0,0)
for rep,(q,order) in enumerate(orders,1):
 setup(q);expected=track[q]
 for pos,key in enumerate(order,1):
    a,r=run(key,'time',rep,pos)
    record('times.csv',[a])
    event('Accepted',q,rep,key,a['wall'],'attempt',a['trial'])
event('Finished')
