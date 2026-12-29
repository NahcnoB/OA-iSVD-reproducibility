import numpy as np,csv,sys,time
from scipy.linalg import eigh
from pathlib import Path
def inter(a,b):
 x=np.empty((len(a),2*a.shape[1]))
 x[:,::2]=a;x[:,1::2]=b
 return x
def prefix(Y,Z,step,selected):
 # Relative operator norm via largest eigenvalue of Rr (Y^T Y)_r Rr^T.
 G=Y.T@Y; R=np.linalg.qr(Z,mode='r')
 ans={}
 for i in selected:
  j=step*i
  B=R[:j,:j]
  H=B@G[:j,:j]@B.T
  a=eigh(H,subset_by_index=(j-1,j-1),eigvals_only=True,check_finite=False)[0]
  ans[i]=np.sqrt(a)
 return ans
def diff(F0,du,dF,U,selected):
 t=np.linalg.norm(du,axis=0)
 assert np.min(t)>0
 return prefix(inter(F0*t,dF),inter(du/t,U),2,selected)
data=np.load('ref_tmp.npz')
U0,F0=data['U0'],data['F0']
allr=list(range(1,201))
den=prefix(F0,U0,1,allr)
old={}
for row in csv.DictReader(open('../data/comparison.csv')):
 if row['reference']=='hi':old.setdefault(row['method'],{})[int(row['r'])]=float(row['relative'])
case=['batch','oa','H']
out=[];cmp=[]
for name in case:
 d=np.load(name+'_tmp.npz')
 A=diff(F0,d['dU'],d['dF'],d['U'],allr)
 B=diff(F0,d['U']-U0,d['dF'],d['U'],allr)
 print(name,time.ctime(), 'done',flush=True)
 before=old['explicit' if name=='H' else name]
 for i in allr:
  n=A[i]/den[i];b=B[i]/den[i]
  out.append([name,i,n,b,A[i],den[i]])
  if i in before:cmp.append([name,i,before[i],n,b,n/before[i]-1,b/before[i]-1])
with open('audit_all.csv','w') as f:
 w=csv.writer(f);w.writerow(['key','r','refined','prior_rounding','numerator','denominator']);w.writerows(out)
with open('audit_previous.csv','w') as f:
 w=csv.writer(f);w.writerow(['key','r','previous','refined','prior_rounding','relative_change','prior_rounding_change']);w.writerows(cmp)
def stats(i):
 data=np.array([t[i] for t in out]).reshape(3,200)
 print('all-rank error ranges')
 for n,x in zip(case,data):
  print(n,'min',x.min(),x.argmin()+1,'max',x.max(),x.argmax()+1,'median',np.median(x))
 print('best count',np.bincount(np.argmin(data,axis=0)))
 for a,b in [(1,0),(1,2),(2,0)]:
  ratio=data[b]/data[a]
  print(case[a],'best of',case[b],int((ratio>1).sum()),'median ratio',np.median(ratio),'ratio min max',ratio.min(),ratio.argmin()+1,ratio.max(),ratio.argmax()+1)
  print('losers',(np.where(ratio<=1)[0]+1))
 return data
D=stats(2);R=stats(3)
print('change in best',(np.where(D.argmin(0)!=R.argmin(0))[0]+1))
print('changes from rounding')
for r,q in zip(D,R):
 i=np.argmax(abs(r/q-1));print(i+1,r[i]/q[i]-1)
print('mismatch archived previous eight for each method prior rounding',max(abs(row[-1]) for row in cmp))
print('change full precision previous eight for each method',max(abs(row[-2]) for row in cmp))
