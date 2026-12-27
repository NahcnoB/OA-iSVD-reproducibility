from pathlib import Path
import numpy as np, scipy.linalg as la, os,csv
os.chdir(Path(__file__).resolve().parent)
norm=np.linalg.norm
tab=[]
for c in 'PV':
 x,y=np.split(np.fromfile('../../rev3/data/'+c+'.bin','<f8').reshape(512,-1).T,2)
 for n in (324,512):
  X=x[:,:n];Y=y[:,:n]
  ws={};sv={}
  for d in ('gesdd','gesvd'):
   _,sv[d],w=la.svd(X,full_matrices=False,lapack_driver=d)
   ws[d]=w.T
  for d in 'HRNZ':
   ws[d]=np.fromfile(f'raw/{c}{d}{n}W','<f8').reshape(n,n).T
   sv[d]=np.fromfile(f'raw/{c}{d}{n}S','<f8')
  for level in [.9,.99]:
   ranks={1+np.searchsorted(np.cumsum(s*s)/np.dot(s,s),level)for s in sv.values()}
   assert len(ranks)==1
   r=int(next(iter(ranks)))
   # Accuracy check for the same projector and input in the same storage order.
   fits={}
   for d,W in ws.items():
    Wr=np.asfortranarray(W[:,:r])
    fits[d]=(Y@Wr)@Wr.T
   diff=lambda a,b:norm(fits[a]-fits[b])/norm(Y)
   row=dict(field=c,n=n,level=level,r=r,br=diff('gesdd','gesvd'),pair=diff('R','N'),pair_over_batch_difference=diff('R','N')/diff('gesdd','gesvd'),r_ref=diff('R','gesdd'),n_ref=diff('N','gesdd'),fitR=norm(Y-fits['R'])/norm(Y),fitN=norm(Y-fits['N'])/norm(Y))
   tab.append(row);print(c,n,r,*[f'{v:.4g}'for v in list(row.values())[4:]])
with open('driver.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=tab[0]);w.writeheader();w.writerows(tab)
