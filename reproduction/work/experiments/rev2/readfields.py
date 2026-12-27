from pathlib import Path
import csv, numpy as np
root=Path(__file__).resolve().parent
v=root/'analysis'
r=list(csv.DictReader(open(v/'switch.csv')))
def stats(a):return np.min(a),np.median(a),np.max(a)
z=lambda x:np.array([float(t[x]) for t in r])
for sl in (slice(0,8),slice(8,None)):
 print('p0 rel',stats(abs(z('p0')/z('d')-1)[sl]),'d/v',stats((z('d')/z('v'))[sl]),'p/(2c)',stats((z('p')/(2*z('c')))[sl]),'bound/d',stats((z('rad')/z('d'))[sl]),'Kappa',stats(z('kappa')[sl]))
print("identity max",abs(z("p")**2/(2*z("c")**2+2*z("a")**2)-1).max())
assert len(r)==15 and np.allclose(z('p')**2,2*z('c')**2+2*z('a')**2,rtol=1e-12,atol=0)
assert np.all(abs(z('d')-z('p0'))<=z('rad'))
print('switch',[(x['case'],x['n'])for x in r])
grams=[]
for file in ('c1','cf'):
 M=np.fromfile(v/(file+'.bin'),'<f8').reshape(200,200)
 assert np.array_equal(M,M.T)
 row,col=np.unravel_index(abs(M).argmax(),M.shape)
 grams.append(dict(method='plain' if file=='c1' else 'forced',n=200,gram_fro=np.linalg.norm(M),
                   tail10_squared=np.sum(M**2)-np.sum(M[:-10,:-10]**2),
                   maximum=abs(M[row,col]),row=row+1,column=col+1))
 print(file,np.linalg.norm(M),stats(abs(M)),np.unravel_index(abs(M).argmax(),M.shape),np.sum(M[-10:,:]**2)/np.sum(M**2),1-np.sum(M[:-10,:-10]**2)/np.sum(M**2),np.sum((M[0]**2+M[:,0]**2))/np.sum(M**2))
fields=[]
for n in (540,544):
 X,Y,O,B,T=np.fromfile(v/('f%d.bin'%n),'<f8').reshape(5,2,30,71)
 assert np.array_equal(np.fromfile(root/'../paper/extension.bin','<f8').reshape(640,2,30,71)[n-1],X)
 norm=np.linalg.norm
 fields.append(dict(n=n,input_norm=norm(X),residual_norm=norm(X-Y),batch6_norm=norm(B),
                    difference_norm=norm(Y-B),relative_residual=norm(X-Y)/norm(X),
                    relative_batch_difference=norm(Y-B)/norm(B)))
 print(n,'v',*[stats(Z[1]) for Z in (X,Y,X-Y)],'norm rel all, v, six residual,energy ratio',norm(Y-B)/norm(B),norm(Y[1]-B[1])/norm(B[1]),norm(X-Y)/norm(X),norm(X[1]-Y[1])/norm(X[1]),norm(O-T)/norm(T),norm(X-Y),'map',np.max(abs(Y[1]-B[1])),np.max(abs(Y-B)))
for filename,rows in [('fields.csv',fields),('gram.csv',grams)]:
 with (v/filename).open('w',newline='') as stream:
  writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
  writer.writeheader()
  writer.writerows(rows)
