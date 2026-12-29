import numpy as np,csv
z=list(csv.DictReader(open('data/reorder.csv')))
result=[]
b,a,h=(np.array([[float(row[f'{i}_{m}']) for row in z] for i in range(8)]) for m in ['batch','OA','H'])
for i in range(8):
 result.append(dict(seed=1226+i,OA_lt_batch=sum(a[i]<b[i]),H_lt_batch=sum(h[i]<b[i]),OA_lt_H=sum(a[i]<h[i]),median_batch_over_OA=np.median(b[i]/a[i]),median_batch_over_H=np.median(b[i]/h[i]),median_H_over_OA=np.median(h[i]/a[i]),batch_peak=b[i].argmax()+1,OA_peak=a[i].argmax()+1,H_peak=h[i].argmax()+1))
with open('order_summary.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
print(open('order_summary.csv').read())
for v in [a<b,h<b,a<h]:
 print('total',v.sum(),'n always',sum(v.all(0)),'n never',sum(~v.any(0)),'r128,200',v[:,[127,199]].sum(0))
for r in (127,199):
 print(r+1,'best',np.bincount(np.argmin([b[:,r],a[:,r],h[:,r]],axis=0),minlength=3),'E ranges',[(min(t[:,r]),max(t[:,r])) for t in (b,a,h)])
