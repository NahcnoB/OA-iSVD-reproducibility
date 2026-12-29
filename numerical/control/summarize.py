import csv,numpy as np
v=list(csv.DictReader(open('permutations.csv')))
assert len(v)==24
results=[]
for r in [20,127,128,129,200]:
 names=[x['name']for x in v];labels=['batch','OA','H']
 assert all(names[i]==str(i//3)+'_'+labels[i%3] for i in range(24))
 a=np.array([float(x['e'+str(r)])for x in v]).reshape(8,3)
 msg={'rank':r,'oa_lt_batch':sum(a[:,1]<a[:,0]),'h_lt_batch':sum(a[:,2]<a[:,0]),'oa_lt_h':sum(a[:,1]<a[:,2])}
 for i,name in enumerate(labels):
  msg[name+'_lowest']=int(sum(np.argmin(a,axis=1)==i));msg[name+'_min']=float(a[:,i].min()); msg[name+'_median']=float(np.median(a[:,i])); msg[name+'_max']=float(a[:,i].max())
 print(r,msg['oa_lt_batch'],msg['h_lt_batch'],msg['oa_lt_h'],[msg[k+'_lowest'] for k in labels],np.median(a,axis=0));results.append(msg)
 if r==128:print(a)
with open('permutation_summary.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
