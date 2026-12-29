from control import svd,np
for key in ('OA','H'):
 q=np.fromfile(key+'_basis.bin','<f8').reshape(200,5700).T
 z=np.fromfile(key+'_coordinates.bin','<f8').reshape(200,200).T
 y,s,w=svd(z)
 with open(key+'_redone.bin','wb') as f:
  for t in (s,(q@y).T,w.T): np.ascontiguousarray(t,dtype='<f8').tofile(f)
