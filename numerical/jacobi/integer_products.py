import numpy as np
def chunks(A,bits,width=19):
 # Exact signed base-2^19 digits. A is already an integer object array.
 m=(1<<width)-1; s=np.sign(A)
 B=abs(A)
 parts=[]
 for k in range(0,bits,width):
  parts.append(np.ascontiguousarray((B&m)*s,dtype='d'))
  B=B>>width
 assert not B.any()
 return parts
def integer_gemm(A,B):
 # Each BLAS dot is exact since all products and sums are integers below 2^53.
 assert A[0].shape[1]*((1<<19)-1)**2 < 2**53
 acc=None
 for i,a in enumerate(A):
  for j,b in enumerate(B):
   z=a@b
   assert np.all(z==np.rint(z))
   v=z.astype('int64').astype(object) << (19*(i+j))
   if acc is None:acc=v
   else:acc+=v
 return acc
