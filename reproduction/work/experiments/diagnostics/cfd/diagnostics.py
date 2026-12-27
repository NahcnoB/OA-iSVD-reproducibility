"""Simulated wake diagnostic. The supplied matrices are never altered."""
from compute import *
h={} 
for name in ('oa','forced'):
 h[name]=np.load('../../../../publicplots/data/gram.npz')[name]
def plane(a):return a.reshape(2,50,57)
def cube(X):return X.T.reshape(-1,2,50,57)
def scalar(a):return a.reshape(50,57)
P0=P-P.mean(axis=0)
Pc=P0-P0.mean(axis=1,keepdims=True)
j=113
result={}
fields={'x':gx,'y':gy,'t':t,'raw':cube(X),'j':np.int64(j+1),'p_raw':P.T.reshape(200,50,57),'p_fluct':Pc.T.reshape(200,50,57),
 'mode_labels':np.array([1,2,3,4,5,6,j+1]),'methods':np.array(methods)}
rows=[]
for met in methods:
 s,U,W=load(met);sgn=np.sign((U*U0).sum(0));U=U*sgn;W=W*sgn
 G=W.T@W-np.eye(M)
 if met in h:
  Gd=h[met]*sgn[:,None]*sgn[None,:]
  assert norm(G-Gd)<2e-14
  G=Gd
 Xf=(U*s)@W.T
 X6=(U[:,:6]*s[:6])@W[:,:6].T
 Xref=(U0[:,:6]*s0[:6])@W0[:,:6].T
 Uback=X@W/s
 Einh=U@((s[:,None]*G)/s[None,:])
 Wdual=np.linalg.solve(W.T,np.eye(M))
 Udual=X@Wdual/s
 Eback=Uback-U
 ELEAK=Einh
 Eth=Eback-Einh
 Erec=(X-Xf)@W/s
 err_d=norm(Erec-Eth)
 val=dict(kappa=s[0]/s[-1],ev=norm(G),ex=norm(Xf-X)/norm(X),eu=norm(U.T@U-np.eye(M)),
   e6rel_full=norm(X6-Xref)/norm(X),e6rel_ref=norm(X6-Xref)/norm(Xref),last6=norm(X6[:,-1]-Xref[:,-1])/norm(Xref[:,-1]),
   e6rel_trunc=norm(X6-X)/norm(X),energy_modes_123=sum(s[:3]**2)/sum(s**2),energy_modes_6=sum(s[:6]**2)/sum(s**2),
   e_back_head6=max(vec(Eback)[:6]),e_back_peak=max(vec(Eback)),j_peak=int(1+np.argmax(vec(Eback))),
   e_back_median=np.median(vec(Eback)),e_back_114=vec(Eback)[j],e_leak_114=vec(ELEAK)[j],e_residual_114=vec(Eth)[j],
   e_dual_114=vec(Udual-U)[j],e_dual_max=max(vec(Udual-U)),
   e_back_ref_114=vec(Uback-U0)[j],e_Uref_114=vec(U-U0)[j],e_Vref_114=vec(W-W0)[j],
   e_leak_1_114=s[0]*G[0,j]/s[j],e_leak_2_114=s[1]*G[1,j]/s[j],
   leakage_pair_fraction=sum((s[:2]*G[:2,j])**2)/sum((s*G[:,j])**2),
   mode114_energy_frac=s[j]**2/sum(s**2),
   raw_ortho_mass=norm(ELEAK*s)/norm(X),backproj_total_mass=norm(Eback*s)/norm(X),
   last_reconstruction_err=norm(Xf[:,-1]-X[:,-1])/norm(X[:,-1]),
   backproj114_mass=vec(Eback)[j]*s[j]/norm(X))
 plt=np.r_[0:6,j]
 fields.update({met+'_W':W,met+'_s':s,met+'_Uk':cube(U[:,plt]),met+'_V6':cube(X6),met+'_last_full':plane(Xf[:,-1]),
    met+'_G':G,met+'_back114':plane(Uback[:,j]),met+'_dual114':plane(Udual[:,j]),met+'_U114':plane(U[:,j]),
    met+'_E114':plane(Eback[:,j]),met+'_dualE114':plane((Udual-U)[:,j]),met+'_error_per_mode':vec(Eback),met+'_leak_per_mode':vec(ELEAK),
    met+'_component_1':plane(U[:,0]*s[0]*G[0,j]/s[j]),met+'_component_2':plane(U[:,1]*s[1]*G[1,j]/s[j])})
 for srcname,Pmat in [('raw',P),('gauge',P0),('fluct',Pc)]:
  Craw=Pmat@W/s; Cdual=Pmat@Wdual/s; Cref=Pmat@W0/s0
  val.update({srcname+'_p_114_rel':norm(Craw[:,j]-Cref[:,j])/norm(Cref[:,j]),srcname+'_p_114_dual_rel':norm(Cdual[:,j]-Cref[:,j])/norm(Cref[:,j]),
    srcname+'_p_114_rel_energy':norm(Cref[:,j]*s0[j])**2/norm(Pmat)**2,srcname+'_p_114_norm':norm(Cref[:,j]),
    srcname+'_p_full_err':norm((Craw*s)@W.T-Pmat)/norm(Pmat),srcname+'_p_dual_err':norm((Cdual*s)@W.T-Pmat)/norm(Pmat),
    srcname+'_p6_dev':norm((Craw[:,:6]*s[:6])@W[:,:6].T-(Cref[:,:6]*s0[:6])@W0[:,:6].T)/norm(Pmat)})
  fields[met+'_'+srcname+'_p114']=scalar(Craw[:,j])
  fields[met+'_'+srcname+'_pdual114']=scalar(Cdual[:,j])
 result[met]=val
 for k in range(200):
  rows.append(dict(method=met,j=k+1,sigma=s[k],energy=s[k]**2/sum(s**2),back=vec(Eback)[k],leak=vec(ELEAK)[k],
    dual=vec(Udual-U)[k],ref=vec(U-U0)[k],p_fluct_ref=vec(Craw-Cref)[k]/vec(Cref)[k],p_fluct_dual=vec(Cdual-Cref)[k]/vec(Cref)[k]))
np.savez_compressed('wake.npz',**fields)
Path('metrics.json').write_text(json.dumps(result,indent=2)+'\n')
with open('per_mode.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('oa,forced,explicit,batch')
for k in result['oa']:
 print(k,*['%.6g'%result[m][k] for m in ('oa','forced','explicit','batch')])
