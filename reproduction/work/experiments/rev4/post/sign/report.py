from pathlib import Path
import csv,numpy as np,json,os
os.chdir(Path(__file__).resolve().parent.parent)
rows=list(csv.DictReader(open('sign/details.csv')))
assert len(rows)==96
a={(z['case'],z['n'],z['key']):z for z in csv.DictReader(open('verification/check.csv'))if z['q']=='4' and z['emit']=='1'}
for r in rows:
 for k in 'RO':
  ref=a[r['case'],r['n'],k]
  assert r['proof_'+k]==ref['probe']
  assert r['x_'+k]==ref['x']
print('All 192 output fingerprints and R3-style reconstruction errors reproduced')
d={}
for c in 'PV':
 sub=[z for z in rows if z['case']==c]
 assert [int(z['n']) for z in sub]==list(range(324,513,4))
 v=lambda key:np.array([float(z[key]) for z in sub])
 diff=v('cos')-v('threshold')
 diff_meas=v('x_O')/v('x_R')-1
 diff_split=v('ratio_measured')-1
 d[c]={}
 def describe(key,A):
  vals=[float(y) for y in np.quantile(A,[0.,.5,1.])]
  d[c][key]=vals
  print(c,key,' '.join(f'{y:.6g}'for y in vals))
 for key in ['cos','threshold','ratio_ideal','ratio_measured','relative_remainder','sign_margin','shift','gram']:
  describe(key,v(key))
 describe('sign_margin_minus_remainder',v('sign_margin')-v('relative_remainder'))
 describe('delta',v('delta_over_scale'))
 describe('cos_minus_threshold',diff)
 describe('ratio_R3',diff_meas+1)
 describe('relative_change_in_R_from_split',v('split_R')/v('x_R')-1)
 describe('relative_change_in_O_from_split',v('split_O')/v('x_O')-1)
 describe('squared_norm_identity_residual',np.abs(v('ratio_ideal')**2-1-v('delta_over_scale')))
 for key,x in [('agrees_R3',np.sign(diff)==np.sign(diff_meas)),('agrees_split',np.sign(diff)==np.sign(diff_split)),('positive_margin',v('sign_margin')>v('relative_remainder')),('improves',diff<0)]:
  d[c][key]=int(x.sum());print(c,key,x.sum())
 assert max(np.abs(v('ratio_ideal')**2-1-v('delta_over_scale')))<2e-11
 assert np.all(abs(diff_split+1-v('ratio_ideal'))<=v('relative_remainder')+1e-13)
Path('sign/results.json').write_text(json.dumps(d,indent=2))
