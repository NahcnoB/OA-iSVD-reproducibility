"""Usage: python3 compact_audit.py OA_ROOT Reference_Check_EXTRACTED"""
import csv, sys, statistics as st
from pathlib import Path
root=Path(sys.argv[1])/'reproduction/work/experiments'
def read(file):
 return list(csv.DictReader(file.open()))
for label in ['structured','uncompressed','dense']:
 a=read(root/('rev4/kernels/'+label+'_trace.csv'))
 f=[int(r['n']) for r in a if float(r['delta'])>1.e-11]
 print(label,len(a),len(f),'first',min(f),'last defect',a[-1]['delta'])
 assert (len(a),len(f),min(f))==((168,168,33) if label=='dense' else (168,158,43))
b=[r for r in csv.reader((root/'rev2/analysis/counters.csv').open()) if r[2]=='0']
t=read(root/'rev2/analysis/times.csv')
print('Alternatives',len(b),'reject',sum(r[3]=='76' for r in b))
assert len(b)==234 and len(t)==120
d={};i=0
for a in t:
 j=i
 while True:
  r=b[i];i+=1
  assert r[:2]==[a['case'],a['cut']]
  assert r[3] in ('0','76')
  if r[3]=='0':break
 d[a['case'],a['cut'],int(a['rep'])]=(float(a['wall']),i-j)
assert i==len(b)
for alt in ['2','99']:
 for case in ['P1','V1']:
  for cond in ('all','both-first','three-first'):
   sel=[n for n in range(1,21) if cond=='all' or all(d[case,m,n][1]==1 for m in (['2','4','99'] if cond=='three-first' else [alt,'4']))]
   print(alt,case,cond,len(sel),100*(sum(d[case,alt,j][0] for j in sel)/sum(d[case,'4',j][0] for j in sel)-1))
a=[x for x in read(root/'rev4/qr/attempts.csv') if x['mode']=='time']
print('QR',len(a),'reject',sum(x['pcore']=='0' for x in a))
assert len(a)==258 and sum(x['pcore']=='0' for x in a)==114
p=read(root/'rev4/post/verification/attempt.csv')
assert len(p)==320 and all(x['ok']==x['try']=='1' for x in p)
print('H R N O first attempts',len(p),'pass')
s=[r for r in read(Path(sys.argv[2])/'shear/shear_storage/all_angles.csv') if int(r['seed'])]
for rank in [31,199]:
 a=[r for r in s if int(r['rank'])<=rank]
 print('Angles',rank,len(a),max(abs(float(r['lead_deg'])-float(r['direct_lead_deg'])) for r in a))
 print('direct median at',rank,st.median(float(r['direct_lead_deg']) for r in a if int(r['rank'])==rank))
