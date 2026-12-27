from pathlib import Path
import shutil,os
os.chdir(Path(__file__).resolve().parent)
d=Path('inc');d.mkdir(exist_ok=True)
for p in Path('../../rev2/isolated').glob('*.hpp'):shutil.copyfile(p,d/p.name)
p=d/'dense_core.hpp';s=p.read_text();anchor='inline bool inactive_or_repeated(const Vec& s, const Vec& p) {'
assert anchor in s
p.write_text(s.replace(anchor,anchor+'\n    if(std::getenv("REPLAY_DENSE")) return true;'))
s=Path('../ledger/transport.cpp').read_text()
s=s.replace('n,probe,delta','n,lowP,lowQ,probe,delta').replace("<<n<<','<<probe(w)","<<n<<','<<count_if(plan.P.begin(),plan.P.end(),[](const Block&b){return b.k>0;})<<','<<count_if(plan.Q.begin(),plan.Q.end(),[](const Block&b){return b.k>0;})<<','<<probe(w)")
s=s.replace('  dump(Q);','''  if(n==200){
   ofstream g("state.bin",ios::binary);
   for(const Vec*a:{&w.s,&w.U,&w.V})g.write((char*)a->data(),8*a->size());
  }
  dump(Q);''')
assert 'count_if(' in s and 'state.bin' in s
Path('counter.cpp').write_text(s)
s=Path('../ledger/split.py').read_text().split("prs=rd(")[0]
s=s.replace("ref={int(t['n']):t for t in rd('../../rev2/analysis/local.csv') if t['case']=='Craw'}","ref={int(t['n']):t for t in rd('trace.csv')}").replace("['delta','omega','r','e']","['delta','w','r','e']").replace("assert set((rows[-1]['i'],rows[-1]['j']))=={2,114}","assert len(rows)==168")
Path('replay.py').write_text(s+'\nnp.savez("last.npz",**allC)\n')
p=d/'core.hpp'
anchor='build(l,s,p,rho,z,nt,1e-16,128,false,false)'
assert anchor in p.read_text()
p.write_text(p.read_text().replace(anchor,'build(l,s,p,rho,z,nt,1e-16,(std::getenv("UNCOMPRESSED")?256:128),false,false)'))
