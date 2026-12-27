from pathlib import Path
import csv,statistics as st,json
def claims():
    def rows(name):
        with open(name) as f:return list(csv.DictReader(f))
    data=json.load(open('precision/results.json'))
    b,r,c=(data['modes'][m] for m in ('base','round','carry'))
    for a,m in zip([b,r,c],['base','round','carry']):
        v=rows('precision/'+m+'_trace.csv')
        assert a['B_Z_unchanged'] and sum(float(t['delta'])>1e-11 for t in v)==a['gram_failures']==len(v)==168
        assert float(v[-1]['delta'])==a['gram_final']
    elapsed=rows('precision/times.csv')
    assert len(elapsed)==40 and all(t['p_only']=='1' for t in elapsed)
    def times(m):
        return [float(t['wall_s']) for t in elapsed if t['mode']==m]
    raw=times('base');high=times('carry'); ratios=[y/x for x,y in zip(raw,high)]
    for i,t in enumerate(elapsed):assert int(t['pair'])==i//2 and int(t['position'])==i%2 and (t['mode']=='base')==((i//2)%2==i%2)
    for s,m in zip([raw,high],['base','carry']):
        assert abs(st.mean(s)-data['timing']['all'][m+'_mean_s'])<1e-14
    v=rows('ranktest/rank_curve.csv')
    assert len(v)==800
    for m in ['batch','OA','H','forced_R']:
        a=[t for t in v if t['method']==m]
        assert [int(t['r']) for t in a]==list(range(1,201))
        for k in ('res_direct','res_dual'):
            ranks=[next(i for i,t in enumerate(a,1) if float(t[k])<=s)for s in (.1,.01,.001,.0001)]
            assert ranks==[5,9,15,20]
    err=max(float(t['map_direct'])for t in v if t['method']=='forced_R' and int(t['r'])<=20)
    assert err<5.e-10
    convert=lambda x:x['direct_map_rel']
    return dict(d0u=1e6*convert(b),d1u=1e6*convert(r),d2ten=1e7*convert(c),improve=convert(b)/convert(c),remain=100*convert(c)/convert(b),
        subtract=100*data['archived_frozen_J_residual'],gramB=b['gram_final']*1e8,gramC=c['gram_final']*1e8,
        tbase=st.mean(raw),tcarry=st.mean(high),loC=min(ratios),hiC=max(ratios),znano=b['Z_map_rel']*1.e9,
        nrA=ranks[0],nrB=ranks[1],nrC=ranks[2],nrD=ranks[3])
