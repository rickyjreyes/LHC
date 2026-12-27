import json,math,sys
from pathlib import Path
root=Path(__file__).resolve().parent
waves=json.loads((root/'waves.json').read_text())
rings=json.loads((root/'rings.json').read_text())
assert len(waves)==12
for r in waves:
    assert r['plane_error']<1e-5 and max(r['plane_drift'])<1e-5
    assert max(r['drift'])<.001
    if r['N']==12:assert r['alternate']<.001
grid=[]
for a in waves[:4]:
    group=[x for x in waves if (x['r'],x['d'])==(a['r'],a['d'])]
    assert len(group)==3
    for b in group:grid.append(math.dist(a['carrier'],b['carrier']))
assert max(grid)<.001
print('max errors plane, grid, integrator, perturbed drift',max(x['plane_error'] for x in waves),max(grid),max(x.get('alternate',0) for x in waves),max(max(x['drift']) for x in waves))
for s in rings:
    assert s['res']<1e-5 and abs(s['nu']+.3625)<1e-5
    for i in [0,2]:
        a,b=s['rows'][i:i+2]
        assert a['l']==b['l']==2+i//2 and a['omega']>b['omega']>0
    for r in s['rows']:assert abs(r['direct']/r['omega']-1)<1e-7
delta=max(abs(a['omega']/b['omega']-1) for a,b in zip(*[s['rows'] for s in rings]))
assert delta<.03
print('ring max grid relative difference',delta)
for e in (.01,.04):
    exact=math.sqrt(1+e)-1
    assert abs(e/2/exact-1)<.011
    print('envelope',e,exact,e/2,abs(e/2/exact-1))
if len(sys.argv)>1:
    # Original receipts in rickyjreyes/mass at 35daea6, validation/scale_winding_mass/physical_closure/results
    for n in (17,23):
        for j in (0,1):
            a=json.loads((Path(sys.argv[1])/f'n{n}_g{j}.json').read_text())
            B=a['sectors']
            assert a['stability']=='stable_discrete'
            assert all(s['status'] in ('positive','symmetry_band') for s in B)
            assert len(B)==2*a['high']['cut']+2
            print('inherited sector blocks',n,j,len(B),a['high']['cut'])
