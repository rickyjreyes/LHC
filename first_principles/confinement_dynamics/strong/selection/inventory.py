"""Run with the Mass checkout at f967cbef as argv[1], or a flat receipt directory."""
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
base = root / 'validation/scale_winding_mass'
h = .3627705683884937
names = (['n13','n17','n23','A1_control_n16'] +
         [f'A4_{family}_n{n}' for family in ('M18000','m1100','m925')
          for n in (12,16,20)] + [f'window_M18000_n{n}' for n in (15,17,19)])
print('family,lambda0,lambda1,max_res,phase,wave,cut0,cut1,neg0,neg1,radial_schur0,radial_schur1')
for name in names:
    neutral = name.startswith('n')
    sub = ('physical_closure/results' if neutral else
           'stable_hierarchy/window_results' if name.startswith('window')
           else 'stable_hierarchy/results')
    rows = []
    stationary = True
    for i in range(2):
        filename = f'{name}_g{i}.json'
        path = (base/sub if base.exists() else root) / filename
        v = json.loads(path.read_text())
        assert v['grid'] == i and v.get('b',.1) == .1
        sectors, high = v['sectors'], v['high']
        assert high['lower'] > 1e-5 and high['min_a'] >= 1 and high['t'] > 1
        assert {s['l'] for s in sectors} == set(range(high['cut']))
        if neutral:
            assert {(s['l'],s['parity']) for s in sectors} == {
                (l,p) for l in range(high['cut']) for p in (-1,1)}
        neg = '+'.join(str(s['l']) for s in sectors if s['status']=='negative') or '-'
        schur = ''
        if not neutral:
            stationary &= (v["res"]<=1e-5 and v["edge"]<=1e-3 and
                           v["virial"]["relative_residual"]<=.01)
            a, = [s['upper'] for s in sectors if s['l']==0 and s['part']=='real']
            assert a['shift']==.0002 and a['negative']==0 and a['schur']>0
            schur = '%.6g' % a['schur']
        rows.append((v['nu']+h, v['res'], high['cut'], neg, schur))
    lam, res, cuts, negs, schurs = zip(*rows)
    if neutral:
        assert max(map(abs,lam)) < 1e-7
        phase = wave = 'static-target'
    else:
        assert lam[0]*lam[1]>0 and min(map(abs,lam)) > max(res)
        phase = 'relative'
        wave = 'relative' if min(lam)>0 else 'excluded'
    if not stationary:
        phase = wave = 'unresolved'
    print(name,*('%.9g'%x for x in lam),'%.3g'%max(res),phase,wave,*cuts,*negs,*schurs,sep=',')
