import json
from pathlib import Path

results = json.loads(Path('results.json').read_text())
for power in (False, True):
    if power:
        rows = [(f"A {v['A']}    phase {i%4}π/2", v['power'])
                for i,v in enumerate(results['pooled6']['injections'])]
        name, title = 'power', 'Injected log odds  |  rejection fraction'
    else:
        rows = [(k,v['T']) for k,v in results.items()]
        name, title = 'controls', 'Conditional likelihood ratio  |  2 quadratures'
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="680" height="{80+40*len(rows)}">',
           '<rect width="100%" height="100%" fill="#f5f8fc"/>',
           '<g font-family="sans-serif" font-size="16" fill="#142c44">',
           f'<text x="20" y="34" font-weight="bold">{title}</text>']
    for j,(label,value) in enumerate(rows):
        y = 60+j*40
        length = 370*value/(1 if power else 120)
        color = '#ad4325' if label=='control6' else '#097775'
        svg.extend([f'<text x="20" y="{y+16}">{label}</text>',
                    f'<rect x="200" y="{y}" width="370" height="20" fill="#dde6ef"/>',
                    f'<rect x="200" y="{y}" width="{length}" height="20" fill="{color}"/>',
                    f'<text x="585" y="{y+16}">{value:.4f}</text>'])
    Path(name+'.svg').write_text('\n'.join(svg+['</g></svg>'])+'\n')
