"""Reproduce the strict R=6 infeasibility for h3 zzzpzz (theta4=50.5), then shrink the lazy deletion cuts
to a minimal infeasible subset (deletion filter) and describe the sets."""
import json, sys
import numpy as np

import adversary as A
thb = float(sys.argv[1]) if len(sys.argv) > 1 else 50.5
case = A.load_case('m5-h3-zzzpzz')
th = [0, 0, 0, thb, 0, 0]
names, pos, dist, adj, conf, nfix, pts = A.build(case, th, 6)
M = A.Master(case, names, pos, dist, adj, conf, nfix, 6)
base = len(M.rows)
cuts = []
for it in range(200):
    st, pres = M.solve(120)
    if st != 'ok':
        break
    found, best = A.separate(adj, M.inner, pres)
    if not found:
        print('survivor'); sys.exit()
    for S in found:
        M.add_cut(S); cuts.append(S)
print(f'theta {thb}: infeasible after {it} rounds, {len(cuts)} cuts')
keep = list(range(len(cuts)))
rows0 = M.rows[:base]
def feas(idx):
    M.rows = rows0 + [M.rows_cut[i] for i in idx]
    return M.solve(120)[0] == 'ok'
M.rows_cut = [None] * len(cuts)
allrows = M.rows
for i in range(len(cuts)):
    M.rows_cut[i] = allrows[base + i]
for i in list(keep):
    trial = [k for k in keep if k != i]
    if not feas(trial):
        keep = trial
print('minimal infeasible cut subset:', len(keep))
p4 = pts['p4']
out = []
for k in keep:
    S = cuts[k]
    need = (14 * len(S)) // 5 + 1
    desc = [(names[v], round(abs(pos[v] - p4), 2), round(dist[v], 2)) for v in S]
    print(f'  |S|={len(S)} need |N|>={need}:', desc)
    out.append({'S': [names[v] for v in S], 'need': need,
                'pos': [[names[v], round(pos[v].real, 4), round(pos[v].imag, 4)] for v in S]})
json.dump({'theta4': thb, 'rounds': it, 'cuts': len(cuts), 'minimal': out},
          open(A.ROOT / 'results' / f'2e_iis_th{str(thb).replace(".", "p")}.json', 'w'), indent=1)
