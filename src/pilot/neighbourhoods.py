"""Vertex-neighbourhood types in penny graphs.

A vertex of degree d has d unit neighbours with angular gaps >= 60 degrees. A gap equals 60
exactly iff the two neighbours are adjacent (a unit triangle). Types are cyclic tight/loose gap
patterns up to rotation and reflection. A pattern with T tight and L loose gaps is realizable
iff 60T + 60L < 360 when L >= 1, or T = 6 (the hexagon); boundary vertices also record which gap
faces the outer face (that gap is loose and > 180 degrees if the vertex is a convex corner).
"""
from itertools import product

def canon(p):
    n = len(p); rots = [p[i:] + p[:i] for i in range(n)]
    rots += [tuple(reversed(r)) for r in rots]
    return min(rots)

for d in range(1, 7):
    types = set()
    for p in product("TL", repeat=d):
        T, L = p.count("T"), p.count("L")
        if (L >= 1 and 60 * d < 360) or (L == 0 and d == 6):
            types.add(canon(p))
    print(f"degree {d}: {len(types)} types: {' '.join(''.join(t) for t in sorted(types))}")
