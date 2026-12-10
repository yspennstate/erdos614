"""Checks for the k=4 open-question paragraph of erdos614.tex.
(1) Every bipartite graph on 6 vertices with minimum degree >= 2 contains C6 or K_{2,4}.
    Negative control: K_{3,3} minus a perfect matching is C6 itself (must be found), and a min-deg-2
    non-bipartite 6-vertex graph (two triangles) contains neither (shows the detector can say no).
(2) FNV Section 2.1 glued graph from the symplectic quadrangle W(q), q = 2, 3: girth of H is 8,
    the glued graph H^sigma has no C6, contains K_{2,q+1}, and has 2(q+1)(q^3+q^2+q+1) edges.
"""
import itertools
import networkx as nx
from networkx.algorithms import isomorphism as iso

C6 = nx.cycle_graph(6)
K24 = nx.complete_bipartite_graph(2, 4)


def has_sub(G, F):
    return iso.GraphMatcher(G, F).subgraph_is_monomorphic()


# (1)
pairs = list(itertools.combinations(range(6), 2))
seen = 0
bad = 0
for mask in range(1 << 15):
    E = [pairs[i] for i in range(15) if mask >> i & 1]
    G = nx.Graph(); G.add_nodes_from(range(6)); G.add_edges_from(E)
    if min(d for _, d in G.degree()) < 2 or not nx.is_bipartite(G):
        continue
    seen += 1
    if not (has_sub(G, C6) or has_sub(G, K24)):
        bad += 1
print(f"(1) labelled bipartite min-deg-2 graphs on 6 vertices: {seen}, without C6 and K24: {bad}")
T = nx.Graph([(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)])
print("    control C6 found in K33-minus-PM:", has_sub(nx.cycle_graph(6), C6),
      "| two triangles contain neither:", not has_sub(T, C6) and not has_sub(T, K24))
assert bad == 0 and seen > 0


# (2)
def wq(q):
    F = range(q)
    pts = []
    for v in itertools.product(F, repeat=4):
        if any(v):
            # normalise: first nonzero coordinate = 1
            i = next(j for j in range(4) if v[j])
            inv = pow(v[i], q - 2, q)
            w = tuple(x * inv % q for x in v)
            if w not in pts:
                pts.append(w)
    def form(x, y):  # symplectic form x0y1 - x1y0 + x2y3 - x3y2
        return (x[0]*y[1] - x[1]*y[0] + x[2]*y[3] - x[3]*y[2]) % q
    lines = set()
    for a, b in itertools.combinations(pts, 2):
        if form(a, b) == 0:
            span = set()
            for s, t in itertools.product(F, repeat=2):
                if s or t:
                    v = tuple((s*a[k] + t*b[k]) % q for k in range(4))
                    i = next(j for j in range(4) if v[j]); inv = pow(v[i], q - 2, q)
                    span.add(tuple(x * inv % q for x in v))
            lines.add(frozenset(span))
    H = nx.Graph()
    for L in lines:
        for p in L:
            H.add_edge(('P', p), ('L', L))
    return H, pts, lines


for q in (2, 3):
    H, pts, lines = wq(q)
    n_side = q**3 + q**2 + q + 1
    assert len(pts) == n_side and len(lines) == n_side, (len(pts), len(lines))
    g = nx.girth(H)
    # glue: R = points, L = lines, L' = copies of lines (sigma = identity)
    Hs = H.copy()
    for L in lines:
        for p in L:
            Hs.add_edge(('P', p), ('L2', L))
    e = Hs.number_of_edges()
    c6 = has_sub(Hs, C6)
    L0 = next(iter(lines))
    common = len(set(Hs[('L', L0)]) & set(Hs[('L2', L0)]))
    k2 = has_sub(Hs, nx.complete_bipartite_graph(2, q + 1))
    print(f"(2) q={q}: |R|=|L|={n_side}, girth(H)={g}, edges(H^s)={e} (formula {2*(q+1)*n_side}), "
          f"C6 in H^s: {c6}, common nbrs of a line and its copy: {common}, K_(2,{q+1}) in H^s: {k2}")
    assert g == 8 and e == 2*(q+1)*n_side and not c6 and common == q + 1 and k2
    # positive control on the same scale: a third copy of the lines must create C6
    H3 = Hs.copy()
    for L in lines:
        for p in L:
            H3.add_edge(('P', p), ('L3', L))
    c6_3 = has_sub(H3, C6)
    print(f"    control q={q}: three copies of the lines contain C6: {c6_3}")
    assert c6_3


# (3) graphs with no C3, C4: every 6-vertex min-deg-2 one contains C6
C3, C4 = nx.cycle_graph(3), nx.cycle_graph(4)
seen3 = bad3 = 0
for mask in range(1 << 15):
    E = [pairs[i] for i in range(15) if mask >> i & 1]
    G = nx.Graph(); G.add_nodes_from(range(6)); G.add_edges_from(E)
    if min(d for _, d in G.degree()) < 2 or has_sub(G, C3) or has_sub(G, C4):
        continue
    seen3 += 1
    if not has_sub(G, C6):
        bad3 += 1
print(f"(3) labelled 6-vertex min-deg-2 graphs with no C3, C4: {seen3}, without C6: {bad3}")
assert seen3 > 0 and bad3 == 0


# (4) polarity graph of W(2): involutory automorphism of the incidence graph swapping the parts
def f4_free(G):
    """True iff no 6 vertices induce a graph of minimum degree >= 2."""
    V = list(G)
    adj = {v: set(G[v]) for v in V}
    for S in itertools.combinations(V, 6):
        s = set(S)
        if all(len(adj[v] & s) >= 2 for v in S):
            return False
    return True


H, pts, lines = wq(2)
sigma = None
for m in iso.GraphMatcher(H, H).isomorphisms_iter():
    if all(m[v][0] == 'L' for v in H if v[0] == 'P') and all(m[m[v]] == v for v in H):
        sigma = m
        break
assert sigma is not None
P = [v for v in H if v[0] == 'P']
Pol = nx.Graph(); Pol.add_nodes_from(P)
absolute = 0
for x in P:
    for y in P:
        if x != y and H.has_edge(x, sigma[y]):
            Pol.add_edge(x, y)
    absolute += H.has_edge(x, sigma[x])
n = Pol.number_of_nodes(); e = Pol.number_of_edges()
print(f"(4) W(2) polarity graph: n={n}, e={e}, absolute points={absolute}, (n*3-abs)/2={(n*3-absolute)//2}, "
      f"girth={nx.girth(Pol)}, C6: {has_sub(Pol, C6)}, F4-free: {f4_free(Pol)}, "
      f"e/n^(4/3)={e/n**(4/3):.3f} (2^(-4/3)={2**(-4/3):.3f})")
assert e == (3*n - absolute)//2 and not has_sub(Pol, C3) and not has_sub(Pol, C4) and not has_sub(Pol, C6) and f4_free(Pol)
pet = nx.petersen_graph()
print(f"    controls: Petersen (has C6) F4-free: {f4_free(pet)}; incidence graph of W(2) F4-free: {f4_free(H)}")
assert not f4_free(pet) and f4_free(H)
print("ALL PASS")
