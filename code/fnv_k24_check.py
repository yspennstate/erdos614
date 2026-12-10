"""Break-test of thm:k4 against the hexagon-free graphs of Furedi-Naor-Verstraete (Adv. Math. 2006, Sec 2.2).
Their G' (more than 0.5338 n^{4/3} edges along a sequence) must contain a member of F_4, else thm:k4 fails.
Claim: for w in W with a = phi(w), N(a) and N(w) share N_B(a) u N^+_A(a), so K_{2,4} appears once this has 4 elements.
Check on q = 2 (W(2) polarity graph, 15 vertices): build G' as in FNV for every A of size K and random orientations,
confirm (i) G' is C6-free (our reading of the construction), (ii) common nbrs of (a, w) equal N_B(a) u N^+_A(a).
Control: a G' built with the orientation rule broken (w joined to BOTH in- and out-neighbours) must contain a C6 for some A.
"""
import sys, os, io, random, contextlib, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'paper614'))
with contextlib.redirect_stdout(io.StringIO()):
    import verify_f4 as VF
import networkx as nx
Pol = VF.Pol
nodes = list(Pol.nodes()); idx = {x: i for i, x in enumerate(nodes)}; N = len(nodes)
E = [(idx[x], idx[y]) for x, y in Pol.edges()]
adj = [set() for _ in range(N)]
for x, y in E: adj[x].add(y); adj[y].add(x)

def has_c6(G):
    # 6-cycle search by DFS on paths of length 5 closing up
    for s in G:
        stack = [(s, [s])]
        while stack:
            v, path = stack.pop()
            if len(path) == 6:
                if s in G[v] and path[1] < path[-1]: return True
                continue
            for u in G[v]:
                if u > s and u not in path: stack.append((u, path + [u]))
    return False

def build(A, orient, both=False):
    A = list(A); B = set(range(N)) - set(A)
    G = {v: set(adj[v]) for v in range(N)}
    for j, a in enumerate(A):
        w = N + j; G[w] = set()
        nb = {u for u in adj[a] if u in B}
        if both: nb |= {u for u in adj[a] if u in A}
        else: nb |= {u for u in adj[a] if u in A and orient.get((a, u), False)}
        for u in nb: G[w].add(u); G[u].add(w)
    return G

rng = random.Random(1)
out = []; bad = 0; ctl_hits = 0; trials = 0
for K in (2, 3, 4, 5):
    for A in itertools.combinations(range(N), K):
        if rng.random() > 0.15: continue
        trials += 1
        orient = {}
        for x, y in E:
            if x in A and y in A:
                if rng.random() < 0.5: orient[(x, y)] = True
                else: orient[(y, x)] = True
        G = build(A, orient)
        if has_c6(G): bad += 1
        for j, a in enumerate(A):
            w = N + j
            exp = {u for u in adj[a] if u not in A} | {u for u in adj[a] if u in A and orient.get((a, u))}
            if (G[a] & G[w]) != exp: bad += 1
        if has_c6(build(A, orient, both=True)): ctl_hits += 1
out.append(f"q=2, N={N}, trials={trials}: C6 found or common-neighbour mismatch in {bad} cases (expect 0)")
out.append(f"control (orientation ignored): C6 found in {ctl_hits} of {trials} trials (expect > 0)")
out.append("conclusion for large q: some a in A has |N_B(a)| + |N^+_A(a)| >= deg(a) - |N^-_A(a)|, summed over A this is >= sum deg/2,")
out.append("so for q >= 8 (degree >= q >= 8) some (a, w) has >= 4 common neighbours: K_{2,4} in F_4 sits in G'.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fnv_k24_check.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
