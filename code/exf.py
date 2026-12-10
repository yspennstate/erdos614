"""ex(n, F_k): max edges of an n-vertex graph H with no m-vertex subgraph (m=k+2) of min degree >= 2.
Then f(n,k) = C(n,2) - ex(n,F_k) (complement: G[S] has a vertex of degree >= m-2 iff H[S] has a vertex of degree <= 1).

Exact search: every graph on n+1 vertices is a graph on n vertices plus a vertex v of minimum degree.
A graph with E edges on n+1 vertices has delta <= floor(2E/(n+1)), so deleting v leaves >= E - floor(2E/(n+1)) edges.
Given a lower bound T for ex(N), we keep, at each level n, only F-free graphs with >= thr(n) edges, where
thr(N)=T and thr(n)=thr(n+1)-floor(2*thr(n+1)/(n+1)). Isomorphs are merged by WL hash + VF2.
usage: python exf.py k N [T]
"""
import sys, itertools, random
from math import comb
import networkx as nx

def popc(x): return bin(x).count('1')

def has_core_subset(adj, n, m, v):
    """True if some m-set containing v induces min degree >= 2 (adj: list of bitmasks)."""
    others = [u for u in range(n) if u != v]
    nb = adj[v]
    for T in itertools.combinations(others, m - 1):
        S = (1 << v)
        for u in T: S |= 1 << u
        if popc(nb & S) < 2: continue
        ok = True
        for u in T:
            if popc(adj[u] & S) < 2: ok = False; break
        if ok: return True
    return False

def free_all(adj, n, m):
    for S in itertools.combinations(range(n), m):
        mask = 0
        for u in S: mask |= 1 << u
        if all(popc(adj[u] & mask) >= 2 for u in S): return False
    return True

def to_nx(adj, n):
    g = nx.Graph(); g.add_nodes_from(range(n))
    for u in range(n):
        for w in range(u + 1, n):
            if adj[u] >> w & 1: g.add_edge(u, w)
    return g

def greedy_lb(n, m, trials, seed=1):
    rng = random.Random(seed); best = 0; bestadj = None
    pairs = [(u, w) for u in range(n) for w in range(u + 1, n)]
    for _ in range(trials):
        adj = [0] * n; rng.shuffle(pairs); e = 0
        for (u, w) in pairs:
            adj[u] |= 1 << w; adj[w] |= 1 << u
            if n >= m and (has_core_subset(adj, n, m, u)):
                adj[u] &= ~(1 << w); adj[w] &= ~(1 << u)
            else:
                e += 1
        if e > best: best, bestadj = e, adj[:]
    return best, bestadj

def exact(k, N, T):
    m = k + 2
    thr = {N: T}
    for n in range(N - 1, 0, -1):
        thr[n] = max(0, thr[n + 1] - (2 * thr[n + 1]) // (n + 1))
    level = {(): None}  # n=0
    graphs = [[]]
    for n in range(0, N):
        new = {}  # hash -> list of (adj, nxgraph)
        cnt = 0
        for adj in graphs:
            mindeg_old = min((popc(a) for a in adj), default=99)
            e_old = sum(popc(a) for a in adj) // 2
            for nbmask in range(1 << n):
                d = popc(nbmask)
                if e_old + d < thr[n + 1]: continue
                # v must be a minimum-degree vertex of the new graph
                if n > 0 and d > mindeg_old + 1: continue
                newadj = [adj[u] | ((nbmask >> u & 1) << n) for u in range(n)] + [nbmask]
                if any(popc(a) < d for a in newadj[:n]): continue
                if n + 1 >= m and d >= 2 and has_core_subset(newadj, n + 1, m, n): continue
                g = to_nx(newadj, n + 1)
                h = (e_old + d, nx.weisfeiler_lehman_graph_hash(g, iterations=3))
                bucket = new.setdefault(h, [])
                if any(nx.is_isomorphic(g, g2) for (_, g2) in bucket): continue
                bucket.append((newadj, g)); cnt += 1
        graphs = [a for b in new.values() for (a, _) in b]
        emax = max((sum(popc(a) for a in adj) // 2 for adj in graphs), default=None)
        print(f'  level n={n+1} thr={thr[n+1]} kept={len(graphs)} emax={emax}', flush=True)
    best = max(graphs, key=lambda a: sum(popc(x) for x in a)) if graphs else None
    return (sum(popc(x) for x in best) // 2 if best else None), best

if __name__ == '__main__':
    k, N = int(sys.argv[1]), int(sys.argv[2])
    m = k + 2
    if len(sys.argv) > 3: T = int(sys.argv[3])
    else:
        T, _ = greedy_lb(N, m, 300)
    print(f'k={k} N={N} greedy/given lower bound T={T}', flush=True)
    e, adj = exact(k, N, T)
    if e is None:
        print('NO graph >= T found: T was not a lower bound?!')
    else:
        assert free_all(adj, N, m)
        print(f'RESULT k={k} n={N} ex={e} f={comb(N,2)-e} degs={sorted(popc(a) for a in adj)}')
        print('EDGES', [(u, w) for u in range(N) for w in range(u + 1, N) if adj[u] >> w & 1])
