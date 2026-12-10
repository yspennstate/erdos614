"""Check the local lemma behind 'bipartite F_5-free graphs have (1+o(1))(n/2)^{3/2} edges'.
Lemma: in a bipartite graph with no 7-vertex subgraph of min degree >= 2, for every vertex a the sets
C_ab = N(a) & N(b) with |C_ab| >= 2 (b on a's side) have size <= 4 and pairwise union <= 3 (if there are two or more).
Test: greedy random F_5-free bipartite graphs on 7+7 and 8+8 vertices (add an edge only if no 7-set gets min degree 2).
Negative control: the 7-vertex config (a; b, c; 2+2 common neighbours) must be detected as containing a member."""
import itertools, random

def has_member(adj, verts, m=7):
    vs = sorted(verts)
    for S in itertools.combinations(vs, m):
        Ss = set(S)
        if all(len(adj[v] & Ss) >= 2 for v in S):
            return True
    return False

def lemma_ok(adj, side):
    for a in side:
        sets = [adj[a] & adj[b] for b in side if b != a and len(adj[a] & adj[b]) >= 2]
        if any(len(s) > 4 for s in sets):
            return False, ("size", a)
        if len(sets) >= 2 and any(len(s | t) > 3 for s, t in itertools.combinations(sets, 2)):
            return False, ("union", a)
    return True, None

random.seed(614)
# negative control: a=0,b=1,c=2 ; Y = 10,11 (common a,b), 12,13 (common a,c)
adj = {v: set() for v in [0, 1, 2, 10, 11, 12, 13]}
for x, y in [(0, 10), (1, 10), (0, 11), (1, 11), (0, 12), (2, 12), (0, 13), (2, 13)]:
    adj[x].add(y); adj[y].add(x)
print("negative control detected:", has_member(adj, adj.keys()))
results = []
for (h, trials) in [(7, 6), (8, 3)]:
    for t in range(trials):
        X = list(range(h)); Y = list(range(100, 100 + h))
        adj = {v: set() for v in X + Y}
        cand = [(x, y) for x in X for y in Y]; random.shuffle(cand)
        for x, y in cand:
            adj[x].add(y); adj[y].add(x)
            # only 7-sets containing both x and y can be new members
            rest = [v for v in X + Y if v not in (x, y)]
            bad = False
            for S in itertools.combinations(rest, 5):
                Ss = set(S) | {x, y}
                if all(len(adj[v] & Ss) >= 2 for v in Ss):
                    bad = True; break
            if bad:
                adj[x].discard(y); adj[y].discard(x)
        e = sum(len(adj[x]) for x in X)
        c4pairs = sum(1 for a, b in itertools.combinations(X, 2) if len(adj[a] & adj[b]) >= 2)
        okX, wX = lemma_ok(adj, X); okY, wY = lemma_ok(adj, Y)
        free = not has_member(adj, X + Y)
        results.append((h, t, e, c4pairs, free, okX, okY))
        print("h", h, "trial", t, "edges", e, "pairs with codeg>=2", c4pairs, "F5-free", free, "lemma X", okX, wX, "Y", okY, wY)
print("all lemma checks pass:", all(r[4] and r[5] and r[6] for r in results))
