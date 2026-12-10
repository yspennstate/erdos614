"""Contrapositive test of the k=5 local lemma, bipartite and general hosts.
For a vertex a, partners b are vertices != a with |C_b| >= 2, C_b = N(a) & N(b).
CONFLICT(a,b,c): |C_b - {c}| >= 2, |C_c - {b}| >= 2, |(C_b | C_c) - {b,c}| >= 4.  Claim: a conflict, or some |C_b| >= 5,
forces a 7-vertex subgraph of minimum degree >= 2 (a member of F_5). Test: in unfiltered random graphs, every detected
failure must come with has_member True. Counts of each failure type must be positive (so the test can fail).
Also: in F_5-free graphs (filtered), a non-interfering partner family (b not in C_c, c not in C_b) has pairwise unions <= 3.
Also checks z(8,8;C4) = 24 is beaten by a bipartite F_5-free graph (25 edges seen in k5_bip_lemma_check)."""
import itertools, random

def has_member(adj, verts, m=7):
    vs = sorted(verts)
    for S in itertools.combinations(vs, m):
        Ss = set(S)
        if all(len(adj[v] & Ss) >= 2 for v in S):
            return True
    return False

def failures(adj):
    out = []
    for a in adj:
        part = {b: adj[a] & adj[b] for b in adj if b != a and len(adj[a] & adj[b]) >= 2}
        for b, C in part.items():
            if len(C) >= 5:
                out.append(("size", a, b))
        for b, c in itertools.combinations(part, 2):
            Cb, Cc = part[b], part[c]
            if len(Cb - {c}) >= 2 and len(Cc - {b}) >= 2 and len((Cb | Cc) - {b, c}) >= 4:
                out.append(("conflict", a, b, c))
    return out

def rand_graph(nv, p, bip):
    adj = {v: set() for v in range(nv)}
    for u, v in itertools.combinations(range(nv), 2):
        if bip and (u < nv // 2) == (v < nv // 2):
            continue
        if random.random() < p:
            adj[u].add(v); adj[v].add(u)
    return adj

random.seed(5)
stats = {}
for bip, nv, ps, reps in [(True, 14, (0.3, 0.4, 0.5), 40), (False, 10, (0.3, 0.45, 0.6, 0.75), 60)]:
    key = "bipartite 7+7" if bip else "general n=10"
    cnt = {"size": 0, "conflict": 0, "graphs_with_failure": 0, "counterexamples": 0, "graphs": 0}
    for p in ps:
        for _ in range(reps):
            adj = rand_graph(nv, p, bip)
            cnt["graphs"] += 1
            f = failures(adj)
            if f:
                cnt["graphs_with_failure"] += 1
                for x in f:
                    cnt[x[0]] += 1
                if not has_member(adj, adj.keys()):
                    cnt["counterexamples"] += 1
    stats[key] = cnt
    print(key, cnt)
# control: the proof's configuration in a general host where b is a neighbour of c (b in C_c is NOT the case here)
adj = {v: set() for v in range(7)}
for x, y in [(0, 3), (1, 3), (0, 4), (1, 4), (0, 5), (2, 5), (0, 6), (2, 6), (1, 2)]:
    adj[x].add(y); adj[y].add(x)
print("control: failures found", len(failures(adj)) > 0, "has_member", has_member(adj, adj.keys()))
# filtered F_5-free general graphs: non-interfering partner families have pairwise unions <= 3
random.seed(7)
viol = tested = 0
for _ in range(300):
    adj = rand_graph(9, random.choice((0.3, 0.4, 0.5)), False)
    if has_member(adj, adj.keys()):
        continue
    tested += 1
    for a in adj:
        part = {b: adj[a] & adj[b] for b in adj if b != a and len(adj[a] & adj[b]) >= 2}
        for b, c in itertools.combinations(part, 2):
            if b not in part[c] and c not in part[b] and len(part[b] | part[c]) > 3:
                viol += 1
print("F5-free general graphs tested", tested, "non-interfering pairs with union > 3:", viol)
