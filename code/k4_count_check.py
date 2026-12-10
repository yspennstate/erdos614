"""Second check of k4_upper.md (advisor round 9): extremal cases and the counting inequalities.
For each graph: (C) max C4 per edge <= 6, (D) max |P_3(u,v)| <= 6, (E) every pair with >= 2 directed 3-paths has its
paths pairwise sharing an internal vertex AND one end on a C4/triangle whose some vertex is adjacent to the other end,
(B) no two disjoint triangles, counting: #bad <= 8 Delta #C4 + 18 Delta #tri, |P_3| <= (m(m-1)-#bad) + 6 #bad,
|W_3| = |P_3| + 6 #tri >= m d (d-1)^2 (AHL, min degree >= 2 graphs only).
Graphs: K5 (attains 6), greedy F_4-free from a K5 seed, W(2) polarity graph (from paper614/verify_f4.py).
Control: unconstrained random graphs must violate something."""
import itertools, random, sys, os

def f4_ok_after_adding(adj, u, v, n):
    others = [w for w in range(n) if w != u and w != v]
    for rest in itertools.combinations(others, 4):
        S = (u, v) + rest
        if all(sum(1 for y in S if y != x and (y in adj[x] or {x, y} == {u, v})) >= 2 for x in S):
            return False
    return True

def analyse(adj):
    n = len(adj); V = range(n)
    E = [(a, b) for a in V for b in adj[a] if a < b]
    m = n; e = len(E)
    Delta = max(len(a) for a in adj); dmin = min(len(a) for a in adj)
    tris = [t for t in itertools.combinations(V, 3) if t[1] in adj[t[0]] and t[2] in adj[t[0]] and t[2] in adj[t[1]]]
    disj = any(not (set(s) & set(t)) for s, t in itertools.combinations(tris, 2))
    c4set = set()
    c4e = 0
    for a, b in E:
        cyc = [(x, y) for x in adj[b] - {a} for y in adj[a] - {b} if x != y and y in adj[x]]
        c4e = max(c4e, len(cyc))
        for x, y in cyc:
            c4set.add(frozenset([frozenset((a, b)), frozenset((b, x)), frozenset((x, y)), frozenset((y, a))]))
    nC4 = len(c4set)
    c4verts = [set().union(*c) for c in c4set]
    trverts = [set(t) for t in tris]
    P3 = 0; bad = 0; maxp = 0; Efail = 0
    for u in V:
        for v in V:
            if u == v: continue
            paths = [(a, b) for a in adj[u] if a != v for b in adj[a] if b != u and b != v and v in adj[b]]
            P3 += len(paths); maxp = max(maxp, len(paths))
            if len(paths) >= 2:
                bad += 1
                ok = all({a, b} & {a2, b2} for (a, b), (a2, b2) in itertools.combinations(paths, 2))
                struct = any((u in Z and any(v in adj[z] or v == z for z in Z)) or
                             (v in Z and any(u in adj[z] or u == z for z in Z)) for Z in c4verts + trverts)
                if not (ok and struct):
                    Efail += 1
    W3 = P3 + 6 * len(tris)
    d = 2 * e / m
    res = dict(n=n, e=e, Delta=Delta, dmin=dmin, tri=len(tris), disjoint_tri=disj, C4=nC4, maxC4perEdge=c4e,
               maxP3=maxp, P3=P3, bad=bad, Efail=Efail)
    viol = []
    if c4e > 6: viol.append('C')
    if maxp > 6: viol.append('D')
    if Efail: viol.append('E')
    if disj: viol.append('B')
    if bad > 8 * Delta * nC4 + 18 * Delta * len(tris): viol.append('badcount')
    if P3 > (m * (m - 1) - bad) + 6 * bad: viol.append('P3count')
    if dmin >= 2 and W3 < m * d * (d - 1) ** 2 - 1e-9: viol.append('AHL')
    res['viol'] = viol
    return res

def greedy(n, seed, seedK5=True):
    rnd = random.Random(seed)
    adj = [set() for _ in range(n)]
    if seedK5:
        for a, b in itertools.combinations(range(5), 2):
            adj[a].add(b); adj[b].add(a)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if j not in adj[i]]
    rnd.shuffle(pairs)
    for u, v in pairs:
        if f4_ok_after_adding(adj, u, v, n):
            adj[u].add(v); adj[v].add(u)
    return adj

def unconstrained(n, seed, p):
    rnd = random.Random(seed)
    adj = [set() for _ in range(n)]
    for i, j in itertools.combinations(range(n), 2):
        if rnd.random() < p:
            adj[i].add(j); adj[j].add(i)
    return adj

if __name__ == '__main__':
    lines = []; nviol = 0
    K5 = [set(range(5)) - {i} for i in range(5)]
    cases = [('K5', K5)] + [(f'greedy_from_K5 n={n} seed={s}', greedy(n, s)) for n, s in [(10, 1), (12, 2), (14, 3), (16, 4)]]
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'paper614'))
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        import verify_f4 as VF
    Pol = VF.Pol; idx = {x: i for i, x in enumerate(Pol.nodes())}
    adjW = [set() for _ in idx]
    for x, y in Pol.edges():
        adjW[idx[x]].add(idx[y]); adjW[idx[y]].add(idx[x])
    cases.append(('W(2) polarity graph', adjW))
    for name, adj in cases:
        r = analyse(adj); nviol += bool(r['viol'])
        lines.append(f"{name}: {r}")
    for n, s, p in [(14, 11, 0.4), (16, 12, 0.35)]:
        r = analyse(unconstrained(n, s, p))
        lines.append(f"CONTROL unconstrained n={n} p={p}: viol={r['viol']} maxC4perEdge={r['maxC4perEdge']} maxP3={r['maxP3']} "
                     f"Efail={r['Efail']} {'violates as expected' if r['viol'] else 'CONTROL DID NOT FAIL'}")
    lines.append('ALL PASS' if nviol == 0 else f'{nviol} GRAPHS WITH VIOLATIONS')
    print('\n'.join(lines))
