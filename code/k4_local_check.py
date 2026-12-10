"""Check the local facts (A)-(D) of k4_upper.md on random maximal F_4-free graphs (small n, seconds of CPU).
F_4-free <=> no 6-set induces min degree >= 2. Negative control: same counters on random graphs WITHOUT the
F_4 constraint must show violations (so the counters can fail)."""
import itertools, random, sys

def f4_ok_after_adding(adj, u, v, n):
    # does adding uv create a 6-set (containing u,v) inducing min degree >= 2?
    others = [w for w in range(n) if w != u and w != v]
    for rest in itertools.combinations(others, 4):
        S = (u, v) + rest
        ok = True
        for x in S:
            c = 0
            for y in S:
                if y != x and (y in adj[x] or (x == u and y == v) or (x == v and y == u)):
                    c += 1
            if c < 2:
                ok = False; break
        if ok:
            return False
    return True

def stats(adj, n):
    codeg = max((len(adj[x] & adj[y]) for x in range(n) for y in range(x+1, n)), default=0)
    tris = [t for t in itertools.combinations(range(n), 3) if t[1] in adj[t[0]] and t[2] in adj[t[0]] and t[2] in adj[t[1]]]
    disj = any(not (set(s) & set(t)) for s, t in itertools.combinations(tris, 2))
    c4e = 0
    for a in range(n):
        for b in adj[a]:
            cnt = sum(1 for x in adj[b] - {a} for y in adj[a] - {b} if x != y and y in adj[x])
            c4e = max(c4e, cnt)
    p3 = 0
    for u in range(n):
        for v in range(n):
            if u == v: continue
            cnt = sum(1 for a in adj[u] if a != v for b in adj[a] if b != u and b != v and v in adj[b])
            p3 = max(p3, cnt)
    return codeg, len(tris), disj, c4e, p3

def run(n, seed, constrained):
    rnd = random.Random(seed)
    adj = [set() for _ in range(n)]
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)]
    rnd.shuffle(pairs)
    target = None if constrained else int(0.25 * len(pairs))
    added = 0
    for u, v in pairs:
        if constrained and not f4_ok_after_adding(adj, u, v, n):
            continue
        adj[u].add(v); adj[v].add(u); added += 1
        if target and added >= target: break
    e = sum(len(a) for a in adj) // 2
    return e, stats(adj, n)

if __name__ == '__main__':
    out = []
    bad = 0
    for n, seed in [(12, 1), (14, 2), (16, 3), (16, 4), (18, 5)]:
        e, (cd, nt, disj, c4e, p3) = run(n, seed, True)
        viol = cd > 3 or disj or c4e > 6 or p3 > 6
        bad += viol
        out.append(f"F4-free n={n} seed={seed} e={e} maxcodeg={cd} tri={nt} disjoint_tri={disj} maxC4perEdge={c4e} maxP3={p3} {'VIOLATION' if viol else 'ok'}")
    for n, seed in [(16, 7), (18, 8)]:
        e, (cd, nt, disj, c4e, p3) = run(n, seed, False)
        viol = cd > 3 or disj or c4e > 6 or p3 > 6
        out.append(f"CONTROL (unconstrained) n={n} e={e} maxcodeg={cd} tri={nt} disjoint_tri={disj} maxC4perEdge={c4e} maxP3={p3} {'violates as expected' if viol else 'CONTROL DID NOT FAIL'}")
    out.append('ALL PASS' if bad == 0 else f'{bad} VIOLATIONS')
    print('\n'.join(out))
