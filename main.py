# Shortest Path Blitz -- exact Dijkstra, one search per distinct source.
# Reads the single case in $MAKEFUN_INPUT_DIR (default /input) and writes
# <id>.out to $MAKEFUN_OUTPUT_DIR (default /output). Standard library only.
import gc
gc.disable()                      # many small lists/ints, no cycles: GC is pure cost
import os
from _heapq import heappush, heappop, heappushpop
from operator import lshift, rshift, or_, and_, add, sub, eq
from itertools import repeat, compress

SH = 15                           # node ids < 2**15 (N <= 25,000)
MASK = (1 << SH) - 1
INF = 1 << 200                    # above any packed key or distance
FEW = 24                          # distinct sources grouped with C-level scans
DIAL_MAXW = 64                    # bucket queue when every weight is this small


_COMMAS = bytes.maketrans(b' \n', b',,')


class _Ctx:
    # the attributes _json.make_scanner reads; int/float select its fast paths
    strict = True
    object_hook = None
    object_pairs_hook = None
    parse_float = float
    parse_int = int
    parse_constant = None
    memo = None


def parse_ints(data):
    """Every decimal int of data (LF-terminated, space-separated), as a list.
    One C pass with the stdlib JSON scanner over "[a,b,...]"; the caller
    checks the count and falls back to map(int, split) if anything is off."""
    try:
        from _json import make_scanner
        buf = bytearray(b'[')
        buf += data
        if buf[-1] == 10:
            buf[-1] = 93                  # final LF -> ']'
        else:
            buf.append(93)
        s = buf.translate(_COMMAS).decode('ascii')
        vals, end = make_scanner(_Ctx())(s, 0)
        if type(vals) is list:
            return vals
    except Exception:
        pass
    return list(map(int, data.split()))


def heap_search(s, adj, best, ts, R):
    """Dijkstra over packed keys K = d << SH | u (ints compare like (d, u)).
    Edges are packed e = w << SH | v, so the new key is (K - u) + e.
    Stops when every node of ts is settled; their distances go to R.
    Returns the heap (its live keys name the touched, unsettled nodes)."""
    best[s] = s
    h = []
    pop = heappop
    push = heappush
    pushpop = heappushpop
    rem = len(ts)
    K = s
    while True:
        u = K & MASK
        if K == best[u]:                  # else: stale entry
            if u in ts:
                R[u] = K >> SH
                rem -= 1
                if not rem:
                    return h
            b = K - u
            p = None
            for e in adj[u]:
                nk = b + e
                v = e & MASK
                if nk < best[v]:
                    best[v] = nk
                    if p is not None:
                        push(h, p)
                    p = nk
            if p is not None:
                # push the last improvement and pop in one call: O(1)
                # when it is already the minimum (chains, 0-weight edges)
                K = pushpop(h, p)
                continue
        if not h:
            return h
        K = pop(h)


def heap_search_log(s, adj, best, ts, R, done):
    """heap_search that also lists settled nodes, so a shared `best`
    can be reset in O(touched) instead of O(N) per source."""
    best[s] = s
    h = []
    pop = heappop
    push = heappush
    pushpop = heappushpop
    app = done.append
    rem = len(ts)
    K = s
    while True:
        u = K & MASK
        if K == best[u]:                  # else: stale entry
            app(u)
            if u in ts:
                R[u] = K >> SH
                rem -= 1
                if not rem:
                    return h
            b = K - u
            p = None
            for e in adj[u]:
                nk = b + e
                v = e & MASK
                if nk < best[v]:
                    best[v] = nk
                    if p is not None:
                        push(h, p)
                    p = nk
            if p is not None:
                # push the last improvement and pop in one call: O(1)
                # when it is already the minimum (chains, 0-weight edges)
                K = pushpop(h, p)
                continue
        if not h:
            return h
        K = pop(h)


def dial_search(s, adj, dist, ts, R, C):
    """Dial's bucket queue for weights 0..C-1; adj holds (v, w) pairs.
    C circular buckets suffice: live entries lie in [d, d + C - 1].
    Returns the settled nodes and the buckets (for resets)."""
    bk = [[] for _ in range(C)]
    dist[s] = 0
    bk[0].append(s)
    cnt = 1
    d = 0
    i = 0
    rem = len(ts)
    while cnt:
        b = bk[i]
        while b:
            u = b.pop()
            cnt -= 1
            if dist[u] != d:
                continue                  # stale entry
            if u in ts:
                R[u] = d
                rem -= 1
                if not rem:
                    return bk
            for v, w in adj[u]:
                nd = d + w
                if nd < dist[v]:
                    dist[v] = nd
                    bk[nd % C].append(v)
                    cnt += 1
            # a 0-weight edge appends to b itself; the while picks it up
        d += 1
        i += 1
        if i == C:
            i = 0
    return bk


def solve(data):
    if not data.endswith(b'\n'):
        data += b'\n'
    nl = data.index(b'\n')
    n, m, q = map(int, data[:nl].split())
    e1 = 3 + 3 * m
    e2 = e1 + 2 * q
    if q > m:
        # query-heavy (e.g. 50,000 queries over a few pairs): key the answers
        # by the raw query line, so only distinct lines are parsed at all
        parts = data.rsplit(b'\n', q + 1)
        qlines = parts[1:q + 1]
        D = list(set(qlines))
        dt = b' '.join(D).split()
        S = list(map(int, dt[0::2]))
        T = list(map(int, dt[1::2]))
        E = parse_ints(parts[0]) if m else [n, m, q]
        del parts
        if len(E) != e1:
            E = list(map(int, data.split()))[:e1]
    else:
        qlines = None
        E = parse_ints(data)
        if len(E) != e2:
            E = list(map(int, data.split()))
        S = E[e1:e2:2]
        T = E[e1 + 1:e2:2]

    if not m:
        # no edges: t is reachable from s only when s == t
        del E
        ans = map(sub, map(eq, S, T), repeat(1))
        if qlines is not None:
            amap = dict(zip(D, map(str, ans)))
            return '\n'.join(map(amap.__getitem__, qlines)) + '\n'
        return '\n'.join(map(str, ans)) + '\n'

    U = E[3:e1:3]
    V = E[4:e1:3]
    W = E[5:e1:3]
    del E
    maxw = max(W)
    dial = maxw <= DIAL_MAXW and sum(W) <= 4 * m
    # per-node edge lists, appended from C: any() drains the map
    # (list.append returns None)
    adj = [[] for _ in range(n)]
    if dial:
        any(map(list.append, map(adj.__getitem__, U), zip(V, W)))
    else:
        any(map(list.append, map(adj.__getitem__, U),
                map(or_, map(lshift, W, repeat(SH)), V)))
    del U, V, W
    C = maxw + 1

    # a query's key is s << SH | t; when pairs repeat a lot, every step
    # below runs over the distinct pairs only and answers come from a dict
    keys = list(map(or_, map(lshift, S, repeat(SH)), T))
    dk = set(keys)
    rep = qlines is None and 2 * len(dk) < q
    if rep:
        DK = list(dk)
        S = list(map(rshift, DK, repeat(SH)))
        T = list(map(and_, DK, repeat(MASK)))

    srcs = set(S)
    ns = len(srcs)
    if ns * n <= 2_000_000:
        # one answer row per source; answers gathered with C-level maps
        allr = []
        off = [0] * n
        k = 0
        few = ns <= FEW
        if not few:
            groups = {}
            for key in dk:
                s = key >> SH
                g = groups.get(s)
                if g is None:
                    groups[s] = {key & MASK}
                else:
                    g.add(key & MASK)
        for s in sorted(srcs):
            ts = set(compress(T, map(eq, S, repeat(s)))) if few else groups[s]
            R = [-1] * n
            if dial:
                dial_search(s, adj, [INF] * n, ts, R, C)
            else:
                heap_search(s, adj, [INF] * n, ts, R)
            allr += R
            off[s] = k
            k += n
        ans = map(allr.__getitem__, map(add, map(off.__getitem__, S), T))
    else:
        # many sources: shared arrays, reset only what each search touched
        groups = {}
        for key in dk:
            s = key >> SH
            g = groups.get(s)
            if g is None:
                groups[s] = {key & MASK}
            else:
                g.add(key & MASK)
        res = {}
        R = [-1] * n
        best = [INF] * n
        for s in sorted(groups):
            ts = groups[s]
            if dial:
                dial_search(s, adj, best, ts, R, C)
                best = [INF] * n
            else:
                done = []
                h = heap_search_log(s, adj, best, ts, R, done)
                for u in done:
                    best[u] = INF
                for K in h:
                    best[K & MASK] = INF
            b = s << SH
            for t in ts:
                res[b | t] = R[t]
                R[t] = -1
        ans = map(res.__getitem__, DK if rep else keys)

    if qlines is not None:
        amap = dict(zip(D, map(str, ans)))
        return '\n'.join(map(amap.__getitem__, qlines)) + '\n'
    if rep:
        amap = dict(zip(DK, map(str, ans)))
        return '\n'.join(map(amap.__getitem__, keys)) + '\n'
    return '\n'.join(map(str, ans)) + '\n'


def main():
    ind = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    outd = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    name = None
    for f in sorted(os.listdir(ind)):
        if f.endswith('.in'):
            name = f
            break
    with open(os.path.join(ind, name), 'rb') as f:
        data = f.read()
    out = solve(data)
    with open(os.path.join(outd, name[:-3] + '.out'), 'w') as f:
        f.write(out)


if __name__ == '__main__':
    main()
