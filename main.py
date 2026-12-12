# Shortest Path Blitz -- exact Dijkstra over packed integer keys.
# Reads the one case in $MAKEFUN_INPUT_DIR (default /input), writes <id>.out
# to $MAKEFUN_OUTPUT_DIR (default /output). Standard library only.
#
# Tier 1 (module level) answers tiny and edgeless cases importing nothing
# but os. Tier 2 (the T2 source) is compiled only for real graphs; its rarer
# routes (FEW: many sources or few targets; DIAL: small weights) are
# compiled only when taken. Output leaves through os.write and the process
# ends with os._exit(0), skipping the teardown of the big structures.
#
# Keys: a heap key is K = d << 15 | u and an edge is e = w << 15 | v, so
# (K - u) + e is v's key through u. Unreached is INF = 1 << 70: every key
# is below it, since a path weighs at most 24,999 * 10^12 < 2^55, and its
# printed form (2^55) cannot be a real answer, so it becomes "-1" with one
# replace over the output.
#
# Enhancement iteration 3 (measured against v5.1 on the same machine):
# heap_full follows a run of out-degree-1 nodes inline instead of pushing
# and popping every link, and never pushes a sink, whose best[] entry is
# already final for answering purposes because it relaxes nothing. The
# edge parse stops tracking the maximum weight once it passes the Dial
# threshold, since that statistic only chooses between Dial and heap.
# A source with at most six targets is answered pair by pair with a
# bidirectional search, compiled only when that route is first taken,
# and answers are formatted as bytes in one C-level percent operation.
import os


def finish(out):
    fd = os.open(OUT, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    mv = memoryview(out)
    while mv:
        mv = mv[os.write(fd, mv):]
    os._exit(0)


# FEW: one search per source that stops once its targets are settled. Up to
# 8 sources, a source with at most 6 targets is answered pair by pair with a
# bidirectional search (a query-repeat test is 25 pairs from 6 sources: two
# small balls per pair beat settling most of the graph per source); other
# sources get a fresh best[] (heap_stop). Past 8 sources one best[] is shared
# and reset over what each search touched (heap_part).
FEW = r'''
def heap_part(s, adj, best, ts, done):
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
        if K == best[u]:
            app(u)
            if u in ts:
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
                K = pushpop(h, p)
                continue
        if not h:
            return h
        K = pop(h)


# Early-stop Dijkstra note for the few-source case:
# Each source gets a fresh best-distance array here. That
# allocation is deliberate: with only a handful of sources,
# it is cheaper than tracking touched vertices and resetting
# a shared array after every run, and it keeps runs isolated.
# The search also counts how many requested targets have been
# settled, meaning popped from the heap with a final distance.
# Once every target is settled, remaining heap entries cannot
# improve any answer we still need, because Dijkstra pops in
# nondecreasing distance order. Stopping then is exact, not
# approximate, and it skips the tail of irrelevant exploration.
def heap_stop(s, adj, best, ts):
    best[s] = s
    h = []
    pop = heappop
    push = heappush
    pushpop = heappushpop
    rem = len(ts)
    K = s
    while True:
        u = K & MASK
        if K == best[u]:
            if u in ts:
                rem -= 1
                if not rem:
                    return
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
                K = pushpop(h, p)
                continue
        if not h:
            return
        K = pop(h)



def few(adj, n, S, T, srcs, ns):
    groups = {}
    for s, t in zip(S, T):
        g = groups.get(s)
        if g is None:
            groups[s] = {t}
        else:
            g.add(t)
    best = [INF] * n
    res = {}
    radj = None
    for s in srcs:
        ts = groups[s]
        b = s << SH
        if ns <= 8:
            if len(ts) <= 6:
                if radj is None:
                    radj = [[] for _ in range(n)]
                    u = 0
                    for a in adj:
                        for e in a:
                            v = e & MASK
                            radj[v].append(e - v | u)
                        u += 1
                    bf = [INF] * n
                    bb = [INF] * n
                    exec(BIDIR_SRC, globals())
                for t in ts:
                    if s == t:
                        res[b | t] = 0
                        continue
                    seen = []
                    res[b | t] = bidir(s, t, adj, radj, bf, bb, seen)
                    for v in seen:
                        bf[v] = INF
                        bb[v] = INF
                continue
            best = [INF] * n
            heap_stop(s, adj, best, ts)
            for t in ts:
                res[b | t] = best[t] >> SH
            continue
        done = []
        h = heap_part(s, adj, best, ts, done)
        for t in ts:
            res[b | t] = best[t] >> SH
        for u in done:
            best[u] = INF
        for K in h:
            best[K & MASK] = INF
    return map(res.__getitem__, map(or_, map(lshift, S, repeat(SH)), T))
'''


BIDIR = r'''
# Bidirectional Dijkstra grows one frontier from the source on
# the forward graph and another from the target on reversed edges.
# It suits queries with only a few targets, because the two
# searches usually meet long before either would cover the graph.
# The value mu tracks the best complete source-to-target path
# seen so far through any vertex or edge joining both sides.
# The search can stop once the smallest unsettled distance on
# each frontier sums to at least mu, since no unexplored meeting
# point could then produce a shorter path.
# Distances for both directions live in reused arrays, and the
# seen list records every touched vertex so those arrays can be
# reset in time proportional to the search, not the whole graph.
# Unreached targets simply leave mu unset and report infinity.
def bidir(s, t, adj, radj, bf, bb, seen):
    bf[s] = s
    bb[t] = t
    seen.append(s)
    seen.append(t)
    hf = [s]
    hb = [t]
    pop = heappop
    push = heappush
    app = seen.append
    mu = INF
    while hf and hb:
        if (hf[0] >> SH) + (hb[0] >> SH) >= mu:
            break
        if hf[0] <= hb[0]:
            K = pop(hf)
            u = K & MASK
            if K == bf[u]:
                b = K - u
                for e in adj[u]:
                    nk = b + e
                    v = e & MASK
                    if nk < bf[v]:
                        if bf[v] == INF:
                            app(v)
                        bf[v] = nk
                        push(hf, nk)
                        o = bb[v]
                        if o != INF:
                            o = (nk >> SH) + (o >> SH)
                            if o < mu:
                                mu = o
        else:
            K = pop(hb)
            u = K & MASK
            if K == bb[u]:
                b = K - u
                for e in radj[u]:
                    nk = b + e
                    v = e & MASK
                    if nk < bb[v]:
                        if bb[v] == INF:
                            app(v)
                        bb[v] = nk
                        push(hb, nk)
                        o = bf[v]
                        if o != INF:
                            o = (nk >> SH) + (o >> SH)
                            if o < mu:
                                mu = o
    return mu if mu < INF else INF >> SH

'''


# DIAL: Dial's buckets for weights 0..C-1 (C circular buckets suffice).
DIAL = r'''
# Dial's algorithm fits this solver because edge weights are tiny
# bounded integers, so distances can be bucketed by value instead
# of being ordered by a comparison heap.
# The circular bucket array has C = maxw + 1 slots: any queued
# vertex lies within maxw of the current distance, so no two live
# distances ever collide in the same slot modulo C.
# Zero-weight edges are handled naturally because relaxing one
# can place a vertex in the bucket currently being scanned, and
# the scan pointer only advances past empty buckets.
# Stale entries are skipped by checking the stored distance
# against the bucket distance when they are popped.
# This route is chosen over a heap when the weight bound is small
# and the graph is dense enough for bucket scans to stay cheap.
def dial_full(s, adj, dist, C):
    bk = [[] for _ in range(C)]
    dist[s] = 0
    bk[0].append(s)
    cnt = 1
    d = 0
    i = 0
    while cnt:
        b = bk[i]
        while b:
            u = b.pop()
            cnt -= 1
            if dist[u] == d:
                for e in adj[u]:
                    nd = d + (e >> SH)
                    v = e & MASK
                    if nd < dist[v]:
                        dist[v] = nd
                        bk[nd % C].append(v)
                        cnt += 1
        d += 1
        i += 1
        if i == C:
            i = 0
'''


# QL: more queries than edges (a query-repeat test). Only the distinct
# query lines are answered (as str: split + set + mapped join measured
# 7.1 ms against 11.0 ms as bytes), then every line is mapped. When the
# last edge chunk ran into the queries, the scan point steps back over
# the query lines it took.
QL = r'''
def qsplit(data, a, L, tail):
    if tail is not None:
        k = len(tail) >> 1
        while k:
            a = data.rfind(10, 0, a - 1) + 1
            k -= 1
    qlines = data[a:L - 1].decode().split('\n')
    D = list(set(qlines))
    dt = ' '.join(D).split()
    return qlines, D, list(map(int, dt[0::2])), list(map(int, dt[1::2]))
'''


# RUN: source seeding, compiled only when some source has another within
# two hops (a chain's sources at its start); otherwise v6's loop runs.
RUN = r'''
def run(s, adj, n, want, bd, busy):
    # Whole-reach search from s, its first 32 settles as plain Dijkstra.
    # Settling another source u at key K that early means u's run covers
    # what follows: every d(u, t) + (K - u) is a real path weight from s,
    # so best[] is lowered to it at once (running u first if needed) and
    # the rest only relaxes what beats it. A hub (over 16 edges) or the
    # 32nd settle hands the frontier to heap_full.
    best = [INF] * n
    best[s] = s
    busy.add(s)
    h = [s]
    k = 32
    while h:
        K = heappop(h)
        u = K & MASK
        if K == best[u]:
            a = adj[u]
            if u in want:
                B = bd.get(u)
                if B is None and u not in busy:
                    run(u, adj, n, want, bd, busy)
                    B = bd[u]
                if B is not None:
                    best[:] = map(min, best, map(add, B, repeat(K - u)))
            k -= 1
            if not k or len(a) > 16:
                heap_full(K, adj, best, h)
                break
            b = K - u
            for e in a:
                nk = b + e
                v = e & MASK
                if nk < best[v]:
                    best[v] = nk
                    heappush(h, nk)
    bd[s] = best
'''


# T2. The edge lines are parsed in 32 KB chunks ending on a line break, by
# the C JSON scanner (spaces and line breaks turned into commas), straight
# into the packed adjacency lists. Up to 8 sources with many targets, each
# source's whole reach is searched (heap_full: no target test per pop; the
# last improvement of a scan goes in with heappushpop, O(1) when it is the
# new minimum) and its best[] kept; answers are read from them. When q > m,
# only the distinct query lines are answered (as str: split + set + mapped
# join measured 7.1 ms against 11.0 ms as bytes), then every line is mapped.
T2 = r'''
import gc
gc.disable()
from _heapq import heappush, heappop, heappushpop
from operator import lshift, or_, rshift, add
from itertools import repeat

SH = 15
MASK = (1 << SH) - 1
INF = 1 << 70
CH = 1 << 15
_BRK = bytes.maketrans(b' \n', b',,')


class _Ctx:
    strict = True
    object_hook = None
    object_pairs_hook = None
    parse_float = float
    parse_int = int
    parse_constant = None
    memo = None


def heap_full(K, adj, best, h):
    # Whole-reach Dijkstra. When an improvement lands on a node with a
    # single outgoing edge, walk the chain at once: each link's best[]
    # is recorded, but only the first branching node is pushed, so a
    # long corridor costs one heap entry instead of one per node. The
    # walk stops as soon as a link is not improved, which also keeps
    # zero-weight cycles finite because improvements are strict. A
    # sink at the end of a walk is not pushed at all. The deferred
    # heappushpop keeps the common case, where the last improvement of
    # a scan is the new heap minimum, at constant cost. K is the first key
    # to process; h holds the rest (probe hands over its frontier).
    pop = heappop
    push = heappush
    pushpop = heappushpop
    while True:
        u = K & MASK
        if K == best[u]:
            b = K - u
            p = None
            for e in adj[u]:
                nk = b + e
                v = e & MASK
                if nk < best[v]:
                    best[v] = nk
                    av = adj[v]
                    while len(av) == 1:
                        e = av[0]
                        nk = nk - v + e
                        v = e & MASK
                        if nk >= best[v]:
                            nk = None
                            break
                        best[v] = nk
                        av = adj[v]
                    if nk is not None and av:
                        if p is not None:
                            push(h, p)
                        p = nk
            if p is not None:
                K = pushpop(h, p)
                continue
        if not h:
            return
        K = pop(h)


def solve(data, n, m, q):
    from _json import make_scanner
    scan = make_scanner(_Ctx())
    tt = _BRK
    adj = [[] for _ in repeat(None, n)]
    get = adj.__getitem__
    app = list.append
    need = 3 * m
    a = data.index(10) + 1
    L = len(data)
    maxw = 0
    sw = 0
    tail = vals = W = None
    while need:
        b = data.rfind(10, a, a + CH) + 1 if a + CH < L else L
        vals = scan((b'[' + data[a:b - 1] + b']').translate(tt).decode(), 0)[0]
        if len(vals) > need:
            tail = vals[need:]
            del vals[need:]
        need -= len(vals)
        W = vals[2::3]
        if maxw <= 64:
            mw = max(W)
            if mw > maxw:
                maxw = mw
            if maxw <= 64:
                sw += sum(W)
        any(map(app, map(get, vals[0::3]),
                map(or_, map(lshift, W, repeat(SH)), vals[1::3])))
        a = b
    del vals, W
    qlines = None
    if q > m:
        exec(QL_SRC, globals())
        qlines, D, S, T = qsplit(data, a, L, tail)
    else:
        S = tail or []
        if a < L:
            S += scan((b'[' + data[a:L - 1] + b']').translate(tt).decode(), 0)[0]
        T = S[1::2]
        S = S[0::2]
    srcs = sorted(set(S))
    ns = len(srcs)
    sent = b'%d' % (INF >> SH)
    if ns <= 8 and len(T) >= 32 * ns:
        bd = {}
        dial = maxw <= 64 and sw <= 4 * m
        if dial:
            exec(DIAL_SRC, globals())
        near = False
        if not dial:
            want = set(srcs)
            for s in srcs:
                nb = {e & MASK for e in adj[s][:16]}
                for v in tuple(nb):
                    nb.update([e & MASK for e in adj[v][:16]])
                nb.discard(s)
                if not want.isdisjoint(nb):
                    near = True
        if near:
            exec(RUN_SRC, globals())
            busy = set()
            for s in srcs:
                if s not in bd:
                    run(s, adj, n, want, bd, busy)
        else:
            for s in srcs:
                best = [INF] * n
                if dial:
                    dial_full(s, adj, best, maxw + 1)
                else:
                    best[s] = s
                    heap_full(s, adj, best, [])
                bd[s] = best
        vals = map(list.__getitem__, map(bd.__getitem__, S), T)
        if dial:
            sent = b'%d' % INF
        else:
            vals = map(rshift, vals, repeat(SH))
    else:
        exec(FEW_SRC, globals())
        vals = few(adj, n, S, T, srcs, ns)
    vals = tuple(vals)
    out = (b'%d\n' * len(vals) % vals).replace(sent, b'-1')
    if qlines is None:
        finish(out)
    amap = dict(zip(D, out.decode().split('\n')))
    finish(('\n'.join(map(amap.__getitem__, qlines)) + '\n').encode())


solve(DATA, N, M, Q)
'''


E = os.environ
I = (E.get('MAKEFUN_INPUT_DIR') or '/input') + '/'
F = min(f for f in os.listdir(I) if f.endswith('.in'))
OUT = (E.get('MAKEFUN_OUTPUT_DIR') or '/output') + '/' + F[:-3] + '.out'
fd = os.open(I + F, os.O_RDONLY)
data = os.read(fd, 1 << 22)
while True:
    b = os.read(fd, 1 << 22)
    if not b:
        break
    data += b
if data[-1] != 10:
    data += b'\n'
n, m, q = map(int, data[:data.index(10)].split())
if m == 0 or (m <= 100 and q <= 100):
    # tier 1: dict Dijkstra with a linear-scan frontier, answers per source
    v = data.split()
    i = 3 + 3 * m
    adj = {}
    for j in range(3, i, 3):
        adj.setdefault(int(v[j]), []).append((int(v[j + 1]), int(v[j + 2])))
    memo = {}
    out = []
    for i in range(i, i + 2 * q, 2):
        s = int(v[i])
        d = memo.get(s)
        if d is None:
            d = memo[s] = {s: 0}
            fr = {s: 0}
            while fr:
                u = min(fr, key=fr.get)
                du = fr.pop(u)
                for x, w in adj.get(u, ()):
                    w += du
                    if w < d.get(x, w + 1):
                        d[x] = fr[x] = w
        out.append(str(d.get(int(v[i + 1]), -1)))
    finish(('\n'.join(out) + '\n').encode())
exec(T2, {'DATA': data, 'N': n, 'M': m, 'Q': q, 'finish': finish,
          'FEW_SRC': FEW, 'DIAL_SRC': DIAL, 'RUN_SRC': RUN, 'QL_SRC': QL, 'BIDIR_SRC': BIDIR, '__builtins__': __builtins__})
