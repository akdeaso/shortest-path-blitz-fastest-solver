# Shortest Path Blitz -- exact Dijkstra, one search per distinct source.
# Reads the one case in $MAKEFUN_INPUT_DIR (default /input), writes <id>.out
# to $MAKEFUN_OUTPUT_DIR (default /output). Standard library only.
# Tier 1 (top level) answers tiny and edgeless cases importing nothing but
# os; tier 2 (the T2 source) is compiled only for real graphs, and its rarer
# branches (PART, DIAL) only when taken. Output goes out through os.write and
# the process ends with os._exit(0): no teardown of the big structures.
import os


def finish(out):
    # write the answers, then leave without interpreter teardown
    fd = os.open(OUT, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    mv = memoryview(out)
    while mv:
        mv = mv[os.write(fd, mv):]
    os.close(fd)
    os._exit(0)


def tiny(data):
    # small cases: dict Dijkstra with a linear-scan frontier, answers cached
    v = data.split()
    n, m, q = int(v[0]), int(v[1]), int(v[2])
    adj = [[] for _ in range(n)]
    i = 3
    for _ in range(m):
        adj[int(v[i])].append((int(v[i + 1]), int(v[i + 2])))
        i += 3
    memo = {}
    out = []
    for _ in range(q):
        s = int(v[i])
        d = memo.get(s)
        if d is None:
            d = memo[s] = {s: 0}
            fr = {s: 0}
            while fr:
                u = min(fr, key=fr.get)
                du = fr.pop(u)
                for x, w in adj[u]:
                    w += du
                    if w < d.get(x, w + 1):
                        d[x] = fr[x] = w
        out.append(str(d.get(int(v[i + 1]), -1)))
        i += 2
    finish(('\n'.join(out) + '\n').encode())


PART = r'''
def heap_part(s, adj, best, ts, done):
    # heap_full that stops once every node of ts is settled and lists the
    # settled nodes; returns the heap, whose keys name the touched rest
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


def heap_stop(s, adj, best, ts):
    # heap_part for a fresh best[] (few sources): no settled-node log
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
'''


DIAL = r'''
def dial_full(s, adj, dist, C):
    # Dial's buckets for weights 0..C-1 (C circular buckets suffice)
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


T2 = r'''
import gc
gc.disable()
from _heapq import heappush, heappop, heappushpop
from operator import lshift, or_, rshift
from itertools import repeat, count

SH = 15
MASK = (1 << SH) - 1
INF = 1 << 200
CH = 1 << 15
_BRK = bytes.maketrans(b' \n', b',,')


class _Ctx:
    # the attributes _json.make_scanner reads; int/float pick its fast paths
    strict = True
    object_hook = None
    object_pairs_hook = None
    parse_float = float
    parse_int = int
    parse_constant = None
    memo = None


def heap_full(s, adj, best):
    # Dijkstra over packed keys K = d << SH | u; edges packed e = w << SH | v,
    # so (K - u) + e is v's key through u. Runs until the heap is empty, so
    # best[] ends with every reachable node's final key. The last improvement
    # of a scan goes in with heappushpop: O(1) when it is the new minimum.
    best[s] = s
    h = []
    pop = heappop
    push = heappush
    pushpop = heappushpop
    K = s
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
    # stream the edge lines in cache-sized chunks straight into packed
    # adjacency lists: no whole-file int list or string copy is made
    from _json import make_scanner
    scan = make_scanner(_Ctx())
    tt = _BRK
    adj = [[] for _ in range(n)]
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
    if tail is not None and q > m:
        # back up to the first query line inside the last chunk
        k = len(tail) >> 1
        while k:
            a = data.rfind(10, 0, a - 1) + 1
            k -= 1
        tail = None
    if tail is not None:
        S = tail
        if a < L:
            S += scan((b'[' + data[a:L - 1] + b']').translate(tt).decode(), 0)[0]
        T = S[1::2]
        S = S[0::2]
    elif q > m:
        # query-heavy: answer the distinct query lines, then map lines.
        # As str, not bytes: split + set + dict-mapped join of 50,000
        # lines measured 7.1 ms against 11.0 ms for the bytes version
        qlines = data[a:L - 1].decode().split('\n')
        D = list(set(qlines))
        dt = ' '.join(D).split()
        S = list(map(int, dt[0::2]))
        T = list(map(int, dt[1::2]))
    else:
        S = scan((b'[' + data[a:L - 1] + b']').translate(tt).decode(), 0)[0]
        T = S[1::2]
        S = S[0::2]

    srcs = sorted(set(S))
    ns = len(srcs)
    if ns <= 8 and len(T) >= 32 * ns:
        # few sources, many targets: search each whole reach, keep only the
        # targets' keys (so the next search reuses the freed memory)
        rows = []
        dial = maxw <= 64 and sw <= 4 * m
        sidx = {}
        if dial:
            exec(DIAL_SRC, globals())
        for s in srcs:
            best = [INF] * n
            if dial:
                dial_full(s, adj, best, maxw + 1)
            else:
                heap_full(s, adj, best)
            sidx[s] = len(rows)
            rows.append(list(map(best.__getitem__, T)))
            del best
        vals = map(list.__getitem__, map(rows.__getitem__, map(sidx.__getitem__, S)), count())
        if dial:
            sent = str(INF)
        else:
            vals = map(rshift, vals, repeat(SH))
            sent = str(INF >> SH)
    else:
        # many sources or few targets: one shared best[], early stop, reset
        # over what each search touched
        groups = {}
        for s, t in zip(S, T):
            g = groups.get(s)
            if g is None:
                groups[s] = {t}
            else:
                g.add(t)
        best = [INF] * n
        res = {}
        exec(PART_SRC, globals())
        for s in srcs:
            ts = groups[s]
            b = s << SH
            if ns <= 8:
                # few sources: a fresh best[] costs less than logging and
                # resetting every settled node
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
        vals = map(res.__getitem__, map(or_, map(lshift, S, repeat(SH)), T))
        sent = str(INF >> SH)
    # unreachable keys print as the sentinel's digits: make them -1
    out = '\n'.join(map(str, vals)).replace(sent, '-1')
    if qlines is None:
        finish((out + '\n').encode())
    else:
        # answers follow the distinct lines D: map every query line to its own
        amap = dict(zip(D, out.split('\n')))
        finish(('\n'.join(map(amap.__getitem__, qlines)) + '\n').encode())


solve(DATA, N, M, Q)
'''


def main():
    env = os.environ
    ind = env.get('MAKEFUN_INPUT_DIR') or '/input'
    outd = env.get('MAKEFUN_OUTPUT_DIR') or '/output'
    name = min(f for f in os.listdir(ind) if f.endswith('.in'))
    global OUT
    OUT = outd + '/' + name[:-3] + '.out'
    fd = os.open(ind + '/' + name, os.O_RDONLY)
    parts = []
    while True:
        b = os.read(fd, 1 << 20)
        if not b:
            break
        parts.append(b)
    os.close(fd)
    data = b''.join(parts)
    if not data.endswith(b'\n'):
        data += b'\n'
    nl = data.index(b'\n')
    n, m, q = map(int, data[:nl].split())
    if m == 0 or (m <= 100 and q <= 100):
        tiny(data)
    exec(T2, {'DATA': data, 'N': n, 'M': m, 'Q': q, 'finish': finish,
              'PART_SRC': PART, 'DIAL_SRC': DIAL, '__builtins__': __builtins__})


main()
