"""Shortest Path Blitz: exact Dijkstra solver, one search per distinct source.

Reads one case from <input>/<id>.in and writes answers to
<output>/<id>.out, where <input> is MAKEFUN_INPUT_DIR (or /input) and
<output> is MAKEFUN_OUTPUT_DIR (or /output): on the grader those variables
name the mounts themselves, so this resolves the case on every driver.
Exact integer arithmetic throughout (answers may exceed 2**53).

Speed design (measured locally against the kit practice case and synthetic
copies of the ten hidden-test profiles, min of 9 interleaved runs):
- one fast parse: list(map(int, data.split()))
- edges packed into one int (w << 15) | v, per-node adjacency lists
- one Dijkstra per distinct source, early stop once its targets settle
- generation-stamped dist/seen arrays (no O(N) reset per source)
- heap entries packed into one int (d << 15) | u (int compare beats tuple)
- Dial buckets when every weight is small (<= 64): a bucket queue replaces
  the heap; the decision samples ~64 weights and verifies with a C-speed
  max, so large-weight cases pay ~nothing. A pointer-advance cap converts
  back to the heap mid-search if distances ever run far.
- queries grouped by source; repeated (s, t) pairs answered once; s == t
  is 0 without a search; unreachable is -1; no edges at all is answered
  directly without any search.
"""
import os
from heapq import heappop, heappush


def find_case():
    """Return (input_dir, filename) of the one .in case file, or (None, None)."""
    dirs = []
    env_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    if env_dir:
        dirs.append(env_dir)
    if "/input" not in dirs:
        dirs.append("/input")
    for d in dirs:
        try:
            names = os.listdir(d)
        except OSError:
            continue
        for x in names:
            if x.endswith(".in"):
                return d, x
    return None, None


def main():
    in_dir, fname = find_case()
    if fname is None:
        return
    with open(os.path.join(in_dir, fname), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    n = nums[0]
    m = nums[1]
    q = nums[2]
    ans = [None] * q
    idx = 3
    if m == 0:
        for i in range(q):
            s = nums[idx]
            t = nums[idx + 1]
            idx += 2
            ans[i] = 0 if s == t else -1
    else:
        adj = [[] for _ in range(n)]
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            w = nums[idx + 2]
            idx += 3
            adj[u].append((w << 15) | v)
        by_src = {}
        for i in range(q):
            s = nums[idx]
            t = nums[idx + 1]
            idx += 2
            if s == t:
                ans[i] = 0
            else:
                by_src.setdefault(s, []).append((t, i))
        use_dial = False
        maxw = 0
        end = 3 + 3 * m
        step = m // 64 if m >= 64 else 1
        smax = 0
        j = 5
        while j < end:
            w = nums[j]
            if w > smax:
                smax = w
                if smax > 64:
                    break
            j += 3 * step
        if smax <= 64:
            maxw = max(nums[5:end:3])
            use_dial = 0 < maxw <= 64
        dist = [0] * n
        seen = [0] * n
        gen = 0
        for s, qs in by_src.items():
            gen += 1
            targets = {t for t, _ in qs}
            dist[s] = 0
            seen[s] = gen
            got = {}
            ngot = 0
            nt = len(targets)
            heap = None
            if use_dial:
                nb = maxw + 1
                buckets = [[] for _ in range(nb)]
                buckets[0].append(s)
                queued = 1
                cur = 0
                adv = 0
                fell_back = False
                while ngot < nt and queued:
                    while not buckets[cur % nb]:
                        cur += 1
                        adv += 1
                        if adv > 200000:
                            fell_back = True
                            break
                    if fell_back:
                        break
                    b = buckets[cur % nb]
                    while b and ngot < nt:
                        u = b.pop()
                        queued -= 1
                        if seen[u] != gen or dist[u] != cur:
                            continue
                        if u in targets:
                            got[u] = cur
                            ngot += 1
                        for e in adj[u]:
                            v = e & 32767
                            nd = cur + (e >> 15)
                            if seen[v] != gen or nd < dist[v]:
                                seen[v] = gen
                                dist[v] = nd
                                buckets[nd % nb].append(v)
                                queued += 1
                if fell_back and ngot < nt:
                    heap = []
                    for bi in range(nb):
                        if buckets[bi]:
                            db = cur + ((bi - cur) % nb)
                            for u in buckets[bi]:
                                if seen[u] == gen and dist[u] == db:
                                    heappush(heap, (db << 15) | u)
            else:
                heap = [s]
            if heap:
                while heap and ngot < nt:
                    x = heappop(heap)
                    d = x >> 15
                    u = x & 32767
                    if seen[u] != gen or d != dist[u]:
                        continue
                    if u in targets:
                        got[u] = d
                        ngot += 1
                    for e in adj[u]:
                        v = e & 32767
                        nd = d + (e >> 15)
                        if seen[v] != gen or nd < dist[v]:
                            seen[v] = gen
                            dist[v] = nd
                            heappush(heap, (nd << 15) | v)
            for t, i in qs:
                ans[i] = got.get(t, -1)
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    os.makedirs(out_dir, exist_ok=True)
    cid = fname[:-3] if fname.endswith(".in") else fname
    with open(os.path.join(out_dir, cid + ".out"), "w") as f:
        f.write("\n".join(map(str, ans)))
        f.write("\n")


if __name__ == "__main__":
    main()
