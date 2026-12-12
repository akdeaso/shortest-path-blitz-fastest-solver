# Shortest Path Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/akdeaso/shortest-path-blitz-fastest-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/akdeaso/shortest-path-blitz-fastest-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Exact single-source shortest-path solver for
[Shortest Path Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
on make.fun. Python 3.13, standard library only.

## How it works

`main.py` reads one case from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and
writes the answers to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`) — one
exact integer per query, or `-1` when unreachable. Python 3.13, standard
library only.

- **Two tiers.** Tiny and edgeless cases are answered by a small solver that
  imports nothing but `os`. The full solver is compiled only for real
  graphs, and its rarer branches (early-stop search, Dial buckets) only
  when taken.
- **Streamed parse.** Edge lines are read in 32 KB chunks straight into
  packed adjacency lists (`w << 15 | v`) with the standard library's JSON
  scanner (`_json`), built by `map(list.append, ...)` driven from C; no
  whole-file int list or string copy is made. Query-heavy cases key answers
  by the raw query line, so only distinct pairs are searched.
- **Packed-key Dijkstra.** Heap keys are `d << 15 | u`, so a relaxation is
  one add: `(K - u) + e`. The last improved neighbour of each node goes in
  through `heappushpop`, O(1) when it is already the minimum. With few
  sources and many targets each search runs to exhaustion (no per-pop
  target check); with many sources it stops once that source's targets are
  settled and resets only the nodes it touched.
- **Dial buckets** replace the heap when every weight is at most 64 and
  the mean weight is at most 4 (the many-ties profile).
- **Source seeding.** When one source reaches another within its first
  few settles (a long chain whose sources sit at its start), that
  source's finished distances lower the whole `best[]` array at once
  through C-level `map(min, ...)`, and the rest of the search only
  relaxes what can beat them. Compiled lazily, only when some source
  has another within two hops; every other case runs the plain loop.
- **POSIX exit.** Answers go out through `os.write` and the process ends
  with `os._exit(0)`, skipping teardown of the large structures. Exact
  Python integers throughout: answers may exceed 2^53 (up to ~10^16).

## Local results

All four kit examples pass byte-exact, and the solver matches an
independent Dijkstra oracle on randomized cases and synthetic copies of
the hidden-test profiles (edge graphs, no edges, sparse, long chain,
fan-out, repeated pairs, many ties, road grid, many sources, mixed).
Deterministic: repeated runs produce byte-identical output. Versus the
previous version the long-chain profile is 18-24% faster (source
seeding) and every other profile runs the same code (practice within
noise, net of a null entry, median of interleaved rounds).
