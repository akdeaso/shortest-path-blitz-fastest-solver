# Shortest Path Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/akdeaso/shortest-path-blitz-fastest-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/akdeaso/shortest-path-blitz-fastest-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Exact single-source shortest-path solver for
[Shortest Path Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
on make.fun. Python 3.13, standard library only.

## How it works

`main.py` reads one case from `/input/<id>.in` and writes the answers to
`/output/<id>.out` — one exact integer per query, or `-1` when unreachable.

- One Dijkstra run per distinct source, stopping as soon as that source's
  targets are all settled; queries are grouped by source and repeated
  `(s, t)` pairs are answered once. `s == t` is `0` with no search.
- Edges are packed into a single int `(w << 15) | v` in per-node adjacency
  lists; heap entries are packed the same way `(d << 15) | u`, so the heap
  compares ints instead of tuples.
- Generation-stamped `dist` / `seen` / `done` arrays: no O(N) reset per
  source, and no node is relaxed twice at its final distance.
- Dial buckets replace the heap when every weight is small (≤ 64), which
  covers the many-ties profile (weights 0/1/2 plus a few shortcuts). The
  choice samples ~64 weights and verifies with a C-speed max, so
  large-weight cases pay almost nothing; a pointer-advance cap converts
  back to the heap mid-search if distances ever run far.
- Exact Python integers throughout: answers may exceed 2^53 (up to ~10^16).

## Local results

All four kit examples pass byte-exact, and the solver matches an
independent slow Dijkstra oracle on synthetic copies of all ten hidden-test
profiles (edge graphs, no edges, sparse, long chain, fan-out, repeated
pairs, many ties, road grid, many sources, mixed). Deterministic: repeated
runs produce byte-identical output.
