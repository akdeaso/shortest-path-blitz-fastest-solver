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
exact integer per query, or `-1` when unreachable.

- **One C pass to parse.** The whole file is turned into `[a,b,c,...]` with
  one `translate` and read by the standard library's JSON scanner (`_json`),
  which is faster than `map(int, split())`; any surprise falls back to
  `map(int, split())`. Query-heavy cases (more queries than edges) key the
  answers by the raw query line instead, so only distinct pairs are parsed,
  searched and formatted.
- **Packed ints everywhere.** Edges are `w << 15 | v` in per-node lists,
  built by `map(list.append, ...)` driven from C. Heap keys are
  `d << 15 | u`, so a relaxation is one add: `(K - u) + e`.
- **Dijkstra with a fused push/pop.** One search per distinct source,
  stopping once that source's targets are settled. The last improved
  neighbour of each node is handed to `heappushpop`, which costs O(1)
  whenever it is already the minimum (chains, 0-weight edges).
- **Dial buckets** replace the heap when every weight is ≤ 64 and the mean
  weight is ≤ 4 (the many-ties profile).
- **Answers gathered from C.** With few sources, each source fills an answer
  row and the output is built with `map` over `off[s] + t`. With many
  sources, the arrays are shared and only the nodes a search touched get reset.
- Exact Python integers throughout: answers may exceed 2^53 (up to ~10^16).
  `gc` is disabled (no reference cycles are created).

## Local results

All four kit examples pass byte-exact, and the solver matches an
independent slow Dijkstra oracle on synthetic copies of all ten hidden-test
profiles (edge graphs, no edges, sparse, long chain, fan-out, repeated
pairs, many ties, road grid, many sources, mixed). Deterministic: repeated
runs produce byte-identical output.
