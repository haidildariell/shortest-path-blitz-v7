# Shortest Path Blitz v7

Entry for the make.fun bounty [Shortest Path Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6).

[![make.fun](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/haidildariell/shortest-path-blitz-v7/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/haidildariell/shortest-path-blitz-v7/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Bounty page: https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6

## Approach

`main.py` (Python 3.13, standard library only) reads one case from
`/input/<id>.in` and writes exact answers to `/output/<id>.out`.
Queries are grouped by source (or by target on the reversed graph when
distinct targets are far fewer), and each search stops as soon as its
last target is settled. Engines are picked from the input's own shape:

- monotone graphs (every edge lower-to-higher or the reverse): a single
  relaxation pass in node order, no heap;
- weights 0..2: Dial's three circular buckets;
- max weight <= 64: Dial over absolute distances, one heap step per
  bucket instead of per node;
- few distinct query pairs: bidirectional Dijkstra per pair;
- many sources with tiny reach: budgeted label-correcting stack search
  with heap fallback;
- otherwise packed-int binary-heap Dijkstra (distance in the high
  bits, node in the low bits), fresh distance list for few sources and
  token stamps for many.

Integer parsing uses the stdlib C JSON scanner on a whitespace-to-comma
translation of the input, with `map(int, data.split())` as fallback.
All arithmetic is exact integer arithmetic; answers may pass 2**53.

## License

MIT — see `LICENSE`.
