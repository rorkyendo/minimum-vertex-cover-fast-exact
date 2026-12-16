# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rorkyendo/minimum-vertex-cover-fast-exact/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rorkyendo/minimum-vertex-cover-fast-exact/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up
to 40 vertices, entered in the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
([bounty page](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)).
Fastest correct entry wins, so the solver is built around Python int
bitmasks: neighbour unions, intersections and degree counts all run in C.

## How it works

The answer per graph is `N - alpha`, where `alpha` is the size of a
maximum independent set. Per connected component:

- **Bipartite components** (trees, grids, even cycles, crown and
  complete bipartite graphs, ...) are solved by Koenig's theorem:
  minimum vertex cover = maximum matching (Kuhn augmenting paths).
- **Kernel reductions**: isolated vertices and leaves are taken into
  the independent set, as is a degree-2 vertex whose neighbours are
  adjacent; the remainder is re-split into components.
- **Dense components** are split into complement components: an
  independent set is a clique of the complement graph, so it lies in
  one complement component and `alpha` is the maximum over them. This
  collapses complete multipartite graphs and complements of sparse
  graphs.
- **Everything else** runs a BBMC-style bitmask branch-and-bound for
  maximum clique on the complement graph: a greedy clique-cover
  colouring of the candidate mask bounds the branch, vertices are
  tried in reverse colour order, and a dynamic minimum-degree greedy
  independent set seeds the incumbent.

Duplicate edges, isolated vertices and empty graphs are handled by
construction (adjacency is a bitmask; isolated vertices are always in
the independent set and never in the cover).

## Run

```sh
python3 -P -s main.py                          # /input/<id>.in -> /output/<id>.out
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 -P -s main.py
```

Input: `T`, then per graph `N M` and `M` edge lines `u v`. Output: one
integer per graph, the size of a minimum vertex cover. Python 3.13,
standard library only, no network.

Verified against the bounty's three public examples (including the
38-graph random-regular practice test) and against brute force on
hundreds of small random graphs with duplicate edges.

## Layout

```text
main.py                 entrypoint: exact solver described above
.makefun/owner.json     make.fun wallet claim for this repository
LICENSE                 MIT
```
