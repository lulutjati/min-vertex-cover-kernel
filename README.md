# Minimum Vertex Cover: Fast Exact Graph Kernel

![competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lulutjati/min-vertex-cover-kernel/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lulutjati/min-vertex-cover-kernel/reward.svg)

Entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

## Approach

Minimum vertex cover = N - (maximum independent set), and a maximum
independent set of G is a maximum clique of the complement of G. Each
connected component is solved exactly with a Tomita-style branch and
bound on the complement graph over integer bitmasks: greedy colouring of
the candidate set gives the bound, vertices are tried in reverse colour
order, and vertices are first sorted by degree in G so the bound bites
early. Very sparse bipartite components (trees, forests, grids) instead
go through a memoized branch-and-reduce search on G itself, where
degree <= 1 vertices join the independent set for free.

Pure Python 3 standard library, one file (`main.py`). It reads the single
`.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
matching `.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`), one exact
cover size per line.

## Verification

- All three kit examples match the reference outputs (practice test,
  38 random regular graphs of 40 vertices, in about 50 ms locally).
- Checked against brute force on 3,000 random small graphs (N <= 14,
  densities 0.1-0.8): no mismatches.
- Deterministic: two runs write identical bytes.

MIT licensed.
