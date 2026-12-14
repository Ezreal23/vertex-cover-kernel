# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Ezreal23/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Ezreal23/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of undirected graphs
(up to 64 graphs of up to 40 vertices), as fast as pure Python allows.

The program splits each graph into connected components and
kernelises each component by repeatedly taking vertices of degree at
most one into a maximum independent set (deleting them and their
neighbour). The remaining core is solved exactly over integer
bitmasks, by whichever search fits it: a maximum-independent-set
branch and bound with degree-2 folding and a greedy clique-cover
bound for sparse and medium graphs, or a Tomita-style maximum-clique
search on the complement graph with a greedy colouring bound for
dense graphs with a small independent set. The minimum vertex cover
size is `N` minus the maximum independent set size.

## Run

```sh
python3 -P -s main.py
```

Reads the single batch file in `$MAKEFUN_INPUT_DIR` (or `/input` if
that variable is not set) and writes one answer per graph, in input
order, to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR`
(or `/output`).

## License

MIT — see [LICENSE](LICENSE).
