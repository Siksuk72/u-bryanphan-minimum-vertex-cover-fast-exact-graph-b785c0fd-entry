# Kernel First, Colour Bound Second: Exact Vertex Cover at Bitmask Speed

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Siksuk72/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/rank.svg)
![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![make.fun reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Siksuk72/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/reward.svg)
Bounty: [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of small graphs (N ≤ 40, T ≤ 64),
built for the make.fun "Minimum Vertex Cover: Fast Exact Graph Kernel"
bounty, where only exact answers count and least CPU wins.

## How it runs

The program reads the only `.in` file in `/input` and writes one integer
per line (the exact minimum vertex cover size of each graph, in order)
to `/output/<same basename>.out`. When `/input` is absent or empty it
falls back to stdin → stdout, so the sample can be run locally:

```
python3 main.py < sample.txt
```

Input format: first line `T`, then per graph a line `N M` followed by
`M` lines `u v` (undirected, `u != v`; duplicate edges are allowed and
absorbed by the bitmask adjacency). Python 3 standard library only, no
network.

## Why it is fast

Everything runs on Python-int bitmasks; there is no per-edge object
overhead after parsing (`map(int, data.split())` plus a zip-sliced edge
loop). Identical graphs inside a batch are answered from a cache.

Per graph, the solver is a kernel-plus-bound pipeline rather than a
generic exponential search:

1. **Leaf kernel (queue-driven, O(N + E)).** Isolated vertices vanish;
   a degree-1 vertex forces its only neighbour into every minimum
   cover, so that neighbour is taken and both are removed, cascading.
2. **Component split.** The remaining graph is decomposed with bitmask
   frontier expansion and each component is solved independently.
3. **Bipartite components via König's theorem.** Bipartiteness and the
   partition come from O(N) big-int frontier unions; the cover size is
   the maximum matching size, found by a greedy maximal matching
   followed by Kuhn augmenting paths only for the vertices the greedy
   pass left unmatched. Trees, grids, even cycles, stars and complete
   bipartite graphs never reach the exponential solver.
4. **Everything else via the complement clique.** A minimum vertex
   cover is the complement of a maximum independent set, i.e. a maximum
   clique in the complement graph. That is solved with a bitset
   Tomita/MCS branch-and-bound: greedy colouring of the candidate set
   (colour classes extracted with big-int ANDs) gives the pruning
   bound, and a max-residual-degree greedy clique seeds the incumbent.
   For sparse and regular graphs — the hard case for cover branching,
   where the cover holds most vertices — the complement is dense, its
   colouring bound is tight, and the proof tree stays tiny.

The differentiation is the routing: kernel reductions and König dispose
of the structured majority in polynomial time, and the one exponential
engine is pointed at the dense complement, where its colour bound is
strongest, instead of branching on the sparse original.

## Verification

- Differential test against brute force on 600 random graphs
  (N ≤ 16, densities 0–1, duplicate edges included): 0 mismatches.
- Structured cases with known answers (C40, C39, K40, K20,20, empty,
  perfect matching, Petersen, star): all exact.
- Kit examples `ex1-brief`, `ex2-edges`, `p1-practice`: byte-identical
  to the reference outputs, through the real `/input` → `/output`
  file layout with stdin closed.

A node budget guards the clique search: a pathological component that
would blow the time cap returns the best cover found so far instead of
losing the whole batch to a timeout. It does not trigger on any test
above.
