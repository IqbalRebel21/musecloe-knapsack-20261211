# 0/1 Knapsack Blitz

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/IqbalRebel21/musecloe-knapsack-20261211/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/IqbalRebel21/musecloe-knapsack-20261211/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in one Python file, built for least CPU time:
reads the batch from `/input/<id>.in`, writes one optimal value per case to
`/output/<id>.out`.

Techniques, picked per case:

- Fast exits: everything fits, nothing usable, and per-weight grouping when
  there are many items but a tiny capacity (keep only the `floor(W/w)`
  largest values of each weight).
- Branch and bound over ratio-sorted items with a fractional-knapsack bound
  (prefix sums + bisect), tried first with a node budget scaled to the DP
  it replaces; near-equal ratios skip it.
- SWAR dynamic programming: all capacity lanes (or all value lanes, capped
  at `W+1`) packed into one big integer, one item applied with a few
  big-int operations; lane width shrinks via a fractional upper bound.
- Meet in the middle with Pareto-pruned subset keys for small `n` with
  large weights and values, including the correlated case that defeats
  branch and bound.
- Large inputs are parsed with the C JSON scanner over the separator-
  translated text; imports stay minimal and lazy.
