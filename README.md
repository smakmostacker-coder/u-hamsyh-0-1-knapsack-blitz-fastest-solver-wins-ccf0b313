# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/smakmostacker-coder/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/smakmostacker-coder/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only). It reads
the batch of cases from `/input/<id>.in` and writes one maximum total value
per case to `/output/<id>.out`.

Per case it picks the cheapest exact method for the regime it is in:

- everything usable fits: the answer is the total value;
- branch and bound in density order with a fractional-knapsack bound,
  under a node limit so correlated items cannot stall it;
- a DP over capacities, or a DP over values, with the whole table packed
  into one big integer and updated fieldwise in C (SWAR): adding an item's
  value to every field at once, shifting by its weight, and taking a
  carry-free fieldwise max/min;
- meet in the middle with a Pareto-pruned half for small item counts and
  huge weights/values.

Many items sharing a small capacity are first reduced to the most valuable
`W // w` items of each weight `w`, the most that can ever be taken.
