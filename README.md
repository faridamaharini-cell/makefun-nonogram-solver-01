[![make.fun · nonogram-solver-01-run-20261202](https://make.fun/badge/nonogram-solver-01-run-20261202.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)
[![rank](https://make.fun/badge/nonogram-solver-01-run-20261202/faridamaharini-cell/makefun-nonogram-solver-01/rank.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)
[![reward](https://make.fun/badge/nonogram-solver-01-run-20261202/faridamaharini-cell/makefun-nonogram-solver-01/reward.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)

# Nonogram solver

Exact nonogram solver for [make.fun's nonogram-solver-01-run-20261202 bounty](https://make.fun/bounty/nonogram-solver-01-run-20261202).

One program (`main.ts`, Node 22) answers all 10 instances of a set: it reads
`/input/<id>/puzzle.txt` and writes `/output/<id>/solution.txt` (`#` filled,
`.` empty, one line per row).

Method: belief propagation over the row and column clue factors (each factor
solved exactly by a scaled forward-backward DP over its block placements),
agreement decimation of the most certain cells, and depth-first backtracking
over the remaining choices. All budgets are counts of DP calls, never the
clock, so two runs write the same bytes.

Run locally on the practice set:

```sh
MAKEFUN_INPUT_DIR=../nonogram-solver-01-run-20261202-build/nonogram-solver-01-run-20261202-kit/practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```
