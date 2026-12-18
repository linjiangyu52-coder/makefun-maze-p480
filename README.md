# Two Frontiers, One Byte Grid

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/linjiangyu52-coder/makefun-maze-p480/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/linjiangyu52-coder/makefun-maze-p480/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

An entry for [Fastest Python 3.13 Maze Shortest-Path Solver](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) on make.fun.

`main.py` reads the mazes from the single file in `/input` and writes
one answer per maze to the matching file in `/output`: the number of
moves in a shortest 4-directional path from `S` to `E`, or `-1` when
`E` is unreachable.

How it stays fast:

- A maze with no walls is answered with the Manhattan distance.
- A large maze with very few walls is solved with A* (Manhattan
  heuristic, deepest-first tie-breaking, heap entries packed into
  single integers), with an expansion cap that falls back to the
  search below.
- Everything else uses bidirectional breadth-first search, always
  expanding the smaller frontier a level at a time, over a byte grid
  padded with a wall border so neighbour steps need no bounds
  checks. Visited cells are marked in place; a parallel distance
  list makes the first meeting of the two frontiers exact.

Verified against the kit's three public examples and fuzzed against
a plain reference BFS on thousands of random small mazes.

Run it with:

```sh
python3 main.py
```
