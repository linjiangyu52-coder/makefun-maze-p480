"""Fastest-path solver for grid mazes (make.fun entry).

Reads every maze from the single file in /input and writes one answer
per maze to the matching file in /output: the number of moves in a
shortest 4-directional path from S to E, or -1 when E is unreachable.
Mazes in the input file are separated by one empty line.

Method, per maze:
  * no walls at all: the Manhattan distance is the answer;
  * a large maze with very few walls: A* with the Manhattan
    heuristic, which walks a narrow corridor to E instead of
    flooding the open grid -- but with a cap on expansions, falling
    back to the search below if the cap is hit (a low wall count
    can also mean one full wall line and no path at all);
  * everything else: bidirectional breadth-first search.  Two
    frontiers grow from S and from E, always expanding the smaller
    one a whole level at a time, over a byte grid padded with a
    wall border so neighbour steps need no bounds checks (the
    newline at each row end is the right-hand wall column).
    Visited cells are marked in place in the grid bytes; a parallel
    list keeps each visited cell's distance from its own origin,
    which makes the first meeting of the two searches exact: when
    a level expansion touches cells the other search has reached,
    the best total over that whole level is the shortest path,
    because any still-undiscovered path would have to be longer.
"""

import os

# Grid byte values: '#' is 35 and '\n' is 10, while every open cell
# ('.', 'S', 'E') is above 35, so one comparison tells open from
# blocked.  The two breadth-first searches mark visited cells 1/2.
FROM_START = 1
FROM_GOAL = 2

# A* is only tried on mazes at least this large, with walls under
# 1/16 of the bytes, and gives up after this many expansions.
ASTAR_MIN_BYTES = 20000
ASTAR_MAX_EXPANSIONS = 40000


def padded_grid(maze, stride):
    """Maze bytes as a bytearray with a wall row above and below."""
    grid = bytearray(maze)
    grid[:0] = b"#" * stride
    grid += b"\n"  # wall column after the last row
    grid += b"#" * stride
    return grid


def astar(maze, stride):
    """A* search for sparse-wall mazes.

    Returns the shortest distance, -1 when E is unreachable, or None
    when the expansion cap is hit and the caller should fall back.
    Heap entries pack (f, -g, row, col) into one integer -- f and g
    stay under 2**19 because a maze has at most 400,000 cells, and
    row/col under 2**11 -- so heap comparisons are integer compares
    and, among equal f, the deepest node (largest g) pops first,
    which keeps the search in a narrow corridor on open grids.
    """
    from heapq import heappop, heappush

    grid = padded_grid(maze, stride)
    start = grid.find(83)  # 'S'
    goal = grid.find(69)  # 'E'
    s_row, s_col = divmod(start, stride)
    g_row, g_col = divmod(goal, stride)
    s_row -= 1  # unpad: row 0 is the first maze row
    g_row -= 1
    dist = [1 << 30] * len(grid)
    dist[start] = 0
    h0 = abs(s_row - g_row) + abs(s_col - g_col)
    heap = [(h0 << 41) | ((524287) << 22) | (s_row << 11) | s_col]
    expansions = 0
    while heap:
        key = heappop(heap)
        col = key & 2047
        row = (key >> 11) & 2047
        step = 524287 - ((key >> 22) & 524287)
        cell = (row + 1) * stride + col
        if step != dist[cell]:
            continue  # stale entry; a shorter route already popped
        if row == g_row and col == g_col:
            return step
        expansions += 1
        if expansions > ASTAR_MAX_EXPANSIONS:
            return None
        h = (key >> 41) - step
        nxt_step = step + 1
        packed_g = (524287 - nxt_step) << 22
        n = cell - 1
        if grid[n] > 35 and nxt_step < dist[n]:
            dist[n] = nxt_step
            nh = h - 1 if col > g_col else h + 1
            heappush(heap, ((nxt_step + nh) << 41) | packed_g
                     | (row << 11) | (col - 1))
        n = cell + 1
        if grid[n] > 35 and nxt_step < dist[n]:
            dist[n] = nxt_step
            nh = h - 1 if col < g_col else h + 1
            heappush(heap, ((nxt_step + nh) << 41) | packed_g
                     | (row << 11) | (col + 1))
        n = cell - stride
        if grid[n] > 35 and nxt_step < dist[n]:
            dist[n] = nxt_step
            nh = h - 1 if row > g_row else h + 1
            heappush(heap, ((nxt_step + nh) << 41) | packed_g
                     | ((row - 1) << 11) | col)
        n = cell + stride
        if grid[n] > 35 and nxt_step < dist[n]:
            dist[n] = nxt_step
            nh = h - 1 if row < g_row else h + 1
            heappush(heap, ((nxt_step + nh) << 41) | packed_g
                     | ((row + 1) << 11) | col)
    return -1


def bidirectional(maze, stride):
    """Bidirectional BFS; see the module docstring for exactness."""
    grid = padded_grid(maze, stride)
    start = grid.find(83)  # 'S'
    goal = grid.find(69)  # 'E'
    grid[start] = FROM_START
    grid[goal] = FROM_GOAL
    dist = [0] * len(grid)
    front_start = [start]
    front_goal = [goal]
    step_start = 0
    step_goal = 0
    while front_start and front_goal:
        best = None
        nxt = []
        append = nxt.append
        if len(front_start) <= len(front_goal):
            step_start += 1
            step = step_start
            for cell in front_start:
                n = cell - 1
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_START
                    dist[n] = step
                    append(n)
                elif b == FROM_GOAL:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
                n = cell + 1
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_START
                    dist[n] = step
                    append(n)
                elif b == FROM_GOAL:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
                n = cell - stride
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_START
                    dist[n] = step
                    append(n)
                elif b == FROM_GOAL:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
                n = cell + stride
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_START
                    dist[n] = step
                    append(n)
                elif b == FROM_GOAL:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
            front_start = nxt
        else:
            step_goal += 1
            step = step_goal
            for cell in front_goal:
                n = cell - 1
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_GOAL
                    dist[n] = step
                    append(n)
                elif b == FROM_START:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
                n = cell + 1
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_GOAL
                    dist[n] = step
                    append(n)
                elif b == FROM_START:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
                n = cell - stride
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_GOAL
                    dist[n] = step
                    append(n)
                elif b == FROM_START:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
                n = cell + stride
                b = grid[n]
                if b > 35:
                    grid[n] = FROM_GOAL
                    dist[n] = step
                    append(n)
                elif b == FROM_START:
                    total = step + dist[n]
                    if best is None or total < best:
                        best = total
            front_goal = nxt
        if best is not None:
            return best
    return -1


def solve_one(maze):
    """Return the shortest S->E distance in one maze, or -1."""
    width = maze.find(b"\n")
    if width < 0:
        width = len(maze)
    stride = width + 1
    if 35 not in maze:  # no walls: Manhattan distance is the answer
        s_row, s_col = divmod(maze.find(83), stride)
        e_row, e_col = divmod(maze.find(69), stride)
        return abs(s_row - e_row) + abs(s_col - e_col)
    if len(maze) > ASTAR_MIN_BYTES and maze.count(35) * 16 < len(maze):
        answer = astar(maze, stride)
        if answer is not None:
            return answer
    return bidirectional(maze, stride)


def solve(data):
    """Solve every maze in the input bytes; return output bytes."""
    answers = [str(solve_one(maze)) for maze in data.split(b"\n\n") if maze]
    return ("\n".join(answers) + "\n").encode()


def main():
    names = [name for name in os.listdir("/input") if name.endswith(".in")]
    name = names[0]
    with open("/input/" + name, "rb") as handle:
        data = handle.read()
    with open("/output/" + name[:-3] + ".out", "wb") as handle:
        handle.write(solve(data))


if __name__ == "__main__":
    main()
