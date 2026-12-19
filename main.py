"""Batch Futoshiki solver.

A cell's domain is one int: bit ``v`` set means value ``v`` is still allowed. Domains live
in a flat list indexed by ``r * n + c``.

Layout is cached per grid size: for every cell the tuple of row peers and the tuple of
column peers, plus the row unit and column unit index tuples.

Two things narrow the domains before any search:

1. ``chain_bounds`` walks the inequality DAG once, in topological order, so each cell gets
   a floor from the longest chain above it and a ceiling from the longest chain below it.
2. A work queue, drained as a stack over a fresh mark bytearray, reaches a fixed point over
   two rules: a cell that becomes single-valued strikes that value from its row peers and
   its column peers, and an inequality arc ``a < b`` trims b to the values above a's lowest
   remaining value and trims a to the values below b's highest. Each trim is a single AND
   against a precomputed mask table, so no shift arithmetic runs inside the loop.
   Once the queue is settled, one sweep over all 2n units finds hidden singles with the
   once/twice bit trick: ``once |= dc; twice |= once & dc`` per unit, then
   ``singles = once & ~twice``, and any cell whose mask intersects ``singles`` is forced to
   it. If the sweep changed anything the queue runs again from those cells, and the two
   alternate until neither changes anything.

Only then does search branch, on the cell with the fewest remaining values (stopping the
scan at two), recursing on a copy of the domain list seeded with just that cell and trying
values in their natural order.

Chains are only computed when the inequality arcs are acyclic; a cyclic arc list yields no
chain bounds at all rather than a partial set. Every puzzle in this bounty has exactly one
solution, so a record that comes back unsatisfiable is skipped and the rest of the batch is
still written -- a batch never dies on one malformed record.
"""

import os
import sys

sys.setrecursionlimit(10000)

_LAYOUT = {}


def layout(n):
    """Row peers, column peers, row units, column units, and the two trim masks for size n."""
    cached = _LAYOUT.get(n)
    if cached is not None:
        return cached
    cells = n * n
    rng = range(n)
    rowpeers = []
    colpeers = []
    for idx in range(cells):
        r, c = divmod(idx, n)
        base = r * n
        rowpeers.append(tuple(base + j for j in rng if j != c))
        colpeers.append(tuple(j * n + c for j in rng if j != r))
    rowunits = tuple(tuple(r * n + c for c in rng) for r in rng)
    colunits = tuple(tuple(r * n + c for r in rng) for c in rng)
    full = (1 << (n + 1)) - 2
    # higher[v]: every value strictly above v.  lower[v]: every value strictly below v.
    higher = tuple(full & ~((1 << (v + 1)) - 1) for v in range(n + 1))
    lower = tuple((1 << v) - 1 for v in range(n + 1))
    cached = (
        tuple(rowpeers),
        tuple(colpeers),
        rowunits + colunits,
        higher,
        lower,
        full,
    )
    _LAYOUT[n] = cached
    return cached


def chain_bounds(n, cons):
    """Floors and ceilings implied by the inequality chains alone."""
    cells = n * n
    up = [[] for _ in range(cells)]
    down = [[] for _ in range(cells)]
    indeg = [0] * cells
    for a, b in cons:
        up[a].append(b)
        down[b].append(a)
        indeg[b] += 1
    floor = [1] * cells
    ceiling = [n] * cells
    ready = [i for i in range(cells) if indeg[i] == 0]
    order = []
    push = order.append
    while ready:
        cell = ready.pop()
        push(cell)
        f = floor[cell]
        for nxt in up[cell]:
            if floor[nxt] <= f:
                floor[nxt] = f + 1
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                ready.append(nxt)
    # A cell still carrying indegree was never emitted, which means the arcs reachable from
    # it form a cycle: no topological order exists, so no longest chain exists either. Half a
    # set of bounds is worse than none, because the cells outside the cycle would be narrowed
    # while the cells inside it kept full domains and the two sets would disagree. Fall back to
    # the trivial window (1..n) for the whole grid and let propagation report the contradiction.
    if len(order) != cells:
        return [1] * cells, [n] * cells, up, down
    for cell in reversed(order):
        c = ceiling[cell]
        for prev in down[cell]:
            if ceiling[prev] >= c:
                ceiling[prev] = c - 1
    return floor, ceiling, up, down


def solve(n, clues, cons):
    cells = n * n
    rowpeers, colpeers, units, higher, lower, full = layout(n)
    floor, ceiling, up, down = chain_bounds(n, cons)

    dom = []
    for i in range(cells):
        low = floor[i]
        high = ceiling[i]
        if low > high:
            return None
        dom.append(((1 << (high + 1)) - 1) & ~((1 << low) - 1))
    for i, v in enumerate(clues):
        if v:
            bit = 1 << v
            if not (dom[i] & bit):
                return None
            dom[i] = bit

    def propagate(d, work):
        # Fresh mark bytearray every call: no state survives from an earlier run.
        inq = bytearray(cells)
        stack = []
        for i in work:
            if not inq[i]:
                inq[i] = 1
                stack.append(i)
        push = stack.append
        pop = stack.pop
        while stack:
            i = pop()
            inq[i] = 0
            di = d[i]
            if di == 0:
                return False
            if di & (di - 1):
                # still open: only the arcs can tighten it
                for b in up[i]:
                    db = d[b] & higher[(di & -di).bit_length() - 1]
                    if db != d[b]:
                        if db == 0:
                            return False
                        d[b] = db
                        if not inq[b]:
                            inq[b] = 1
                            push(b)
                for a in down[i]:
                    da = d[a] & lower[di.bit_length() - 1]
                    if da != d[a]:
                        if da == 0:
                            return False
                        d[a] = da
                        if not inq[a]:
                            inq[a] = 1
                            push(a)
                continue
            # settled: strike this value from row peers and column peers
            for p in rowpeers[i]:
                dp = d[p] & ~di
                if dp != d[p]:
                    if dp == 0:
                        return False
                    d[p] = dp
                    if not inq[p]:
                        inq[p] = 1
                        push(p)
            for p in colpeers[i]:
                dp = d[p] & ~di
                if dp != d[p]:
                    if dp == 0:
                        return False
                    d[p] = dp
                    if not inq[p]:
                        inq[p] = 1
                        push(p)
            for b in up[i]:
                db = d[b] & higher[(di & -di).bit_length() - 1]
                if db != d[b]:
                    if db == 0:
                        return False
                    d[b] = db
                    if not inq[b]:
                        inq[b] = 1
                        push(b)
            for a in down[i]:
                da = d[a] & lower[di.bit_length() - 1]
                if da != d[a]:
                    if da == 0:
                        return False
                    d[a] = da
                    if not inq[a]:
                        inq[a] = 1
                        push(a)
        return True

    def hidden_singles(d):
        """One full sweep over all 2n units; returns the cells that were forced."""
        changed = []
        for unit in units:
            once = 0
            twice = 0
            for cell in unit:
                dc = d[cell]
                twice |= once & dc
                once |= dc
            singles = once & ~twice & full
            if singles:
                for cell in unit:
                    dc = d[cell]
                    ms = dc & singles
                    if ms and ms != dc:
                        d[cell] = ms
                        changed.append(cell)
        return changed

    def search(d, work):
        if not propagate(d, work):
            return None
        while True:
            changed = hidden_singles(d)
            if not changed:
                break
            if not propagate(d, changed):
                return None
        best = -1
        bestn = n + 1
        for i in range(cells):
            cnt = d[i].bit_count()
            if cnt == 1:
                continue
            if cnt == 0:
                return None
            if cnt < bestn:
                best = i
                bestn = cnt
                if cnt == 2:
                    break
        if best < 0:
            return d
        mask = d[best]
        for v in range(1, n + 1):
            bit = 1 << v
            if not (mask & bit):
                continue
            branch = d[:]
            branch[best] = bit
            got = search(branch, (best,))
            if got is not None:
                return got
        return None

    solved = search(dom, range(cells))
    if solved is None:
        return None
    return [[solved[r * n + c].bit_length() - 1 for c in range(n)] for r in range(n)]


def parse(text):
    it = iter(text.split())
    out = []
    for _ in range(int(next(it))):
        n = int(next(it))
        k = int(next(it))
        clues = [int(next(it)) for _ in range(n * n)]
        cons = [(int(next(it)), int(next(it)), int(next(it)), int(next(it))) for _ in range(k)]
        out.append((n, clues, [(a * n + b, c * n + d) for (a, b, c, d) in cons]))
    return out


def run(text):
    chunks = []
    for (n, clues, cons) in parse(text):
        grid = solve(n, clues, cons)
        if grid is None:
            # Every puzzle in this bounty has exactly one solution, so an unsat result means a
            # malformed record. Drop just that record and keep the rest of the batch.
            continue
        chunks.append('\n'.join(' '.join(str(x) for x in row) for row in grid))
    return '\n'.join(chunks) + '\n'


def main():
    src = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    dst = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    if not os.path.isdir(src):
        sys.stdout.write(run(sys.stdin.read()))
        return
    os.makedirs(dst, exist_ok=True)
    for name in sorted(os.listdir(src)):
        if not name.endswith('.in'):
            continue
        with open(os.path.join(src, name)) as fh:
            body = run(fh.read())
        with open(os.path.join(dst, name[:-3] + '.out'), 'w') as fh:
            fh.write(body)


if __name__ == '__main__':
    main()
