"""Batch Futoshiki solver.

Bit ``v`` of a cell's domain means value ``v`` is still allowed. Three things happen
before any search:

1. Inequality chains give each cell a floor and a ceiling. A cell at the top of a chain of
   length L cannot hold anything below L + 1, and a cell at the bottom cannot hold anything
   above N - L. Both are computed once by a topological walk of the inequality graph.
2. Propagation runs to a fixed point over two rules: a settled cell strikes its value from
   its row and column peers, and an inequality pushes the floor of the higher cell and the
   ceiling of the lower one.
3. Only then does search split the tightest remaining cell, trying values nearest the middle
   of its range first, which keeps sparse grids from thrashing.

Layouts are cached per grid size, so a batch pays for them once.
"""

import os
import sys

sys.setrecursionlimit(10000)

_LAYOUT = {}


def layout(n):
    """Peers, units and inequality-free structure for grid size n, built once."""
    cached = _LAYOUT.get(n)
    if cached is not None:
        return cached
    cells = n * n
    peers = []
    for idx in range(cells):
        r, c = divmod(idx, n)
        group = [r * n + j for j in range(n) if j != c]
        group += [j * n + c for j in range(n) if j != r]
        peers.append(tuple(group))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    cached = (tuple(peers), tuple(units))
    _LAYOUT[n] = cached
    return cached


def chain_bounds(n, cons):
    """Floors and ceilings implied by inequality chains alone."""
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
    while ready:
        cell = ready.pop()
        order.append(cell)
        for nxt in up[cell]:
            if floor[nxt] <= floor[cell]:
                floor[nxt] = floor[cell] + 1
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                ready.append(nxt)
    for cell in reversed(order):
        for prev in down[cell]:
            if ceiling[prev] >= ceiling[cell]:
                ceiling[prev] = ceiling[cell] - 1
    return floor, ceiling, up, down


def solve(n, clues, cons):
    cells = n * n
    full = ((1 << (n + 1)) - 2)
    peers, units = layout(n)
    floor, ceiling, up, down = chain_bounds(n, cons)

    dom = []
    for i in range(cells):
        low = max(1, floor[i])
        high = min(n, ceiling[i])
        if low > high:
            return None
        dom.append(full & ~((1 << low) - 1) & ((1 << (high + 1)) - 1))
    for i, v in enumerate(clues):
        if v:
            dom[i] = 1 << v
            if not (dom[i] & full):
                return None

    # Peers of an inequality arc are not the row/column peers, so the two are separate.
    def propagate(d, work):
        inq = bytearray(cells)
        for i in work:
            inq[i] = 1
        stack = list(work)
        while stack:
            i = stack.pop()
            inq[i] = 0
            di = d[i]
            if di == 0:
                return False
            if di & (di - 1) == 0:
                # settled: strike this value from row and column peers
                for p in peers[i]:
                    dp = d[p] & ~di
                    if dp != d[p]:
                        if dp == 0:
                            return False
                        d[p] = dp
                        if not inq[p]:
                            inq[p] = 1
                            stack.append(p)
            # an arc a < b: b's floor rises above a's smallest, a's ceiling falls below b's largest
            for b in up[i]:
                lowest = (di & -di).bit_length() - 1
                keep = full & ~((1 << (lowest + 1)) - 1)
                db = d[b] & keep
                if db != d[b]:
                    if db == 0:
                        return False
                    d[b] = db
                    if not inq[b]:
                        inq[b] = 1
                        stack.append(b)
            for a in down[i]:
                highest = di.bit_length() - 1
                keep = (1 << highest) - 1
                da = d[a] & keep
                if da != d[a]:
                    if da == 0:
                        return False
                    d[a] = da
                    if not inq[a]:
                        inq[a] = 1
                        stack.append(a)
        return True

    # Hidden singles: a value with exactly one home in a unit must go there.
    def hidden_singles(d, work):
        changed = []
        touched = set()
        for i in work:
            r, c = divmod(i, n)
            touched.add(('r', r))
            touched.add(('c', c))
        for kind, k in touched:
            unit = units[k] if kind == 'r' else units[n + k]
            seen_once = {}
            multi = 0
            for cell in unit:
                dc = d[cell]
                multi |= seen_once.get('multi', 0)
                for v in range(1, n + 1):
                    bit = 1 << v
                    if dc & bit:
                        if bit in seen_once:
                            seen_once[bit] = -1
                        else:
                            seen_once[bit] = cell
            for bit, host in seen_once.items():
                if bit == 'multi' or host < 0:
                    continue
                if d[host] != bit:
                    d[host] = bit
                    changed.append(host)
        return changed

    def search(d):
        if not propagate(d, list(range(cells))):
            return None
        hs = hidden_singles(d, range(cells))
        if hs and not propagate(d, hs):
            return None
        # pick the tightest undecided cell
        best = -1
        bestn = n + 1
        for i in range(cells):
            cnt = d[i].bit_count()
            if cnt == 0:
                return None
            if cnt > 1 and cnt < bestn:
                best, bestn = i, cnt
                if cnt == 2:
                    break
        if best < 0:
            return d
        # values nearest the middle of the range first
        mask = d[best]
        values = [v for v in range(1, n + 1) if mask >> v & 1]
        mid = (min(values) + max(values)) / 2
        values.sort(key=lambda v: abs(v - mid))
        for v in values:
            branch = d[:]
            branch[best] = 1 << v
            got = propagate(branch, [best])
            if not got:
                continue
            more = hidden_singles(branch, [best])
            if more and not propagate(branch, more):
                continue
            result = search(branch)
            if result is not None:
                return result
        return None

    solved = search(dom)
    if solved is None:
        return None
    return [[(solved[r * n + c].bit_length() - 1) for c in range(n)] for r in range(n)]


def parse(text):
    it = iter(text.split())
    out = []
    for _ in range(int(next(it))):
        n = int(next(it)); k = int(next(it))
        clues = [int(next(it)) for _ in range(n * n)]
        cons = [(int(next(it)), int(next(it)), int(next(it)), int(next(it))) for _ in range(k)]
        out.append((n, clues, [(a * n + b, c * n + d) for (a, b, c, d) in cons]))
    return out


def run(text):
    chunks = []
    for (n, clues, cons) in parse(text):
        grid = solve(n, clues, cons)
        if grid is None:
            raise SystemExit('unsolvable puzzle')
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
