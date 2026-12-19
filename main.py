#!/usr/bin/env python3
"""Futoshiki Blitz solver.

Bitmask domains with queue-driven propagation: singleton elimination
across row/column peers, inequality bound trimming, static chain
bounds from the inequality graph, hidden singles in touched units,
then MRV branching with least-support value ordering.
"""
import os
import sys

# Per-size static tables, built once and reused across the batch.
_TABLES = {}
_DIGITS = ("0", "1", "2", "3", "4", "5", "6", "7", "8")
# For every possible domain mask: bits strictly above its minimum
# (what a greater inequality neighbour may keep) and bits strictly
# below its maximum (what a smaller neighbour may keep).
_KEEP_GT = [~(((d & -d) * 2 - 1) if d else 0) for d in range(256)]
_KEEP_LT = [((1 << (d.bit_length() - 1)) - 1) if d else 0 for d in range(256)]


def tables(n):
    t = _TABLES.get(n)
    if t is None:
        peers = []
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        for r in range(n):
            for c in range(n):
                p = [r * n + cc for cc in range(n) if cc != c]
                p += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(p))
        unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(n * n)]
        t = (peers, units, unit_mask)
        _TABLES[n] = t
    return t


def solve(n, givens, ineq):
    """givens: list of n*n ints (0 empty). ineq: list of (a, b), a < b.
    Returns list of n*n solved values, or None if unsatisfiable."""
    nn = n * n
    full = (1 << n) - 1
    peers, units, unit_mask = tables(n)

    gt = [[] for _ in range(nn)]   # cells that must exceed i
    lt = [[] for _ in range(nn)]   # cells that must stay below i
    for a, b in ineq:
        gt[a].append(b)
        lt[b].append(a)

    # Static chain bounds: longest inequality chain ending / starting
    # at each cell caps how small / large its value can be.
    below = [0] * nn
    above = [0] * nn
    for _ in range(n):
        changed = False
        for a, b in ineq:
            if below[b] < below[a] + 1:
                below[b] = below[a] + 1
                changed = True
            if above[a] < above[b] + 1:
                above[a] = above[b] + 1
                changed = True
        if not changed:
            break

    dom = [0] * nn
    for i in range(nn):
        lo = below[i]
        hi = n - 1 - above[i]
        if lo > hi:
            return None
        d = full & (~0 << lo) & ((1 << (hi + 1)) - 1)
        g = givens[i]
        if g:
            bit = 1 << (g - 1)
            if not d & bit:
                return None
            d = bit
        dom[i] = d

    def propagate(dom, stack, sing_done, touched):
        """Run propagation to a fixed point. Returns False on
        contradiction. Mutates dom and the sing_done bytearray."""
        peers_l, units_l, umask_l = peers, units, unit_mask
        gt_l, lt_l, full_l = gt, lt, full
        keep_gt_t, keep_lt_t = _KEEP_GT, _KEEP_LT
        push, pop = stack.append, stack.pop
        while True:
            while stack:
                i = pop()
                d = dom[i]
                if not d:
                    return False
                touched |= umask_l[i]
                if d & (d - 1) == 0 and not sing_done[i]:
                    sing_done[i] = 1
                    for p in peers_l[i]:
                        if dom[p] & d:
                            dom[p] &= ~d
                            if not dom[p]:
                                return False
                            push(p)
                # Inequality bounds: greater cells keep bits above
                # i's minimum, smaller cells keep bits below i's max.
                keep_gt = keep_gt_t[d]
                for j in gt_l[i]:
                    nd = dom[j] & keep_gt
                    if nd != dom[j]:
                        if not nd:
                            return False
                        dom[j] = nd
                        push(j)
                keep_lt = keep_lt_t[d]
                for j in lt_l[i]:
                    nd = dom[j] & keep_lt
                    if nd != dom[j]:
                        if not nd:
                            return False
                        dom[j] = nd
                        push(j)
            # Hidden singles, only in units a change touched.
            progress = False
            m = touched
            touched = 0
            while m:
                bit = m & -m
                m ^= bit
                unit = units_l[bit.bit_length() - 1]
                once = 0
                twice = 0
                singles = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once = (once | d) & ~twice
                    if d & (d - 1) == 0:
                        singles |= d
                if once | twice != full_l:
                    return False
                hidden = once & ~singles
                while hidden:
                    hb = hidden & -hidden
                    hidden ^= hb
                    for i in unit:
                        if dom[i] & hb:
                            dom[i] = hb
                            push(i)
                            progress = True
                            break
            if not progress:
                return True

    def search(dom, stack, sing_done, touched):
        if not propagate(dom, stack, sing_done, touched):
            return None
        # MRV: fewest remaining values, first such cell.
        best = -1
        best_size = n + 1
        for i, d in enumerate(dom):
            if d & (d - 1):
                size = d.bit_count()
                if size < best_size:
                    best_size = size
                    best = i
                    if size == 2:
                        break
        if best < 0:
            return dom
        # Least-support value ordering: try values fewest peers hold.
        vals = []
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            support = 0
            for p in peers[best]:
                if dom[p] & bit:
                    support += 1
            vals.append((support, bit))
        vals.sort()
        for _, bit in vals:
            child = dom[:]
            child[best] = bit
            got = search(child, [best], sing_done[:], 0)
            if got is not None:
                return got
        return None

    # Static chain bounds already encode every untouched cell's
    # inequality trims, so only singleton cells need seeding.
    seed = [i for i, d in enumerate(dom) if d & (d - 1) == 0]
    solved = search(dom, seed, bytearray(nn), (1 << (2 * n)) - 1)
    if solved is None:
        return None
    return [d.bit_length() for d in solved]


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, ineq)
        for r in range(n):
            out_lines.append(" ".join(_DIGITS[v] for v in grid[r * n:(r + 1) * n]))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    if not in_dir and os.path.isdir("/input"):
        in_dir, out_dir = "/input", "/output"
    if in_dir:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            result = solve_batch(data)
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(result)
            return
    data = sys.stdin.buffer.read()
    sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
