"""Futoshiki Blitz solver.

Bitmask domains with cascading propagation: singleton elimination
batched per row/column (only the cross unit's count moves per peer),
inequality bound pushes, and hidden singles from per-unit value
counts.  Branching picks the fewest-candidate cell (inequality degree
breaks ties); values are tried in an order biased by the cell's
inequality position and peer support.  State is copied on branch.
Mask facts (popcount, extremes, bit values) come from 256-entry
tables so the hot loops avoid method calls.
"""
import os
import sys

sys.setrecursionlimit(10000)

POP = [bin(i).count("1") for i in range(256)]
MINV = [((i & -i).bit_length() if i else 0) for i in range(256)]
MAXV = [i.bit_length() for i in range(256)]
BITVAL = [0] * 256
for _v in range(1, 9):
    BITVAL[1 << (_v - 1)] = _v

_STRUCT = {}


def _struct(n):
    """Per-size peer/unit tables, built once and reused across puzzles."""
    st = _STRUCT.get(n)
    if st is None:
        nn = n * n
        stride = n + 1
        row_peers = []
        col_peers = []
        row_cells = []
        col_cells = []
        off1 = []
        off2 = []
        for i in range(nn):
            r, c = divmod(i, n)
            row = [r * n + k for k in range(n)]
            col = [k * n + c for k in range(n)]
            row_cells.append(row)
            col_cells.append(col)
            row_peers.append([x for x in row if x != i])
            col_peers.append([x for x in col if x != i])
            off1.append(r * stride)
            off2.append((n + c) * stride)
        full = (1 << n) - 1
        # gt[m]: values > m ; lt[m]: values < m   (m in 0..n+1)
        gt = [full & ~((1 << m) - 1) if m <= n else 0 for m in range(n + 2)]
        lt = [(1 << (m - 1)) - 1 if m >= 1 else 0 for m in range(n + 2)]
        st = (row_peers, col_peers, row_cells, col_cells,
              off1, off2, full, gt, lt)
        _STRUCT[n] = st
    return st


def _solve_one(n, givens, ineqs, out):
    (row_peers, col_peers, row_cells, col_cells,
     off1, off2, full, gt, lt) = _struct(n)
    nn = n * n
    stride = n + 1

    # smaller[a] holds cells that must exceed a; larger[b] cells that
    # must stay below b.  ineqs is a flat [a, b, a, b, ...] list.
    smaller = [[] for _ in range(nn)]
    larger = [[] for _ in range(nn)]
    for x in range(0, len(ineqs), 2):
        a = ineqs[x]
        b = ineqs[x + 1]
        smaller[a].append(b)
        larger[b].append(a)

    dom = [(1 << (g - 1)) if g else full for g in givens]
    # Every unit starts with all n cells holding every value; givens
    # then subtract the values they rule out.
    cnt = [n] * (2 * n * stride)
    for i, g in enumerate(givens):
        if g:
            o1 = off1[i]
            o2 = off2[i]
            m = full ^ (1 << (g - 1))
            while m:
                bit = m & -m
                v = BITVAL[bit]
                cnt[o1 + v] -= 1
                cnt[o2 + v] -= 1
                m ^= bit

    def elim(dom, cnt, i, row_peers=row_peers, col_peers=col_peers,
             row_cells=row_cells, col_cells=col_cells, off1=off1,
             off2=off2, smaller=smaller, larger=larger, gt=gt, lt=lt,
             BITVAL=BITVAL, MINV=MINV, MAXV=MAXV):
        """Cell i is a singleton: remove its value from row/col peers.

        Per peer only the cross unit's count moves (with its hidden
        single check); the singleton's own unit count is settled in
        one subtraction per side once the side is done.
        """
        bit = dom[i]
        v = BITVAL[bit]
        for peers_i, cross_off, cross_cells, own_slot in (
                (row_peers[i], off2, col_cells, off1[i] + v),
                (col_peers[i], off1, row_cells, off2[i] + v)):
            removed_peers = 0
            for p in peers_i:
                d = dom[p]
                if not d & bit:
                    continue
                new = d ^ bit
                if not new:
                    return False
                dom[p] = new
                removed_peers += 1
                co = cross_off[p] + v
                c = cnt[co] - 1
                cnt[co] = c
                if c == 0:
                    return False
                if c == 1:
                    for j in cross_cells[p]:
                        if dom[j] & bit:
                            if dom[j] != bit and not shrink(dom, cnt, j, bit):
                                return False
                            break
                if new & (new - 1) == 0:
                    if not elim(dom, cnt, p):
                        return False
                if bit & ((new & -new) - 1):
                    keep_gt = gt[MINV[new]]
                    for j in smaller[p]:
                        if dom[j] & ~keep_gt and not shrink(dom, cnt, j,
                                                            keep_gt):
                            return False
                if bit >> MAXV[new]:
                    keep_lt = lt[MAXV[new]]
                    for j in larger[p]:
                        if dom[j] & ~keep_lt and not shrink(dom, cnt, j,
                                                            keep_lt):
                            return False
            cnt[own_slot] -= removed_peers
        return True

    def shrink(dom, cnt, i, keep, smaller=smaller, larger=larger,
               row_cells=row_cells, col_cells=col_cells,
               off1=off1, off2=off2, gt=gt, lt=lt,
               BITVAL=BITVAL, MINV=MINV, MAXV=MAXV):
        """Shrink cell i to dom[i] & keep, cascading all consequences."""
        old = dom[i]
        new = old & keep
        if new == old:
            return True
        if not new:
            return False
        dom[i] = new
        removed = old ^ new
        o1 = off1[i]
        o2 = off2[i]
        m = removed
        while m:
            bit = m & -m
            v = BITVAL[bit]
            m ^= bit
            c1 = cnt[o1 + v] - 1
            cnt[o1 + v] = c1
            if c1 == 0:
                return False
            if c1 == 1:
                for j in row_cells[i]:
                    if dom[j] & bit:
                        if dom[j] != bit and not shrink(dom, cnt, j, bit):
                            return False
                        break
            c2 = cnt[o2 + v] - 1
            cnt[o2 + v] = c2
            if c2 == 0:
                return False
            if c2 == 1:
                for j in col_cells[i]:
                    if dom[j] & bit:
                        if dom[j] != bit and not shrink(dom, cnt, j, bit):
                            return False
                        break
        if new & (new - 1) == 0:
            if not elim(dom, cnt, i):
                return False
        if removed & ((new & -new) - 1):
            keep_gt = gt[MINV[new]]
            for j in smaller[i]:
                if dom[j] & ~keep_gt and not shrink(dom, cnt, j, keep_gt):
                    return False
        if removed >> MAXV[new]:
            keep_lt = lt[MAXV[new]]
            for j in larger[i]:
                if dom[j] & ~keep_lt and not shrink(dom, cnt, j, keep_lt):
                    return False
        return True

    def search(dom, cnt, smaller=smaller, larger=larger, off1=off1,
               off2=off2, POP=POP, BITVAL=BITVAL):
        best = -1
        best_key = 1 << 30
        for i, d in enumerate(dom):
            if d & (d - 1):
                key = (POP[d] << 5) - len(smaller[i]) - len(larger[i])
                if key < best_key:
                    best_key = key
                    best = i
        if best < 0:
            return dom
        # Value order: inequality position first (a cell that must sit
        # above others tends to hold a large value), peer support as a
        # smaller correction.
        net = len(smaller[best]) - len(larger[best])
        o1 = off1[best]
        o2 = off2[best]
        m = dom[best]
        bits = []
        while m:
            bit = m & -m
            m ^= bit
            v = BITVAL[bit]
            bits.append((cnt[o1 + v] + cnt[o2 + v] - 4 * net * v, bit))
        bits.sort()
        for _key, bit in bits:
            d2 = dom[:]
            c2 = cnt[:]
            if shrink(d2, c2, best, bit):
                got = search(d2, c2)
                if got is not None:
                    return got
        return None

    ok = True
    for i, g in enumerate(givens):
        if g and not elim(dom, cnt, i):
            ok = False
            break
    if ok:
        for x in range(0, len(ineqs), 2):
            a = ineqs[x]
            b = ineqs[x + 1]
            keep_gt = gt[MINV[dom[a]]]
            if dom[b] & ~keep_gt and not shrink(dom, cnt, b, keep_gt):
                ok = False
                break
            keep_lt = lt[MAXV[dom[b]]]
            if dom[a] & ~keep_lt and not shrink(dom, cnt, a, keep_lt):
                ok = False
                break
    if ok:
        sol = search(dom, cnt)
        if sol is None:
            sol = dom
    else:
        sol = dom

    app = out.append
    for r in range(n):
        base = r * n
        for c in range(n):
            d = sol[base + c]
            app(48 + MINV[d] if d else 48)
            app(32 if c < n - 1 else 10)


def solve_batch(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = bytearray()
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        ineqs = []
        app = ineqs.append
        for _ in range(k):
            app(nums[pos] * n + nums[pos + 1])
            app(nums[pos + 2] * n + nums[pos + 3])
            pos += 4
        _solve_one(n, givens, ineqs, out)
    return bytes(out)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            result = solve_batch(data)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
                fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
