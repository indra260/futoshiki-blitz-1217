"""Futoshiki Blitz solver.

Bitmask domains, queue propagation (batched singleton elimination
plus inequality bound trimming), incremental hidden singles via
exact per-unit value counts, MRV branching (degree tie-break among
two-value cells) with least-support value ordering. State is copied
per branch; the copies are small flat lists.
"""
import os
import sys

# ABOVE[m]: bits above the lowest set bit of m; BELOW[m]: bits below
# the highest set bit. Bit v (1..8) represents value v.
ABOVE = [0] * 512
BELOW = [0] * 512
for _m in range(1, 512):
    _lo = (_m & -_m).bit_length() - 1
    _hi = _m.bit_length() - 1
    ABOVE[_m] = 0x1FE & ~((1 << (_lo + 1)) - 1)
    BELOW[_m] = (1 << _hi) - 2 if _hi >= 2 else 0
BITVAL = [0] * 512
for _v in range(1, 9):
    BITVAL[1 << _v] = _v
POP = [bin(i).count("1") for i in range(512)]

_tables = {}
_DIG = [b"", b"1", b"2", b"3", b"4", b"5", b"6", b"7", b"8"]


def tables(n):
    t = _tables.get(n)
    if t is None:
        nn = n * n
        stride = n + 1
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        row_peers, col_peers, ro, co, runit, cunit = [], [], [], [], [], []
        for i in range(nn):
            r, c = divmod(i, n)
            ro.append(r * stride)
            co.append((n + c) * stride)
            runit.append(units[r])
            cunit.append(units[n + c])
            row_peers.append(tuple(r * n + cc for cc in range(n)
                                   if cc != c))
            col_peers.append(tuple(rr * n + c for rr in range(n)
                                   if rr != r))
        t = (row_peers, col_peers, units, ro, co, runit, cunit,
             (1 << (n + 1)) - 2)
        _tables[n] = t
    return t


def solve_one(n, givens, flat, k):
    """givens: nn ints (0=empty); flat: 4k inequality coordinates."""
    nn = n * n
    row_peers, col_peers, units, ro, co, runit, cunit, full = tables(n)
    stride = n + 1
    greater = [[] for _ in range(nn)]
    lesser = [[] for _ in range(nn)]
    degree = [0] * nn
    ineqs = []
    for t in range(k):
        a = flat[4 * t] * n + flat[4 * t + 1]
        b = flat[4 * t + 2] * n + flat[4 * t + 3]
        ineqs.append((a, b))
        greater[a].append(b)
        lesser[b].append(a)
        degree[a] += 1
        degree[b] += 1
    # static domain bounds from longest inequality chains
    lo = [1] * nn
    hi = [n] * nn
    for _ in range(n):
        changed = False
        for a, b in ineqs:
            if lo[b] <= lo[a]:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] >= hi[b]:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break
    # cnt[unit*stride + v]: holders of value v in that row/column unit
    dom = [0] * nn
    cnt = [0] * (2 * n * stride)
    bv = BITVAL
    for i in range(nn):
        g = givens[i]
        if g:
            m = 1 << g
        else:
            m = full
            if lo[i] > 1:
                m &= ~((1 << lo[i]) - 1)
            if hi[i] < n:
                m &= (1 << (hi[i] + 1)) - 1
        dom[i] = m
        r0, c0 = ro[i], co[i]
        while m:
            b = m & -m
            v = bv[b]
            cnt[r0 + v] += 1
            cnt[c0 + v] += 1
            m ^= b
    above, below, pop = ABOVE, BELOW, POP

    def shrink(dom, cnt, queue, inq, j, nd):
        """Narrow dom[j] to nd; update counts, fire hidden singles.
        Only cells that can propagate further (singleton, or with
        inequality neighbours) enter the queue."""
        old = dom[j]
        dom[j] = nd
        if nd == 0:
            return False
        r0, c0 = ro[j], co[j]
        removed = old & ~nd
        while removed:
            b = removed & -removed
            removed ^= b
            v = bv[b]
            kk = r0 + v
            c = cnt[kk] - 1
            cnt[kk] = c
            if c == 0:
                return False
            if c == 1:
                for hj in runit[j]:
                    if dom[hj] & b:
                        if dom[hj] != b and not shrink(
                                dom, cnt, queue, inq, hj, b):
                            return False
                        break
            kk = c0 + v
            c = cnt[kk] - 1
            cnt[kk] = c
            if c == 0:
                return False
            if c == 1:
                for hj in cunit[j]:
                    if dom[hj] & b:
                        if dom[hj] != b and not shrink(
                                dom, cnt, queue, inq, hj, b):
                            return False
                        break
        if not inq[j] and (degree[j] or nd & (nd - 1) == 0):
            inq[j] = 1
            queue.append(j)
        return True

    def propagate(dom, cnt, queue, inq):
        while queue:
            i = queue.pop()
            inq[i] = 0
            di = dom[i]
            for j in greater[i]:
                nd = dom[j] & above[di]
                if nd != dom[j] and not shrink(dom, cnt, queue, inq,
                                               j, nd):
                    return False
            for j in lesser[i]:
                nd = dom[j] & below[di]
                if nd != dom[j] and not shrink(dom, cnt, queue, inq,
                                               j, nd):
                    return False
            if di & (di - 1) == 0:
                # singleton: row peers lose the value (only their
                # column counts move), then column peers likewise
                v = bv[di]
                keep = ~di
                for j in row_peers[i]:
                    dj = dom[j]
                    if dj & di:
                        nd = dj & keep
                        if nd == 0:
                            return False
                        dom[j] = nd
                        kk = co[j] + v
                        c = cnt[kk] - 1
                        cnt[kk] = c
                        if c == 0:
                            return False
                        if c == 1:
                            for hj in cunit[j]:
                                if dom[hj] & di:
                                    if dom[hj] != di and not shrink(
                                            dom, cnt, queue, inq,
                                            hj, di):
                                        return False
                                    break
                        if not inq[j] and (degree[j]
                                           or nd & (nd - 1) == 0):
                            inq[j] = 1
                            queue.append(j)
                cnt[ro[i] + v] = 1
                for j in col_peers[i]:
                    dj = dom[j]
                    if dj & di:
                        nd = dj & keep
                        if nd == 0:
                            return False
                        dom[j] = nd
                        kk = ro[j] + v
                        c = cnt[kk] - 1
                        cnt[kk] = c
                        if c == 0:
                            return False
                        if c == 1:
                            for hj in runit[j]:
                                if dom[hj] & di:
                                    if dom[hj] != di and not shrink(
                                            dom, cnt, queue, inq,
                                            hj, di):
                                        return False
                                    break
                        if not inq[j] and (degree[j]
                                           or nd & (nd - 1) == 0):
                            inq[j] = 1
                            queue.append(j)
                cnt[co[i] + v] = 1
        return True

    def search(dom, cnt):
        best, bestpop, bestdeg = -1, 99, -1
        for i in range(nn):
            p = pop[dom[i]]
            if p > 1 and (p < bestpop or (p == 2 and bestpop == 2
                                          and degree[i] > bestdeg)):
                bestpop, best = p, i
                bestdeg = degree[i] if p == 2 else -1
        if best < 0:
            return dom
        r0, c0 = ro[best], co[best]
        m = dom[best]
        if bestpop == 2:
            b1 = m & -m
            b2 = m ^ b1
            v1, v2 = bv[b1], bv[b2]
            if cnt[r0 + v1] + cnt[c0 + v1] <= cnt[r0 + v2] + cnt[c0 + v2]:
                vals = (b1, b2)
            else:
                vals = (b2, b1)
        else:
            scored = []
            while m:
                b = m & -m
                v = bv[b]
                scored.append((cnt[r0 + v] + cnt[c0 + v], b))
                m ^= b
            scored.sort()
            vals = [b for _, b in scored]
        for bit in vals:
            dom2, cnt2 = dom[:], cnt[:]
            queue, inq = [], bytearray(nn)
            if shrink(dom2, cnt2, queue, inq, best, bit) and \
                    propagate(dom2, cnt2, queue, inq):
                res = search(dom2, cnt2)
                if res is not None:
                    return res
        return None

    queue, inq = [], bytearray(nn)
    for i in range(nn):
        d = dom[i]
        if d & (d - 1) == 0:
            inq[i] = 1
            queue.append(i)
    for a, b in ineqs:
        for i in (a, b):
            if not inq[i]:
                inq[i] = 1
                queue.append(i)
    # initial hidden singles
    for u in range(2 * n):
        base = u * stride
        unit = units[u]
        for v in range(1, n + 1):
            if cnt[base + v] == 1:
                b = 1 << v
                for hj in unit:
                    if dom[hj] & b:
                        if dom[hj] != b and not shrink(
                                dom, cnt, queue, inq, hj, b):
                            return None
                        break
    if not propagate(dom, cnt, queue, inq):
        return None
    solved = search(dom, cnt)
    return [bv[d] for d in solved] if solved else None


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = bytearray()
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        flat = nums[pos:pos + 4 * k]
        pos += 4 * k
        sol = solve_one(n, givens, flat, k)
        for r in range(n):
            out += b" ".join(map(_DIG.__getitem__, sol[r * n:(r + 1) * n]))
            out.append(10)
    return bytes(out).decode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    data = None
    name = None
    try:
        for fn in sorted(os.listdir(in_dir)):
            if fn.endswith(".in"):
                name = fn[:-3]
                with open(os.path.join(in_dir, fn), "rb") as f:
                    data = f.read()
                break
    except OSError:
        data = None
    if data is None:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    result = solve_batch(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name + ".out"), "w") as f:
        f.write(result)


if __name__ == "__main__":
    main()
