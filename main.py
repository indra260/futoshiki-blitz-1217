import os
import sys

# Futoshiki Blitz solver.
# Domains are bitmasks (bit v-1 set <=> value v still possible).
# Propagation is queue driven: a cell that shrinks to one value removes
# that value from its row and column; an inequality a < b trims a above
# b's largest remaining value and b below a's smallest remaining value.
# Before search, longest inequality chains bound every cell (a chain of
# L smaller cells forces value >= L+1, a chain of L larger cells forces
# value <= N-L). At every search node, hidden singles are forced too:
# a value with only one possible cell left in a row or column goes
# there. Search branches on the cell with fewest values left, trying
# first the value fewest row/column mates still allow (the value the
# rest of the grid is least able to take instead).

_SHAPES = {}


def shape(n):
    got = _SHAPES.get(n)
    if got is None:
        peers = [[r * n + cc for cc in range(n) if cc != c] +
                 [rr * n + c for rr in range(n) if rr != r]
                 for r in range(n) for c in range(n)]
        units = [[r * n + c for c in range(n)] for r in range(n)] + \
                [[r * n + c for r in range(n)] for c in range(n)]
        got = (peers, units)
        _SHAPES[n] = got
    return got


def solve_one(n, grid, ineq):
    nn = n * n
    peers, units = shape(n)
    less = [[] for _ in range(nn)]     # i < each of these
    greater = [[] for _ in range(nn)]  # each of these < i
    for a, b in ineq:
        less[a].append(b)
        greater[b].append(a)

    # Longest-chain bounds: lo[i] = 1 + longest chain of smaller cells
    # below i, hi[i] = n - longest chain of larger cells above i.
    # Relaxing the inequalities settles in at most n-1 passes, since a
    # chain of distinct values in an n-grid is at most n-1 long.
    lo = [1] * nn
    hi = [n] * nn
    for _ in range(n):
        changed = False
        for a, b in ineq:
            if lo[b] <= lo[a]:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] >= hi[b]:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    dom = [0] * nn
    for i in range(nn):
        g = grid[i]
        if g:
            dom[i] = 1 << (g - 1)
        else:
            dom[i] = (1 << hi[i]) - (1 << (lo[i] - 1))

    def propagate(dom, queue):
        inq = bytearray(nn)
        for i in queue:
            inq[i] = 1
        head = 0
        while head < len(queue):
            i = queue[head]
            head += 1
            inq[i] = 0
            d = dom[i]
            if not d:
                return False
            if d & (d - 1) == 0:
                for p in peers[i]:
                    if dom[p] & d:
                        nd = dom[p] & ~d
                        if not nd:
                            return False
                        dom[p] = nd
                        if not inq[p]:
                            inq[p] = 1
                            queue.append(p)
            low = d & -d
            keep_hi = ~(low | (low - 1))
            for b in less[i]:
                nd = dom[b] & keep_hi
                if nd != dom[b]:
                    if not nd:
                        return False
                    dom[b] = nd
                    if not inq[b]:
                        inq[b] = 1
                        queue.append(b)
            keep_lo = (1 << (d.bit_length() - 1)) - 1
            for a in greater[i]:
                nd = dom[a] & keep_lo
                if nd != dom[a]:
                    if not nd:
                        return False
                    dom[a] = nd
                    if not inq[a]:
                        inq[a] = 1
                        queue.append(a)
        return True

    full = (1 << n) - 1

    def hidden_singles(dom):
        # Force every value that has one home left in its row/column.
        # Returns the changed cells, or None if some value has no home.
        queue = []
        for unit in units:
            once = 0
            more = 0
            for i in unit:
                d = dom[i]
                more |= once & d
                once |= d
            if once != full:
                return None
            singles = once & ~more
            while singles:
                bit = singles & -singles
                singles ^= bit
                for i in unit:
                    if dom[i] & bit:
                        if dom[i] != bit:
                            dom[i] = bit
                            queue.append(i)
                        break
        return queue

    def search(dom):
        while True:
            queue = hidden_singles(dom)
            if queue is None:
                return None
            if not queue:
                break
            if not propagate(dom, queue):
                return None
        best = -1
        best_cnt = n + 1
        for i in range(nn):
            d = dom[i]
            if d & (d - 1):
                cnt = d.bit_count()
                if cnt < best_cnt:
                    best_cnt = cnt
                    best = i
                    if cnt == 2:
                        break
        if best < 0:
            return dom
        d = dom[best]
        bits = []
        while d:
            bit = d & -d
            d ^= bit
            bits.append(bit)
        if len(bits) > 1:
            mates = peers[best]
            bits.sort(key=lambda bit: sum(1 for p in mates if dom[p] & bit))
        for bit in bits:
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best]):
                got = search(nd)
                if got is not None:
                    return got
        return None

    if not propagate(dom, list(range(nn))):
        return None
    solved = search(dom)
    return [d.bit_length() for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ''
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        sol = solve_one(n, grid, ineq)
        for r in range(n):
            out.append(' '.join(str(sol[r * n + c]) for c in range(n)))
    return '\n'.join(out) + ('\n' if out else '')


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = None
    try:
        for f in os.listdir(in_dir):
            if f.endswith('.in'):
                name = f
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.write(run(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), 'rb') as fh:
        data = fh.read()
    text = run(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as fh:
        fh.write(text)


if __name__ == '__main__':
    main()
