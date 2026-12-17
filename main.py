import os
import sys

_CACHE = {}


def _tables(n):
    t = _CACHE.get(n)
    if t is None:
        peers = []
        for r in range(n):
            for c in range(n):
                peers.append(tuple(
                    [r * n + cc for cc in range(n) if cc != c]
                    + [rr * n + c for rr in range(n) if rr != r]))
        units = tuple(
            [tuple(r * n + c for c in range(n)) for r in range(n)]
            + [tuple(r * n + c for r in range(n)) for c in range(n)])
        unit_pair = tuple((1 << r) | (1 << (n + c))
                          for r in range(n) for c in range(n))
        full = (1 << n) - 1
        # GT[v]: bits for values > v ; LT[v]: bits for values < v
        gt = tuple(full ^ ((1 << v) - 1) for v in range(n + 1))
        lt = tuple((1 << (v - 1)) - 1 if v else 0 for v in range(n + 1))
        t = (tuple(peers), units, unit_pair, full, gt, lt)
        _CACHE[n] = t
    return t


def _solve(n, dom, greater, smaller, degree):
    peers, units, unit_pair, full, gt, lt = _tables(n)
    nn = n * n
    # Branching scans cells in this order, so among the cells with the
    # fewest candidates the most constrained is branched on first: most
    # inequality neighbours, then the longest inequality chain through
    # the cell (up = longest chain of cells that must be larger, down =
    # longest chain that must be smaller; relaxed to a fixed point).
    up = [0] * nn
    down = [0] * nn
    for _ in range(n):
        changed = False
        for a in range(nn):
            g = greater[a]
            if g:
                ua = up[a]
                da = down[a]
                for b in g:
                    if ua <= up[b]:
                        ua = up[b] + 1
                        changed = True
                    if down[b] <= da:
                        down[b] = da + 1
                        changed = True
                up[a] = ua
        if not changed:
            break
    key = [degree[i] * 16 + up[i] + down[i] for i in range(nn)]
    order = tuple(sorted(range(nn), key=key.__getitem__, reverse=True))

    def propagate(dom, queue, dirty):
        peers_l = peers
        units_l = units
        unit_pair_l = unit_pair
        greater_l = greater
        smaller_l = smaller
        gt_l = gt
        lt_l = lt
        full_l = full
        inq = bytearray(nn)
        for i in queue:
            inq[i] = 1
            dirty |= unit_pair_l[i]
        while True:
            while queue:
                i = queue.pop()
                inq[i] = 0
                d = dom[i]
                if d & (d - 1) == 0:
                    nd = ~d
                    for p in peers_l[i]:
                        dp = dom[p]
                        if dp & d:
                            dp &= nd
                            if not dp:
                                return False
                            dom[p] = dp
                            dirty |= unit_pair_l[p]
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                g = greater_l[i]
                if g:
                    keep = gt_l[(d & -d).bit_length()]
                    for j in g:
                        dj = dom[j]
                        ndj = dj & keep
                        if ndj != dj:
                            if not ndj:
                                return False
                            dom[j] = ndj
                            dirty |= unit_pair_l[j]
                            if not inq[j]:
                                inq[j] = 1
                                queue.append(j)
                s = smaller_l[i]
                if s:
                    keep = lt_l[d.bit_length()]
                    for j in s:
                        dj = dom[j]
                        ndj = dj & keep
                        if ndj != dj:
                            if not ndj:
                                return False
                            dom[j] = ndj
                            dirty |= unit_pair_l[j]
                            if not inq[j]:
                                inq[j] = 1
                                queue.append(j)
            # Hidden singles in units whose cells changed since the last scan:
            # a value with exactly one possible cell in a row/column is forced.
            assigns = []
            while dirty:
                bit = dirty & -dirty
                dirty ^= bit
                unit = units_l[bit.bit_length() - 1]
                once = 0
                twice = 0
                assigned = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        assigned |= d
                if once != full_l:
                    return False
                h = once & ~twice & ~assigned
                while h:
                    b = h & -h
                    h ^= b
                    for i in unit:
                        if dom[i] & b:
                            if dom[i] != b:
                                assigns.append((i, b))
                            break
            if not assigns:
                return True
            for i, b in assigns:
                if not dom[i] & b:
                    return False
                if dom[i] != b:
                    dom[i] = b
                    dirty |= unit_pair_l[i]
                    if not inq[i]:
                        inq[i] = 1
                        queue.append(i)
            if not queue:
                return True

    def search(dom):
        best = -1
        bestc = 99
        cand = []
        for i in order:
            c = dom[i].bit_count()
            if 1 < c < bestc:
                bestc = c
                cand = [i]
            elif c == bestc and c > 1:
                cand.append(i)
        if cand:
            best = cand[0]
            if len(cand) > 1:
                bestdyn = -1
                for i in cand:
                    dyn = 0
                    g = greater[i]
                    if g:
                        for j in g:
                            if dom[j] & (dom[j] - 1):
                                dyn += 1
                    sm = smaller[i]
                    if sm:
                        for j in sm:
                            if dom[j] & (dom[j] - 1):
                                dyn += 1
                    if dyn > bestdyn:
                        bestdyn = dyn
                        best = i
        if best < 0:
            return dom
        d = dom[best]
        bits = []
        while d:
            b = d & -d
            d ^= b
            bits.append(b)
        g = greater[best]
        s = smaller[best]
        # A cell that must be smaller than its neighbours tends to take a
        # small value, and vice versa; try the likely end first.
        if (len(s) if s else 0) > (len(g) if g else 0):
            bits.reverse()
        for b in bits:
            nd = dom[:]
            nd[best] = b
            if propagate(nd, [best], 0):
                r = search(nd)
                if r is not None:
                    return r
        return None

    if not propagate(dom, list(range(nn)), (1 << (2 * n)) - 1):
        return None
    return search(dom)


def solve_bytes(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = bytearray()
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        full = (1 << n) - 1
        dom = [((1 << (g - 1)) if g else full) for g in nums[pos:pos + nn]]
        pos += nn
        greater = [None] * nn
        smaller = [None] * nn
        degree = [0] * nn
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            degree[a] += 1
            degree[b] += 1
            if greater[a] is None:
                greater[a] = [b]
            else:
                greater[a].append(b)
            if smaller[b] is None:
                smaller[b] = [a]
            else:
                smaller[b].append(a)
        sol = _solve(n, dom, greater, smaller, degree)
        for r in range(n):
            base = r * n
            for c in range(n):
                if c:
                    out.append(32)
                out.append(48 + sol[base + c].bit_length())
            out.append(10)
    return bytes(out)


def main():
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
        result = solve_bytes(data)
        try:
            os.makedirs('/output', exist_ok=True)
        except OSError:
            pass
        out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
        with open('/output/' + out_name, 'wb') as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.buffer.write(solve_bytes(data))


if __name__ == '__main__':
    main()
