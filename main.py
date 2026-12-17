"""Futoshiki Blitz solver: fastest inequality-grid solver.

Reads one batch from the single file in /input and writes the solved
grids to the matching file in /output.  When /input is absent or empty
(local check), reads stdin and writes stdout instead.

Algorithm: bitmask domains with queue-driven propagation (singleton
elimination from row/column peers, inequality bound trimming through
empty cells, hidden singles in dirty rows/columns), then branching on
the minimum-remaining-values cell, ties broken by dynamic degree,
values tried smallest first unless the cell is mostly the larger side
of its inequalities, in which case largest first.
"""

import os
import sys

POP = tuple(bin(i).count("1") for i in range(256))
CACHE = {}
IN_DIR = "/input"
OUT_DIR = "/output"


def setup(n):
    """Per-size tables: peers, units (rows then columns), cell units."""
    got = CACHE.get(n)
    if got is not None:
        return got
    peers = []
    units = []
    for r in range(n):
        units.append(tuple(r * n + c for c in range(n)))
    for c in range(n):
        units.append(tuple(r * n + c for r in range(n)))
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]
            ))
    cell_units = [(i // n, n + i % n) for i in range(n * n)]
    got = (peers, units, cell_units)
    CACHE[n] = got
    return got


def solve(n, givens, ineqs):
    """Return the solved domain list (one singleton mask per cell)."""
    peers, units, cell_units = setup(n)
    full = (1 << n) - 1
    m = n * n
    gt = [[] for _ in range(m)]  # gt[a]: cells b with a < b
    lt = [[] for _ in range(m)]  # lt[b]: cells a with a < b
    deg = [0] * m
    for a, b in ineqs:
        gt[a].append(b)
        lt[b].append(a)
        deg[a] += 1
        deg[b] += 1
    dom = [full] * m
    queue = []
    marked = bytearray(m)
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            queue.append(i)
            marked[i] = 1
    for a, b in ineqs:
        if not marked[a]:
            marked[a] = 1
            queue.append(a)
        if not marked[b]:
            marked[b] = 1
            queue.append(b)

    def propagate(dom, queue, dirty0):
        """Shrink domains to a fixed point; False on contradiction.

        Only cells whose domain just shrank are queued.  A singleton
        removes its value from every row/column peer; an inequality
        a < b trims a below b's largest value and b above a's
        smallest.  Rows/columns touched by a shrink are rescanned for
        hidden singles (a value that fits in only one cell of the
        unit) and for a value that fits nowhere.
        """
        inq = bytearray(m)
        for a in queue:
            inq[a] = 1
        dirty = bytearray(len(units))
        dstack = []
        for u in dirty0:
            if not dirty[u]:
                dirty[u] = 1
                dstack.append(u)
        qpop = queue.pop
        qapp = queue.append
        dapp = dstack.append
        while True:
            while queue:
                a = qpop()
                inq[a] = 0
                d = dom[a]
                if d & (d - 1) == 0:
                    nd = ~d
                    for p in peers[a]:
                        dp = dom[p]
                        if dp & d:
                            np_ = dp & nd
                            if not np_:
                                return False
                            dom[p] = np_
                            if not inq[p]:
                                inq[p] = 1
                                qapp(p)
                            u1, u2 = cell_units[p]
                            if not dirty[u1]:
                                dirty[u1] = 1
                                dapp(u1)
                            if not dirty[u2]:
                                dirty[u2] = 1
                                dapp(u2)
                ga = gt[a]
                if ga:
                    # b > a >= min(a): keep only values above min(a)
                    keep = full ^ (((d & -d) << 1) - 1)
                    for b in ga:
                        db = dom[b]
                        nb = db & keep
                        if nb != db:
                            if not nb:
                                return False
                            dom[b] = nb
                            if not inq[b]:
                                inq[b] = 1
                                qapp(b)
                            u1, u2 = cell_units[b]
                            if not dirty[u1]:
                                dirty[u1] = 1
                                dapp(u1)
                            if not dirty[u2]:
                                dirty[u2] = 1
                                dapp(u2)
                la = lt[a]
                if la:
                    # c < a <= max(a): keep only values below max(a)
                    keep = (1 << (d.bit_length() - 1)) - 1
                    for c in la:
                        dc = dom[c]
                        nc = dc & keep
                        if nc != dc:
                            if not nc:
                                return False
                            dom[c] = nc
                            if not inq[c]:
                                inq[c] = 1
                                qapp(c)
                            u1, u2 = cell_units[c]
                            if not dirty[u1]:
                                dirty[u1] = 1
                                dapp(u1)
                            if not dirty[u2]:
                                dirty[u2] = 1
                                dapp(u2)
            if not dstack:
                return True
            scan = dstack
            dstack = []
            dapp = dstack.append
            for u in scan:
                dirty[u] = 0
                unit = units[u]
                once = 0
                twice = 0
                assigned = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        assigned |= d
                if once != full:
                    return False
                hidden = once & ~twice & ~assigned
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                if not inq[i]:
                                    inq[i] = 1
                                    qapp(i)
                                u1, u2 = cell_units[i]
                                if not dirty[u1]:
                                    dirty[u1] = 1
                                    dapp(u1)
                                if not dirty[u2]:
                                    dirty[u2] = 1
                                    dapp(u2)
                            break
                    else:
                        return False
            if not queue and not dstack:
                return True

    def search(dom, queue, dirty0):
        if not propagate(dom, queue, dirty0):
            return None
        # Branch cell: fewest values left; ties by dynamic degree
        # (open peers, inequality neighbours counted double).
        bestpc = 99
        cand = []
        for i, d in enumerate(dom):
            pc = POP[d]
            if pc > 1:
                if pc < bestpc:
                    bestpc = pc
                    cand = [i]
                elif pc == bestpc:
                    cand.append(i)
        if not cand:
            return dom
        if len(cand) == 1:
            best = cand[0]
        else:
            best = cand[0]
            bestscore = -1
            for i in cand:
                score = deg[i] * 2
                for p in peers[i]:
                    dp = dom[p]
                    if dp & (dp - 1):
                        score += 1
                if score > bestscore:
                    bestscore = score
                    best = i
        vals = []
        dd = dom[best]
        while dd:
            bit = dd & -dd
            dd ^= bit
            vals.append(bit)
        if len(lt[best]) > len(gt[best]):
            vals.reverse()
        cu = cell_units[best]
        for bit in vals:
            nd = dom[:]
            nd[best] = bit
            got = search(nd, [best], cu)
            if got is not None:
                return got
        return None

    return search(dom, queue, range(len(units)))


def run(data):
    """Solve a whole batch; return the output text."""
    nums = list(map(int, data.split()))
    idx = 1
    out = []
    for _ in range(nums[0]):
        n = nums[idx]
        k = nums[idx + 1]
        idx += 2
        givens = nums[idx:idx + n * n]
        idx += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[idx:idx + 4]
            idx += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        dom = solve(n, givens, ineqs)
        for r in range(n):
            out.append(" ".join(
                str(dom[r * n + c].bit_length()) for c in range(n)
            ))
    return "\n".join(out) + "\n"


def main():
    try:
        names = os.listdir(IN_DIR)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(IN_DIR, name), "rb") as fh:
            data = fh.read()
        text = run(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        try:
            fh = open(os.path.join(OUT_DIR, out_name), "w")
        except OSError:
            os.makedirs(OUT_DIR, exist_ok=True)
            fh = open(os.path.join(OUT_DIR, out_name), "w")
        with fh:
            fh.write(text)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
