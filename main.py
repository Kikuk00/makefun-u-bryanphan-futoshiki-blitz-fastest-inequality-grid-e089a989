"""Futoshiki Blitz solver.

Bitmask domains with queue-driven propagation:
  - a singleton value is removed from its row/column peers,
  - an inequality a < b trims a below b's maximum and b above a's minimum
    (bounds carried through empty cells, so chains propagate),
  - hidden singles in any row/column whose cells changed.
Branching picks a minimum-remaining-values cell (ties: most
inequalities) and tries larger values first.

Reads the only /input/<id>.in file and writes /output/<id>.out.
With no /input file (local sample runs) it falls back to stdin -> stdout.
"""
from os import listdir
from sys import stdin, stdout

# Domain masks are < 256 (values 1..8 are bits 0..7); tables indexed by mask.
MRVTAB = bytes(p if (p := i.bit_count()) > 1 else 9 for i in range(256))
# GTMASK[m]: values greater than m's smallest value (for the larger side).
GTMASK = bytes(0xFF ^ ((1 << (i & -i).bit_length()) - 1) if i else 0xFF
               for i in range(256))
# LTMASK[m]: values smaller than m's largest value (for the smaller side).
LTMASK = bytes((1 << (i.bit_length() - 1)) - 1 if i else 0 for i in range(256))
DIGIT = bytes(48 + (i & -i).bit_length() if i else 48 for i in range(256))
VALBITS = {n: tuple(1 << v for v in range(n - 1, -1, -1)) for n in range(4, 9)}

_cache = {}


def structure(n):
    """Per-size peers, row/column units, unit bitmasks, output template."""
    s = _cache.get(n)
    if s is not None:
        return s
    peers = []
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    for i in range(n * n):
        r, c = divmod(i, n)
        peers.append(tuple([r * n + j for j in range(n) if j != c] +
                           [j * n + c for j in range(n) if j != r]))
    unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(n * n)]
    template = bytes(bytearray((b'0 ' * n)[:-1] + b'\n') * n)
    s = (peers, tuple(units), unit_mask, template)
    _cache[n] = s
    return s


def solve_one(n, givens, ineqs):
    peers, units, unit_mask, _ = structure(n)
    m_cells = n * n
    full = (1 << n) - 1
    dom = [full] * m_cells
    for i, g in enumerate(givens):
        if g:
            dom[i] = 1 << (g - 1)
    gt = [[] for _ in range(m_cells)]   # gt[a]: cells b with a < b
    lt = [[] for _ in range(m_cells)]   # lt[b]: cells a with a < b
    deg = [0] * m_cells
    for a, b in ineqs:
        gt[a].append(b)
        lt[b].append(a)
        deg[a] += 1
        deg[b] += 1
    valbits = VALBITS[n]

    def propagate(dom, stack):
        inq = bytearray(m_cells)
        dirty = 0
        for i in stack:
            inq[i] = 1
            dirty |= unit_mask[i]
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                m = dom[i]
                if m & (m - 1) == 0:            # singleton: clear peers
                    bit = ~m
                    for p in peers[i]:
                        pm = dom[p]
                        if pm & m:
                            nm = pm & bit
                            if nm == 0:
                                return False
                            dom[p] = nm
                            dirty |= unit_mask[p]
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                g = GTMASK[m]                    # i < b: b above min(i)
                for b in gt[i]:
                    bm = dom[b]
                    nm = bm & g
                    if nm != bm:
                        if nm == 0:
                            return False
                        dom[b] = nm
                        dirty |= unit_mask[b]
                        if not inq[b]:
                            inq[b] = 1
                            stack.append(b)
                l = LTMASK[m]                    # a < i: a below max(i)
                for a in lt[i]:
                    am = dom[a]
                    nm = am & l
                    if nm != am:
                        if nm == 0:
                            return False
                        dom[a] = nm
                        dirty |= unit_mask[a]
                        if not inq[a]:
                            inq[a] = 1
                            stack.append(a)
            if not dirty:
                return True
            progressed = False
            while dirty:                         # hidden singles
                bit = dirty & -dirty
                dirty ^= bit
                cells = units[bit.bit_length() - 1]
                once = 0
                twice = 0
                for c in cells:
                    m = dom[c]
                    twice |= once & m
                    once |= m
                if once != full:
                    return False
                singles = once & ~twice
                if singles:
                    for c in cells:
                        m = dom[c]
                        hit = m & singles
                        if hit and m != hit:
                            if hit & (hit - 1):
                                return False
                            dom[c] = hit
                            progressed = True
                            dirty |= unit_mask[c] & ~bit
                            if not inq[c]:
                                inq[c] = 1
                                stack.append(c)
            if not progressed:
                return True

    def search(dom):
        pops = bytes(dom).translate(MRVTAB)
        mp = min(pops)
        if mp == 9:
            return dom
        best = pops.index(mp)
        nxt = pops.find(mp, best + 1)
        if nxt >= 0:                             # MRV tie: most inequalities
            bs = deg[best]
            while nxt >= 0:
                s = deg[nxt]
                if s > bs:
                    bs = s
                    best = nxt
                nxt = pops.find(mp, nxt + 1)
        m = dom[best]
        for bit in valbits:
            if m & bit:
                nd = dom[:]
                nd[best] = bit
                if propagate(nd, [best]):
                    r = search(nd)
                    if r is not None:
                        return r
        return None

    init = [i for i in range(m_cells) if dom[i] != full or gt[i] or lt[i]]
    if not propagate(dom, init):
        return None
    return search(dom)


def solve(data):
    it = list(map(int, data.split()))
    pos = 1
    out = []
    for _ in range(it[0]):
        n, k = it[pos], it[pos + 1]
        pos += 2
        givens = it[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            ineqs.append((it[pos] * n + it[pos + 1],
                          it[pos + 2] * n + it[pos + 3]))
            pos += 4
        sol = solve_one(n, givens, ineqs)
        buf = bytearray(structure(n)[3])
        buf[::2] = bytes(sol).translate(DIGIT)
        out.append(bytes(buf))
    return b''.join(out)


def main():
    try:
        names = [name for name in listdir('/input') if name.endswith('.in')]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
        with open('/output/' + name[:-3] + '.out', 'wb') as f:
            f.write(solve(data))
    else:
        data = stdin.buffer.read()
        if data:
            stdout.buffer.write(solve(data))


if __name__ == '__main__':
    main()
