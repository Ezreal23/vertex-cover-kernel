import os


def max_clique(comp, verts):
    """Size of a maximum clique in the graph given by bitmasks `comp`,
    restricted to the vertex list `verts` (Tomita MCS branch and bound
    with a greedy-colouring upper bound)."""
    # Initial lower bound: greedy clique, always extending with the
    # candidate of largest degree inside the candidate set.
    cand = 0
    for v in verts:
        cand |= 1 << v
    best = 0
    c = cand
    while c:
        # pick max-degree vertex in c
        bv = -1
        bd = -1
        m = c
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (comp[v] & c).bit_count()
            if d > bd:
                bd = d
                bv = v
            m ^= lsb
        best += 1
        c &= comp[bv]

    def colour_sort(p):
        order = []
        colours = []
        uncoloured = p
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            uncoloured = []
            while avail:
                v = avail.pop()
                order.append(v)
                colours.append(colour)
                adj = comp[v]
                rest = []
                for u in avail:
                    if (adj >> u) & 1:
                        uncoloured.append(u)
                    else:
                        rest.append(u)
                avail = rest
        return order, colours

    def expand(order, colours, depth):
        nonlocal best
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            adj = comp[v]
            new_p = [u for u in order[:i] if (adj >> u) & 1]
            if new_p:
                new_order, new_colours = colour_sort(new_p)
                expand(new_order, new_colours, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    # Order the initial candidates by degree so the colouring is tight.
    verts.sort(key=lambda v: (comp[v] & cand).bit_count())
    order, colours = colour_sort(verts)
    if colours and colours[-1] > best:
        expand(order, colours, 0)
    return best


def greedy_is(adj, p):
    """Size of a greedy independent set: repeatedly take a vertex of
    fewest neighbours in what is left."""
    cnt = 0
    while p:
        bv = -1
        bd = 99
        m = p
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (adj[v] & p).bit_count()
            if d < bd:
                bd = d
                bv = v
            m ^= lsb
        cnt += 1
        p &= ~((1 << bv) | adj[bv])
    return cnt


def mis_alpha(adj, mask, best):
    """Exact maximum independent set size inside `mask`, by branch and
    bound with kernelisation reductions, pruned by a greedy
    clique-cover bound (an independent set meets each clique at most
    once):

    - a vertex of degree <= 1 is always taken, deleting it and its
      neighbour; the same holds for a degree-2 vertex whose two
      neighbours are adjacent (a triangle);
    - a degree-2 vertex v with non-adjacent neighbours a, b is folded:
      a, b and v merge into one vertex joined to every neighbour of a
      or b, and the answer grows by exactly one;
    - otherwise branch on a vertex of most neighbours: take it, or
      drop it.
    """
    best = [best]

    def clique_cover_bound(adj, p):
        cnt = 0
        while p:
            cnt += 1
            lsb = p & -p
            v = lsb.bit_length() - 1
            p ^= lsb
            cand = p & adj[v]
            while cand:
                lsb2 = cand & -cand
                u = lsb2.bit_length() - 1
                p ^= lsb2
                cand &= adj[u]
        return cnt

    def search(adj, p, cur):
        while True:
            if not p:
                if cur > best[0]:
                    best[0] = cur
                return
            if cur + p.bit_count() <= best[0]:
                return
            act = None
            bv = -1
            bd = -1
            m = p
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                nbrs = adj[v] & p
                d = nbrs.bit_count()
                if d <= 2:
                    act = (v, nbrs, d)
                    break
                if d > bd:
                    bd = d
                    bv = v
                m ^= lsb
            if act is None:
                break
            v, nbrs, d = act
            if d <= 1:
                cur += 1
                p &= ~((1 << v) | nbrs)
                continue
            a = (nbrs & -nbrs).bit_length() - 1
            b = (nbrs ^ (1 << a)).bit_length() - 1
            if (adj[a] >> b) & 1:
                cur += 1
                p &= ~((1 << v) | nbrs)
                continue
            # Fold a, b and v into v (on a copy of the adjacency).
            new_nbrs = (adj[a] | adj[b]) & p & ~((1 << v) | (1 << a) | (1 << b))
            adj = adj[:]
            adj[v] = new_nbrs
            clear = ~((1 << a) | (1 << b))
            m = new_nbrs
            while m:
                lsb = m & -m
                u = lsb.bit_length() - 1
                adj[u] = (adj[u] & clear) | (1 << v)
                m ^= lsb
            cur += 1
            p &= ~((1 << a) | (1 << b))
        if cur + clique_cover_bound(adj, p) <= best[0]:
            return
        search(adj, p & ~((1 << bv) | adj[bv]), cur + 1)
        search(adj, p & ~(1 << bv), cur)

    search(adj, mask, 0)
    return best[0]


def alpha(adj, n):
    """Size of a maximum independent set; adj[v] is a neighbour bitmask."""
    total = 0
    remaining = (1 << n) - 1
    while remaining:
        # Extract one connected component.
        lsb = remaining & -remaining
        comp_mask = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            m = frontier
            while m:
                bit = m & -m
                nxt |= adj[bit.bit_length() - 1]
                m ^= bit
            frontier = nxt & remaining & ~comp_mask
            comp_mask |= frontier
        remaining &= ~comp_mask

        # Kernelise first: a vertex of degree <= 1 in what is left can
        # always be taken into the independent set, deleting it and
        # its (at most one) neighbour.  This alone solves trees,
        # stars and paths, and strips reducible parts off a hard core.
        p = comp_mask
        taken = 0
        changed = True
        while changed and p:
            changed = False
            m = p
            while m:
                bit = m & -m
                v = bit.bit_length() - 1
                nbrs = adj[v] & p
                if nbrs.bit_count() <= 1:
                    taken += 1
                    p &= ~(bit | nbrs)
                    changed = True
                    break
                m ^= bit
        if not p:
            total += taken
            continue

        size = p.bit_count()
        deg_sum = 0
        m = p
        while m:
            bit = m & -m
            deg_sum += (adj[bit.bit_length() - 1] & p).bit_count()
            m ^= bit
        # The independent-set search wins on sparse and medium graphs
        # and whenever the independent set is large; the complement
        # maximum-clique search wins on dense graphs with a small
        # independent set.  (Measured on batches of 64 graphs of 40
        # vertices across those families.)
        if deg_sum >= 25 * size // 2:
            greedy = greedy_is(adj, p)
            if 3 * greedy < size:
                # A maximum independent set of the remainder is a
                # maximum clique of its complement graph.
                verts = []
                m = p
                while m:
                    bit = m & -m
                    verts.append(bit.bit_length() - 1)
                    m ^= bit
                comp = [0] * n
                for v in verts:
                    comp[v] = p & ~adj[v] & ~(1 << v)
                total += taken + max_clique(comp, verts)
                continue
            total += taken + mis_alpha(adj, p, greedy)
        else:
            total += taken + mis_alpha(adj, p, greedy_is(adj, p))
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    if not names:
        names = os.listdir(in_dir)
    if not names:
        return
    name = sorted(names)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    it = iter(map(int, data.split()))
    t = next(it, 0)
    answers = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(n - alpha(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
