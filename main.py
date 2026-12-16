"""Minimum vertex cover, exact and fast, for batches of graphs (N <= 40).

Answer per graph is N - alpha, alpha = size of a maximum independent set.
The solver combines, per connected component:

* Koenig's theorem when the component is bipartite (maximum matching);
* kernel reductions: isolated vertices and leaves are taken into the
  independent set, as is a degree-2 vertex whose neighbours are adjacent;
* for dense components, a split into complement components (an
  independent set is a clique of the complement, so it lies inside one
  complement component and alpha is the maximum over them) -- this
  collapses complete multipartite and other dense graphs;
* otherwise a bitmask branch-and-bound for maximum clique on the
  complement graph (BBMC style): greedy clique-cover colouring of the
  candidate mask gives the bound, vertices are branched on in reverse
  colour order, and a dynamic minimum-degree greedy independent set
  seeds the incumbent.

All graph operations are Python int bitmasks (<= 40 bits), so neighbour
unions/intersections and degree counts run in C.  Input is the single
.in file in $MAKEFUN_INPUT_DIR (default /input); answers go to the
matching .out file in $MAKEFUN_OUTPUT_DIR (default /output), one
integer per line.
"""
import os

BITS = [1 << i for i in range(64)]


def components(adj, mask):
    comps = []
    while mask:
        b = mask & -mask
        comp = b
        frontier = b
        mask ^= b
        while frontier:
            neigh = 0
            x = frontier
            while x:
                bb = x & -x
                neigh |= adj[bb.bit_length() - 1]
                x ^= bb
            frontier = neigh & mask
            comp |= frontier
            mask ^= frontier
        comps.append(comp)
    return comps


def bipartite_alpha(adj, comp):
    """alpha(comp) if comp is bipartite, else None (Koenig)."""
    b = comp & -comp
    left = b
    right = 0
    seen = b
    frontier = b
    while frontier:
        neigh = 0
        x = frontier
        while x:
            bb = x & -x
            neigh |= adj[bb.bit_length() - 1]
            x ^= bb
        same = left if frontier & left else right
        if neigh & same:
            return None
        nxt = neigh & comp & ~seen
        if frontier & left:
            right |= nxt
        else:
            left |= nxt
        seen |= nxt
        frontier = nxt
    # Maximum matching, left -> right: Kuhn augmenting paths with a
    # direct-free-neighbour fast path, vertices in increasing degree.
    match_r = {}
    order = []
    x = left
    while x:
        bb = x & -x
        u = bb.bit_length() - 1
        x ^= bb
        order.append(((adj[u] & right).bit_count(), u))
    order.sort()

    def try_k(u, vis):
        y = adj[u] & right
        while y:
            bb = y & -y
            v = bb.bit_length() - 1
            y ^= bb
            if v in vis:
                continue
            vis.add(v)
            if v not in match_r or try_k(match_r[v], vis):
                match_r[v] = u
                return True
        return False

    for _, u in order:
        y = adj[u] & right
        placed = False
        while y:
            bb = y & -y
            v = bb.bit_length() - 1
            y ^= bb
            if v not in match_r:
                match_r[v] = u
                placed = True
                break
        if not placed:
            try_k(u, set())
    return comp.bit_count() - len(match_r)


def reduce_mask(adj, mask):
    """Take isolated/leaf/degree-2-triangle vertices into the set.

    Returns (taken, remaining_mask, degree_list, degree_sum)."""
    deg = [0] * 64
    queue = []
    degsum = 0
    x = mask
    while x:
        b = x & -x
        v = b.bit_length() - 1
        x ^= b
        d = (adj[v] & mask).bit_count()
        deg[v] = d
        degsum += d
        if d <= 2:
            queue.append(v)
    taken = 0
    while queue:
        v = queue.pop()
        bit = BITS[v]
        if not mask & bit:
            continue
        d = deg[v]
        if d > 2:
            continue
        if d == 2:
            nb = adj[v] & mask
            b1 = nb & -nb
            u = b1.bit_length() - 1
            w = (nb ^ b1).bit_length() - 1
            if not (adj[u] >> w) & 1:
                continue
        taken += 1
        removed = mask & (adj[v] | bit)
        mask ^= removed
        x = removed
        while x:
            b = x & -x
            vv = b.bit_length() - 1
            x ^= b
            y = adj[vv] & mask
            while y:
                b2 = y & -y
                u = b2.bit_length() - 1
                y ^= b2
                deg[u] -= 1
                if deg[u] <= 2:
                    queue.append(u)
    return taken, mask, deg, degsum


def complement_components(adj, mask):
    comps = []
    remaining = mask
    while remaining:
        b = remaining & -remaining
        comp = b
        remaining ^= b
        while True:
            inter = None
            x = comp
            while x:
                bb = x & -x
                w = bb.bit_length() - 1
                x ^= bb
                inter = adj[w] if inter is None else inter & adj[w]
                if not inter:
                    break
            new = remaining & ~inter
            if not new:
                break
            comp |= new
            remaining ^= new
        comps.append(comp)
    return comps


def bbmc(adj, mask, deg):
    """alpha of the induced subgraph on mask: max clique of complement."""
    # Dynamic minimum-degree greedy independent set = incumbent.
    mm = mask
    best = 0
    while mm:
        bv = -1
        bd = 99
        x = mm
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            if deg[v] < bd:
                bd = deg[v]
                bv = v
        best += 1
        removed = mm & (adj[bv] | BITS[bv])
        mm ^= removed
        x = removed
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            y = adj[v] & mm
            while y:
                b2 = y & -y
                deg[b2.bit_length() - 1] -= 1
                y ^= b2
    box = [best]

    def expand(mask, r):
        # Cheap bound first: even taking every candidate cannot beat
        # the incumbent, so skip the colouring entirely.
        if r + mask.bit_count() <= box[0]:
            return
        ordered = []
        remaining = mask
        color = 0
        while remaining:
            color += 1
            avail = remaining
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                ordered.append((color << 6) | v)
                remaining ^= b
                avail &= adj[v]
        if r + color <= box[0]:
            return
        cur = mask
        for i in range(len(ordered) - 1, -1, -1):
            p = ordered[i]
            if r + (p >> 6) <= box[0]:
                return
            v = p & 63
            cur ^= BITS[v]
            new = cur & ~adj[v]
            if new:
                expand(new, r + 1)
            elif r + 1 > box[0]:
                box[0] = r + 1

    expand(mask, 0)
    return box[0]


def solve_comp(adj, comp):
    """alpha of one connected component (induced subgraph on comp)."""
    if comp.bit_count() <= 1:
        return comp.bit_count()
    a = bipartite_alpha(adj, comp)
    if a is not None:
        return a
    taken, mask2, deg, degsum = reduce_mask(adj, comp)
    if mask2 != comp:
        return taken + sum(solve_comp(adj, c) for c in components(adj, mask2))
    # Dense enough that complement components may split the problem.
    if degsum > 10 * comp.bit_count():
        ccomps = complement_components(adj, comp)
        if len(ccomps) > 1:
            best = 0
            for cc in ccomps:
                if cc.bit_count() > best:
                    val = solve_comp(adj, cc)
                    if val > best:
                        best = val
            return best
    return bbmc(adj, comp, deg)


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [n for n in os.listdir(inp) if n.endswith(".in")][0]
    with open(os.path.join(inp, name), "rb") as f:
        a = list(map(int, f.read().split()))
    i = 1
    lines = []
    for _ in range(a[0]):
        n, m = a[i], a[i + 1]
        i += 2
        adj = [0] * n
        end = i + 2 * m
        it = iter(a[i:end])
        i = end
        for u, v in zip(it, it):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        mask = 0
        for v in range(n):
            if adj[v]:
                mask |= BITS[v]
        alpha = n - mask.bit_count()
        if mask:
            alpha += sum(solve_comp(adj, c) for c in components(adj, mask))
        lines.append(str(n - alpha))
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


main()
