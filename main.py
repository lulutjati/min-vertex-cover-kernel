"""Exact minimum vertex cover size for a batch of undirected graphs.

Minimum vertex cover = N - (maximum independent set size), and a maximum
independent set of G is a maximum clique of the complement of G, so each
connected component is solved with a Tomita-style branch and bound on the
complement graph over integer bitmasks: greedy colouring of the candidate
set gives the bound, vertices are tried in reverse colour order, and the
component's vertices are first sorted by degree in G (highest complement
degree first) so the colouring bound bites early.

Very sparse bipartite components (trees, forests, grids) are instead
solved by a memoized branch-and-reduce search on G itself -- degree <= 1
vertices join the independent set for free, otherwise branch on a
highest-degree vertex -- which collapses those graphs almost instantly.

Reads the single .in file in $MAKEFUN_INPUT_DIR (default /input) and
writes the matching .out in $MAKEFUN_OUTPUT_DIR (default /output).
"""

import os
import sys

sys.setrecursionlimit(10000)


def mis_sparse(adj, mask, memo):
    """Maximum independent set size of a sparse (bipartite) induced subgraph."""
    got = memo.get(mask)
    if got is not None:
        return got
    taken = 0
    m = mask
    while m:
        mm = m
        reduced = False
        while mm:
            lsb = mm & -mm
            mm ^= lsb
            if not m & lsb:
                continue
            nb = adj[lsb.bit_length() - 1] & m
            if nb == 0:
                taken += 1
                m ^= lsb
                reduced = True
            elif nb & (nb - 1) == 0:
                # A leaf can always replace its neighbour in some maximum
                # independent set: take it, drop it and its neighbour.
                taken += 1
                m &= ~(lsb | nb)
                reduced = True
        if not reduced:
            break
    if not m:
        memo[mask] = taken
        return taken
    best_v = -1
    best_d = -1
    mm = m
    while mm:
        lsb = mm & -mm
        v = lsb.bit_length() - 1
        d = (adj[v] & m).bit_count()
        if d > best_d:
            best_d = d
            best_v = v
        mm ^= lsb
    without_v = m & ~(1 << best_v)
    take = 1 + mis_sparse(adj, without_v & ~adj[best_v], memo)
    leave = mis_sparse(adj, without_v, memo)
    ans = taken + (take if take >= leave else leave)
    memo[mask] = ans
    return ans


def mis_clique(adj, mask):
    """Maximum independent set size via max clique on the complement."""
    verts = []
    mm = mask
    while mm:
        lsb = mm & -mm
        verts.append(lsb.bit_length() - 1)
        mm ^= lsb
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    k = len(verts)
    cadj = [0] * k
    for i, v in enumerate(verts):
        nb = 0
        av = adj[v]
        for j, w in enumerate(verts):
            if i != j and not (av >> w) & 1:
                nb |= 1 << j
        cadj[i] = nb
    best = [0]

    def expand(cand, depth):
        # Greedy colouring of the complement graph: order + colour bounds.
        order = []
        colors = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best[0]:
                return
            v = order[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(new_cand, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            cand &= ~(1 << v)

    expand((1 << k) - 1, 0)
    return best[0]


def is_bipartite(adj, mask):
    color = {}
    mm = mask
    while mm:
        lsb = mm & -mm
        start = lsb.bit_length() - 1
        mm ^= lsb
        if start in color:
            continue
        color[start] = 0
        stack = [start]
        while stack:
            v = stack.pop()
            nb = adj[v] & mask
            while nb:
                l2 = nb & -nb
                w = l2.bit_length() - 1
                nb ^= l2
                if w not in color:
                    color[w] = color[v] ^ 1
                    stack.append(w)
                elif color[w] == color[v]:
                    return False
    return True


def cover_size(n, adj):
    """Minimum vertex cover size of one graph given as adjacency bitmasks."""
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= 1 << v
    independent = n - remaining.bit_count()  # isolated vertices
    memo = {}
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nxt & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        k = comp.bit_count()
        if k <= 2:
            independent += 1
            continue
        degree_sum = 0
        mm = comp
        while mm:
            lsb = mm & -mm
            degree_sum += (adj[lsb.bit_length() - 1] & comp).bit_count()
            mm ^= lsb
        if degree_sum < 3.2 * k and is_bipartite(adj, comp):
            independent += mis_sparse(adj, comp, memo)
        else:
            independent += mis_clique(adj, comp)
    return n - independent


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
