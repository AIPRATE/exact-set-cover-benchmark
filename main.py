# Exact set cover: fewest subsets covering the universe, per instance.
import math
import os
import sys

sys.setrecursionlimit(10000)


def solve_one(U, masks):
    full = (1 << U) - 1
    masks = list({m for m in masks if m})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1

    # Forced sets: an element in exactly one set forces that set.
    forced = 0
    while full:
        freq = [0] * U
        owner = [0] * U
        for m in masks:
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                freq[e] += 1
                owner[e] = m
                x ^= b
        take = {owner[e] for e in range(U) if full >> e & 1 and freq[e] == 1}
        if not take:
            break
        forced += len(take)
        for m in take:
            full &= ~m
        if not full:
            return forced
        masks = list({m & full for m in masks if m & full})

    # Drop dominated sets (a subset of another set is never needed).
    # Only sets containing the rarest element of m can dominate m.
    freq = [0] * U
    for m in masks:
        x = m
        while x:
            b = x & -x
            freq[b.bit_length() - 1] += 1
            x ^= b
    by_elem = [[] for _ in range(U)]
    for m in masks:
        x = m
        while x:
            b = x & -x
            by_elem[b.bit_length() - 1].append(m)
            x ^= b
    kept = []
    for m in masks:
        # rarest element of m
        x = m
        e_best = -1
        f_best = 999
        while x:
            b = x & -x
            e = b.bit_length() - 1
            if freq[e] < f_best:
                f_best = freq[e]
                e_best = e
            x ^= b
        pm = m.bit_count()
        dominated = False
        for t in by_elem[e_best]:
            if t is not m and t.bit_count() > pm and m | t == t:
                dominated = True
                break
        if not dominated:
            kept.append(m)
    masks = kept

    # Relabel elements by increasing frequency: the lowest set bit of the
    # uncovered mask is then (nearly) the hardest element to cover.
    elems = [e for e in range(U) if full >> e & 1]
    elems.sort(key=lambda e: freq[e])
    remap = [0] * U
    for i, e in enumerate(elems):
        remap[e] = 1 << i
    n = len(elems)
    new_masks = []
    for m in masks:
        nm = 0
        x = m
        while x:
            b = x & -x
            nm |= remap[b.bit_length() - 1]
            x ^= b
        new_masks.append(nm)
    masks = new_masks
    full = (1 << n) - 1

    # Per element: sets containing it (largest first), and the union of
    # those sets (for the packing lower bound).
    elem_sets = [[] for _ in range(n)]
    elem_idx = [[] for _ in range(n)]
    co = [0] * n
    for i, m in enumerate(masks):
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            elem_sets[e].append(m)
            elem_idx[e].append(i)
            co[e] |= m
            x ^= b
    for lst in elem_sets:
        lst.sort(key=lambda m: -m.bit_count())

    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    size_prefix = [0]
    for s in sizes:
        size_prefix.append(size_prefix[-1] + s)
    max_size = sizes[0]

    # Greedy upper bound (a few deterministic tie-break variants).
    def greedy(score):
        u = full
        cnt = 0
        while u:
            best = 0
            best_key = None
            for m in masks:
                g = (m & u).bit_count()
                if g:
                    key = score(g, m)
                    if best_key is None or key > best_key:
                        best_key = key
                        best = m
            u &= ~best
            cnt += 1
        return cnt

    ub = greedy(lambda g, m: g)
    if ub > 1:
        ub = min(ub, greedy(lambda g, m: (g, -m.bit_count())))
        ub = min(ub, greedy(lambda g, m: (g * g, m.bit_count())))

    # Packing lower bound at the root: elements no two of which share a set.
    def packing(u):
        cnt = 0
        while u:
            b = u & -u
            cnt += 1
            u &= ~co[b.bit_length() - 1]
        return cnt

    if max(packing(full), -(-n // max_size)) >= ub:
        return forced + ub

    # Dual weights by water-filling: raise w[e] at rate 1/sqrt(freq[e])
    # for all still-active elements until some set's weight sum reaches 1,
    # then freeze that set's elements.  The result satisfies
    # sum_{e in s} w[e] <= 1 for every set s, so the weight of the
    # uncovered elements is a lower bound on the sets still needed.
    rate = [1.0 / math.sqrt(len(elem_idx[e])) for e in range(n)]
    w = [0.0] * n
    active = [True] * n
    nactive = n
    load = [0.0] * len(masks)
    rsum = [0.0] * len(masks)
    for i, m in enumerate(masks):
        x = m
        s = 0.0
        while x:
            b = x & -x
            s += rate[b.bit_length() - 1]
            x ^= b
        rsum[i] = s
    while nactive:
        dt = None
        tight = -1
        for i in range(len(masks)):
            r = rsum[i]
            if r > 1e-12:
                d = (1.0 - load[i]) / r
                if dt is None or d < dt:
                    dt = d
                    tight = i
        if tight < 0:
            break
        if dt < 0:
            dt = 0.0
        for i in range(len(masks)):
            if rsum[i]:
                load[i] += dt * rsum[i]
        x = masks[tight]
        while x:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            if active[e]:
                active[e] = False
                nactive -= 1
                w[e] += rate[e] * dt
                for i in elem_idx[e]:
                    rsum[i] -= rate[e]
        for e in range(n):
            if active[e]:
                w[e] += rate[e] * dt
    # Rescale to exact feasibility (guards against float drift).
    maxload = 0.0
    for m in masks:
        s = 0.0
        x = m
        while x:
            b = x & -x
            s += w[b.bit_length() - 1]
            x ^= b
        if s > maxload:
            maxload = s
    if maxload > 1.0:
        inv = 1.0 / maxload
        w = [v * inv for v in w]
    # Quantize to integers (rounding down keeps every set's sum <= 4096).
    w = [int(v * 4096) for v in w]
    w_full = sum(w)
    if -(-w_full // 4096) >= ub:
        return forced + ub

    # Branch and bound: look for a cover smaller than the greedy one.
    # visited[u] = smallest depth at which u was already explored; reaching
    # u again no shallower cannot lead to a better cover.
    best = [ub]
    visited = {}
    nmasks = len(masks)

    def dfs(u, depth, wu):
        if not u:
            if depth < best[0]:
                best[0] = depth
            return
        budget = best[0] - depth - 1  # sets we may still use and improve
        if budget <= 0 or wu > budget * 4096:
            return
        seen = visited.get(u)
        if seen is not None and seen <= depth:
            return
        visited[u] = depth
        pop = u.bit_count()
        if size_prefix[budget if budget < nmasks else nmasks] < pop:
            return
        # Packing bound.
        p = 0
        x = u
        while x:
            b = x & -x
            p += 1
            if p > budget:
                return
            x &= ~co[b.bit_length() - 1]
        # Branch on the rarest uncovered element: some set covering it
        # must be chosen.  Options that cannot lead to an improvement
        # (too few new elements, or too little weight) are dropped here
        # rather than in the child.  When even the rarest element is in
        # many sets, also try the next two and branch on whichever has
        # the fewest surviving options.
        min_gain = pop - size_prefix[budget - 1 if budget - 1 < nmasks else nmasks]
        min_gw = wu - (budget - 1) * 4096
        b = u & -u
        cand_elems = [b.bit_length() - 1]
        if len(elem_sets[cand_elems[0]]) > 12:
            xx = u ^ b
            while xx and len(cand_elems) < 3:
                bb = xx & -xx
                cand_elems.append(bb.bit_length() - 1)
                xx ^= bb
        opts = None
        best_key = None
        for e in cand_elems:
            o = []
            for m in elem_sets[e]:
                g = m & u
                if g.bit_count() < min_gain:
                    continue
                gw = 0
                x = g
                while x:
                    bb = x & -x
                    gw += w[bb.bit_length() - 1]
                    x ^= bb
                if gw >= min_gw:
                    o.append((gw, g))
            key = len(o)
            if best_key is None or key < best_key:
                best_key = key
                opts = o
                if key <= 2:
                    break
        opts.sort(reverse=True)
        tried = []
        for gw, g in opts:
            dominated = False
            for t in tried:
                if g | t == t:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(g)
            dfs(u & ~g, depth + 1, wu - gw)

    dfs(full, 0, w_full)
    return forced + best[0]


def main():
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
        name = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    it = iter(nums)
    T = next(it)
    out = []
    pos = 1
    for _ in range(T):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[pos]
                pos += 1
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    text = '\n'.join(out) + '\n'
    if name is not None:
        base = name[:-3] if name.endswith('.in') else name
        with open('/output/' + base + '.out', 'w') as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
