#!/usr/bin/env python3
"""Exact minimum set cover solver (standard library only, no network).

Reads T cases from stdin; each case is "U M" followed by M subsets
(k then k indices in [0, U-1]).  Prints, per case, the minimum number
of subsets covering {0..U-1}, or -1 if impossible.

Method: bitmask representation, duplicate/dominated subset removal,
connected-component splitting, greedy + randomised-greedy upper bounds,
then branch-and-bound branching on the rarest uncovered element with
essential-subset forcing, a packing lower bound, a cardinality lower
bound, dominated-candidate pruning and a transposition table.

Branching on the rarest uncovered element is the blitz move: an element
only two or three subsets can cover turns the search into a narrow fork,
and the packing bound then proves no smaller cover exists long before
the tree is exhausted.  Every reduction is exact, so the printed count
is the proven minimum, never a heuristic guess.
"""
import random
import sys

sys.setrecursionlimit(10000)


def _greedy_sol(uncovered, masks, noise=None):
    """Greedy cover; returns list of masks (assumes a cover exists)."""
    sol = []
    unc = uncovered
    if noise is None:
        while unc:
            best_gain = 0
            best_mask = 0
            for m in masks:
                g = (m & unc).bit_count()
                if g > best_gain:
                    best_gain = g
                    best_mask = m
            sol.append(best_mask)
            unc &= ~best_mask
    else:
        while unc:
            best_score = -1.0
            best_mask = 0
            for i, m in enumerate(masks):
                g = (m & unc).bit_count()
                if g:
                    score = g + noise[i]
                    if score > best_score:
                        best_score = score
                        best_mask = m
            sol.append(best_mask)
            unc &= ~best_mask
    return sol


def _strip_redundant(sol, full):
    """Drop subsets whose elements are all covered by other chosen ones."""
    if len(sol) <= 1:
        return sol
    counts = {}
    for m in sol:
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            counts[e] = counts.get(e, 0) + 1
            mm ^= lsb
    kept = []
    # Try to drop later (usually smaller-gain) subsets first.
    for m in reversed(sol):
        mm = m
        redundant = True
        while mm:
            lsb = mm & -mm
            if counts[lsb.bit_length() - 1] < 2:
                redundant = False
                break
            mm ^= lsb
        if redundant:
            mm = m
            while mm:
                lsb = mm & -mm
                counts[lsb.bit_length() - 1] -= 1
                mm ^= lsb
        else:
            kept.append(m)
    kept.reverse()
    return kept


def _upper_bound(uncovered, masks, elem_sets, lower):
    """Best cover size found heuristically (greedy + randomised restarts
    + destroy-and-repair).  Stops early once it meets the lower bound."""
    best = _strip_redundant(_greedy_sol(uncovered, masks), uncovered)
    if len(best) <= lower:
        return len(best)
    # Rarity-weighted greedy.
    max_elem = uncovered.bit_length()
    rarity = [0.0] * max_elem
    for e in range(max_elem):
        c = len(elem_sets[e])
        if c:
            rarity[e] = 1.0 / c
    unc = uncovered
    sol = []
    while unc:
        best_score = -1.0
        best_mask = 0
        for m in masks:
            g = m & unc
            if not g:
                continue
            score = 0.0
            gg = g
            while gg:
                lsb = gg & -gg
                score += rarity[lsb.bit_length() - 1]
                gg ^= lsb
            if score > best_score:
                best_score = score
                best_mask = m
        sol.append(best_mask)
        unc &= ~best_mask
    sol = _strip_redundant(sol, uncovered)
    if len(sol) < len(best):
        best = sol
        if len(best) <= lower:
            return len(best)

    n = uncovered.bit_count()
    trials = 16 if n >= 24 else 8
    rng = random.Random(0x5EED + n * 131 + len(masks))
    nm = len(masks)
    for _ in range(trials):
        noise = [rng.random() * 1.6 for _ in range(nm)]
        sol = _greedy_sol(uncovered, masks, noise)
        if len(sol) <= len(best) + 1:
            sol = _strip_redundant(sol, uncovered)
        if len(sol) < len(best):
            best = sol
            if len(best) <= lower:
                return len(best)
    # Destroy-and-repair around the incumbent.
    for _ in range(trials // 2):
        sol = list(best)
        rng.shuffle(sol)
        drop = rng.randint(1, 3)
        kept = sol[drop:]
        unc = uncovered
        for m in kept:
            unc &= ~m
        if unc:
            noise = [rng.random() * 1.6 for _ in range(nm)]
            kept = kept + _greedy_sol(unc, masks, noise)
        if len(kept) <= len(best) + 1:
            kept = _strip_redundant(kept, uncovered)
        if len(kept) < len(best):
            best = kept
            if len(best) <= lower:
                return len(best)
    return len(best)


def _solve_component(uncovered, masks):
    """Exact minimum cover of `uncovered` using `masks` (cover exists)."""
    if uncovered == 0:
        return 0
    # Restrict to the component, dedupe, drop dominated subsets.
    eff = []
    seen = set()
    for m in masks:
        g = m & uncovered
        if g and g not in seen:
            seen.add(g)
            eff.append(g)
    eff.sort(key=lambda m: -m.bit_count())
    kept = []
    for m in eff:
        for k in kept:
            if m & ~k == 0:
                break
        else:
            kept.append(m)
    masks = kept
    if masks[0] == uncovered:
        return 1
    max_size = masks[0].bit_count()
    total = uncovered.bit_count()

    max_elem = uncovered.bit_length()
    elem_sets = [[] for _ in range(max_elem)]
    for m in masks:
        mm = m
        while mm:
            lsb = mm & -mm
            elem_sets[lsb.bit_length() - 1].append(m)
            mm ^= lsb
    # Static element order, rarest first; block[e] = union of subsets
    # covering e (for the packing bound).
    order = [e for e in range(max_elem) if uncovered >> e & 1]
    order.sort(key=lambda e: len(elem_sets[e]))
    order_bits = [1 << e for e in order]
    block = [0] * max_elem
    for e in order:
        b = 0
        for m in elem_sets[e]:
            b |= m
        block[e] = b

    def packing(unc, limit):
        """Greedy packing bound; stops as soon as it exceeds `limit`."""
        blocked = 0
        bound = 0
        for e, bit in zip(order, order_bits):
            if unc & bit and not blocked & bit:
                bound += 1
                if bound > limit:
                    return bound
                blocked |= block[e]
        return bound

    lower = -(-total // max_size)
    p = packing(uncovered, total)
    if p > lower:
        lower = p
    best = [_upper_bound(uncovered, masks, elem_sets, lower)]
    if best[0] <= lower:
        return best[0]

    seen_depth = {}

    def dfs(unc, depth):
        # Essential-subset forcing + rarest-element selection.
        while True:
            if unc == 0:
                if depth < best[0]:
                    best[0] = depth
                return
            if depth + 1 >= best[0]:
                return
            rarest = -1
            rarest_cnt = 1 << 30
            forced = 0
            for e, bit in zip(order, order_bits):
                if not unc & bit:
                    continue
                cnt = 0
                last = 0
                for m in elem_sets[e]:
                    if m & unc:
                        cnt += 1
                        last = m
                        if cnt >= rarest_cnt and cnt >= 2:
                            break
                if cnt == 1:
                    forced = last
                    break
                if cnt < rarest_cnt:
                    rarest_cnt = cnt
                    rarest = e
            if forced:
                unc &= ~forced
                depth += 1
                continue
            break

        pc = unc.bit_count()
        room = best[0] - depth  # need a cover strictly smaller than room
        # Cardinality bound: prune unless some subset gains enough that
        # ceil(pc / gain) <= room - 1, i.e. gain * (room - 1) >= pc.
        need = pc
        for m in masks:
            if (m & unc).bit_count() * (room - 1) >= need:
                break
        else:
            return
        if packing(unc, room - 1) >= room:
            return
        prev = seen_depth.get(unc)
        if prev is not None and prev <= depth:
            return
        seen_depth[unc] = depth

        cands = [m for m in elem_sets[rarest] if m & unc]
        # One subset finishing the job?
        for m in cands:
            if m & unc == unc:
                best[0] = depth + 1
                return
        cands.sort(key=lambda m: -(m & unc).bit_count())
        tried = []
        for m in cands:
            g = m & unc
            for t in tried:
                if g & ~t == 0:
                    break
            else:
                tried.append(g)
                dfs(unc & ~m, depth + 1)
                if depth + 1 >= best[0]:
                    return

    dfs(uncovered, 0)
    return best[0]


def solve_case(U, subsets):
    if U == 0:
        return 0
    full = (1 << U) - 1
    masks = []
    seen = set()
    union = 0
    for m in subsets:
        m &= full
        union |= m
        if m and m not in seen:
            seen.add(m)
            masks.append(m)
    if union != full:
        return -1
    if full in seen:
        return 1

    # Connected components via union-find over elements.
    parent = list(range(U))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for m in masks:
        first = -1
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            mm ^= lsb
            if first < 0:
                first = e
            else:
                ra, rb = find(first), find(e)
                if ra != rb:
                    parent[ra] = rb
    comps = {}
    for e in range(U):
        r = find(e)
        comps[r] = comps.get(r, 0) | (1 << e)
    if len(comps) == 1:
        return _solve_component(full, masks)
    total = 0
    for comp_mask in comps.values():
        total += _solve_component(
            comp_mask, [m for m in masks if m & comp_mask])
    return total


def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    pos = 0
    t = data[pos]
    pos += 1
    out = []
    for _ in range(t):
        if pos + 1 >= len(data):
            break
        U = data[pos]
        M = data[pos + 1]
        pos += 2
        subsets = []
        for _ in range(M):
            k = data[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << data[pos]
                pos += 1
            subsets.append(mask)
        out.append(str(solve_case(U, subsets)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
