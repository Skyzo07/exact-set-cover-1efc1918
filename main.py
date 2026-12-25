import os
import sys
from operator import itemgetter


def waterfill(U, masks, deg):
    # Fractional packing weights: grow w[e] at rate deg[e]**-1.25 for all
    # active elements at once; freeze the elements of a set once its total
    # weight reaches 1. The result is dual feasible (every set's weight
    # sum <= 1), so the weight of any uncovered remainder lower-bounds
    # the number of sets still needed to cover it.
    sets = []
    elem_j = [[] for _ in range(U)]
    for j, m in enumerate(masks):
        s = []
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            s.append(e)
            elem_j[e].append(j)
            mm ^= lsb
        sets.append(s)
    rate = [deg[e] ** -1.25 if deg[e] else 0.0 for e in range(U)]
    w = [0.0] * U
    active = bytearray(b"\x01") * U
    load = [0.0] * len(sets)
    srate = [0.0] * len(sets)
    for j, s in enumerate(sets):
        r = 0.0
        for e in s:
            r += rate[e]
        srate[j] = r
    nactive = U
    while nactive:
        dt = None
        for j in range(len(sets)):
            r = srate[j]
            if r > 1e-12:
                t = (1.0 - load[j]) / r
                if dt is None or t < dt:
                    dt = t
        if dt is None:
            break
        for e in range(U):
            if active[e]:
                w[e] += rate[e] * dt
        for j in range(len(sets)):
            if srate[j] > 1e-12:
                load[j] += srate[j] * dt
        for j, s in enumerate(sets):
            if srate[j] > 1e-12 and load[j] >= 1.0 - 1e-9:
                srate[j] = 0.0
                for e in s:
                    if active[e]:
                        active[e] = 0
                        nactive -= 1
                        re = rate[e]
                        for jj in elem_j[e]:
                            srate[jj] -= re
    maxload = 0.0
    for s in sets:
        l = 0.0
        for e in s:
            l += w[e]
        if l > maxload:
            maxload = l
    if maxload > 1.0:
        w = [x / maxload for x in w]
    return w


def solve(U, masks_in):
    full = (1 << U) - 1
    if not full:
        return 0
    masks = [m for m in set(masks_in) if m]
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full in masks:
        return 1
    masks.sort(key=int.bit_count, reverse=True)

    def build(ms):
        elem = [[] for _ in range(U)]
        for m in ms:
            mm = m
            while mm:
                lsb = mm & -mm
                elem[lsb.bit_length() - 1].append(m)
                mm ^= lsb
        return elem

    elem = build(masks)
    deg = [len(e) for e in elem]
    # Cheap early exit: if the greedy cover already meets the
    # size/packing lower bound, it is optimal.
    sizes0 = [m.bit_count() for m in masks]
    pref0 = [0]
    for s in sizes0:
        pref0.append(pref0[-1] + s)
    lb0 = 1
    while pref0[lb0] < U:
        lb0 += 1
    co0 = [0] * U
    for e in range(U):
        c = 0
        for m in elem[e]:
            c |= m
        co0[e] = c
    c = 0
    rem = full
    while rem:
        lsb = rem & -rem
        c += 1
        rem &= ~co0[lsb.bit_length() - 1]
    if c > lb0:
        lb0 = c
    unc = full
    ub0 = 0
    ms0 = list(zip(masks, sizes0))
    while unc:
        best = 0
        bestm = 0
        for m, s in ms0:
            if s <= best:
                break
            gain = (m & unc).bit_count()
            if gain > best:
                best = gain
                bestm = m
        unc &= ~bestm
        ub0 += 1
    if ub0 <= lb0:
        return ub0
    # Drop dominated sets: if A is a subset of B, some optimal cover
    # uses B instead of A. A superset of A must contain A's rarest
    # element, so only those sets need checking.
    keep = []
    for m in masks:
        mm = m
        be = -1
        bd = 999
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            if deg[e] < bd:
                bd = deg[e]
                be = e
            mm ^= lsb
        dom = False
        for b in elem[be]:
            if b != m and m | b == b:
                dom = True
                break
        if not dom:
            keep.append(m)
    masks = keep
    elem = build(masks)
    deg = [len(e) for e in elem]
    w = waterfill(U, masks, deg)
    co = [0] * U
    for e in range(U):
        c = 0
        for m in elem[e]:
            c |= m
        co[e] = c
    # Relabel elements by increasing degree: the lowest set bit of an
    # uncovered mask is then a minimum-degree element, which is both
    # the branching element and the packing choice below.
    order = sorted(range(U), key=lambda e: (deg[e], co[e].bit_count()))
    newbit = [0] * U
    for i, e in enumerate(order):
        newbit[e] = 1 << i
    nmasks = []
    for m in masks:
        nm = 0
        mm = m
        while mm:
            lsb = mm & -mm
            nm |= newbit[lsb.bit_length() - 1]
            mm ^= lsb
        nmasks.append(nm)
    masks = nmasks
    w = [w[order[i]] for i in range(U)]
    full = 0
    for m in masks:
        full |= m
    elem = build(masks)
    co = [0] * U
    for e in range(U):
        c = 0
        for m in elem[e]:
            c |= m
        co[e] = c
    sizes = [m.bit_count() for m in masks]
    pref = [0]
    for s in sorted(sizes, reverse=True):
        pref.append(pref[-1] + s)
    pop_full = full.bit_count()
    W = sum(w)
    # Byte-chunk tables for the weight of any mask.
    wt = []
    for chunk in range(5):
        t = [0.0]
        for i in range(chunk * 8, min(chunk * 8 + 8, U)):
            x = w[i]
            t = t + [y + x for y in t]
        while len(t) < 256:
            t = t + t
        wt.append(t)
    t0, t1, t2, t3, t4 = wt
    # Root lower bound: largest-set sizes, packing, fractional weight.
    lb = 1
    while pref[lb] < pop_full:
        lb += 1
    c = 0
    rem = full
    while rem:
        lsb = rem & -rem
        c += 1
        rem &= ~co[lsb.bit_length() - 1]
    if c > lb:
        lb = c
    wl = int(W - 1e-9)
    if W - 1e-9 > wl:
        wl += 1
    if wl > lb:
        lb = wl
    # Beam search (width 24, states scored by uncovered weight) for a
    # strong upper bound. Branching on the lowest uncovered element
    # keeps every cover reachable in principle; the beam only prunes
    # the heuristic, never the exact search below.
    ub = None
    states = [(full, W)]
    depth = 0
    found = None
    while states and depth < U:
        cand = {}
        for unc, wsum in states:
            e = (unc & -unc).bit_length() - 1
            for m in elem[e]:
                g = m & unc
                child = unc ^ g
                if child in cand:
                    continue
                gw = (t0[g & 255] + t1[(g >> 8) & 255] +
                      t2[(g >> 16) & 255] + t3[(g >> 24) & 255] +
                      t4[g >> 32])
                cand[child] = wsum - gw
                if child == 0:
                    found = depth + 1
        if found is not None:
            break
        if not cand:
            break
        states = sorted(cand.items(), key=itemgetter(1))[:24]
        depth += 1
    if found is not None:
        ub = found
        if ub <= lb:
            return ub
    else:
        # Fallback greedy upper bound (beam should always find a cover).
        unc = full
        ub = 0
        ms = list(zip(masks, sizes))
        while unc:
            best = 0
            bestm = 0
            for m, s in ms:
                if s <= best:
                    break
                gain = (m & unc).bit_count()
                if gain > best:
                    best = gain
                    bestm = m
            unc &= ~bestm
            ub += 1
        if ub <= lb:
            return ub
    memo = {}

    def dfs(unc, k, wsum, pop):
        # Can the uncovered mask be covered with k more sets?
        if not unc:
            return True
        if k == 0:
            return False
        if memo.get(unc, -1) >= k:
            return False
        if pref[k] < pop or wsum > k + 1e-9:
            memo[unc] = k
            return False
        # Packing bound: elements no two of which share a set each
        # need a distinct set.
        c = 0
        rem = unc
        while rem:
            lsb = rem & -rem
            c += 1
            if c > k:
                memo[unc] = k
                return False
            rem &= ~co[lsb.bit_length() - 1]
        if k == 1:
            for m in masks:
                if m & unc == unc:
                    return True
            memo[unc] = k
            return False
        e = (unc & -unc).bit_length() - 1
        need = pop - pref[k - 1]
        wneed = wsum - (k - 1) - 1e-9
        for m in elem[e]:
            g = m & unc
            gc = g.bit_count()
            if gc < need:
                continue
            gw = (t0[g & 255] + t1[(g >> 8) & 255] +
                  t2[(g >> 16) & 255] + t3[(g >> 24) & 255] +
                  t4[g >> 32])
            if gw < wneed:
                continue
            if dfs(unc ^ g, k - 1, wsum - gw, pop - gc):
                return True
        if memo.get(unc, -1) < k:
            memo[unc] = k
        return False

    k = lb
    while k < ub:
        if dfs(full, k, W, pop_full):
            return k
        k += 1
    return ub


def run(data):
    it = iter(map(int, data.split()))
    try:
        t = next(it)
    except StopIteration:
        return b""
    out = []
    for _ in range(t):
        U = next(it)
        M = next(it)
        masks = []
        for _ in range(M):
            k = next(it)
            m = 0
            for _ in range(k):
                m |= 1 << next(it)
            masks.append(m)
        out.append(str(solve(U, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for fn in sorted(os.listdir(in_dir)):
            if fn.endswith(".in"):
                name = fn
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    result = run(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
        f.write(result)


if __name__ == "__main__":
    main()
