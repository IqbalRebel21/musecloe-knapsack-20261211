import os

MC = {}
BR = None


def masks(lanes, b):
    key = (lanes, b)
    r = MC.get(key)
    if r is None:
        full = (1 << (lanes * b)) - 1
        rep = full // ((1 << b) - 1)
        r = (full, rep, rep << (b - 1), (1 << b) - 1)
        MC[key] = r
    return r


def frac_bound(items, W):
    # Fractional-knapsack upper bound on the optimum (items usable, v >= 0).
    # The 1e-7 relative guard plus 1 makes float error unable to cut the optimum.
    rem = W
    bound = 0.0
    for w, v in sorted(items, key=lambda x: x[1] / x[0], reverse=True):
        if w <= rem:
            rem -= w
            bound += v
        else:
            bound += v * rem / w
            break
    return int(bound * 1.0000001) + 1


def cap_dp(items, W, sv):
    # SWAR DP over capacities: lane c holds the best value with weight <= c,
    # all lanes packed into one big int, one item applied with a few big-int ops.
    # sv bounds every lane (sum of item values, or a larger total).
    if W >= 500 and len(items) >= 40:
        bound = frac_bound(items, W) + max(v for w, v in items)
        if bound > sv:
            bound = sv
    else:
        bound = sv
    b = bound.bit_length() + 1
    r = MC.get((W + 1, b))
    full, rep, H, lanemask = r if r is not None else masks(W + 1, b)
    hb = b - 1
    dp = 0
    for w, v in items:
        if v and w <= W:
            cand = ((dp + v * rep) << (w * b)) & full
            mh = ((dp | H) - cand) & H
            m = (mh >> hb) * lanemask
            dp = cand ^ ((dp ^ cand) & m)
    return dp >> (W * b)


def val_dp(items, W, sv):
    # SWAR DP over values: lane v holds the least weight reaching value v,
    # capped at INF = W + 1 (anything heavier is equally unusable, and the
    # cap keeps lanes narrow). Lanes above the fractional bound are dropped.
    if len(items) >= 40:
        vlim = frac_bound(items, W) + 1
        if vlim > sv:
            vlim = sv
    else:
        vlim = sv
    inf = W + 1
    b = (inf + max(w for w, v in items)).bit_length() + 1
    r = MC.get((vlim + 1, b))
    full, rep, H, lanemask = r if r is not None else masks(vlim + 1, b)
    hb = b - 1
    dp = inf * (rep - 1)
    fills = {}
    for w, v in items:
        if v and w <= W and v <= vlim:
            cand = ((dp + w * rep) << (v * b)) & full
            fill = fills.get(v)
            if fill is None:
                # Lanes below v would read 0 after the shift; force INF there.
                fill = inf * (((1 << (v * b)) - 1) // lanemask)
                fills[v] = fill
            cand |= fill
            mh = ((dp | H) - cand) & H
            m = (mh >> hb) * lanemask
            dp = dp ^ ((dp ^ cand) & m)
    mh = (((W * rep) | H) - dp) & H
    return (mh.bit_length() - 1) // b


def mitm(items, W):
    global BR
    if BR is None:
        from _bisect import bisect_right
        BR = bisect_right
    half = len(items) // 2
    # Subsets of the first half as single int keys w << 40 | v (v sums stay
    # below 2**40), sorted and Pareto-pruned.
    ks = [0]
    for w, v in items[:half]:
        d = (w << 40) | v
        ks += [k + d for k in ks]
    lim = (W + 1) << 40
    ks = [k for k in ks if k < lim]
    ks.sort()
    fw = []
    fv = []
    best = -1
    for k in ks:
        v = k & 1099511627775
        if v > best:
            best = v
            fw.append(k >> 40)
            fv.append(v)
    ws = [0]
    vs = [0]
    for w, v in items[half:]:
        ws += [x + w for x in ws]
        vs += [x + v for x in vs]
    return max(v + fv[BR(fw, W - w) - 1] for w, v in zip(ws, vs) if w <= W)


def bnb(items, W, budget):
    # Branch and bound over ratio-sorted items with a fractional-knapsack
    # bound (prefix sums + bisect). Items are usable with v > 0. Returns
    # None when near-equal ratios make B&B hopeless (the caller then runs
    # DP or MITM) or when the node budget runs out. Pruning keeps a 0.01
    # margin under best + 1 so float error in the bound can never cut the
    # integer optimum.
    global BR
    if BR is None:
        from _bisect import bisect_right
        BR = bisect_right
    items = sorted(items, key=lambda x: x[1] / x[0], reverse=True)
    if items[0][1] / items[0][0] < 1.2 * (items[-1][1] / items[-1][0]):
        return None
    m = len(items)
    pw = [0]
    pv = [0]
    sw = 0
    sv = 0
    best = 0
    for w, v in items:
        sw += w
        sv += v
        pw.append(sw)
        pv.append(sv)
        if v > best:
            best = v
    rs = [v / w for w, v in items]
    rem = W
    greedy = 0
    for w, v in items:
        if w <= rem:
            rem -= w
            greedy += v
    if greedy > best:
        best = greedy
    stack = [(0, 0, 0)]
    pop = stack.pop
    push = stack.append
    nodes = 0
    while stack:
        i, wu, vu = pop()
        if vu > best:
            best = vu
        if i == m:
            continue
        nodes += 1
        if nodes > budget:
            return None
        rem = W - wu
        j = BR(pw, pw[i] + rem, i, m + 1) - 1
        bound = vu + pv[j] - pv[i]
        if j < m:
            bound += (rem - (pw[j] - pw[i])) * rs[j]
        if bound < best + 0.99:
            continue
        push((i + 1, wu, vu))
        w, v = items[i]
        if w <= rem:
            push((i + 1, wu + w, vu + v))
    return best


def bnb_mitm(items, W):
    r = bnb(items, W, 8000)
    return mitm(items, W) if r is None else r


def solve(items, W, sv, sw):
    # items: usable pairs (w <= W); sv/sw bound their value/weight sums.
    # The all-fit case (sw <= W) is answered by the caller.
    if not items:
        return 0
    if W > 12000 and sv > 12000:
        items = [(w, v) for w, v in items if v]
        if not items:
            return 0
        suw = sum(w for w, v in items)
        if suw <= W:
            return sum(v for w, v in items)
        if len(items) <= 34:
            return bnb_mitm(items, W)
        # Large n with large W and sv: the case bounds leave a DP whose
        # lane count is at most ~2e6 / n; run the cheaper of the two.
        sv = sum(v for w, v in items)
        sw = suw
    # Pick the cheaper SWAR DP by packed size, then, when that DP is big
    # enough to matter, first try branch and bound with a node budget
    # scaled to the DP's size: on random-value cases B&B closes in a few
    # hundred nodes, far under the DP, and the budget caps the waste when
    # it cannot (correlated values), falling back to the DP.
    b = sv.bit_length() + 1
    if (W + 1) * b <= (sv + 1) * (sw.bit_length() + 1):
        lanes = W + 1
        use_val = False
    else:
        lanes = sv + 1
        b = sw.bit_length() + 1
        use_val = True
    bits = len(items) * lanes * b
    if bits > 300000:
        pos = [(w, v) for w, v in items if v]
        if pos:
            r = bnb(pos, W, min(12000, 400 + bits // 8000))
            if r is not None:
                return r
    return val_dp(items, W, sv) if use_val else cap_dp(items, W, sv)


def main():
    fn = os.listdir("/input")[0]
    with open("/input/" + fn, "rb") as f:
        data = f.read()
    if len(data) > 60000:
        # Fast int parsing: turn separators into commas and let the C JSON
        # scanner read the whole batch as one list.
        from _json import make_scanner

        class Ctx:
            object_hook = None
            parse_int = int
            parse_float = float
            parse_constant = lambda x: 0
            strict = True
            object_pairs_hook = None
            memo = {}

        text = "[" + data.translate(bytes.maketrans(b" \n", b",,")).decode()[:-1] + "]"
        a = make_scanner(Ctx)(text, 0)[0]
    else:
        a = list(map(int, data.split()))
    ans = []
    i = 1
    for _ in range(a[0]):
        n = a[i]
        W = a[i + 1]
        i += 2
        ws = a[i:i + 2 * n:2]
        vs = a[i + 1:i + 2 * n:2]
        i += 2 * n
        sw = sum(ws)
        if sw <= W:
            ans.append(sum(vs))
        elif n > 3000 and W <= 256:
            # Many items, tiny capacity: per weight keep only the
            # floor(W / w) largest values any solution could ever take.
            buckets = [[] for _ in range(W + 1)]
            for w, v in zip(ws, vs):
                if v and w <= W:
                    buckets[w].append(v)
            items = []
            for w in range(1, W + 1):
                bk = buckets[w]
                if bk:
                    k = W // w
                    if len(bk) > k:
                        bk.sort(reverse=True)
                        del bk[k:]
                    items += [(w, v) for v in bk]
            ans.append(solve(items, W, sum(v for w, v in items), sum(w for w, v in items)))
        elif n > 1500:
            items = [(w, v) for w, v in zip(ws, vs) if w <= W]
            suw = sum(w for w, v in items)
            if suw <= W:
                ans.append(sum(v for w, v in items))
            else:
                ans.append(solve(items, W, sum(v for w, v in items), suw))
        else:
            items = [(w, v) for w, v in zip(ws, vs) if v and w <= W]
            ans.append(solve(items, W, sum(vs), sw))
    with open("/output/" + fn[:-3] + ".out", "w") as f:
        f.write("\n".join(map(str, ans)) + "\n")
    os._exit(0)


main()
