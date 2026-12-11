import os
import sys
from bisect import bisect_right


def swar_cap(ws, vs, W, total_v, cache):
    # DP over capacities packed into one big int: field c (B bits) holds the
    # best value for capacity c.  B leaves the top bit of every field zero,
    # so adding v to every field at once and taking a fieldwise max are both
    # carry-free.  All field operations run in C on the whole table.
    B = total_v.bit_length() + 1
    key = (W << 7) | B
    got = cache.get(key)
    if got is None:
        if B % 8 == 0:
            rep = int.from_bytes(
                (b"\x01" + b"\x00" * (B // 8 - 1)) * (W + 1), "little")
        else:
            rep = ((1 << (B * (W + 1))) - 1) // ((1 << B) - 1)
        got = (rep, (1 << (B * (W + 1))) - 1, rep << (B - 1))
        cache[key] = got
    rep, full, hrep = got
    dp = 0
    bm1 = B - 1
    for w, v in zip(ws, vs):
        cand = ((dp + v * rep) << (w * B)) & full
        # sign field bit set where dp >= cand; mask expands it to the
        # lower B-1 bits (the only bits a field value can occupy).
        sign = ((dp | hrep) - cand) & hrep
        mask = sign - (sign >> bm1)
        dp = (dp & mask) | (cand & ~mask)
    return dp >> (W * B)


def swar_val(ws, vs, W, total_v):
    # DP over values packed the same way, 64-bit fields: field x holds the
    # least weight achieving value x, capped at INF = W + 1.  A field can
    # grow to at most INF + total weight < 2^63, so the top bit stays zero.
    V = total_v
    inf = W + 1
    rep = int.from_bytes(b"\x01\0\0\0\0\0\0\0" * (V + 1), "little")
    full = (1 << (64 * (V + 1))) - 1
    hrep = rep << 63
    infrep = inf * rep
    dp = infrep - inf
    low = {}
    for w, v in zip(ws, vs):
        lm = low.get(v)
        if lm is None:
            lm = infrep & ((1 << (v * 64)) - 1)
            low[v] = lm
        cand = (((dp + w * rep) << (v * 64)) & full) | lm
        sign = ((cand | hrep) - dp) & hrep
        mask = sign - (sign >> 63)
        dp = (dp & mask) | (cand & ~mask)
    fields = memoryview(dp.to_bytes(8 * (V + 1), "little")).cast("Q")
    best = 0
    for i, x in enumerate(fields):
        if x <= W:
            best = i
    return best


def mitm(ws, vs, W):
    h = len(ws) // 2
    # Value sums of a half fit under 2^S, so (weight << S) | value sorts
    # by weight first, decodes with one shift and one mask, and subsets
    # enumerate by adding one encoded item at a time.
    S = max(sum(vs[:h]), sum(vs[h:])).bit_length() or 1
    mask = (1 << S) - 1

    def enum(ews, evs):
        keys = [0]
        for w, v in zip(ews, evs):
            add = (w << S) | v
            keys += [k + add for k in keys if (k >> S) + w <= W]
        return keys

    keys = enum(ws[h:], vs[h:])
    keys.sort()
    pw = []
    pv = []
    best = -1
    for k in keys:
        v = k & mask
        if v > best:
            pw.append(k >> S)
            pv.append(v)
            best = v
    ans = 0
    br = bisect_right
    for k in enum(ws[:h], vs[:h]):
        t = (k & mask) + pv[br(pw, W - (k >> S)) - 1]
        if t > ans:
            ans = t
    return ans


def bnb(ws, vs, W, limit):
    # Branch and bound in density order with the fractional-knapsack bound
    # read off prefix sums by bisection.  Returns None once the node limit
    # is spent, so the caller can fall back to a DP / meet-in-the-middle
    # whose cost is known in advance (correlated items defeat the bound).
    items = sorted(zip(ws, vs), key=lambda p: p[1] / p[0], reverse=True)
    ws = [p[0] for p in items]
    vs = [p[1] for p in items]
    n = len(ws)
    pw = [0]
    pv = [0]
    for w, v in items:
        pw.append(pw[-1] + w)
        pv.append(pv[-1] + v)
    cap = W
    best = 0
    for w, v in items:
        if w <= cap:
            cap -= w
            best += v
    br = bisect_right
    stack = [(0, W, 0)]
    nodes = 0
    while stack:
        i, cap, val = stack.pop()
        nodes += 1
        if nodes > limit:
            return None
        if val > best:
            best = val
        j = br(pw, pw[i] + cap, i, n + 1) - 1
        bound = val + pv[j] - pv[i]
        if j == n:
            if bound > best:
                best = bound
            continue
        bound += (cap - pw[j] + pw[i]) * vs[j] / ws[j]
        if bound < best + 0.999:
            continue
        stack.append((i + 1, cap, val))
        if ws[i] <= cap:
            stack.append((i + 1, cap - ws[i], val + vs[i]))
    return best


def solve(ws, vs, W, cache):
    if ws and min(ws) == 0:
        # Zero-weight items are always taken (the kit bounds weights at 1,
        # but this keeps the solver exact outside that bound too).
        base = sum(v for w, v in zip(ws, vs) if w == 0)
        pairs = [(w, v) for w, v in zip(ws, vs) if w > 0]
        if not pairs:
            return base
        return base + solve_inner([p[0] for p in pairs],
                                  [p[1] for p in pairs], W, cache)
    return solve_inner(ws, vs, W, cache)


def solve_inner(ws, vs, W, cache):
    if sum(ws) <= W:
        return sum(vs)
    if max(ws) > W or min(vs) == 0:
        pairs = [(w, v) for w, v in zip(ws, vs) if w <= W and v]
        ws = [p[0] for p in pairs]
        vs = [p[1] for p in pairs]
        if not ws:
            return 0
        if sum(ws) <= W:
            return sum(vs)
    n = len(ws)
    if n == 1:
        return vs[0]
    if n > 300 and W <= 2000 and n > 8 * W:
        # At most W//w items of weight w can ever be taken; keep only the
        # most valuable ones of each weight.
        groups = {}
        for w, v in zip(ws, vs):
            try:
                groups[w].append(v)
            except KeyError:
                groups[w] = [v]
        ws = []
        vs = []
        for w, lst in groups.items():
            k = W // w
            if len(lst) > k:
                lst.sort(reverse=True)
                del lst[k:]
            ws += [w] * len(lst)
            vs += lst
        n = len(ws)
        if sum(ws) <= W:
            return sum(vs)
    total_v = sum(vs)
    big = 1 << 62
    cap_cost = n * (W + 1) if W <= 300000 and n * (W + 1) <= 6000000 else big
    val_cost = (2 * n * (total_v + 1)
                if total_v <= 300000 and n * (total_v + 1) <= 6000000
                else big)
    mitm_cost = (1 << ((n + 1) // 2)) * 8 if n <= 42 else big
    best_cost = min(cap_cost, val_cost, mitm_cost)
    if (n >= 35 and best_cost > 30000) or (mitm_cost == best_cost and n >= 18):
        limit = best_cost // 60
        if limit < 800:
            limit = 800
        elif limit > 6000:
            limit = 6000
        got = bnb(ws, vs, W, limit)
        if got is not None:
            return got
    if cap_cost <= val_cost and cap_cost <= mitm_cost:
        return swar_cap(ws, vs, W, total_v, cache)
    if val_cost <= mitm_cost:
        return swar_val(ws, vs, W, total_v)
    if mitm_cost != big:
        return mitm(ws, vs, W)
    # Outside every stated bound: branch and bound without a node limit is
    # still exact, just unbounded in time.
    return bnb(ws, vs, W, big)


def run(data):
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    t = ints[0]
    idx = 1
    cache = {}
    out = []
    for _ in range(t):
        n = ints[idx]
        W = ints[idx + 1]
        idx += 2
        end = idx + 2 * n
        out.append(solve(ints[idx:end:2], ints[idx + 1:end:2], W, cache))
        idx = end
    return ("\n".join(map(str, out)) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))
        return
    for name in names:
        if name.endswith(".in"):
            with open("/input/" + name, "rb") as f:
                data = f.read()
            try:
                out = open("/output/" + name[:-3] + ".out", "wb")
            except OSError:
                os.makedirs("/output", exist_ok=True)
                out = open("/output/" + name[:-3] + ".out", "wb")
            with out:
                out.write(run(data))


if __name__ == "__main__":
    main()
