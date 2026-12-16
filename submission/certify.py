#!/usr/bin/env python3
"""Exact rational and integer certificate for walks.md §§5-8 (c = 8700813/25000000 = 0.34803252).

Declared executable experiment: reads `{}` from stdin, performs all exact
rational and outward-rounded integer checks described in walks.md §§5-8,
and emits a deterministic JSON summary object with `"all_passed": true`.
"""

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

from fractions import Fraction as F
import gc
import json
import sys


U_BITS = 96
U = 1 << U_BITS
N0 = 17
V = (0, 50, 79)
S = range(3)
S2 = range(2)

# Two-step weights on K_{3,3} (walks.md §6)
K_W = (96, 102, 97)
J_W = (94, 112, 99)
B_W = tuple(2 * k + j for k, j in zip(K_W, J_W))
M_W = tuple(F(b * j, k) for b, j, k in zip(B_W, J_W, K_W))
AUX = tuple(m + 2 * b for m, b in zip(M_W, B_W))

# 38 reversal-invariant right-label strings where §7 reverses the base sign
FLIPS_38 = (
    "01210 02101 021012 1201202 1212102 0210121 1210121 "
    "2101212 0210120 01201201 02102102 01201202 12102102 02121021 "
    "01212102 01212101 01210120 01012012 01012121 12101212 02102101 "
    "02101212 012012012 201201212 012012120 012012121 101202102 201202102 "
    "012021020 120210102 012121012 010121212 202101012 010210101 101201212 "
    "020210201 021021012 021010120"
).split()


def down(x: F) -> int:
    return (x * U) // 1


def up(x: F) -> int:
    return -((-x * U) // 1)


def frame_check() -> int:
    """Verify the 18-copy fiber bijection on all 18 non-backtracking slot turns (walks.md §6)."""
    checked = 0
    expected = {(l, i, h) for l in S for i in S for h in S if l != h}
    for x in S:
        for y in S:
            for z in S:
                if y == z:
                    continue
                triples = []
                for a in S:
                    for t in (-1, 1):
                        u = (a + t * x) % 3
                        second = (u + t * (z - y)) % 3
                        for l in S:
                            i = (u - l) % 3
                            triples.append((l, i, (second - i) % 3))
                assert len(triples) == 18 and set(triples) == expected
                checked += 1
    return checked


def setup_intervals():
    """130-round outward-rounded interval enclosure on grid 1/U (walks.md §8)."""
    assert tuple(b * b / z for b, z in zip(B_W, AUX)) == K_W
    assert tuple(m * b / z for m, b, z in zip(M_W, B_W, AUX)) == J_W
    a = r = [(F(0), F(1))] * 3

    def bounds(lo: F, hi: F):
        assert 0 <= lo <= hi <= 1
        return F(down(lo), U), F(up(hi), U)

    h0 = sum(B_W)
    for _ in range(130):
        ra = [bounds(*(B_W[i] / (AUX[i] - B_W[i] * a[i][t]) for t in S2)) for i in S]
        aa = [bounds(*(F(B_W[i], h0 - sum(B_W[j] * r[j][t] for j in S if j != i)) for t in S2)) for i in S]
        a, r = aa, ra
    e = [bounds(*(M_W[i] / (AUX[i] - 2 * B_W[i] * a[i][t]) for t in S2)) for i in S]
    assert all(0 < lo <= hi < 1 and hi - lo < F(20, U) for lo, hi in a + r + e)

    d = [sum(M_W[i] * (1 - e[i][1 - t]) for i in S) for t in S2]
    p = [bounds(*(M_W[i] * (1 - e[i][1 - t]) / d[1 - t] for t in S2)) for i in S]
    harm = sum(F(1, k) + F(2, j) for k, j in zip(K_W, J_W)) / 9
    gain = 18 / (harm * d[1])

    # Verify reversal invariance & suffix-weight normalization on the interval enclosure
    for i in S:
        denom = lambda t: sum(B_W[j] * (1 - r[j][t]) for j in S)
        lhs = lambda t: M_W[i] * r[i][t] / (e[i][1 - t] * a[i][1 - t])
        assert lhs(0) <= denom(0) and lhs(1) >= denom(1)
        s_norm = lambda t: sum(r[i][t] * a[j][t] * (1 + e[j][t]) / (1 - e[i][t]) for j in S if j != i)
        assert s_norm(0) <= 1 <= s_norm(1)

    q_mat = [
        [F(0) if i == j else r[i][1] * a[j][1] * (1 - e[j][0] + 2 * e[j][1] * p[j][1]) / (1 - e[i][1]) for j in S]
        for i in S
    ]
    rho = max(sum(row) for row in q_mat)
    assert rho < F(2, 3)
    assert min(m / z for m, z in zip(M_W, AUX)) > F(1, 4)
    assert d[0] / sum(M_W) > F(1, 3)
    assert all(0 < lo <= hi < F(1, 2) for lo, hi in p)

    pi = [(down(lo), up(hi)) for lo, hi in p]
    first = [down(2 * m / d[1]) for m in M_W]
    last = [down(lo) for lo, _hi in e]
    edge = [[down(r[i][0] * a[j][0]) for j in S] for i in S]
    return gain, pi, first, last, edge, q_mat, rho


# Exact 24-squaring 148-bit outward-rounded log2 table on [4096..8192] + convexity secant upper bound
BASE148 = 1 << 148
KBITS = 12
KSIZE = 1 << KBITS


def exact_log2_floor24(x: int) -> int:
    """Exact floor(2^24 * log2(x)) certified by 24 outward-rounded 148-bit squarings."""
    assert 0 < x <= U
    k = x.bit_length() - 1
    lo = hi = (x * BASE148) >> k
    for _ in range(24):
        lo = (lo * lo) >> 148
        hi = (hi * hi + BASE148 - 1) >> 148
        sh = lo.bit_length() - 149
        lo >>= sh
        hi = (hi + (1 << sh) - 1) >> sh
        assert BASE148 <= lo <= hi < (BASE148 << 1)
        k = (k << 1) + sh
    return k


def build_price_fn():
    t_tab = [(KBITS << 24) - exact_log2_floor24(KSIZE + idx) for idx in range(KSIZE + 1)]
    t_diff = [t_tab[idx] - t_tab[idx + 1] for idx in range(KSIZE)]
    assert all(dv >= 0 for dv in t_diff)

    def price24(x: int) -> int:
        """Rigorous integer upper bound in units of 2^-24 on log2(U / x) via convexity of -log2."""
        assert 0 < x <= U
        k = x.bit_length() - 1
        if k < KBITS:
            return (U_BITS << 24) - exact_log2_floor24(x)
        sh = k - KBITS
        m = x >> sh
        rem = x - (m << sh)
        idx = m - KSIZE
        num = (t_tab[idx] << sh) - rem * t_diff[idx]
        return ((U_BITS - k) << 24) + ((num + (1 << sh) - 1) >> sh)

    return price24


def resolve_tie(i0: int, n: int, nc: int) -> int:
    """Central-entry (odd n) or central-pair (even n) tie-breaker when score sum vanishes."""
    mid = (n - 1) >> 1
    cc = i0
    for step in range(mid):
        cc = (cc + 1 + ((nc >> (n - 1 - step)) & 1)) % 3
    b_mid = (nc >> (n - 1 - mid)) & 1
    c_nxt = (cc + 1 + b_mid) % 3
    a_mid = (1 if (mid & 1) == 0 else -1) * (V[c_nxt] - V[cc])
    if (n & 1) == 0:
        b_mid2 = (nc >> (n - 2 - mid)) & 1
        c_nxt2 = (c_nxt + 1 + b_mid2) % 3
        a_mid2 = (1 if ((mid + 1) & 1) == 0 else -1) * (V[c_nxt2] - V[c_nxt])
        z = a_mid + a_mid2
    else:
        z = a_mid
    assert z != 0
    return z


def check_sign_symmetry(flips: set[tuple[int, ...]]) -> None:
    """Verify exact sign reversal symmetry score(P[::-1]) == score(P) * (-1)**n through length 8."""
    def score(path: list[int]) -> int:
        n = len(path) - 1
        a_sc = [((-1) ** j) * (V[y] - V[x]) for j, (x, y) in enumerate(zip(path, path[1:]))]
        z = sum(a_sc)
        if not z:
            mid = (n - 1) // 2
            z = a_sc[mid] + a_sc[n - 1 - mid]
        assert z != 0
        tog = min(tuple(path), tuple(path[::-1])) in flips
        return (1 if z > 0 else -1) * (-1 if tog else 1)

    for n in range(1, 9):
        for i0 in S:
            for code in range(1 << n):
                path = [i0]
                for j in range(n):
                    path.append((path[-1] + 1 + ((code >> (n - 1 - j)) & 1)) % 3)
                assert score(path[::-1]) == score(path) * ((-1) ** n)


def run_certificate() -> dict:
    # Validate empty-object stdin protocol
    raw_in = sys.stdin.read().strip()
    if raw_in:
        inp = json.loads(raw_in)
        if not isinstance(inp, dict) or inp:
            raise ValueError("Expected empty JSON object {} on stdin")

    frame_turns = frame_check()

    flips = {tuple(map(int, s)) for s in FLIPS_38}
    assert len(FLIPS_38) == len(flips) == 38
    assert all(
        2 <= len(s) <= N0 + 1
        and s <= s[::-1]
        and set(s) <= {0, 1, 2}
        and all(x != y for x, y in zip(s, s[1:]))
        for s in flips
    )
    assert max(len(s) for s in flips) == 9
    check_sign_symmetry(flips)

    gain, pi, first, last, edge, q_mat, rho = setup_intervals()
    price24 = build_price_fn()

    # Map flip strings (and their reverses) to (n, start_label) integer bitcodes
    flip_codes = {(n, i0): set() for n in range(1, 9) for i0 in S}
    for fl in flips:
        for seq in (fl, fl[::-1]):
            n_f = len(seq) - 1
            code = 0
            for a_x, b_x in zip(seq, seq[1:]):
                code = (code << 1) | ((b_x - a_x - 1) % 3)
            flip_codes[(n_f, seq[0])].add(code)

    delta_v = [[V[(c + 1 + b) % 3] - V[c] for b in (0, 1)] for c in S]

    # Build oriented single excursions for n = 1..15 (lengths 16 and 17 streamed from prev15 for low RAM)
    # B_all[n][i0][sf] stores tuples (q, rev, wt)
    b_all = [None]
    prev = [[(0, 0, i0, first[i0], 0)] for i0 in S]
    for n in range(1, 16):
        sgn_j = 1 if ((n - 1) & 1) == 0 else -1
        bit_rev = 1 << (n - 1)
        nxt_prev = []
        l_n = []
        for i0 in S:
            fc = flip_codes.get((n, i0))
            cur_s = []
            arr = [[], []]
            for code, rev, cur, mass, z_sum in prev[i0]:
                c2 = code << 1
                for b in (0, 1):
                    nxt = (cur + 1 + b) % 3
                    nc = c2 | b
                    nr = rev | (bit_rev if b else 0)
                    nm = (mass * edge[cur][nxt]) >> U_BITS
                    nz = z_sum + sgn_j * delta_v[cur][b]
                    cur_s.append((nc, nr, nxt, nm, nz))
                    z = nz if nz else resolve_tie(i0, n, nc)
                    tog = fc is not None and nc in fc
                    sf = 1 if ((z > 0) == tog) else 0
                    arr[sf].append((nc, nr, (nm * last[nxt]) >> U_BITS))
            nxt_prev.append(cur_s)
            l_n.append(arr)
        prev = nxt_prev
        b_all.append(l_n)
    prev15 = prev
    del prev

    # Tail probability vector Q^N0 * 1
    prob = [F(1)] * 3
    for _ in range(N0):
        prob = [sum(q_mat[i][j] * prob[j] for j in S) for i in S]

    # Flat word index bijection onto [0, 2^19): 0 for empty; (((1 << n0) | p) << 1) | s for n0 in 1..17
    rate = F(0)
    per_start = []
    for i0 in S:
        rows = [None]
        tot = [0] * (1 << 19)

        # Stream single excursions of length 17 directly into tot
        b17_hi = 1 << 17
        for code15, _r15, cur15, m15, z15 in prev15[i0]:
            c16_base = code15 << 1
            for b16 in (0, 1):
                c16 = (cur15 + 1 + b16) % 3
                nc16 = c16_base | b16
                nm16 = (m15 * edge[cur15][c16]) >> U_BITS
                nz16 = z15 - delta_v[cur15][b16]
                c17_base = nc16 << 1
                for b17 in (0, 1):
                    c17 = (c16 + 1 + b17) % 3
                    nc17 = c17_base | b17
                    nm17 = (nm16 * edge[c16][c17]) >> U_BITS
                    nz17 = nz16 + delta_v[c16][b17]
                    z = nz17 if nz17 else resolve_tie(i0, 17, nc17)
                    tot[((b17_hi | nc17) << 1) | (0 if z > 0 else 1)] += (nm17 * last[c17]) >> U_BITS

        for t in range(1, N0 + 1):
            is_last = t == N0
            if not is_last:
                cur_arr = [0] * (1 << (t + 2))
                if t <= 15:
                    bt = 1 << t
                    for sf in (0, 1):
                        for q, _rev, u in b_all[t][i0][sf]:
                            cur_arr[((bt | q) << 1) | sf] = u
                else:
                    b16_hi = 1 << 16
                    for code15, _r15, cur15, m15, z15 in prev15[i0]:
                        c16_base = code15 << 1
                        for b16 in (0, 1):
                            c16 = (cur15 + 1 + b16) % 3
                            nc16 = c16_base | b16
                            nm16 = (m15 * edge[cur15][c16]) >> U_BITS
                            nz16 = z15 - delta_v[cur15][b16]
                            z = nz16 if nz16 else resolve_tie(i0, 16, nc16)
                            cur_arr[((b16_hi | nc16) << 1) | (0 if z > 0 else 1)] = (nm16 * last[c16]) >> U_BITS
                dst = cur_arr
            else:
                dst = tot

            for n in range(1, t):
                m = t - n
                rn_e, rn_0, rn_1 = rows[n]
                if m == 16:
                    bit_rev16 = 1 << 15
                    b17_h, b16_h, b15_h = 1 << 17, 1 << 16, 1 << 15
                    for j in S:
                        r0_lst, r1_lst = rn_0[j], rn_1[j]
                        if not r0_lst and not r1_lst:
                            continue
                        for code15, rev15, cur15, m15, z15 in prev15[j]:
                            c16_base = code15 << 1
                            for b16 in (0, 1):
                                end_j = (cur15 + 1 + b16) % 3
                                q = c16_base | b16
                                rev = rev15 | (bit_rev16 if b16 else 0)
                                nm16 = (m15 * edge[cur15][end_j]) >> U_BITS
                                nz16 = z15 - delta_v[cur15][b16]
                                z = nz16 if nz16 else resolve_tie(j, 16, q)
                                sf = 0 if z > 0 else 1
                                wt = (nm16 * last[end_j]) >> U_BITS
                                for p_val, _n0, s_val, u in (r1_lst if sf == 0 else r0_lst):
                                    dst[((b17_h | (p_val << 16) | q) << 1) | s_val] += (u * wt) >> U_BITS
                                for p_val, _n0, s_val, u in (r0_lst if sf == 0 else r1_lst):
                                    add_w = (u * wt) >> U_BITS
                                    if not (~(p_val ^ rev) & 1):
                                        dst[((b15_h | (q & 0x7FFF)) << 1) | (sf ^ 1)] += add_w
                                    else:
                                        dst[((b16_h | ((p_val ^ 1) << 15) | (q & 0x7FFF)) << 1) | s_val] += add_w
                    continue

                bm = b_all[m]
                bm_hi = 1 << m
                for j in S:
                    eu = rn_e[j]
                    if eu:
                        for sf in (0, 1):
                            base_e = (bm_hi << 1) | sf
                            for q, _rev, wt in bm[j][sf]:
                                dst[base_e | (q << 1)] += (eu * wt) >> U_BITS
                    for sgn_last, r_lst, diff_sf in ((0, rn_0[j], 1), (1, rn_1[j], 0)):
                        if not r_lst:
                            continue
                        opp_lst = bm[j][diff_sf]
                        for p_val, n0, s_val, u in r_lst:
                            base_idx = (((1 << n0) | p_val) << (m + 1)) | s_val
                            for q, _rev, wt in opp_lst:
                                dst[base_idx | (q << 1)] += (u * wt) >> U_BITS
                        same_lst = bm[j][sgn_last]
                        for p_val, n0, s_val, u in r_lst:
                            min_mn = m if m < n0 else n0
                            mask = (1 << min_mn) - 1
                            nm_m1 = n0 + m - 1
                            for q, rev, wt in same_lst:
                                sm = ~(p_val ^ rev) & mask
                                add_w = (u * wt) >> U_BITS
                                if not sm:
                                    if n0 > m:
                                        nl = n0 - m
                                        dst[(((1 << nl) | (p_val >> m)) << 1) | s_val] += add_w
                                    elif n0 == m:
                                        dst[0] += add_w
                                    else:
                                        nl = m - n0
                                        dst[(((1 << nl) | (q & ((1 << nl) - 1))) << 1) | (sgn_last ^ (n0 & 1))] += add_w
                                else:
                                    h = (sm & -sm).bit_length() - 1
                                    rest = m - h - 1
                                    nl = nm_m1 - (h << 1)
                                    np = (((p_val >> h) ^ 1) << rest) | (q & ((1 << rest) - 1))
                                    dst[(((1 << nl) | np) << 1) | s_val] += add_w

            if not is_last:
                re_t = [0, 0, 0]
                r0_t = [[], [], []]
                r1_t = [[], [], []]
                if cur_arr[0]:
                    v0 = cur_arr[0]
                    tot[0] += v0
                    re_t[i0] = v0
                for nl in range(1, t + 1):
                    base_l = 1 << (nl + 1)
                    end_l = base_l << 1
                    odd_nl = nl & 1
                    rem_len = (i0 + nl) % 3
                    for idx in range(base_l, end_l):
                        u = cur_arr[idx]
                        if u:
                            tot[idx] += u
                            s_val = idx & 1
                            p_val = (idx >> 1) - (1 << nl)
                            ej = (rem_len + p_val.bit_count()) % 3
                            if s_val ^ (1 - odd_nl):
                                r1_t[ej].append((p_val, nl, s_val, u))
                            else:
                                r0_t[ej].append((p_val, nl, s_val, u))
                rows.append((re_t, r0_t, r1_t))
                cur_arr = None

        rows = None
        pi_i_hi = pi[i0][1]
        facs = [U - pi[j][1] for j in S]
        vals = []
        if tot[0]:
            vals.append(tot[0] * facs[i0] // pi_i_hi)
        for nl in range(1, N0 + 1):
            base_l = 1 << (nl + 1)
            end_l = base_l << 1
            rem_len = (i0 + nl) % 3
            for idx in range(base_l, end_l):
                v = tot[idx]
                if v:
                    p_val = (idx >> 1) - (1 << nl)
                    ej = (rem_len + p_val.bit_count()) % 3
                    vals.append(v * facs[ej] // pi_i_hi)
        sup = len(vals)
        tot = None
        gc.collect()

        d_rem = U - sum(vals)
        assert all(x > 0 for x in vals) and 0 < d_rem < U
        ent_num = sum(x * price24(x) for x in vals) + d_rem * price24(d_rem)
        entropy = F(ent_num, U << 24) + F(d_rem * (N0 + 3), U) + 2 * prob[i0] / (1 - rho)
        boundary = F(0)
        for j in S:
            if j != i0:
                l_cnt = pi[j][0] * U // (U - pi[i0][0])
                boundary += F(pi[j][1] * price24(l_cnt), (U - pi[i0][1]) << 24)
        rate += F(pi[i0][1] * (U - pi[i0][0]), U * U) * (entropy + boundary)
        per_start.append({
            "start_label": i0,
            "support_size": sup,
            "entropy_ceil_1e9": int(-(-10**9 * entropy // 1)),
            "boundary_ceil_1e9": int(-(-10**9 * boundary // 1)),
        })

    rate_ceil_1e9 = int(-(-rate * 10**9 // 1))
    gain_floor_1e9 = int(gain * 10**9 // 1)
    h_ub = F(3470235579, 10**9)
    g_lb = F(37830417026, 10**10)
    assert rate < h_ub and gain > g_lb

    gamma = F(573321, 625000)
    c_val = F(8700813, 25000000)
    margin = 1 - gamma * (3 * c_val) ** 2
    assert margin == F(5357701527559, 390625000000000000000) and margin > 0
    eps = F(1, 10**10)
    assert gamma * (3 * c_val * (1 + eps) ** 2 / (1 - eps) ** 2) ** 2 < 1
    p_geom = F(1, 4)
    assert (6 - 6 * p_geom + p_geom * p_geom) / p_geom**3 == 292 and 3 * 8 * 292 == 7008
    s_pow = 1 << 32
    assert 7008 * s_pow**3 < 8192 * s_pow**3 and (8192 * s_pow**3) ** 2 > s_pow
    assert 32 + 2 + 8 + 14 == 56 and 3 * 6 < (1 << 5)
    assert 8 + (h_ub * s_pow + 56) / (1 - F(1, s_pow)) < s_pow * g_lb * gamma
    assert 6**20 * 20**320 * 2**160 < 19**304 * 2**304
    assert all(2 * V[i] != V[j] + V[k] for i in S for j in S for k in S if j != i and k != i)
    assert 1 + sum(1 << (j + 1) for j in range(1, N0 + 1)) == (1 << (N0 + 2)) - 3

    return {
        "all_passed": True,
        "c": "8700813/25000000",
        "c_decimal": "0.34803252",
        "gamma": "573321/625000",
        "margin_1_minus_gamma_9c2": f"{margin.numerator}/{margin.denominator}",
        "frame_turns_checked": frame_turns,
        "reversal_classes": len(flips),
        "N0": N0,
        "U_bits": U_BITS,
        "rate_ceil_1e9": rate_ceil_1e9,
        "h_plus": "3470235579/1000000000",
        "gain_floor_1e9": gain_floor_1e9,
        "g_minus": "37830417026/10000000000",
        "per_start": per_start,
    }


if __name__ == "__main__":
    print(json.dumps(run_certificate(), sort_keys=True))
