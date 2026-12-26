"""Supported-fork (limb) lower sum; graph.md section 3.1, proof.md A.4.

Exact integer arithmetic only.  Inputs are the tables built by
cut_cert.flip: D (1536x960, units 1/P), the pair-summed flat columns
(colcache, units 1/Q), centre-square segments SQ (56-bit lanes, one
segment per D column), the Rf table RT, and GAM/E/PI constants.
Beta blocks are 32 mesh units wide, fork blocks 16; every minimum is
over an enlarged node interval, so each table entry lower-bounds the
corresponding function on its whole block (see proof.md A.4.3).
"""
from array import array
from fractions import Fraction as R
from math import sumprod

BS = 32          # beta block width (mesh units)
WS = 16          # fork-coordinate block width (mesh units)
M = 768
Q = 3 << 18
P = 1 << 24


def _vec4(v):
    b = array('I', v).tobytes()
    o = bytearray(7 * len(v))
    o[0::7] = b[0::4]; o[1::7] = b[1::4]; o[2::7] = b[2::4]; o[3::7] = b[3::4]
    return int.from_bytes(o, 'little')


def _arr7(t, l):
    b = t.to_bytes(7 * l, 'little')
    o = bytearray(8 * l)
    for r in range(7):
        o[r::8] = b[r::7]
    return array('Q', o).tolist()


def _seg64(seg):
    # 56-bit lanes (7 bytes each) -> packed 64-bit lanes
    l = len(seg) // 7
    o = bytearray(8 * l)
    for r in range(7):
        o[r::8] = seg[r::7]
    return int.from_bytes(o, 'little'), l


def limb_credit(D, colcache, SQ, RT, GAM, E, PI):
    gamma = R(GAM - 2, E)
    pi = R(PI + 2, E)
    # Jint[beta block][fork block] <= P * J(a, b) on the whole block.
    nbeta = 1920 // BS
    nfork = 1920 // WS
    Jrows = [[0] * nfork for _ in range(nbeta)]
    for wi in range(nfork):
        wb = -1920 + WS * wi
        seglo = max(0, RT[wb + 3072] // 2 + 3071)
        # packed elementwise min of the WS//2 column-square segments
        packed = None
        seglen = None
        for k in range(WS // 2 * wi, WS // 2 * (wi + 1)):
            x, l = _seg64(SQ[k])
            if packed is None:
                packed, seglen = x, l
                oL = int.from_bytes((b'\1' + b'\0' * 7) * l, 'little')
            else:
                assert l == seglen
                u = ((x - packed) >> 63) & oL
                packed = packed ^ ((x ^ packed) & ((u << 64) - u))
        mkmin = array('Q', packed.to_bytes(8 * seglen, 'little')).tolist()
        rfw = RT[wb + 3072]
        rfw2 = RT[wb + WS + 3072]
        for bi in range(nbeta):
            ib = -1920 + BS * bi
            lo = (rfw - ib - BS) // 2 + 3071
            hi = -(-(rfw2 + 1 - ib) // 2) + 3071
            if lo < 0 or hi > 3070:
                continue    # enlarged interval reaches a zero node
            mn = min(mkmin[lo - seglo:hi - seglo + 1])
            # J >= gamma * (2/(M*P^2)) * mn; store floor(P * that)
            Jrows[bi][wi] = (2 * (GAM - 2) * mn) // (E * M * P)
    cols = list(zip(*D))
    total = 0
    # packed-min constants for the final sliding minimum (2112 lanes)
    oL = int.from_bytes((b'\1' + b'\0' * 7) * 2112, 'little')
    mask = (1 << (64 * 2112)) - 1
    PAD = 700
    for bi in range(nbeta):
        ib = -1920 + BS * bi
        k0 = (ib + 1920) // 2
        dmin = list(map(min, *cols[k0:k0 + BS // 2]))
        jrow = [v for v in Jrows[bi] for _ in range(WS // 2)]
        assert max(dmin) * sum(jrow) < 1 << 56
        assert max(jrow) * sum(dmin) < 1 << 56
        S = _arr7(_vec4(dmin) * _vec4(jrow), len(dmin) + len(jrow) - 1)
        # Smin[j] = min S[base_lo-j .. base_hi-j], zero outside S
        base_lo = RT[ib + 3072] // 2 + 575 + 2495
        base_hi = -(-(RT[ib + BS + 3072] + 1) // 2) + 576 + 2495
        width = base_hi - base_lo + 1
        srev = int.from_bytes(array('Q', [0] * PAD + S[::-1]).tobytes(),
                              'little')
        v = None
        for u in range(width):
            x = (srev >> (64 * (PAD + 2494 - base_lo - u))) & mask
            if v is None:
                v = x
            else:
                t = ((x - v) >> 63) & oL
                v = v ^ ((x ^ v) & ((t << 64) - t))
        smin = array('Q', v.to_bytes(8 * 2112, 'little')).tolist()
        # flat pair-column sum over the beta block (32-bit lanes, no carry:
        # pair sums < 2^23, BS of them < 2^28)
        fcp = 0
        for i in range(ib, ib + BS):
            fcp += int.from_bytes(colcache[i].tobytes(), 'little')
        fcp = array('I', fcp.to_bytes(4 * 2112, 'little')).tolist()
        total += sumprod(fcp, smin)
    bound = (6 * gamma * gamma / (8 * pi)) * total * R(2, Q * M ** 3 * P * P)
    return total, bound
