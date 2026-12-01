"""Uniform polynomial-time evaluator for the certificate-prefix BK family.

No field polynomial is selected by advice or search: the first k input bits
encode the lower coefficients of a monic degree-k polynomial Q over F_2.
Integers represent polynomials over F_2 with bit j equal to the Z^j coefficient.
"""

from math import isqrt


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, isqrt(n) + 1, 2))


def parameters(n):
    """Return (k, m, r, t) for input length n, or None if a guard fails."""
    if n <= 0:
        return None
    # Least positive integer B with 25^5 * B^5 > 24^5 * n^3 (i.e., B > (24/25) * n^(3/5)).
    target = 7962624 * (n ** 3)
    lo, hi = 0, 1
    while 9765625 * (hi ** 5) <= target:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if 9765625 * (mid ** 5) > target:
            hi = mid
        else:
            lo = mid
    k = hi
    while not is_prime(k):
        k += 1
    if 2 * k >= n:
        return None
    m = n - k
    r = (m + k - 1) // k
    t = isqrt(r)
    if r < 2 or t < 1 or t >= r:
        return None
    return k, m, r, t


def poly_mod(a, b):
    if b == 0:
        raise ZeroDivisionError("zero polynomial divisor")
    while a and a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def poly_gcd(a, b):
    while b:
        a, b = b, poly_mod(a, b)
    return a


def field_mul(a, b, modulus):
    degree = modulus.bit_length() - 1
    high_bit = 1 << degree
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & high_bit:
            a ^= modulus
    return out


def field_pow_mersenne(a, w, modulus):
    """Compute a^(2^w - 1) in F_2[Z]/(modulus) for integer w >= 1."""
    if w < 1:
        raise ValueError("w must be at least 1")
    result = 1
    cur = a
    for step in range(w):
        result = field_mul(result, cur, modulus)
        if step + 1 < w:
            cur = field_mul(cur, cur, modulus)
    return result


def irreducible_prime_degree(modulus, k):
    """Exact irreducibility test for monic degree-k Q over F_2 when k is prime."""
    if modulus.bit_length() != k + 1 or not is_prime(k):
        return False
    # Compute Z^(2^k) mod Q by k repeated squarings (Z has bit encoding 2).
    x = 2
    for _ in range(k):
        x = field_mul(x, x, modulus)
    # Check Z^(2^k) == Z (mod Q) and gcd(Q, Z^2 + Z) == 1.
    return x == 2 and poly_gcd(modulus, 0b110) == 1


def evaluate(bits):
    """Evaluate F_N on a sequence of N bits in {0, 1}."""
    if any(bit not in (0, 1) for bit in bits):
        raise ValueError("input alphabet is {0, 1}")
    params = parameters(len(bits))
    if params is None:
        return 0
    k, m, r, t = params
    modulus = (1 << k) | sum(bit << j for j, bit in enumerate(bits[:k]))
    if not irreducible_prime_degree(modulus, k):
        return 0
    payload = list(bits[k:]) + [0] * (r * k - m)
    symmetric = [1] + [0] * t
    for index in range(r):
        block = payload[index * k:(index + 1) * k]
        value = sum(bit << j for j, bit in enumerate(block))
        # For 1-based block index i = index + 1, e_i = r + 1 - i, w_i = r + 2 - i.
        value = field_pow_mersenne(value, r - index + 1, modulus)
        for j in range(min(index + 1, t), 0, -1):
            symmetric[j] ^= field_mul(value, symmetric[j - 1], modulus)
    return symmetric[t] & 1
