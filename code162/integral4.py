"""Exact finite checks for the arithmetic examples. Standard Python only, no randomness."""

from itertools import product
from math import comb, gcd, lcm, prod


def primes(n):
    n = abs(n)
    p = 2
    while p * p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def vu(a, p):
    assert a != 0
    k = 0
    while a % p == 0:
        k += 1
        a //= p
    return k, a


def symbol(a, b, p):
    if p == 0:
        return -1 if a < 0 and b < 0 else 1
    i, u = vu(a, p)
    j, v = vu(b, p)
    if p == 2:
        k = (u - 1) * (v - 1) // 4 + (u * u - 1) // 8 * j + (v * v - 1) // 8 * i
    else:
        k = (p - 1) // 2 * i * j
        k += (pow(u, (p - 1) // 2, p) != 1) * j
        k += (pow(v, (p - 1) // 2, p) != 1) * i
    return (-1) ** (k % 2)


def support(a, b):
    places = [0] + list(primes(2*a*b))
    ans = [v for v in places if symbol(a, b, v) < 0]
    assert len(ans) % 2 == 0
    return ans


def lift_root(a, p, n):
    # Compatible roots are not needed, only a root modulo p^n.
    roots = [0]
    modulus = 1
    for _ in range(n):
        roots = [x + modulus*b for x in roots for b in range(p)
                 if ((x + modulus*b)**2 - a) % (modulus*p) == 0]
        modulus *= p
    return roots[0]


def quaternion():
    a, b = 21, 777
    assert a*b == 21**2*37
    assert support(a, b) == [3, 7]
    assert support(2, a) == [2, 3]
    assert support(a, 37) == []
    for p in [3, 7]:
        assert pow(37, (p-1)//2, p) == 1
    assert symbol(2, 37, 2) == -1
    # At 3 a change yji with y=u/3 has multiplier -1813*u^2.
    u = lift_root(-2*pow(1813, -1, 3**50), 3, 50)
    assert (-1813*u*u-2) % 3**50 == 0
    # At 2 take (3+zj)/4 of norm 1/2 in the split quadratic algebra.
    z = lift_root(pow(b, -1, 2**80), 2, 80)
    assert (9-b*z*z-8) % 2**80 == 0
    print("D ramified at", support(a, b), "support(2,21)", support(2, a))
    print("Cleared local norm equations verified modulo 3^50 and 2^80")
    print("Forced support of (lambda,37) would have odd size, namely {2}")


def parity_count():
    # Bitsets on s division places and one extra split place w. Mod out by [D] and symbols (lambda,delta). If b=0 and delta is globally nonsquare, w carries the additional parity bit.
    tested = 0
    for s in range(2, 13, 2):
        mask = (1 << s) - 1
        for b in range(s+1):
            for square in ([True, False] if b == 0 else [False]):
                width = s + int(not square)
                subsets = {x for x in range(1 << width) if x.bit_count() % 2 == 0}
                allowed = (1 << b) - 1 + (0 if square else 1 << s)
                scalars = {x for x in subsets if (x & ~allowed) == 0}
                shifts = scalars | {x ^ mask for x in scalars}
                assert len(subsets) == len(shifts) * 2**(s-2 if square else max(0, s-b-1))
                tested += 1
    print("Parity quotient cardinalities checked for", tested, "choices through s=12")


if __name__ == "__main__":
    quaternion()
    parity_count()
