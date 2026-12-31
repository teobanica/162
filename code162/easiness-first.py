"""Finite tests for the first derivatives of the rational O_4^+ models in Section 9 of Arithmetic easiness V.

Run with Python 3.10+ and the standard library, without -O. Matrices are 2 by 2, stored in row order over (-1,a^2-7). We compute the brackets in the associative algebra. Separately, we lift the two square roots of 7 to evaluate the valuation parities of the Killing form."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
I = (0, 1, 0, 0)


def add(x, y):
    return tuple(u + v for u, v in zip(x, y))


def scale(a, x):
    return tuple(a * u for u in x)


def bar(x):
    return (x[0], -x[1], -x[2], -x[3])


def check_brackets(a, c):
    b = a * a - 7
    y = (0, a, 1, 0)

    def mul(x, z):
        # (i^r j^s)(i^t j^u), with the coefficient of i^r j^s at r+2*s.
        out = [0] * 4
        for h, v in enumerate(x):
            if not v:
                continue
            r, s = h % 2, h // 2
            for k, w in enumerate(z):
                if not w:
                    continue
                t, u = k % 2, k // 2
                out[h ^ k] += v * w * (-1)**(s*t+r*t) * b**(s*u)
        return tuple(out)

    def mm(x, z):
        return tuple(add(mul(x[2*r], z[s]), mul(x[2*r+1], z[2+s]))
                     for r, s in product(range(2), repeat=2))

    def times(s, x):
        return tuple(scale(s, z) for z in x)

    def plus(x, z):
        return tuple(add(v, w) for v, w in zip(x, z))

    def bracket(x, z):
        return plus(mm(x, z), times(-1, mm(z, x)))

    def off(z):
        return (ZERO, z, scale(Q(c, 7), mul(mul(y, bar(z)), I)), ZERO)

    h = (scale(c, I), ZERO, ZERO, y)
    e = (I, ZERO, ZERO, ZERO)
    te = (ZERO, ZERO, ZERO, y)
    basis = (e, off(ONE), off(I), te, off(mul(I, y)), off(scale(-1, y)))
    null = (ZERO,) * 4
    for x in basis:
        star = tuple(bar(x[k]) for k in (0, 2, 1, 3))
        assert plus(mm(star, h), mm(h, x)) == null

    # Compare every unordered bracket with the predicted K-bilinear table. A triple (h,r,s) here denotes (r+s*sqrt(7)) times basis vector h.
    table = {(0, 1): (2, 1, 0), (0, 2): (1, -1, 0),
             (1, 2): (0, Q(2*c*a, 7), Q(-2*c, 7))}
    for j, k in combinations(range(6), 2):
        v, w = j % 3, k % 3
        expected = null
        if v != w:
            h, r, s = table[min(v, w), max(v, w)]
            for _ in range(j//3 + k//3):
                r, s = 7*s, r
            expected = plus(times(r, basis[h]), times(s, basis[h+3]))
            if v > w:
                expected = times(-1, expected)
        assert bracket(basis[j], basis[k]) == expected, (a, c, j, k)


def ramified(b):
    ans = []
    p = 3
    while p*p <= b:
        v = 0
        while b % p == 0:
            b //= p
            v += 1
        if p % 4 == 3 and v % 2:
            ans.append(p)
        p += 2
    if b % 4 == 3:
        ans.append(b)
    return ans


def valuation(n, p):
    assert n != 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def parity(a, c, p, sign):
    # Both 2 and 7 are units here. Lift more digits than v_p(2c(a^2-7)).
    t = sign * a % p
    modulus = p
    assert (t*t-7) % p == 0 and p not in (2, 7)
    for _ in range(valuation(c*(a*a-7), p)+1):
        t += modulus * (-((t*t-7)//modulus)*pow(2*t, -1, p) % p)
        modulus *= p
    assert (t*t-7) % modulus == 0
    numerator = (2*c*(a-t)) % modulus
    return valuation(numerator, p) % 2


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    families = models = 0
    for a in range(4, 1001, 4):
        if a % 7 == 0:
            continue
        primes = ramified(a*a-7)
        if not primes:
            continue
        families += 1
        seen = {}
        for flags in product((0, 1), repeat=len(primes)-1):
            c = prod(p for p, bit in zip(primes, flags) if bit)
            check_brackets(a, c)
            plus = tuple(parity(a, c, p, 1) for p in primes)
            minus = tuple(parity(a, c, p, -1) for p in primes)
            assert all(x + y == 1 for x, y in zip(plus, minus))
            assert minus == flags + (0,)
            key = min(plus, minus)
            assert key not in seen
            seen[key] = (c, minus)
            models += 1
        assert len(seen) == 2**(len(primes)-1)
        if a in (8, 692):
            print("a =", a, " primes =", primes)
            for c, minus in sorted(seen.values()):
                print("  c =", c, " minus =", ''.join(map(str, minus)))
    print("Families:", families, " Models:", models, " Brackets:", 15*models)
    assert (families, models) == (142, 296)


if __name__ == "__main__":
    main()
