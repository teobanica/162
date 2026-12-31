"""Finite checks for the positive real forms <c i, a i + j>. Run with Python 3."""

from collections import Counter
from itertools import product
from math import prod


def support(n):
    """Places where (-1,n) = -1, for a positive odd integer n."""
    assert n > 0 and n % 2 == 1
    places = {2} if n % 4 == 3 else set()
    p = 3
    while p * p <= n:
        while n % p == 0:
            n //= p
            if p % 4 == 3:
                places ^= {p}
        p += 2
    if n % 4 == 3:
        places.add(n)
    assert len(places) % 2 == 0
    return places


def check(a):
    assert a > 0 and a % 4 == 0 and a % 7 != 0
    B = a * a - 7
    R = sorted(support(B))
    assert B % 8 == 1 and (-7) % 8 == 1  # both squares in Q_2
    for p in R:
        assert p % 4 == 3 and p != 7 and a * a % p == 7 % p
        assert pow(7, (p - 1) // 2, p) == 1
    if not R:
        return R, []  # split algebra

    classes = {}
    for bits in product((0, 1), repeat=len(R) - 1):
        chosen = {p for p, bit in zip(R[:-1], bits) if bit}
        c = prod(chosen)
        # Real symmetric blocks c I_2 and [[a,-sqrt(B)],[-sqrt(B),a]].
        assert c > 0 and B > 0 and a > 0 and a * a - B == 7
        S = support(c)
        assert S == chosen | ({2} if len(chosen) % 2 else set())
        # Quotient by the constant vector, using the last prime as anchor.
        key = tuple(int((p in S) != (R[-1] in S)) for p in R[:-1])
        assert key == bits and key not in classes
        classes[key] = c
    assert len(classes) == 2 ** (len(R) - 1)
    return R, sorted(classes.values())


def first_six(limit):
    """Factor a^2 - 7 by trial division up to its square root, which is less than a."""
    sieve = bytearray([1]) * (limit + 1)
    primes = []
    for p in range(3, limit + 1, 2):
        if not sieve[p]:
            continue
        primes.append(p)
        for k in range(p*p, limit + 1, 2*p):
            sieve[k] = 0
    for a in range(4, limit + 1, 4):
        if a % 7 == 0:
            continue
        n = a*a - 7
        size = 0
        for p in primes:
            if p*p > n:
                break
            odd = False
            while n % p == 0:
                n //= p
                odd = not odd
            size += odd and p % 4 == 3
        size += n % 4 == 3
        if size == 6:
            return a
    raise AssertionError("Search bound too small")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that the checks are enabled.")
    counts = Counter()
    first = {}
    for a in range(4, 1001, 4):
        if a % 7 == 0:
            continue
        R, scalars = check(a)
        counts[len(R)] += 1
        if R:
            first.setdefault(len(R), (a, R, scalars))
    assert first[2][:2] == (8, [3, 19])
    assert first[4][:2] == (692, [3, 19, 31, 271])
    for a, R, scalars in first.values():
        print(f"a = {a}, B = {a*a-7}, R = {R}, c = {scalars}")
    print(f"Checked {sum(counts.values())} values of a. Counts by |R|: {dict(counts)}")

    a = first_six(105344)
    R, scalars = check(a)
    assert a == 105344 and R == [3, 19, 47, 103, 131, 307]
    assert prod(R) == a*a - 7 and len(scalars) == 32
    print(f"First with six division primes: a = {a}, B = {a*a-7}, R = {R}, classes = {len(scalars)}")


if __name__ == "__main__":
    main()
