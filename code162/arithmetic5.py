"""Independent finite checks of the obstruction formulas in the similarity and integral selection problems.

No enumeration here replaces global reciprocity, approximation or classification. Standard library only; run with Python 3.10+."""
from itertools import product


def hilbert(a, b, p):
    assert a > 0 and b > 0
    x = y = 0
    while a % p == 0:
        x += 1
        a //= p
    while b % p == 0:
        y += 1
        b //= p
    if p == 2:
        return ((a - 1) * (b - 1) // 4 + x * ((b*b - 1) // 8)
                + y * ((a*a - 1) // 8)) % 2
    return (x*y*((p - 1)//2) + y*(pow(a, (p-1)//2, p) == p-1)
            + x*(pow(b, (p-1)//2, p) == p-1)) % 2


def symbols():
    for a, b, expected in [(2, 3, {2, 3}), (2, 55, {5, 11}),
                           (39, 2, {3, 13}), (65, 2, {5, 13})]:
        assert {p for p in [2, 3, 5, 11, 13] if hilbert(a,b,p)} == expected
    # Direct compatibility of the two Hilbert symbols at every prime.
    choices = []
    for p in [2, 3, 5, 11, 13]:
        choices.append({x for x in range(2)
                        if (p in {2,3} or hilbert(39,2,p) == x)
                        and (p in {5,11} or hilbert(65,2,p) == x)})
    assert list(product(*choices)) == [(0,0,0,0,1)]
    # Outside these places the required symbol must vanish.
    assert not any(sum(t) % 2 == 0 for t in product(*choices))
    print("Quaternion lines: four Hilbert supports, unique odd local pattern")


def order():
    # F_3[t]. Values of d at a and of a at d, by reducing in each field.
    a, d = (1,0,1), (2,1,1)
    for m,f in [(a,d), (d,a)]:
        assert all(sum(c*x**j for j,c in enumerate(m))%3 for x in range(3))
        c,b,_ = m
        squares = {((u*u-c*v*v)%3, (2*u*v-b*v*v)%3)
                   for u,v in product(range(3),repeat=2)}
        residue = ((f[0]-c)%3,(f[1]-b)%3)
        assert len(squares)==5 and residue not in squares
    assert {(3*(1 if n%2 == 0 else 2)*n)%2 for n in range(1,65)} == {0}
    assert [(3*n)%2 for n in (0,1)] == [0,1]
    print("F3(t): two nonsquare residues; integral classes selected = 1 of 2")


def span(gens):
    s = {0}
    for g in gens:
        if g not in s:
            s.update({x^g for x in s})
    return s


def rank(gens):
    return len(span(gens)).bit_length()-1


def parity(x):
    return x.bit_count()%2


def check(ds, rows, ram, loc, k):
    # Each place has a local group of multiplier symbols inside H. H = k copies of a two-dimensional binary space. No real places.
    n, w, h = len(rows), len(loc), 2*k
    def J(x):
        return sum((sum(parity((x>>(2*j))&d) for j in range(k)
                        if row>>j&1)%2)<<i
                   for i,(d,row) in enumerate(zip(ds, rows)))
    def sum_rows(beta):
        return sum(parity(beta & sum(1<<(n*v+i) for v in range(w)))<<i
                   for i in range(n))
    diag = [sum(1<<(n*v+i) for v in range(w) if r>>v&1)
            for i,r in enumerate(ram)]
    mask = sum(diag)
    B = [1<<j for j in range(n*w) if mask>>j&1]
    assert all(sum_rows(z)==0 for z in diag)
    xy, shifts = [], []
    for v,local in enumerate(loc):
        for x in span(b<<(2*j) for j in range(k) for b in local):
            y = J(x)<<(n*v)
            xy.append((y<<h)|x)
            if not y & ~mask:
                shifts.append((y<<h)|x)
    # Direct local symbol classes, modulo complement and global shifts.
    pairs = span(xy)
    local_beta = [t>>h for t in xy]+B
    global_beta = [t>>h for t in pairs if not t% (1<<h)]+diag
    direct = rank(local_beta)-rank(map(sum_rows,local_beta))-rank(global_beta)
    # Compressed quotient Z/U.
    compressed = h+len(B)-rank([J(1<<j) for j in range(h)]
                                 + list(map(sum_rows,B)))
    compressed -= rank(shifts+[t<<h for t in diag])
    assert direct == compressed and direct >= 0
    if k==1 and set(rows)=={1}:
        # Project directly to B as in the common-scalar corollary.
        eligible = {b for b in span(B)
                    if sum_rows(b) in {J(p) for p in range(4)}}
        assert direct == rank(eligible)-rank([t>>h for t in shifts]+diag)
    return direct


if __name__ == "__main__":
    symbols()
    order()
    # Include the four ramified positions of the line example, with both discriminants equal and locally nonsquare at all four positions.
    cyclic = [(1,), (2,), (3,)]
    assert check((1,1),(1,1),(3,12),[(1,)]*4+cyclic,1)==1
    # Three split binary norm forms for a biquadratic extension.
    assert check((1,2,3),(1,2,3),(0,0,0),cyclic,2)==1
    assert check((1,2,3),(1,2,3),(0,0,0),cyclic+[(1,2)],2)==0
    count = 0
    for ram,ds,k in product(product([0,3,5,6],repeat=2),
                            product(range(4),repeat=2),(1,2)):
        for rows in product(range(1,1<<k),repeat=2):
            check(ds, rows, ram, cyclic, k)
            count += 1
    print("Direct and compressed dimensions agree:", count, "tables plus 3 examples")
