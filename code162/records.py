"""Check the two descriptions of the quotient on small binary tables."""
from itertools import product
from random import Random

def span(rows):
    a = {0}
    for r in rows:
        a |= {x ^ r for x in a}
    return a

def solve(columns, mask):
    ans = 0
    for i, column in enumerate(columns):
        if mask >> i & 1:
            ans ^= column
    return ans

rng = Random(240912)
seen = set()
for case in range(1024):
    # Three bad slots (including one real slot), two away per good place.
    # Two Selmer bits. The last two source vectors force surjectivity.
    e = [rng.randrange(4) for _ in range(5)] + [1, 2]
    j = [rng.randrange(4) for _ in range(3)] + [rng.randrange(4) << 3 for _ in range(2)] + [rng.randrange(4) << 5 for _ in range(2)]
    bad = [1, 2] + ([4] if rng.randrange(2) else [])
    extra = rng.choice(sorted(span(bad)))
    v = span(bad + j)
    rel = span([extra] + [solve(j,a) for a in range(128) if not solve(e,a)])
    pairs = span(bad + [8, 16])
    rows = [extra] + [j[i] ^ (e[i]<<3) for i in range(3)]
    for u in (3, 5):
        for a in range(4):
            if not solve(j, a<<u):
                rows.append(solve(e, a<<u)<<3)
    kernels = span(rows)
    assert len(v)*len(kernels) == len(rel)*len(pairs)
    # Verify every equivalence class, using arbitrary lifts of both e bits.
    def coset(x, space):
        return min(x ^ v for v in space)
    images = {}
    for x in pairs:
        lifts = {coset((x & 7)^solve(j,a),rel) for a in range(128) if solve(e,a)==x>>3}
        assert len(lifts)==1
        key=coset(x,kernels)
        val=lifts.pop()
        assert images.setdefault(key,val)==val
    assert len(images)==len(set(images.values()))==len(v)//len(rel)
    seen.add(len(images))
print("Binary systems checked:",case+1)
print("Observed quotient sizes:",sorted(seen))
