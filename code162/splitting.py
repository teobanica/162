"""Common splitting primes by a sieve and Euler's criterion."""
from math import isqrt
lo, hi = 11, 10**7
prime = bytearray(b'\1')*(hi+1)
prime[:2]=b'\0\0'
for p in range(2, isqrt(hi)+1):
    if prime[p]:
        prime[p*p::p]=bytes((hi-p*p)//p+1)
assert sum(prime[:1000001]) == 78498
def accepted(p):
    return p%4 == 3 and all(pow(d,(p-1)//2,p) == 1 for d in (2,3,5,7))
bins={}
first=[]
for p in range(lo,hi+1):
    if prime[p] and accepted(p):
        if len(first) < 4:
            first.append(p)
        bins[p%840]=bins.get(p%840,0)+1
assert sorted(bins)==[311,479,551,671,719,839]
assert first == [311, 479, 719, 839]
print('First four primes:', *first)
assert sum(bins.values()) == 20768
for a in sorted(bins):
    assert bins[a] == sum(prime[a::840])
    print('Class',a,'count',bins[a])
print('Total',sum(bins.values()),'by independent Euler tests and sieve.')
for s in range(2,15,2):
    for real in (0,1):
        # Exchange the two factors simultaneously, not independently.
        mask=(1<<s)-1
        pairs={min(u,u^mask) for u in range(1<<s)}
        assert len(pairs)==2**(s-1)
        assert sum(u.bit_count()%2==real for u in pairs)==2**(s-2)
print('Orientation checks for every even size from 2 to 14.')
