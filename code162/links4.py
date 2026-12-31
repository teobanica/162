"""Binary restriction and separation in the similarity fiber."""
tests=0
for j in range(1,11):
    mask=(1<<j)-1
    for sym in ([False,True] if j%2==0 else [False]):
        A={min(x,x^mask) for x in range(1<<j) if not sym or x.bit_count()%2==0}
        dim=j-1-int(sym)
        assert len(A)==1<<dim
        assert len({tuple((x>>i^x)&1 for i in range(1,dim+1)) for x in A})==len(A)
        for B in range(1<<j):
            for x in A:
                q=x&B
                assert (min(q,q^B)==0)==(q==0 or q==B)
                tests+=1
print('Binary restriction and separation',tests)
