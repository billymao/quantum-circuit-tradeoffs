"""Independent finite tests for the spectral and component bounds.

The cycle check minimizes the worst distance by explicit enumeration. The
matrix checks use signed integer Pauli traces and rational arithmetic.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from spectrum import invariant, lower, mean_growth


def words(n, letters=0, word=()):
    if len(word)==n:
        if all(word.count(a)>=2 for a in range(letters)):
            yield word
        return
    for a in range(letters+1):
        yield from words(n,max(letters,a+1),word+(a,))


def radius(word):
    # Build the torus and enumerate every reference independently of the bound.
    sizes=tuple(word.count(a) for a in range(1+max(word)))
    x=[0]*len(sizes)
    path=set()
    for a in word:
        path.add(tuple(x))
        x[a]=(x[a]+1)%sizes[a]
    assert not any(x)
    best=len(word)
    for z in product(*(range(n) for n in sizes)):
        worst=0
        for x in path:
            d=sum(min(abs(a-b),n-abs(a-b)) for a,b,n in zip(x,z,sizes))
            worst=max(worst,d)
            if worst>=best:
                break
        best=min(best,worst)
    return best,sizes


def cycles():
    total=0
    for n in range(1,101):
        assert mean_growth(n)==F(sum(3**min(i,n-i) for i in range(n)),n)
        assert mean_growth(n)>=mean_growth(n-1)
    for n in range(2,11):
        for word in words(n):
            radius_val,sizes=radius(word)
            # Cube both sides of the claimed excess bound, with no floating point.
            assert (4*radius_val-n)**3<=n*sum(k*k+8*(k%2==0) for k in sizes)
            total+=1
    print(f'Component radius checked by exhaustive minimization on {total} interleavings through length 10.')


def pauli_traces(h):
    # P = i**popcount(x & z) X**x Z**z. For real symmetric matrices
    # every odd-Y coefficient vanishes. We only need squared traces.
    size=len(h)
    for x,z in product(range(size), repeat=2):
        if not (x or z) or (x&z).bit_count()%2:
            continue
        yield sum(h[i][i^x]*(-1)**((i&z).bit_count()) for i in range(size))


def spectra():
    # Q=I-2vv^T/(v^Tv) is a dense orthogonal reflection for generic v.
    vectors=[(1,0,0,0),(1,1,1,1),(1,2,-3,4),(1,3,7,-2)]
    checks=0
    for vals in combinations_with_replacement(range(-3,4),4):
        hist=Counter(vals)
        m,r,chi=invariant(hist)
        assert (m,r,chi)==invariant(Counter(13-7*x for x in vals))
        if r is None:
            assert chi==0 and lower(hist)==0
            continue
        assert chi>=4/r-1
        for v in vectors:
            scale=sum(x*x for x in v)
            u=[[scale*(i==j)-2*x*y for j,y in enumerate(v)] for i,x in enumerate(v)]
            h=[[sum(a*b*t for a,b,t in zip(row,col,vals)) for col in u] for row in u]
            traces=list(pauli_traces(h))
            assert sum(t!=0 for t in traces)>=chi
            median_cost=sum(abs(x-vals[1]) for x in vals)*scale**2
            assert F(sum(t*t for t in traces),median_cost**2)==chi
            checks+=1
    assert lower({1:1,-1:1,0:2**20-2})==524288-20
    assert lower({1:1,0:2**20-1})==2**20-1-20
    for m in range(2,15):
        for rank in [1,2,2**(m-1),2**m-1]:
            _,r,chi=invariant({1:rank,0:2**m-rank})
            assert chi==F(2**m,min(rank,2**m-rank))-1
    print(f'Spectral checks on {checks} exact matrices, plus shifts, rescalings and projectors.')


def cnot():
    # Encode two-qubit labels by x and z bit masks. Wire 0 is the high bit.
    def cx(p):
        x,z=p
        return x^(x>>1), z^((z&1)<<1)
    local={(x,z) for x,z in product(range(4),repeat=2) if (x|z) in (1,2)}
    changed=local.symmetric_difference(map(cx,local))
    parts=[{(2,0),(2,2),(0,3),(1,3)}, {(0,1),(1,1),(3,0),(3,2)}]
    assert changed==parts[0]|parts[1] and len(changed)==8
    for part in parts:
        for (x,z),(a,b) in product(part,repeat=2):
            assert (((x&b).bit_count()+(z&a).bit_count())%2)==int((x,z)!=(a,b))
    print('All changes of local Pauli labels at a CNOT and both anticommuting sets verified.')

    # Product basis on control and target. Mark neither axis or exactly one.
    # Mask 3 denotes their product. A saturated step must toggle one bit.
    saturated = 0
    for a,b in product([p for p in local if p[0]|p[1]==2],
                       [p for p in local if p[0]|p[1]==1]):
        labels = {1:a, 2:b, 3:(a[0]^b[0], a[1]^b[1])}
        after = {mask for mask,p in labels.items() if cx(p) in local}
        for marked in (0, 1, 2):
            changes = {mask for mask in after ^ {1,2} if mask & marked}
            if len(changes) != 2:
                continue
            saturated += 1
            survivor = 3 ^ marked
            assert changes == {marked,3} and after == {survivor,3}
            assert cx(labels[survivor]) == labels[survivor]
            x,z = cx(labels[3])
            assert x|z == (labels[marked][0] | labels[marked][1])
    assert saturated == 4
    print("All 27 product-basis cases checked, including the four saturated transitions.")


if __name__=='__main__':
    cnot()
    spectra()
    cycles()
