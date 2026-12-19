"""Finite exact-synthesis lower bounds from an eigenvalue histogram.

Each command argument is an eigenvalue or an eigenvalue:multiplicity pair.
Use integers, decimals or fractions. All calculations use exact rational numbers.
"""
from control import control_order
from argparse import ArgumentParser
from fractions import Fraction as F
from math import ceil, comb


def invariant(histogram):
    """Return qubit count, minimum shifted effective rank and nonidentity bound."""
    if not histogram or any(not isinstance(n,int) or n<=0 for n in histogram.values()):
        raise ValueError('each multiplicity must be a positive integer')
    dim=sum(histogram.values())
    if dim<2 or dim & (dim-1):
        raise ValueError('the dimension must be a power of two greater than one')
    m=dim.bit_length()-1
    if len(histogram)==1:
        return m,None,F(0)
    pairs=sorted((F(x),n) for x,n in histogram.items())
    mean=sum(x*n for x,n in pairs)/dim
    norm2=sum(n*(x-mean)**2 for x,n in pairs)
    # A left-to-right scan gives the trace norm at each candidate shift.
    best,median_cost=None,None
    below=0
    prefix=F(0)
    for x,n in pairs:
        tau=dim*(mean-x)+2*(below*x-prefix)
        shifted=norm2+dim*(x-mean)**2
        rank=tau**2/shifted
        if best is None or rank<best:
            best=rank
        if median_cost is None or tau<median_cost:
            median_cost=tau
        below+=n
        prefix+=n*x
    return m,best,dim*norm2/median_cost**2


def mean_growth(t):
    """Mean of 3**distance from a fixed point on the t-cycle."""
    if t<0:
        raise ValueError('gate counts are nonnegative')
    if not t:
        return F(1)
    return F((3 if t%2 else 2)*3**(t//2)-2,t)


def lower(histogram,alpha=F(1),budget=0):
    """Necessary CNOT count for exact fixed topology with the given t0 cap."""
    m,rank,chi=invariant(histogram)
    alpha, q = control_order(alpha)
    if not isinstance(budget,int) or budget<0:
        raise ValueError('use alpha in (0,1] and integer budget >= 0')
    if rank is None:
        return 0
    needed=F(2**max(m-budget,0))/rank
    if budget==0:
        needed=max(needed,1+chi)
    def enough(k):
        n=3*(m+2*k)
        h=0
        for j in range(min(n,q)+1):
            h+=comb(n,j)
            if h>=needed:
                return True
        return False
    lo,hi=-1,0
    while not enough(hi):
        lo,hi=hi,2*hi+1
    while lo+1<hi:
        mid=(lo+hi)//2
        if enough(mid):
            hi=mid
        else:
            lo=mid
    if q==1 and chi>m:
        # A positive numerator always excludes zero CNOTs. For large
        # budgets avoid forming 3**(budget//2) just to retain this fact.
        bound = 1 if budget >= 2*m+2 else ceil((chi-m)/mean_growth(budget))
        hi=max(hi,bound)
    return hi


def parse(items):
    hist={}
    for token in items:
        value,sep,mult=token.partition(':')
        x=F(value)
        hist[x]=hist.get(x,0)+(int(mult) if sep else 1)
    return hist


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('spectrum',nargs='+')
    parser.add_argument('--alpha',type=F,default=F(1))
    parser.add_argument('--budget',type=int,default=0,help='maximal non-Clifford count at zero')
    args=parser.parse_args()
    hist=parse(args.spectrum)
    m,rank,chi=invariant(hist)
    print(f'{m} qubits, shifted effective rank {rank}, nonidentity support >= {ceil(chi)}')
    print(f'Necessary CNOT count >= {lower(hist,args.alpha,args.budget)}')
