"""Finite energy-descent witnesses for Exponential Separations in the Cost
of Parameterized Quantum Circuits. Python 3.10+, standard library only.

Run python3 -B variational_update.py to check the construction.
Use circuit(m, p, theta) for gates in time order, first qubit leftmost.
A tuple ('ry', j, u) denotes exp(-i*u*Y_j), i.e. a conventional Ry(2*u).
Angles are in radians. A tuple ('cx', c, j) denotes CNOT(c -> j).
The cost observable is X on wire 0 times a Hadamard on every other wire.
"""
from math import asin, atan2, cos, pi, sin, sqrt


def condition(controls, target, u):
    """Rotate on the all-zero word using a cyclic Gray walk."""
    n = 1 << len(controls)
    for i in range(n):
        yield ('ry', target, u/n)
        if n > 1:
            j = (i+1) % n
            bit = (i ^ (i >> 1) ^ j ^ (j >> 1)).bit_length()-1
            yield ('cx', controls[bit], target)


def circuit(m, p, theta):
    """Prepare cos(theta)|0^m> - sin(theta)|1,+,...,+>, |theta| <= pi/4.

    p selects how many qubits get controlled Hadamards (0 <= p < m).
    The sequence of CNOTs is independent of theta. At zero the entire
    unitary is identity. No ancillas. Fixed gates do not vary with theta.
    """
    if not (isinstance(m,int) and isinstance(p,int) and m>=2 and
            0 <= p < m and abs(theta) <= pi/4):
        raise ValueError("need m >= 2, 0 <= p < m and |theta| <= pi/4")
    r = m-1-p
    flags = list(range(1,r+1))
    frame = []
    for j in range(r+1, m):
        # R_y(-pi/4) X R_y(pi/4) = (X+Z)/sqrt(2).
        frame += [('ry',j,pi/8), ('cx',0,j), ('ry',j,-pi/8)]
    gates = list(frame)  # frame is self-inverse
    c,s = cos(theta),sin(theta)
    for j in flags:
        gates.append(('h', j))
        weight = s*s+c*c*2**(1-j)
        correction = asin(c*2**(-j/2)/sqrt(weight))-pi/4 if theta else 0.
        gates.extend(condition(flags[:j-1], j, correction))
    gates.extend(condition(flags, 0, atan2(-s*sqrt(2**r),c)))
    gates.extend(('h', j) for j in flags)
    return gates+frame


def apply(state, gates, m):
    """Real statevector simulator for the gates above."""
    v = list(state)
    for gate in gates:
        target = gate[2] if gate[0]=='cx' else gate[1]
        bit = 1 << (m-1-target)
        if gate[0]=='cx':
            control = 1 << (m-1-gate[1])
            for i in range(len(v)):
                if not i&bit and i&control:
                    v[i],v[i|bit] = v[i|bit],v[i]
            continue
        if gate[0]=='h':
            a=b=c=1/sqrt(2)
            d=-a
        else:
            assert gate[0]=='ry'
            a=d=cos(gate[2])
            c=sin(gate[2])
            b=-c
        for i in range(len(v)):
            if not i&bit:
                x,y = v[i],v[i|bit]
                v[i],v[i|bit] = a*x+b*y,c*x+d*y
    return v


def energy(v, m):
    # Apply X on the first wire by swapping the two halves.
    half=len(v)//2
    bv=apply(v[half:]+v[:half], [('h',j) for j in range(1,m)],m)
    return sum(x*y for x,y in zip(v,bv))


def check(limit=8):
    count=0
    worst=0.
    for m in range(2,limit+1):
        half=2**(m-1)
        start=[1.]+[0.]*(2*half-1)
        for p in range(m):
            base=circuit(m,p,0.)
            graph=[g for g in base if g[0]=='cx']
            n=half >> p
            assert len(graph)==2*p+2*n-2
            if m <= 5:
                for i in range(2*half):
                    e=[float(j==i) for j in range(2*half)]
                    assert max(abs(x-y) for x,y in zip(apply(e,base,m),e)) < 1e-12
            for t in (0.,1e-6,.15,-.43,pi/4,-pi/4):
                gates=circuit(m,p,t)
                assert [g for g in gates if g[0]=='cx']==graph
                v=apply(start,gates,m)
                want=[cos(t)]+[0.]*(half-1)+[-sin(t)/sqrt(half)]*half
                err=sqrt(sum((x-y)**2 for x,y in zip(v,want)))
                worst=max(worst,err,abs(energy(v,m)+sin(2*t)))
                assert worst < 1e-11
                count+=1
            # The flag preparations are even in theta. Only target rotations
            # contribute at first order. Differentiate each local Ry exactly.
            terms=[]
            for j,g in enumerate(base):
                if g[:2]==('ry',0):
                    deriv=apply(start,base[:j]+[('ry',0,pi/2)]+base[j+1:],m)
                    terms.append({i for i,x in enumerate(deriv) if abs(x)>1e-10})
            assert len(terms)==n and all(len(t)==2**p for t in terms)
            assert set.union(*terms)==set(range(half,2*half))
            assert sum(map(len,terms))==half
    print(f'{count} circuits through m={limit}, maximum state or energy error {worst:.3g}')
    print('Identity on every column through m=5. Gate counts, fixed topologies and tangent supports passed.')


if __name__=='__main__':
    check()
