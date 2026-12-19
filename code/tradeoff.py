"""Fixed-topology synthesis of Z on wire 0 conditional on zero on all other wires.
Implements both the width and gate-count constructions. Tuples follow hierarchy.py.
"""
from control import control_order
from functools import lru_cache
import math
from random import Random
from hierarchy import u, z, H, X, inv, leaf, block, apply, rx90
from sampled import mask_bias
import packed

def ccx(a,b,t):
    # Relative-phase Toffoli. A global phase on the whole circuit is free.
    ph = ('u', t, z(math.pi/8))
    neg = ('u', t, z(-math.pi/8))
    h = ('u', t, H)
    return [h, ph, ('cx', b, t), neg, ('cx', a, t), ph, ('cx', b, t), neg, h]


def prefix(m, removed):
    """Returns F, the reversible preparation for G, and residual flags."""
    if not removed:
        return [], [], list(range(1, m))
    f, g = (1, 2), (3, 4)
    left, right = [], []
    for a in range(5, removed+3, 2):
        b = a+1
        left += [('u', b, X)] + ccx(*f,b)
        right += [('u', a, X)] + ccx(*g,a)
        f, g = (a,b), (b,a)
    F = left + ccx(*f,0) + inv(left)
    return F, right, list(g) + list(range(removed+3, m))


def exact(t, group):
    return leaf(t, group) if group else u(z(t))


def width_flip(p):
    """Controlled -iX on the first p flags, using no other wires."""
    if p == 0:
        return []
    removed = 0 if p<4 else 2+2*((p-4)//2)
    f,c,bits = prefix(p+1, removed)
    c += [('u',j,X) for j in bits]
    g = c + exact(math.pi/(4 if f else 2),bits) + inv(c)
    mid = g + f + inv(g) + inv(f) if f else g
    return u(H) + mid + u(H)


def parity(t, bits, masks):
    gates = []
    for p in masks:
        toggles = [('cx',i,0) for j,i in enumerate(bits) if (p>>j)&1]
        gates += toggles+u(z(t/len(masks)))+toggles[::-1]
    return gates


@lru_cache(None)
def copies(d):
    """Number of leaf occurrences including inverses."""
    if d == 1:
        return 1
    return 2*(copies(d//2)+copies(d-d//2))


def fixed_test(p):
    """Apply -iX on the target if the first p controls are zero."""
    flips = [('u', i, X) for i in range(1, p+1)]
    return flips + width_flip(p) + inv(flips)


def count(gates):
    return sum(g[0] == 'cx' for g in gates)


class Circuit:
    """Choose one budget, either width or raw gate count. Use angle in radians.

    Exact programs use d=floor(1/alpha). L is a conservative sufficient budget.
    For finite accuracy, max_order sets the last order in the stage construction.
    The method uses parity masks if cheaper. When certify=True (default), it
    checks every word, which requires exponential time and memory in the flags.
    """
    def __init__(self, m, *, alpha=1., L=1., epsilon=0., width=0, budget=None,
                 max_order=None, seed=3, certify=True):
        alpha, q = control_order(alpha)
        if not (isinstance(m,int) and m>=2 and 0<alpha<=1 and L>=1 and 0<=epsilon<=.25):
            raise ValueError('require m >= 2, 0 < alpha <= 1, L >= 1, 0 <= epsilon <= .25')
        if not isinstance(width,int) or not 0<=width<=m:
            raise ValueError('width must be an integer from zero to m')
        if budget is not None and (width or not isinstance(budget,int) or budget<0):
            raise ValueError('supply width or a nonnegative integer budget')
        self.linear = (alpha == 1 and epsilon == 0)
        self.m = m
        self.middle_frame = None
        if budget is None:
            self.p = max(0,width-1)
            self.fixed = fixed_test(self.p)
            self.flags = list(range(1+self.p,m))
            if self.p <= 1:
                self.t0 = 0  # Conditional -iX with one flag is Clifford.
            elif self.p <= 3:
                self.t0 = 2**(self.p+1)
            else:
                j = (self.p-4)//2
                self.t0 = 2*(8+32*j+2**(self.p-1-2*j))
        else:
            self.p, self.fixed, self.flags = packed.build(m,budget,ccx)
            self.t0 = packed.price(self.p)
            self.middle_frame = packed.middle_frame(self.p)
        self.factor = 2 if self.p else 1
        self.r = r = len(self.flags)
        minimum = math.pi**(1-alpha) if q==1 else 64*q*q
        if L < minimum:
            raise ValueError(f'The sufficient bound for this construction is L >= {minimum}')
        last = q if not epsilon else (max_order if max_order is not None else max(q, m))
        if last < q:
            raise ValueError('max_order must be at least floor(1/alpha)')
        choices = [(q,0.)]
        for j in range(q+1,last+1):
            if 64*j*j>L:
                break
            choices.append((j,(64*j*j/L)**(j/(alpha*j-1))))
        self.stages = []
        self.cnot_count = 2*count(self.fixed)
        rng = Random(seed)
        for i,(d,lower) in enumerate(choices):
            end = choices[i+1][1] if i+1<len(choices) else math.pi
            if epsilon and end <= epsilon:
                # The whole interval is within tolerance of the identity.
                self.stages.append((lower, [], None))
                continue
            masks = None
            groups = [self.flags[j::d] for j in range(d)]
            def exact_count(groups):
                if len(groups) == 1:
                    return 2**len(groups[0]) if groups[0] else 0
                n = len(groups)//2
                return 2*(exact_count(groups[:n])+exact_count(groups[n:]))
            cost = exact_count(groups)
            if r and epsilon and d<last:
                # Evaluate the d-th root in log space. At tiny tolerances
                # the mask estimate may exceed floating-point range. In
                # that case keep the exact parity walk already costed above.
                log_delta = (math.log(epsilon) - math.log(end)
                             - (d-1)*math.log(math.pi**2/4))/d
                delta = math.exp(min(0., log_delta))
                square = delta*delta
                estimate = 2*(r+2)*math.log(2)/square if square else math.inf
                if math.isfinite(estimate) and 2*r*math.ceil(estimate)*copies(d)<cost:
                    size = math.ceil(estimate)
                    while True:
                        masks = tuple(rng.getrandbits(r) for _ in range(size))
                        if not certify or mask_bias(r, masks)<=delta:
                            break
                    cost = copies(d)*2*sum(w.bit_count() for w in masks)
            self.cnot_count += self.factor*cost
            self.stages.append((lower,groups,masks))

    def gates(self,theta):
        t = theta if self.linear else math.remainder(theta,2*math.pi)
        active = max(i for i,s in enumerate(self.stages) if s[0]<=abs(t))
        middle = []
        rotated = []
        for i,(_,groups,masks) in enumerate(self.stages):
            if not groups:
                continue
            value = t/self.factor if i==active else 0.
            def terminal(y,group):
                if masks is None:
                    return exact(y,group)
                return parity(y,self.flags,masks)
            middle += block(value,groups,terminal)
            if self.middle_frame is not None:
                rotated += block(value,groups,terminal,self.middle_frame)
        if self.p:
            inner = middle if self.middle_frame is None else rotated
            middle = middle + self.fixed + inv(inner) + inv(self.fixed)
        assert count(middle) == self.cnot_count
        return middle

    def excitation_gates(self,theta):
        """Rotate |0^n 1^n>, |1^n 0^n> for m=2n, costing 2(m-1) extra CNOTs."""
        if self.m%2:
            raise ValueError('an excitation needs an even number of qubits')
        basis=([('u',i,X) for i in range(self.m//2,self.m)]
               + [('cx',0,i) for i in range(1,self.m)] + u(rx90()))
        return basis+self.gates(theta)+inv(basis)


def displacement(ref,gates):
    """Projective chord distance summed over slots for the SU(2) changes here."""
    total = 0.
    assert len(ref)==len(gates)
    for (op,i,a),(op2,j,b) in zip(ref,gates):
        assert (op,i)==(op2,j)
        if op=='cx':
            assert a==b
        elif a!=b:
            # For these slots determinants stay fixed. Use differences rather than arccos.
            total += min(math.sqrt(sum(abs(a[k][l]-sign*b[k][l])**2
                                      for k in (0,1) for l in (0,1))/2)
                         for sign in (-1,1))
    return total


def check():
    from resources import costs
    # Compile gate lists at m=20 once, without assembling any dense matrices.
    actual = []
    for settings in ({},{'alpha':.5,'L':256},{'width':20}):
        plan = Circuit(20,**settings)
        gates = plan.gates(.3)
        actual.append(count(gates))
        del gates
    assert tuple(actual)==costs(20)
    print("Conditional phase, m=20. Counts from gates:",actual)
    columns = 0
    worst = 0.
    for m in range(2,9):
        for p in range(m):
            for alpha in (1.,.5,1/3):
                L = 1 if alpha==1 else 576
                circuit = Circuit(m,alpha=alpha,L=L,width=p+1)
                ref = circuit.gates(0.)
                for theta in (-1e-6,.41,-2.31,7.):
                    gates = circuit.gates(theta)
                    assert displacement(ref,gates) <= L*abs(theta)**alpha+1e-10
                    for x in range(2**m):
                        a = (x>>(m-1))
                        expected = z(theta)[a][a] if x%(2**(m-1))==0 else 1.
                        state = apply(gates,m,x)
                        err = math.sqrt(sum(abs(state.get(i,0)-(expected if i==x else 0))**2
                                            for i in state.keys()|{x}))
                        assert err < 1e-10, (m,p,theta,x,err)
                        worst = max(worst,err)
                        columns += 1
    print(f"Conditional phase, all p through m=8. Columns {columns}, worst error {worst:.3g}")
    # Cross the nonzero thresholds of the same installed topology.
    c = Circuit(5,alpha=1,L=4096,epsilon=.001,max_order=3)
    ref = c.gates(0.)
    assert len(c.stages)==3
    for theta in (.002, .008, -.04, .09, 1, 3.14):
        assert displacement(ref,c.gates(theta)) <= 4096*abs(theta)+1e-10
    print("Fixed topology and displacement verified across three stages.")
    approx = Circuit(16,L=512,epsilon=.2,max_order=2)
    assert approx.stages[0][2] is not None
    ref = approx.gates(0.)
    for theta in (1e-9,.24,-.4):
        assert displacement(ref,approx.gates(theta))<=512*abs(theta)+1e-10
    print('Certified masks on the first stage of a 16-qubit circuit.')
    skipped = Circuit(6,L=4096,epsilon=.1,max_order=3)
    assert not skipped.stages[0][1] and skipped.stages[-1][1]
    for theta in (.002, -.04, .09, 1, 3.14):
        gates=skipped.gates(theta)
        for x in range(64):
            target = z(theta)[x>>5][x>>5] if x%32==0 else 1.
            col = apply(gates,6,x)
            assert math.sqrt(sum(abs(col.get(i,0)-(target if i==x else 0))**2
                                 for i in col.keys()|{x})) <= .1+1e-10
    print('Identity on intervals below tolerance passed on 320 columns.')


if __name__ == '__main__':
    check()
