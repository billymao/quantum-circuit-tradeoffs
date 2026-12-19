"""Independent checks for the gate-count construction. Run from the supplement."""
from math import cos, sin, sqrt
from hierarchy import X, adj, apply, block, mul, z, u, leaf
from packed import axis, price, schedule, middle_frame
from tradeoff import Circuit, displacement


def nonclifford(a):
    # A local unitary normalises the Pauli group iff X and Z go to signed axes.
    axes = (X, ((0,-1j),(1j,0)), ((1,0),(0,-1)))
    for p in (axes[0],axes[2]):
        u = mul(mul(a,p),adj(a))
        if not any(all(abs(u[i][j]-sign*q[i][j]) < 1e-10
                       for i in range(2) for j in range(2))
                   for q in axes for sign in (-1,1)):
            return True
    return False


def check_order(j):
    old = [(c,i,s) for c in 'DE'
           for i in (range(j,0,-1) if c=='D' else range(1,j+1)) for s in range(4)]
    slots = list(schedule(j))
    new = [r for pair in slots for r in pair]
    assert sorted(old)==sorted(new)
    labels = {r:axis(*r) for r in old}
    def anti(a,b):
        x,z,_ = labels[a]
        y,w,_ = labels[b]
        return (x in w) != (y in z)
    assert all(anti(*pair) for pair in slots if len(pair)==2)
    order = {r:i for i,r in enumerate(new)}
    for i,a in enumerate(old):
        assert all(order[a]<order[b] or not anti(a,b) for b in old[i+1:])
    assert 4*len(slots)+(0 if j else 6) == price(2*j+2)


def predicates(j):
    for x in range(1<<(2*j+4)):
        f, g = (x&3)==0, (x&12)==0
        for i in range(1,j+1):
            a,b = (x>>(2*i+2))&1, (x>>(2*i+3))&1
            g, f = (a==(not g) and not b), (b==(not f) and not a)
        assert (g and f)==(x==0)
    return 1<<(2*j+4)


def check():
    for j in range(33):
        check_order(j)
        p = 2*j+2
        for budget in (price(p)-1,price(p),price(p)+1):
            c = Circuit(p+4,budget=budget)
            assert c.p == (p if budget>=price(p) else p-2)
            ref = c.gates(0.)
            actual = sum(nonclifford(a) for op,_,a in ref if op=='u')
            assert actual == c.t0 == price(c.p) <= budget
            if c.p:
                assert c.cnot_count == 64*(c.p//2-1)+(6 if c.p==2 else 4)+2**(c.r+1)
    print('Schedule, budgets, CNOTs and matrix counts verified for j = 0,...,32.')
    print('Predicate truth tables:', sum(predicates(j) for j in range(8)), 'words.')
    for p in range(20):
        plan = Circuit(20,width=p+1)
        assert plan.t0 == 2*sum(nonclifford(a) for op,_,a in plan.fixed if op=='u')
    for budget in (112,128):
        plan = Circuit(20,budget=budget)
        assert plan.cnot_count == (452 if budget==112 else 468)
        assert sum(nonclifford(a) for op,_,a in plan.gates(0.) if op=='u') == budget
        print(f'm=20, t0={plan.t0}, removed={plan.p}, CNOTs={plan.cnot_count}')
    approx = Circuit(20,budget=32,L=512,epsilon=.2,max_order=2)
    assert approx.stages[0][2] is not None
    ref = approx.gates(0.)
    assert sum(nonclifford(a) for op,_,a in ref if op=='u') == approx.t0 == 32
    for theta in (1e-9,.24,-.4):
        assert displacement(ref,approx.gates(theta)) <= 512*abs(theta)+1e-10
    print('Packed two-stage schedule and displacement passed with a certified mask list.')
    # Compare recompilation in the rotated basis with explicit conjugation,
    # independently of the reversible tests, including non-diagonal subtrees.
    cases=0
    for p in (2,4):
        frame=middle_frame(p)
        for d in range(1,7):
            groups=[list(range(i+1,4,d)) for i in range(d)]
            def terminal(y,bits):
                return leaf(y,bits) if bits else u(z(y))
            for value in (0.,-1e-4,.71):
                old=block(value,groups,terminal)
                expected=u(adj(frame))+old+u(frame)
                new=block(value,groups,terminal,frame)
                assert sum(g[0]=='cx' for g in old)==sum(g[0]=='cx' for g in new)
                if value==0:
                    assert not any(nonclifford(a) for op,_,a in new if op=='u')
                for x in range(16):
                    a,b=apply(expected,4,x),apply(new,4,x)
                    assert max(abs(a.get(i,0)-b.get(i,0)) for i in a.keys()|b.keys())<1e-10
                    cases+=1
    print('Rotated control blocks through order six:',cases,'columns.')
    columns = 0
    worst = 0.
    for m in range(5,10):
        for p in range(2,m-2,2):
            for d, theta in [(1,.57),(2,-2.31)]:
                L = 1 if d==1 else 256
                c = Circuit(m,alpha=1/d,L=L,budget=price(p))
                ref, g = c.gates(0.), c.gates(theta)
                assert displacement(ref,g) <= L*abs(theta)**(1/d)+1e-10
                for x in range(1<<m):
                    a = x>>(m-1)
                    goal = z(theta)[a][a] if x%(1<<(m-1))==0 else 1.
                    col = apply(g,m,x)
                    err = sqrt(sum(abs(v-(goal if i==x else 0))**2 for i,v in col.items()))
                    assert x in col and err<1e-10, (m,p,d,x,err)
                    worst = max(worst,err)
                    columns += 1
    print(f'Packed circuits through m=9. Columns {columns}, worst error {worst:.3g}')
    columns=0
    for m,budget in ((6,6),(8,32),(20,112)):
        c=Circuit(m,budget=budget)
        theta=-.37
        ref=c.excitation_gates(0.)
        gates=c.excitation_gates(theta)
        assert sum(g[0]=='cx' for g in gates)==c.cnot_count+2*(m-1)
        assert sum(nonclifford(a) for op,_,a in ref if op=='u')==budget
        assert displacement(ref,gates)<=abs(theta)+1e-10
        if m==20:
            print('Order-ten excitation:',c.cnot_count+2*(m-1),'CNOTs,',budget,'non-Cliffords at zero.')
            continue
        a=(1<<(m//2))-1
        b=a<<(m//2)
        for x in range(1<<m):
            expected=({a:cos(theta),b:sin(theta)} if x==a else
                      {a:-sin(theta),b:cos(theta)} if x==b else {x:1.})
            state=apply(gates,m,x)
            assert max(abs(state.get(i,0)-expected.get(i,0))
                       for i in expected.keys()|state.keys())<1e-10
            columns+=1
    print('Packed excitation basis change:',columns,'columns on six and eight qubits.')


if __name__ == '__main__':
    check()
