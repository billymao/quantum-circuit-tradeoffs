"""The fixed-mask construction for finite accuracy. Uses only Python's standard library.

The default mask count guarantees success with probability at least 1/2 for
independent uniform masks. Choosing a seed makes the demonstration repeatable.
Use bias() on small problems to certify a particular list of masks.
"""
from math import ceil, log, pi, remainder, cos, sin
from random import Random

from hierarchy import circuit, u, z


def tolerance(d, epsilon):
    if d < 1 or not 0 < epsilon <= .25:
        raise ValueError("use d >= 1 and 0 < epsilon <= 1/4")
    return (epsilon / (pi * (pi**2/4)**(d-1)))**(1/d)


def masks_for(n, d, epsilon, seed=None):
    if n < 1 or not 1 <= d < 2*n:
        raise ValueError("use n >= 1 and 1 <= d <= 2*n - 1")
    delta = tolerance(d, epsilon)
    size = ceil(2*(2*n+1)*log(2)/delta**2)
    rng = Random(seed)
    return tuple(rng.getrandbits(2*n-1) for _ in range(size))


def bias(n, masks):
    return mask_bias(2*n-1, masks)


def mask_bias(flags, masks):
    """Check all words using an integer Walsh transform. Exponential in n."""
    size = 1 << flags
    if not masks or min(masks) < 0 or max(masks) >= size:
        raise ValueError("invalid mask list")
    a = [0]*size
    for p in masks:
        a[p] += 1
    step = 1
    while step < size:
        for i in range(0, size, 2*step):
            for j in range(i,i+step):
                a[j],a[j+step] = a[j]+a[j+step],a[j]-a[j+step]
        step *= 2
    assert a[0] == len(masks)
    return max(map(abs,a[1:])) / len(masks)


def sampled_circuit(n, d, theta, masks):
    """Return gates in time order. Reuse exactly the same masks for all theta."""
    if not masks or min(masks) < 0 or max(masks) >= 1 << (2*n-1):
        raise ValueError("invalid mask list")

    def leaf(y, ignored_group):
        gates = []
        for p in masks:
            toggles = [('cx', i, 0) for i in range(1,2*n) if p & (1 << (i-1))]
            gates.extend(toggles)
            gates.extend(u(z(y/len(masks))))
            gates.extend(reversed(toggles))
        return gates

    return circuit(n, d, theta, leaf_fn=leaf)


def check():
    from hierarchy import apply
    # Short, deliberately biased lists exercise the primitive implementation.
    # Appending mask zero to the uniform list gives bias exactly 1/(2**r + 1).
    worst = 0.
    columns = 0
    for n, d in [(2,1),(2,2),(2,3),(3,3)]:
        m = 2*n
        masks = tuple(range(1 << (m-1))) + (0,)
        delta = bias(n,masks)
        assert delta == 1/len(masks)
        p = (1 << n)-1
        q = p << n
        topology = None
        for t in (0., -.19, .74, pi, 7.3):
            gates = sampled_circuit(n,d,t,masks)
            layout = [(op,i,j if op == 'cx' else None) for op,i,j in gates]
            if topology is None:
                topology = layout
            assert topology == layout
            limit = (pi**2/4)**(d-1)*delta**d*abs(remainder(t,2*pi))
            for x in range(1<<m):
                expected = ({p:cos(t),q:sin(t)} if x == p else
                            {q:cos(t),p:-sin(t)} if x == q else {x:1.})
                state = apply(gates,m,x)
                err = sum(abs(state.get(i,0)-expected.get(i,0))**2
                          for i in state.keys() | expected.keys())**.5
                assert err <= limit+2e-12
                if x in (p,q):
                    assert err <= 2e-12
                worst = max(worst,err)
                columns += 1
    print(f"Biased lists passed on {columns} columns. Largest column error {worst:.5g}.")
    n,d,epsilon = 6,2,.1
    masks = masks_for(n,d,epsilon,seed=42)
    measured = bias(n,masks)
    limit = tolerance(d,epsilon)
    assert measured <= limit
    print(f"n={n} d={d} epsilon={epsilon} masks={len(masks)} "
          f"bias={measured:.6g} limit={limit:.6g}")


if __name__ == '__main__':
    check()
