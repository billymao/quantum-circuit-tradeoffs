"""Regression tests for the original-basis programs. Standard library only."""
from cmath import exp
from math import pi, sqrt, ulp
from hierarchy import apply
from resources import costs
from tradeoff import Circuit


def check_costs():
    for m in range(2, 11):
        programs = (Circuit(m), Circuit(m, alpha=.5, L=256), Circuit(m, width=m))
        expected = costs(m)
        assert all(k >= 0 for k in expected)
        for circuit, k in zip(programs, expected):
            assert k == circuit.cnot_count
            for t in (0., .39, pi):
                assert k == sum(g[0] == 'cx' for g in circuit.gates(t))
    for m in (-1, 0, 1, 2.5):
        try:
            costs(m)
        except ValueError:
            continue
        raise AssertionError(m)
    print("CNOT counts match all three programs for m=2..10.")


def error(gates, m, t):
    """Frobenius distance to exp(-it H_*), upper bounding operator error."""
    squared = 0.
    for col in range(1 << m):
        state = apply(gates, m, col)
        target = exp(-1j*t) if col == 0 else exp(1j*t) if col == 1 << (m-1) else 1
        state[col] = state.get(col, 0) - target
        squared += sum(abs(z)**2 for z in state.values())
    return sqrt(squared)


def check_angles():
    angles = sorted({sign*pi + side*h for sign in (-1, 1) for side in (-1, 1)
                     for h in (0., ulp(pi), 1e-12, 1e-10, 1e-8, 1e-7, 1e-5)})
    for d, alpha, eps in [(2, 1., 1e-12), (2, .5, 1e-12),
                          (2, .5, 0.), (3, 1/3, 0.), (4, .25, 0.)]:
        c = Circuit(4, alpha=alpha, L=64*d*d, epsilon=eps, max_order=d)
        assert len(c.stages[-1][1]) == d
        topology = [g for g in c.gates(0.) if g[0] == 'cx']
        for t in angles:
            gates = c.gates(t)
            assert topology == [g for g in gates if g[0] == 'cx']
            distance = error(gates, 4, t)
            assert distance <= 1e-12, (d, alpha, eps, t, distance)
    print(f"Full-unitary endpoint checks: 5 programs x {len(angles)} angles, Frobenius error <= 1e-12.")


if __name__ == '__main__':
    check_costs()
    check_angles()
