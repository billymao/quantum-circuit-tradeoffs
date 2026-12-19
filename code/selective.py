"""One-state phase from the projector expansion in "A phase on one state".

The scalar from the identity term is omitted. Controls and targets are
assigned directly to their physical wires, with no SWAPs. This example
uses the exact, fixed-order construction.
"""
from control import control_order
from cmath import exp
from math import pi, remainder
from hierarchy import z, apply
from tradeoff import Circuit, count, displacement


def selective_phase(m, theta, alpha=1):
    """Return chronological gates for a phase exp(-i theta) on the zero word."""
    alpha, q = control_order(alpha)
    if not isinstance(m, int) or m < 1:
        raise ValueError('require m >= 1 and 0 < alpha <= 1')
    sensitivity = pi**(1-alpha) if q == 1 else 64*q*q
    gates = [('u', 0, z(remainder(theta/2**m, 2*pi)))]
    for j in range(2, m+1):
        block = Circuit(j, alpha=alpha, L=sensitivity, width=0)
        def site(w):
            return w-1 if w else j-1
        for op, wire, value in block.gates(theta/2**(m+1-j)):
            gates.append((op, site(wire), site(value) if op == 'cx' else value))
    return gates


if __name__ == '__main__':
    columns = 0
    worst = 0.
    for m in range(1,8):
        for alpha in (1, .5, 1/3):
            ref = selective_phase(m, 0., alpha)
            for theta in (-1e-5, .42, -pi, 13.):
                gates = selective_phase(m, theta, alpha)
                assert count(gates) == count(ref)
                _, q = control_order(alpha)
                limit = pi**(1-alpha) if q == 1 else 64*q*q
                assert displacement(ref, gates) <= limit*abs(theta)**alpha/(2**alpha-1)+1e-10
                for word in range(1<<m):
                    column = apply(gates, m, word)
                    target = exp(1j*theta*(2**(-m)-(word==0)))
                    err = sum(abs(column.get(i,0)-(target if i==word else 0))**2
                              for i in column.keys()|{word})**.5
                    assert err < 1e-10
                    worst = max(worst, err)
                    columns += 1
    print(f'Selective phase through m=7. Columns {columns}, worst error {worst:.3g}')
