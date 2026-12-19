"""Exact thresholds, adjacent floats and consistency across public entry points."""
from fractions import Fraction as F
from math import inf, nextafter
from control import control_order
from resources import rate, gate_rates
from spectrum import lower
from tradeoff import Circuit
from selective import selective_phase


def check():
    # A very large gate budget cannot remove a strictly positive bound.
    projector = {0:15, 1:1}
    for budget in (9, 10, 11, 10**9):
        assert lower(projector, budget=budget) == 1
    # Either overflow of the mask estimate or underflow of delta**2
    # should leave the exact stage in place.
    for eps in (1e-160, 1e-200):
        c = Circuit(4, epsilon=eps, L=1024, max_order=2)
        assert all(masks is None for _, _, masks in c.stages)
        assert c.gates(.3) == Circuit(4, epsilon=1e-12, L=1024, max_order=2).gates(.3)
    print("Large gate budgets and tiny tolerances passed.")
    hist = {-1: 1, 0: 2**40-2, 1: 1}
    for a, q, k in [(0.2, 5, 77), (F(1,5), 5, 77), ('1/5', 5, 77),
                    (nextafter(.2, 0), 5, 77), (nextafter(.2, inf), 4, 298)]:
        assert lower(hist, a) == k
        assert rate(a) == (F(1,q), q)
        assert len(Circuit(40, alpha=a, L=1600).stages[0][1]) == q
        assert selective_phase(3, .31, a) == selective_phase(3, .31, F(1,q))
    for q in range(2, 33):
        a = F(1,q)
        assert control_order(a) == (a,q)
        for f in (nextafter(float(a),0), float(a), nextafter(float(a),inf)):
            exact = F(str(f))
            assert control_order(f) == (exact, 1//exact)
            assert lower(hist, f) == lower(hist, exact)
            assert rate(f) == rate(exact)
            assert gate_rates(f, tau=.2) == gate_rates(exact, tau=F(1,5))
    print("Thresholds verified through order 32. At m=40, alpha=0.2 gives order 5 and 77 CNOTs as a lower bound.")


if __name__ == '__main__':
    check()
