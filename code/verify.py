"""Exact sparse verification with rational dyadic frequencies in theta."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from excitation import excitation
import argparse

# A term (basis, p, k) represents |basis> w**p z**k where
# w = exp(i*pi/16), z = exp(i*theta/scale). Reduce w**16 = -1.
# All numerators are integers with one shared power-of-two denominator.
def add(state, basis, p, k, coefficient):
    sign, p = divmod(p, 16)
    state[basis, p, k] += -coefficient if sign % 2 else coefficient


@lru_cache(maxsize=None)
def fixed_terms(gate, bit):
    """Return the denominator and (output bit, pi power, theta power, numerator)."""
    name = gate.name
    phase = {"s": 8, "sdg": -8, "t": 4, "tdg": -4}
    if name in phase:
        return 1, [(bit, bit * phase[name], 0, 1)]
    if name == "x":
        return 1, [(1 - bit, 0, 0, 1)]
    if name == "h":
        return 2, [(out, p, 0, (-1) ** (bit * out)) for out in (0, 1) for p in (4, -4)]
    p, k = 8 * gate.pi, 8 * gate.theta
    if p.denominator != 1 or k.denominator != 1:
        raise ValueError(f"Gate outside the verification ring: {gate}")
    p, k = int(p), int(k)
    if name == "rz":
        sign = 2 * bit - 1
        return 1, [(bit, sign * p, sign * k, 1)]
    if name not in ("rx", "ry"):
        raise ValueError(name)
    terms = [(bit, p, k, 1), (bit, -p, -k, 1)]
    # Off-diagonal entries are -i sin(angle/2) for Rx and +/-sin for Ry.
    shift, sign = (0, -1) if name == "rx" else (-8, 1 - 2 * bit)
    terms += [(1 - bit, p + shift, k, sign), (1 - bit, -p + shift, -k, -sign)]
    return 2, terms


@lru_cache(None)
def terms(gate, bit, scale):
    if gate.name!="rz":
        if gate.theta and scale!=16:
            raise ValueError(gate)
        return fixed_terms(gate,bit)
    p=gate.pi*8
    k=gate.theta*scale/2
    assert p.denominator==k.denominator==1
    sign=2*bit-1
    return 1, [(bit, sign*int(p),sign*int(k),1)]

def column(gates, index, width, scale):
    state = {(index, 0, 0): 1}
    denominator = 1
    for gate in gates:
        mask = 1 << (width - 1 - gate.wires[0])
        if gate.name == "cx":
            target = 1 << (width - 1 - gate.wires[1])
            state = {((b ^ target if b & mask else b), p, k): v
                     for (b, p, k), v in state.items()}
            continue
        divisor, zero_terms = terms(gate, 0, scale)
        _, one_terms = terms(gate, 1, scale)
        denominator *= divisor
        result = defaultdict(int)
        for (b, p, k), v in state.items():
            for out, dp, dk, coefficient in (one_terms if b & mask else zero_terms):
                add(result, (b & ~mask) | (out * mask), p + dp, k + dk, v * coefficient)
        state = {key: value for key, value in result.items() if value}
    return state, denominator


def check(n):
    gates = excitation(n)
    scale = max(16, 2**(2*n-1))
    a = (1 << n) - 1
    b = a << n
    for index in range(1 << (2*n)):
        state, denominator = column(gates, index, 2*n, scale)
        expected = {(index, 0, 0): denominator}
        if index in (a, b):
            other, sign = (b, 1) if index == a else (a, -1)
            assert denominator%2==0
            half = denominator // 2
            expected = {(index, 0, scale): half, (index, 0, -scale): half,
                        (other, 8, scale): -sign * half, (other, 8, -scale): sign * half}
        if state != expected:
            raise AssertionError(f"n={n}, column {index}: {state} != {expected}")
    k=sum(g.name=='cx' for g in gates)
    assert k == 2**(2*n-1)+4*n-4
    print(f"n={n}  {4**n} exact columns  {k} CNOTs",flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders",nargs="+",type=int)
    for n in parser.parse_args().orders:
        check(n)
