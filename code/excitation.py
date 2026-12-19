"""Generate a fixed-topology nth-order qubit excitation in OpenQASM 3.

Run: python3 excitation.py 3 > triple.qasm
q[0] denotes the leftmost bit of the mathematical ket 0^n 1^n.
The output uses stdgates.inc, a symbolic theta, and exactly 2*n qubits.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Gate:
    name: str
    wires: tuple
    theta: Fraction = Fraction(0)
    pi: Fraction = Fraction(0)

    def adjoint(self):
        if self.name in ("rx", "ry", "rz"):
            return Gate(self.name, self.wires, -self.theta, -self.pi)
        pairs = {"s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t"}
        return Gate(pairs.get(self.name, self.name), self.wires)

    def qasm(self):
        terms = []
        for coefficient, symbol in ((self.pi, "pi"), (self.theta, "theta")):
            if coefficient:
                num, den = abs(coefficient.numerator), coefficient.denominator
                term = symbol if num == 1 else f"{num}*{symbol}"
                if den != 1:
                    term += f"/{den}"
                terms.append(("-" if coefficient < 0 else "+") + term)
        angle = "(" + "".join(terms).lstrip("+") + ")" if terms else ""
        operands = ", ".join(f"q[{wire}]" for wire in self.wires)
        return f"{self.name}{angle} {operands};"


def single(name, wire):
    return Gate(name, (wire,))


def cx(control, target):
    return Gate("cx", (control, target))


def rot(name, wire, theta=0, pi=0):
    return Gate(name, (wire,), Fraction(theta), Fraction(pi))


def inverse(gates):
    return [gate.adjoint() for gate in reversed(gates)]


def qasm(n, gates):
    count=sum(g.name=="cx" for g in gates)
    return ('OPENQASM 3.0;\ninclude "stdgates.inc";\ninput float[64] theta;\n'
            + f'qubit[{2*n}] q;\n// q[0] is the leftmost ket bit. {count} CNOTs.\n'
            + ''.join(g.qasm()+'\n' for g in gates))


def excitation(n):
    """Return chronological Gate objects. All angles are symbolic and exact."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive integer")
    if n == 1:
        local = [single("h", 0), single("s", 0), rot("rx", 1, pi=Fraction(1, 2))]
        return local + [cx(0, 1), rot("rx", 0, 1), rot("rz", 1, -1), cx(0, 1)] + inverse(local)
    # The n=2 layout follows Shaik, arXiv:2608.11733v3, Fig. 5.
    m = 2*n
    flags = [single("x", j) for j in range(2,n)]
    copy = [cx(0,2), cx(1,3)] + [cx(0,j) for j in range(4,m)]
    half = Fraction(1,2)
    start = [single("sdg",2),single("h",0),cx(0,1),rot("rx",0,pi=-half),rot("rx",1,pi=-half)]
    end = [rot("rz",0,pi=-half),single("h",0),cx(0,1),rot("rx",0,pi=half),rot("rx",1,pi=half)]
    controls = list(range(3,m))+[2]
    walk=[]
    size = 1 << (m-2)
    for i in range(size):
        gray = i ^ (i>>1)
        w = Fraction((-1)**gray.bit_count(),size)
        walk += [rot("rz",0,w),rot("rz",1,-w)]
        if i+1 < size:
            nxt = (i+1) ^ ((i+1)>>1)
            wire = controls[(gray^nxt).bit_length()-1]
            walk += [cx(wire,0),cx(wire,1)]
    return flags + copy + start + walk + end + inverse(copy) + [rot("rz",2,pi=half)] + flags


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    args = parser.parse_args()
    print(qasm(args.n, excitation(args.n)), end="")
