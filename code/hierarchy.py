"""Standard-library demonstration of the exact parameterized construction.
Gates in time order are ('cx', control, target) or ('u', wire, 2x2 matrix).
Embedded numerical matrices use double precision. Wire zero is leftmost.
"""
from math import sin, cos, sqrt, asin, acos, expm1, log1p, pi, remainder, copysign

I = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
H = tuple(tuple(a / sqrt(2) for a in row) for row in ((1, 1), (1, -1)))
S = ((1, 0), (0, 1j))


def adj(a):
    return tuple(tuple(a[j][i].conjugate() for j in range(2)) for i in range(2))


def inv(gates):
    return [('u', i, adj(a)) if op == 'u' else (op, i, a)
            for op, i, a in reversed(gates)]


def u(a):
    return [('u', 0, a)]


def z(t):
    return ((complex(cos(t), -sin(t)), 0), (0, complex(cos(t), sin(t))))


def rx90():
    return ((1/sqrt(2), -1j/sqrt(2)), (-1j/sqrt(2), 1/sqrt(2)))


def leaf(t, bits):
    size = 1 << len(bits)
    gates = []
    for j in range(size):
        gates += u(z(t/size))
        a = (j+1) % size
        delta = (a ^ (a >> 1)) ^ (j ^ (j >> 1))
        gates.append(('cx', bits[delta.bit_length()-1], 0))
    return gates


def align(a, b):
    # Rotate the commutator axis to +Z. At the endpoint the result is -I.
    ca, cb = cos(a), cos(b)
    if abs(a) == pi/2 and abs(b) == pi/2:
        return I
    x, y, zc = ca*sin(b), -sin(a)*cb, ca*cb
    r = sqrt(x*x+y*y+zc*zc)
    q = sqrt(2*r*(r+zc))
    return (((r+zc)/q, complex(x, -y)/q), (complex(-x, -y)/q, (r+zc)/q))


def mul(a,b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))


def rotated_leaf(gates,frame):
    """Conjugate a closed parity walk, keeping every toggle Clifford.

    The frame is a signed pi/8 X exponent times a Clifford. Therefore
    the transformed Z axis is either signed X or in the YZ plane.
    """
    back=adj(frame)
    axis=mul(mul(frame,((1,0),(0,-1))),back)
    use_cz=abs(axis[0][1].real)>.5
    assert abs(abs(axis[0][1].real)-int(use_cz)) < 1e-10
    result=[]
    for op,i,a in gates:
        if op=='u':
            assert i==0
            result+=u(mul(mul(frame,a),back))
        else:
            assert op=='cx' and a==0
            toggle=[(op,i,a)]
            result+=u(H)+toggle+u(H) if use_cz else toggle
    return result


def child_angle(t, power):
    """Evaluate asin(|sin(t/2)|**power) without losing the gap near pi."""
    x = abs(sin(t/2))
    if x < 0.75:
        return asin(x**power)
    # 1 - x**(2*power) = 1 - (1 - cos(t/2)**2)**power.
    # Computing x first can round a whole interval around pi to one.
    c = cos(t/2)
    return acos(sqrt(-expm1(power * log1p(-c*c))))


def block(t, groups, leaf_fn=leaf, frame=None):
    """With a frame R, implement R block R^dagger without emitting R."""
    d = len(groups)
    if d == 1:
        word=leaf_fn(t, groups[0])
        return word if frame is None else rotated_leaf(word,frame)
    l = d//2
    a = copysign(child_angle(t, l/d), t)
    b = child_angle(t, (d-l)/d)
    # H Z H = X and S X S^dagger = Y.
    if frame is None:
        A = u(H) + block(a, groups[:l], leaf_fn) + u(H)
        B = u(adj(S)) + u(H) + block(b, groups[l:], leaf_fn) + u(H) + u(S)
        W = u(align(a, b))
    else:
        A = block(a, groups[:l], leaf_fn, mul(frame,H))
        B = block(b, groups[l:], leaf_fn, mul(frame,mul(S,H)))
        W = u(mul(mul(frame,align(a,b)),adj(frame)))
    return inv(W) + inv(B) + inv(A) + B + A + W


def circuit(n, d, theta, leaf_fn=leaf):
    """Exact family for all real theta. Set 1 <= d <= 2*n-1."""
    m = 2*n
    if n < 1 or not 1 <= d < m:
        raise ValueError("need n >= 1 and 1 <= d <= 2*n-1")
    P = ([('u', i, X) for i in range(n, m)]
         + [('cx', 0, i) for i in range(1, m)] + u(rx90()))
    groups = [tuple(range(i+1, m, d)) for i in range(d)]
    return P + block(remainder(theta, 2*pi), groups, leaf_fn) + inv(P)


def apply(gates, m, col):
    # Sparse basis-column simulation. The fanout can entangle the target.
    state = {col: 1}
    for op, i, a in gates:
        bit = 1 << (m-i-1)
        if op == 'cx':
            flip = 1 << (m-a-1)
            state = {x ^ (flip if x & bit else 0): v for x, v in state.items()}
        else:
            out = {}
            for x, v in state.items():
                for j in range(2):
                    y = (x & ~bit) | (j*bit)
                    out[y] = out.get(y, 0) + v*a[j][int(bool(x & bit))]
            state = {y: val for y, val in out.items() if val != 0}
    return state


def check():
    count = columns = 0
    worst = 0.
    for n in range(1, 5):
        m = 2*n
        a = 2**n-1
        b = a << n
        for d in range(1, m):
            ref = circuit(n, d, 0.)
            topo = [(op, i, j if op == 'cx' else None) for op, i, j in ref]
            k = sum(op == 'cx' for op, _, _ in ref)
            upper = 2*(m-1)+d*2**((d-1).bit_length()+((m-1+d-1)//d))
            assert k <= upper
            for op, i, mat in ref:
                if op == 'u':
                    assert mat in (H, X, S, adj(S), rx90(), adj(rx90()), I)
            for t in (0., -1e-8, .234, -.987, pi, -pi, 4., 7.1):
                g = circuit(n, d, t)
                assert [(op, i, j if op == 'cx' else None) for op, i, j in g] == topo
                for x in range(1 << m):
                    expected = ({a:cos(t), b:sin(t)} if x == a else
                                {b:cos(t), a:-sin(t)} if x == b else {x:1})
                    actual = apply(g, m, x)
                    err = sum(abs(actual.get(y, 0)-expected.get(y, 0))**2
                              for y in actual.keys() | expected.keys())**.5
                    assert err < 1e-11, (n, d, t, x, err)
                    worst = max(worst, err)
                    columns += 1
                count += 1
            print(f"n={n} d={d} CNOTs={k}")
    print(f"{count} circuits, {columns} columns, max column error {worst:.3g}")


if __name__ == '__main__':
    check()
