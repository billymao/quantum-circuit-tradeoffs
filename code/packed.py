"""Reversible tests for a non-Clifford gate budget. All gate lists are chronological."""
from math import cos, sin, pi
from hierarchy import H, X, inv, z, mul


def price(p):
    """Fixed non-Clifford slots for p eliminated controls, including the inverse."""
    if p == 0:
        return 0
    if p < 0 or p % 2:
        raise ValueError('p must be nonnegative and even')
    return 6 if p == 2 else 8*p


def capacity(m, budget):
    if m < 5 or budget < 6:
        return 0
    return 2*min((m-3)//2, max(1, budget//16))


def schedule(j):
    """A tuple is one slot. Each entry gives the chain, level and mask."""
    if not j:
        return
    yield (('D',j,3),)
    yield (('E',j,0),)
    for i in range(j-1,0,-1):
        yield (('D',i+1,1), ('D',i,3))
        yield (('D',i+1,2), ('E',i,0))
    for chain in 'DE':
        for s in (1,2):
            yield ((chain,1,s),)
    for i in range(1,j):
        yield (('D',i,0), ('E',i+1,1))
        yield (('E',i,3), ('E',i+1,2))
    yield (('D',j,0),)
    yield (('E',j,3),)


def pair(i):
    return 2*i+3, 2*i+4


def axis(chain, i, mask):
    """Return X site, Z sites and exponent for one Pauli rotation in E D^dag."""
    target = pair(i)[chain == 'E']
    controls = (1,2) if chain == 'E' and i == 1 else pair(i-1)
    sites = tuple(w for k,w in enumerate(controls) if mask & (1<<k))
    angle = (-1 if chain == 'D' else 1)*(3 if not mask else -1)*pi/8
    return target, sites, angle


def middle_frame(p):
    """If the flip is R F', absorb R^dagger into the middle programme."""
    if not p:
        return None
    return mul(mul(H,z(pi/8 if p==2 else -pi/8)),H)


def encode(slot):
    """Conjugate a single local matrix to implement an ordered pair or a single."""
    first_low = len(slot) == 1 or slot[0][1] < slot[1][1]
    l, sites, a = axis(*slot[0 if first_low else 1])
    v = ((cos(a),-1j*sin(a)),(-1j*sin(a),cos(a)))
    frame = []
    for wire in sites:
        frame += [('u',wire,H),('cx',l,wire),('u',wire,H)]
    if len(slot) == 2:
        h, support, b = axis(*slot[1 if first_low else 0])
        assert support == (l,)
        v = mul(z(b),v) if first_low else mul(v,z(b))
        frame = [('cx',h,l)] + frame + [('u',h,H)]
    return inv(frame) + [('u',l,v)] + frame


def junction(j):
    """Last two slots of W, the zero-controlled flip and the inverse slots.

    Conjugating by the two CZ gates and H on the target leaves only
    single-site X rotations and Z parities. The adjacent 0 -> a toggles
    from the last two pairs cancel.
    """
    a,b=pair(j)
    _,sites,e=axis('E',j,3)
    _,_,d=axis('D',j,0)
    def rx(t):
        return ((cos(t),-1j*sin(t)),(-1j*sin(t),cos(t)))
    frame=[('u',0,H)]
    for site in sites:
        frame += [('u',site,H),('cx',b,site),('u',site,H)]
    q=z(pi/8)
    # Omit the unconditioned rotation on wire zero. It commutes to the end.
    return (frame + [('cx',0,b),('u',b,mul(q,rx(e))),('cx',0,b),
                     ('cx',0,a),('cx',b,a),('u',a,mul(q,rx(d))),
                     ('cx',b,a),('u',a,mul(rx(-d),q)),('cx',0,a),
                     ('u',b,rx(-e))] + inv(frame))


def build(m, budget, ccx):
    """Return eliminated count, F with final rotation removed, and G flags.

    The inner G must be recompiled with middle_frame(p) as in tradeoff.py.
    """
    p = capacity(m,budget)
    if not p:
        return 0, [], list(range(1,m))
    j = p//2-1
    if j:
        slots=list(schedule(j))
        assert slots[-2:] == [(('D',j,0),),(('E',j,3),)]
        w = [gate for slot in slots[:-2] for gate in encode(slot)]
        fixed = w + junction(j) + inv(w)
    else:
        x = [('u',i,X) for i in (1,2)]
        flip = ccx(1,2,0)
        # The last phase just inside the Hadamard is the opposite sign.
        assert flip[-2:]==[('u',0,z(-pi/8)),('u',0,H)]
        fixed = x + flip[:-2] + flip[-1:] + x
    return p, fixed, [*pair(j), *range(p+3,m)]
