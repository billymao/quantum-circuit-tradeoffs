"""Calculate the asymptotic CNOT exponent for two-level rotations and generate figure data."""
import argparse
import csv
from control import control_order, rational
from fractions import Fraction
from math import floor, inf, log2
from pathlib import Path


def term(alpha, beta, lam, sigma, d):
    alpha, _ = control_order(alpha)
    s = (d + 1) / (alpha * (d + 1) - 1)
    return min(1 - sigma, 2 * max(0, beta - lam * s)) / d


def rate(alpha=1, beta=inf, lam=0, sigma=0):
    """Return the maximum and a maximising order. Use inf for exact synthesis."""
    alpha, d = control_order(alpha)
    beta = inf if beta == inf else rational(beta)
    lam, sigma = rational(lam), rational(sigma)
    if not (0 < alpha <= 1 and 0 <= sigma <= 1 and lam >= 0 and beta >= 0):
        raise ValueError('require alpha in (0,1], sigma in [0,1], lambda,beta >= 0')
    if beta == inf:
        return (1 - sigma) / d, d
    if lam >= alpha * beta or sigma == 1:
        return 0., d
    # The numerator never exceeds this bound, even for arbitrarily large d.
    bound = min(1 - sigma, 2 * (beta - lam/alpha))
    # Before this point the accuracy term vanishes.
    d = max(d, floor(beta / (alpha * beta - lam)))
    best, order = 0., d
    while d * best <= bound:
        value = term(alpha, beta, lam, sigma, d)
        if value > best:
            best, order = value, d
        d += 1
    return best, order


def gate_rates(alpha=1, beta=inf, lam=0, tau=0):
    """Lower and upper limiting CNOT exponents for t/m -> tau."""
    alpha, _ = control_order(alpha)
    tau = rational(tau)
    if tau < 0:
        raise ValueError('tau must be nonnegative')
    lower = rate(alpha, beta, lam, min(tau,1))[0]
    upper = rate(alpha, beta, lam, min(tau/8,1))[0]
    if alpha > 1/2 and beta == inf:
        lower = max(lower, 1 - (log2(3)/2)*tau)
    return lower, upper


def costs(m):
    """Exact counts of the three fixed programs on the conditional phase."""
    if not isinstance(m, int) or m < 2:
        raise ValueError("require an integer register size m >= 2")

    def gray(r):
        return 2**r if r else 0  # An unconditional leaf has no CNOTs.

    p = m - 1
    split = 2*(gray(p//2) + gray(p-p//2))
    if p <= 3:
        fixed = 2*gray(p)  # Test and inverse, before the linear recursion applies.
    else:
        j = (p - 4)//2
        r = p - 2 - 2*j
        fixed = 2*(6 + 24*j + 2**(r+1))
    return gray(p), split, fixed


def plots():
    path = Path(__file__).resolve().parents[1] / 'figures'
    rows = [(m, *costs(m)) for m in range(6,25,2)]
    with (path/'counts.csv').open('w',newline='') as f:
        out = csv.writer(f)
        out.writerow(('m','linear_angles','square_root_angles','fixed_control_test'))
        out.writerows(rows)
    with (path/'points.tex').open('w') as f:
        for index,name in enumerate(('regular','two','fixed'),1):
            pairs = [(r[0], log2(r[index])) for r in rows]
            line = ''.join(f'({x},{y:.6f})' for x,y in pairs)
            marks = ','.join(f'{x}/{y:.6f}' for x,y in pairs)
            print(r'\def' + '\\' + name + 'line{' + line + '}',file=f)
            print(r'\def' + '\\' + name + 'points{' + marks + '}',file=f)

    with (path/'phase.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(('alpha','sigma','rate','order'))
        for i in range(1,101):
            for j in range(101):
                alpha=Fraction(i,100)
                sigma=Fraction(j,100)
                value,order=rate(alpha,sigma=sigma)
                assert order==100//i and value==(1-sigma)/order
                out.writerow((float(alpha),float(sigma),float(value),order))
    print('Exact scaling diagram: 10100 values checked with rational arithmetic.')
    lines = []
    with (path/'sensitivity.csv').open('w',newline='') as f:
        out = csv.writer(f)
        out.writerow(('lambda','rate','order','d1','d2','d3','d4'))
        for i in range(401):
            x = Fraction(i,1000)
            beta = Fraction(2,5)
            val, d = rate(Fraction(1), beta, x, Fraction(0))
            terms = [term(Fraction(1),beta,x,Fraction(0),j) for j in range(1,5)]
            assert val >= max(terms)
            out.writerow((float(x),float(val),d,*(float(t) for t in terms)))
            lines.append(f'({float(x):.3f},{float(val):.7f})')
    with (path/'envelope.tex').open('w') as f:
        print(r'\def\envelope{',file=f)
        for start in range(0,len(lines),8):
            print(''.join(lines[start:start+8]),file=f)
        print('}',file=f)
    with (path/'budgets.csv').open('w',newline='') as f:
        out = csv.writer(f)
        out.writerow(('tau','exact_lower','exact_upper','finite_lower','finite_upper'))
        for i in range(801):
            tau = Fraction(i,100)
            exact = gate_rates(tau=tau)
            finite = gate_rates(Fraction(1), Fraction(2,5), Fraction(9,50), tau)
            assert all(0 <= lo <= hi <= 1 for lo,hi in (exact,finite))
            assert (finite[0] == finite[1]) == (tau<=Fraction(74,100) or tau==8)
            out.writerow([float(x) for x in (tau,*exact,*finite)])
    print('Gate budgets: exact and finite intervals checked at 801 points.')
    assert costs(20) == (524288,3072,380)
    assert abs(rate(1,.4,.18)[0]-.13) < 1e-12
    print('Figure 1, m=20:', *costs(20))
    print('Figure 3, beta=0.4, lambda=0.18: exponent 0.13, d=2')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--alpha',type=Fraction,default=Fraction(1))
    ap.add_argument('--beta',type=Fraction,default=inf,help='omit for exact synthesis')
    ap.add_argument('--lam',type=Fraction,default=Fraction(0))
    budget = ap.add_mutually_exclusive_group()
    budget.add_argument('--sigma',type=Fraction,default=Fraction(0))
    budget.add_argument('--tau',type=Fraction,help='gate count at zero divided by qubits')
    ap.add_argument('--plots',action='store_true')
    args=ap.parse_args()
    if args.plots:
        plots()
    elif args.tau is not None:
        lo,hi = gate_rates(args.alpha,args.beta,args.lam,args.tau)
        print(f'CNOT exponent between {float(lo):.10g} and {float(hi):.10g}')
    else:
        value,d = rate(args.alpha,args.beta,args.lam,args.sigma)
        print(f'CNOT exponent {float(value):.10g}, order {d}')
