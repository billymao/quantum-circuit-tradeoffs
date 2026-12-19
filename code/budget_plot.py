"""Generate both panels of the actual non-Clifford budget figure."""
from pathlib import Path
from math import log2
from csv import writer
from tradeoff import Circuit
from spectrum import lower
from resources import gate_rates


def main():
    directory=Path(__file__).resolve().parents[1]/'figures'
    hist={-1:1,0:2**20-2,1:1}
    packed=[Circuit(20,budget=b) for b in [0,6,32,48,64,80,96,112,128]]
    bounds=[max(19,lower(hist,budget=t)) for t in range(129)]
    assert bounds[0]==524268 and bounds[6]==60493  # Spectral bound.
    # Exact original-basis corollary for H_* only. A single non-Clifford
    # among Cliffords cannot close to identity, so t=1 adds no circuits.
    bounds[0] = bounds[1] = 2**19
    assert bounds[0] == packed[0].cnot_count
    assert min(c.cnot_count for c in packed)==452
    assert all(bounds[c.t0]<=c.cnot_count for c in packed)
    with (directory/'finite_budgets.csv').open('w',newline='') as f:
        out=writer(f)
        out.writerow(('budget','necessary','construction_at_budget','best_so_far'))
        for t,bound in enumerate(bounds):
            point=next((c.cnot_count for c in packed if c.t0==t),'')
            out.writerow((t,bound,point,min(c.cnot_count for c in packed if c.t0<=t)))
    def coords(rows):
        # Python 3.10 and 3.11 lack fixed-point formatting for Fraction.
        return ''.join(f'({float(a):.8f},{float(b):.8f})' for a,b in rows)
    # Represent integer budgets by a right-continuous staircase.
    def stairs(points):
        steps=[]
        for x,y in points:
            if steps:
                steps.append((x,steps[-1][1]))
            steps.append((x,log2(y)))
        return coords(steps)
    upper=[(c.t0,c.cnot_count) for c in packed]
    line=[(t,min(b for u,b in upper if u<=t)) for t,k in upper]
    with (directory/'budget_points.tex').open('w') as f:
        for name,points in [('necessary',list(enumerate(bounds[:26]))+[(128,bounds[128])]),
                            ('feasible',line)]:
            print(r'\def'+'\\'+name+'{'+stairs(points)+'}',file=f)
        print(r'\def\candidates{'+','.join(f'{x}/{log2(y):.8f}' for x,y in upper)+'}',file=f)
        threshold=2/log2(3)
        cuts=[0,threshold,8]
        for name,index in [('loweredge',0),('upperedge',1)]:
            print(r'\def'+'\\'+name+'{'+coords((t,gate_rates(tau=t)[index]) for t in cuts)+'}',file=f)
        print(r'\def\threshold{'+f'{threshold:.8f}'+'}',file=f)
    print('Budget plot, explicit (non-Clifford, CNOT) pairs:',upper)
    print('At 500 CNOTs the necessary budget is',next(i for i,k in enumerate(bounds) if k<=500))


if __name__=='__main__':
    main()
