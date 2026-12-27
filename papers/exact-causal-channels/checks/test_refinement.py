"""Check the extension, the weight schedule and the new manuscript entries."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
import re

ROOT = Path(__file__).resolve().parents[1]
ref = run_path(str(ROOT / 'checks' / 'refinement.py'))
check = ref['check']
D, T, stages = ref['D'], ref['T'], ref['STAGES']


def probability(x, y):
    result = Q(1)
    for request, bit in zip(x, y):
        result *= Q(1, 2) if request else Q(1+2*bit, 4)
    return result


def output(policy, x):
    return tuple(policy[x[:j+1]] for j in range(len(x)))


def extension():
    # A policy has one output bit for each nonempty input prefix.
    atoms = [(Q(1), {})]
    equations = 0
    for n in range(5):
        groups = {}
        for mass, policy in atoms:
            h = output(policy, (0,)*n)
            groups.setdefault(h, []).append((mass, policy))
        new = []
        words = list(product((0,1), repeat=n+1))
        for h, group in groups.items():
            q = probability((0,)*n, h)
            need = q/4
            splits = 0
            for mass, policy in group:
                piece = min(need, mass/2)
                need -= piece
                if 0 < piece < mass/2:
                    check(mass <= min(q, Q(1, 2**n)), 'split charge')
                    splits += 1
                for p, bit, last in ((piece,0,0), (mass/2-piece,0,1), (mass/2,1,1)):
                    if not p:
                        continue
                    updated = {}
                    for x in words:
                        k = x.index(1) if 1 in x else n
                        y = (output(policy, x[:k]+x[k+1:]) if 1 in x
                             else output(policy, x[:n]))
                        y = y[:k]+((bit if 1 in x else last),)+y[k:]
                        for t, response in enumerate(y, 1):
                            check(updated.setdefault(x[:t], response) == response, 'causality')
                    new.append((p, updated))
            check(need == 0 and splits <= 1, 'one cut per history')
        atoms = new
        for x in words:
            obtained = dict.fromkeys(words, Q(0))
            for mass, policy in atoms:
                obtained[output(policy, x)] += mass
            for y in words:
                check(obtained[y] == probability(x,y), 'extension product')
                equations += 1
    check(Q(966,1000)**512/(2*(1-Q(966,1000))) < Q(3,10**7), 'series remainder')
    print('First-fair extension: verified', equations, 'labeled probabilities through n=5.')


def sums():
    # Independent representation check. Once D consecutive Boolean entries
    # agree with their shifts by i, the same coin recurrence propagates
    # agreement indefinitely. Recompute the stopping values using that table.
    powers = [3**j for j in range(T+1)]
    for a,i in enumerate(stages, 1):
        coins = stages[:a]
        tab = [True]
        run = 0
        while run < D:
            j = len(tab)
            tab.append(any(j >= c and tab[j-c] for c in coins))
            run = run+1 if j >= i and tab[j] == tab[j-i] else 0
        b = len(tab)-i
        parts = []
        start = 0
        for j in range(len(tab)):
            start = max(start,j-i+1)
            while not tab[start]:
                start += 1
            parts.append(j-start)
        fn = ref['residual'](coins)
        check(all(fn(j) == v for j,v in enumerate(parts)), 'representability')
        # Complementary price recursion. A stop must have removed at
        # least (p - e_j(p))/D. Minimize this mass rather than the residue.
        vals = [max(0, D*p-i*2**T) for p in powers]
        for k in range(T-1,-1,-1):
            def paid(v):
                p = D*v >> k
                rem = parts[p if p < b else b+(p-b)%i]
                return (p-rem) << (2*T-k)
            vals = [min(x+y, paid(v)) for x,y,v in zip(vals,vals[1:],powers)]
        estimate = 1-Q(vals[0], D*4**T)
        check(estimate == ref['stage_bound'](coins,powers), 'complementary stopping values')
        if a in (3,4):
            check(estimate == (Q(1,2) if a == 3 else Q(3,8)), 'exact example')
    print('All 24 stage bounds match independent coin and minimum-cost recursions.')


def replay():
    for n in range(1,6):
        words = list(product((0,1),repeat=n))
        K = 2**n
        leaves = {(x,y): [D*K*probability(x,y)] for x in words for y in words}

        def plan(x=(),y=()):
            if len(x) == n:
                leaf = leaves[x,y]
                return leaf[0], [leaf]
            a,b = [max((plan(x+(i,), y+(j,)) for j in (0,1)), key=lambda z:z[0])
                   for i in (0,1)]
            return min(a[0],b[0]),a[1]+b[1]

        budget = K*D
        scheduled = []
        cap, cells = plan()
        for i in stages:
            while cap >= i:
                for leaf in cells:
                    leaf[0] -= i
                scheduled.append(i)
                budget -= i
                cap,cells = plan()
        greedy = []
        while budget:
            check(0 < cap <= budget, 'greedy completion')
            greedy.append(int(cap))
            for leaf in cells:
                leaf[0] -= cap
            budget -= cap
            cap,cells = plan()
        check(all(v == [0] for v in leaves.values()), 'all scheduled leaves exhausted')
        print(f'n={n}: {len(scheduled)} scheduled, {len(greedy)} greedy, {len(leaves)} leaves')
        if n == 3:
            print('Three-use weights over 4096:', scheduled, greedy)


def logs():
    f = ref['log_fixed']
    for k in range(1,65):
        x = Q(64+k,64)
        lo, hi = ref['basic']['ln_bounds'](x)
        a, b = f(x)
        check(a <= ref['A']*lo <= ref['A']*hi <= b, 'fixed logarithm')
    print('64 integer logarithm intervals contain the independent rational bounds.')


def manuscript():
    text = (ROOT/'main.tex').read_text(encoding='utf-8')
    tex = re.sub(r'\s+', '', re.sub(r'(?m)(?<!\\)%.*$', '', text))
    for expr in (r'\label{eq:previous}1.079001378237\lec_*<1.217259705159.',
                 r'\frac{\rho^n}{2(1-\rho)}.\label{eq:modulus}',
                 r'(K_w-g(w-dx))/d,&b<x\le1.',
                 r'\left\lfloor P_{180}(1)/4^{180}\right\rfloor=12308520063',
                 'G(27/16)=15542281140', 'G(243/64)=10367968581',
                 r'\frac{1066692858174+12308520063}{10^{12}}=1.079001378237',
                 r'\lfloor10^{12}B_{24}\rfloor=24475425219',
                 r'1.217259705158<U<1.217259705159',
                 r'(2^k e_j(p)+r)4^{T-k}'):
        check(tex.count(expr.replace(' ','')) == 1, 'printed expression '+expr)
    check(','.join(map(str,stages)) in tex.replace(r'\\',''), 'printed stage order')
    print('Printed series bound, potential, stage order and interval checked.')


if __name__ == '__main__':
    ref['lower']()
    ref['upper']()
    extension()
    sums()
    replay()
    logs()
    manuscript()
