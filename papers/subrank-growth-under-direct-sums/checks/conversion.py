"""Adversarial checks for Sections 2, 4 and 7. Standard library, Python 3.9+.

All indices below are zero-based. Wedge outputs here are for J=K=0.
The smaller block tests row identification only. The h=1, lambda=3
case uses all dimensions prescribed in the article, before repetition.
"""
from collections import Counter
from itertools import product, combinations
import json


def need(condition, *details):
    if not condition:
        raise AssertionError(details)


def bit_positions(v):
    while v:
        low = v & -v
        yield low.bit_length()-1
        v -= low


def rank(vs):
    basis = {}
    for v in vs:
        while v:
            k = v.bit_length()
            if k not in basis:
                basis[k] = v
                break
            v ^= basis[k]
    return len(basis)


def indexed_spaces(n):
    # Reduced echelon bases, one for each subspace.
    for d in range(n+1):
        for piv in combinations(range(n),d):
            free = [(i,j) for i,k in enumerate(piv)
                    for j in range(k+1,n) if j not in piv]
            for mask in range(1 << len(free)):
                rows = [1 << k for k in piv]
                for i in bit_positions(mask):
                    a,b = free[i]
                    rows[a] |= 1 << b
                yield piv,rows


def output_projection():
    sets = kept = failures = 0
    groups = [0,0,1,1,2,2,3]
    for piv,rows in indexed_spaces(7):
        image = [1 << j for j in range(7)]
        bad = {groups[j] for j in piv}
        for p,r in zip(piv,rows):
            image[p] ^= r
        for r in rows:
            result = 0
            for i in bit_positions(r):
                result ^= image[i]
            need(result == 0, "discarded output not killed")
            failures += int(any(groups[i] not in bad for i in bit_positions(r)))
        for j in range(7):
            if groups[j] not in bad:
                need(image[j] == 1 << j, "retained output changed")
        need(len(bad) <= len(rows))
        sets += 1
        kept += int(len(bad)<4)
    need(failures>0)
    return dict(subspaces=sets,with_survivors=kept,
                surviving_components_if_only_deleting_pivots=failures)


class Block:
    def __init__(self,m,g,L=3):
        self.m,self.g,self.L = m,g,L
        s = self.s = m*L
        r = self.r = g*L
        p = self.p = r+m
        self.ny = m-g
        self.lab = {}
        self.coord = {}
        def val(key):
            if key not in self.lab:
                self.lab[key] = 1 << len(self.lab)
            return self.lab[key]
        for j in range(m):
            for a in range(L):
                self.coord[j*L+a,r+j] = val(('left',j,a))
        for i in range(g):
            for j in range(m):
                for a,b in product(range(L),repeat=2):
                    if i != j:
                        self.coord[j*L+a,i*L+b] = val(('prod',j,a,i,b))
                    elif a != b:
                        self.coord[j*L+a,i*L+b] = val(('ext',i,min(a,b),max(a,b)))
            for t in range(self.ny):
                for b in range(L):
                    self.coord[s+t,i*L+b] = val(('left',i+t,b))
        self.col=[None]*len(self.lab)
        for k,z in self.lab.items():
            self.col[z.bit_length()-1]=k
        self.q = len(self.lab)
        need(self.q == s+g*((m-1)*L*L+L*(L-1)//2))
        self.rows=[[self.coord.get((i,j),0) for i in range(s+self.ny)] for j in range(p)]
        self.first=list(zip(*self.rows))

    def contraction(self,axis,vector):
        rows=self.rows if axis==1 else self.first
        vs=[0]*len(rows[0])
        for j in bit_positions(vector):
            vs=[x^y for x,y in zip(vs,rows[j])]
        return vs


def row_rigidity():
    # m=4, g=3 is an auxiliary model, not a full packing block.
    S=Block(4,3)
    histogram=Counter()
    for row in range(1 << S.p):
        k=rank(S.contraction(1,row)[:S.s])
        histogram[k] += 1
        if row % (1 << S.r):
            need(k>=S.s-1, "low top",row,k)
        else:
            need(k==3*bin(row >> S.r).count('1'),"bottom",row,k)
        need((k==3)==(row in [1 << (S.r+i) for i in range(S.m)]))
    return dict(rows=sum(histogram.values()),rank_histogram=sorted(histogram.items()))


def linear_dependence():
    out={}
    for p in (2,3):
        total=scalar=0
        sample=[]
        for i in range(3):
            a=[0,0,0]
            a[i]=1
            sample.append(tuple(a))
            for j in range(i):
                a[j]=1
                sample.append(tuple(a))
                a[j]=0
        for M in product(range(p),repeat=9):
            good=True
            for x in sample:
                y=tuple(sum(M[3*i+j]*x[j] for j in range(3))%p for i in range(3))
                if any((x[i]*y[j]-x[j]*y[i])%p for i,j in combinations(range(3),2)):
                    good=False
                    break
            exact=all(M[3*i+j]==(M[0] if i==j else 0) for i,j in product(range(3),repeat=2))
            need(good==exact,'scalar rigidity',p,M)
            scalar+=int(good)
            total+=1
        need(scalar==p)
        out[p]=dict(linear_maps=total,scalar=scalar)
    # Losing the condition on simple wedges can increase a kernel.
    # v=e_0. x=e_1 is killed in the quotient by e_0 wedge e_1.
    b=Block(4,3)
    wedge=b.lab[('ext',0,0,1)]
    before=b.contraction(1,1)[:b.s]
    after=[u & ~wedge for u in before]
    need(rank(before)==b.s-1 and rank(after)==b.s-2)
    out['one_simple_wedge']=[rank(before),rank(after)]
    return out


def valid_block():
    b=Block(12,10)
    need((b.s,b.r,b.p,b.q)==(36,30,42,1056))
    # One nonzero vector in each occupied group. For all support
    # subsets and every y, the claimed matrix bound must hold.
    tried=0
    for subset in range(1 << b.m):
        x=sum(1 << (3*j+(j%3)) for j in bit_positions(subset))
        e=bin(subset).count('1')
        for y in range(1 << b.ny):
            u=x+(y << b.s)
            if not u:
                continue
            k=rank(b.contraction(0,u))
            if e>=2:
                need(k==b.r+e,subset,y,k)
            elif e==0:
                need(k==b.r,'shift rank')
            need(2*k>=2*b.p-b.s+3*e,'generic bound',subset,y,k)
            tried+=1
    # Omit 6 singleton rows or 2 top groups at a time.
    choices=0
    for top,omit in [(False,R) for R in combinations(range(b.m),6)]+[
            (True,R) for R in combinations(range(b.g),2)]:
        bottoms=[j for j in range(b.m) if top or j not in omit]
        rows=[j for j in range(b.r) if not top or j//b.L not in omit]
        xs=[j for j in range(b.s) if j % b.L or j//b.L not in bottoms]
        need(len(rows)==len(xs))
        for t,r in enumerate(rows):
            i=r//3
            if i==xs[t]//3:
                swap=next(a for a in range(len(rows)) if rows[a]//3!=i and xs[a]//3!=i)
                xs[t],xs[swap]=xs[swap],xs[t]
        labels=[(3*j,b.r+j) for j in bottoms]+list(zip(xs,rows))
        cols=[b.coord[pair] for pair in labels]
        need(len(set(cols))==b.s and all(b.col[c.bit_length()-1][0]!='ext' for c in cols))
        need(len(set(i for i,_ in labels))==b.s)
        need(len(set(j for _,j in labels))==b.s)
        # Each chosen column comes from a single pair in the full y=0 array.
        choices+=1
    counts=Counter(v for (i,j),v in b.coord.items() if i<b.s)
    need(all(counts[v]==(2 if k[0]=='ext' else 1) for k,v in b.lab.items()))
    return dict(dimensions=(b.s+b.ny,b.p,b.q),group_supports_and_y=tried,
                diagonal_selections=choices)


def leakage():
    # Restrict a full S to F by a map with BOTH y != 0 and top-row
    # contamination of a bottom row. C cancels them with right products.
    b=Block(12,10)
    m=b.m
    maps={v:v for v in b.lab.values()}
    for t in range(2):
        for i in range(b.g):
            for u in range(3):
                col=b.lab['prod',m-1,t,i,u]
                maps[col] ^= b.lab['left',i+t,u]
    for u in range(3):
        maps[b.lab['prod',0,u,1,0]] ^= b.lab['left',0,u]
    need(rank(maps.values())==b.q)
    total=wrong=0
    for x in range(b.s):
        # Precomposition y_t = x_{m,t}, t=0,1.
        z=x-3*(m-1)
        inputs=[x]+([b.s+z] if 0<=z<2 else [])
        for j in range(b.p):
            # xi_1 -> xi_1 + v_{2,1}.
            rows=[j]+([b.r] if j==3 else [])
            actual=raw=0
            for x1,j1 in product(inputs,rows):
                c=b.coord.get((x1,j1),0)
                actual ^= maps.get(c,0)
                raw ^= c
            target=b.coord.get((x,j),0)
            need(actual==target,'nontrivial equality',x,j)
            wrong+=int(raw!=target)
            total+=1
    need(wrong>0)
    # Normalize pairs but allow a common extra direction in every row.
    # After dropping this direction every designated product matches.
    for m in range(2,20):
        row=rank([1 << m]*m)
        first=rank([1 << (m*(m+1)+j) for j in range(m)])
        need((row,first)==(1,m),'shared row error')
    return dict(basis_pairs_checked=total,wrong_without_output_correction=wrong,
                projected_matches_with_wrong_rows=list(range(2,20)))


def higher_split():
    # A dense column map with coefficients other than 0 or 1.
    # Compare sums before the surrounding tensor is applied.
    C=((2,-1), (1,3), (-3,2))
    R=2
    tests=mistakes=0
    for t in range(2,6):
        for j in range(2):
            desired={((l,r),)*t:C[l][j] for l,r in product(range(3),range(R))}
            actual=Counter()
            for l,r in product(range(3),range(R)):
                terms=[((l,r),C[l][j] if z==0 else 1) for z in range(t)]
                coeff=1
                for _,c in terms:
                    coeff*=c
                actual[tuple(i for i,_ in terms)] += coeff
            need(dict(actual)==desired,'synchronized split')
            # Applying the same dense map to each factor produces mixed tuples.
            naive={}
            for labels in product(product(range(3),range(R)),repeat=t):
                c=1
                for l,_ in labels:
                    c*=C[l][j]
                naive[labels]=c
            need(naive!=desired)
            mistakes+=len(set(naive)-set(desired))
            tests+=1
    return dict(dense_columns=tests,spurious_coordinates_under_naive_split=mistakes)


if __name__=='__main__':
    print(json.dumps(dict(valid=valid_block(),auxiliary=row_rigidity(),
        simple=linear_dependence(),left=leakage(),pivots=output_projection(),
        split=higher_split()),indent=2))
