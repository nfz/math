"""Independent checks for the rank-one basis lemma in four.tex on 2x=1 and x^2=1 as controls."""
from itertools import product
import json

def rank(vecs,p):
    piv={}
    for v in vecs:
        v=list(v)
        for j in range(len(v)):
            if v[j]==0: continue
            if j not in piv:
                k=pow(v[j],-1,p)
                piv[j]=[(x*k)%p for x in v]
                break
            v=[(a-v[j]*b)%p for a,b in zip(v,piv[j])]
    return len(piv)

def test(p,add):
    # x1=x2, x1+x2=x3 (control x1*x2=x3), x3=1
    fs=[{(i,0):1,(0,i):-1} for i in (1,2,3)]
    fs.extend([{(1,0):1,(0,2):-1},{(1,0):1,(2,0):1,(0,3):-1} if add else {(1,2):1,(0,3):-1},{(3,0):1}])
    n=4+2*len(fs)
    uv=[4+2*i for i in range(len(fs))]
    wz=[i+1 for i in uv]
    def unit(R,C):
        return [int(i in R and j in C) for i,j in product(range(n),repeat=2)]
    def acceptable(M,affine):
        if M[0]!=affine:return False
        for i,f in enumerate(fs):
            u,w=uv[i],wz[i]
            if M[u] or M[n*w]:return False
            v=sum(M[n*a+b]*s for (a,b),s in f.items())-M[n*u+u]+M[n*w+w]
            if (v-affine*int(i==len(fs)-1))%p:return False
        return True
    base=unit([0],[0])
    base[-1]=1
    assert acceptable(base,1)
    cols=[]
    for i,j in product(range(4),repeat=2):
        if i+j==0:continue
        sel=[uv[t] if f[i,j]>0 else wz[t] for t,f in enumerate(fs) if (i,j) in f]
        cols.append(unit([i]+sel,[j]+sel))
    for u,w in zip(uv,wz):
        cols.append(unit([u,w],[u,w]))
    for i,j in product(range(n),repeat=2):
        if max(i,j)<4 or (i==0 and j in uv) or (j==0 and i in wz) or i==j:continue
        cols.append(unit([i],[j]))
    assert all(acceptable(c,0) and rank([c[i:i+n] for i in range(0,n*n,n)],p)==1 for c in cols)
    dim=rank([base]+cols,p)
    assert dim==1+len(cols)==n*n-3*len(fs)
    # Every normalized rank-one completion has an original rectangle;
    # its correction products vanish, so enumerating those rectangles suffices.
    witnesses=[]
    for a in product(range(p),repeat=6):
        left=(1,)+a[:3]
        right=(1,)+a[3:]
        arr=[0]*(n*n)
        for i,j in product(range(4),repeat=2):arr[n*i+j]=left[i]*right[j]%p
        if acceptable(arr,1):
            assert rank([arr]+cols,p)==dim
            witnesses.append(a[0])
    assert sorted(witnesses)==[x for x in range(p) if ((2*x if add else x*x)-1)%p==0]
    return dict(p=p,test='2x=1' if add else 'x^2=1',dimension=dim,examined=p**6,solutions=witnesses)
print(json.dumps([test(p,add) for p in [2,3,5] for add in (True,False)],indent=2))
