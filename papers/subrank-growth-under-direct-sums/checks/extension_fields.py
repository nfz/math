"""Independent checks of the displayed shifted-row rank over two extension fields."""
from itertools import product
from random import Random
import json
def field(p):
    u,v=(1,1) if p==2 else (0,2)
    assert all((j**3-u*j-v)%p for j in range(p))
    q=p**3
    def vec(a):
        return a%p,(a//p)%p,a//p**2
    def elt(a,b,c):
        return a%p+p*(b%p)+p*p*(c%p)
    def times(x,y):
        a,b,c=vec(x)
        d,e,f=vec(y)
        k,l=b*f+c*e,c*f
        return elt(a*d+v*k,a*e+b*d+u*k+v*l,a*f+b*e+c*d+u*l)
    mul=[[times(i,j) for j in range(q)] for i in range(q)]
    inv=[0]+[row.index(1) for row in mul[1:]]
    sub=[[elt(*(a-b for a,b in zip(vec(i),vec(j)))) for j in range(q)] for i in range(q)]
    def rank(M):
        r=0
        for col in range(len(M[0])):
            i=next((i for i in range(r,len(M)) if M[i][col]),None)
            if i is None:continue
            M[r],M[i]=M[i],M[r]
            for j in range(r+1,len(M)):
                if not M[j][col]:continue
                scale=mul[M[j][col]][inv[M[r][col]]]
                M[j]=[sub[a][mul[scale][b]] for a,b in zip(M[j],M[r])]
            r+=1
            if r==len(M):break
        return r
    return rank
def shifted(z,w):
    return [[0]*i+list(z)+[0]*(w-1-i) for i in range(w)]
def test(w,z,rank):
    s=2*w-1
    x,y=z[:s],z[s:]
    M=[a+b for a,b in zip(shifted(y,w),shifted(x,w))]
    M.extend([[0]*i+[x[i]]+[0]*(2*s+w-2-i) for i in range(s)])
    assert rank(M)==sum(a!=0 for a in x)+w*int(any(z))
rng=Random(1227)
results=[]
for p in (2,7):
    rank=field(p)
    for w in (1,2,3,5):
        q=p**3
        exhaustive=(p==2 and w<=2) or (p==7 and w==1)
        size=3*w-1
        if exhaustive:
            inputs=product(range(q),repeat=size)
        else:
            inputs=[[rng.randrange(q) if rng.randrange(2) else 0 for _ in range(size)] for _ in range(3000)]
            inputs += [[0]*(2*w-1)+[rng.randrange(q) for _ in range(w)] for i in range(1000)]
        for n,z in enumerate(inputs,1):test(w,z,rank)
        results.append(dict(q=q,w=w,exhaustive=exhaustive,count=n))
print(json.dumps(dict(total=sum(t['count'] for t in results),results=results),indent=2))
