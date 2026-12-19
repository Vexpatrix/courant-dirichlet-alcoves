"""Alcove spectra and character computation by multiplying orbit sums by a denominator."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement as multisets,product,permutations
from math import factorial,prod,isqrt,lcm
from collections import Counter,defaultdict
from functools import cache
from flint import arb,ctx
ctx.prec=112
pi=arb.pi()
def ball(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def high(x):
    v=float(x.upper())
    if not arb(v)>=x: v=__import__('math').nextafter(v,float('inf'))
    assert arb(v)>=x
    return v
def sq(v):return sum(i*i for i in v)
def add(u,v,s=1):return tuple(i+s*j for i,j in zip(u,v,strict=True))
def dot(u,v):return sum(i*j for i,j in zip(u,v,strict=True))
def roots(t):
    r=int(t[1]); n=r+(t[0]=='A')
    e=[tuple(int(i==j) for i in range(n)) for j in range(n)]
    a=[add(i,j,-1) for i,j in zip(e,e[1:])]
    if t[0]=='F':return a[1:]+[e[3],(1,-1,-1,-1)]
    if t[0]=='D':return a+[add(e[-2],e[-1])]
    if t[0]=='A':return a
    return a+[e[-1]]
def bounce(x,a):
    q,r=divmod(2*dot(a,x),sq(a))
    assert not r
    return add(x,a,-q)
@cache
def orbit(t,x):
    seen={x}; todo=[x]; R=roots(t)
    while todo:
        y=todo.pop()
        for a in R:
            z=bounce(y,a)
            if z not in seen:seen.add(z);todo.append(z)
    return sorted(seen)
def fold(t,x):
    s=1; R=roots(t)
    while True:
        for a in R:
            p=dot(x,a)
            if p==0:return x,0
            if p<0:x=bounce(x,a);s=-s;break
        else:return x,s
@cache
def char(t,x,rho):
    m=add(x,rho,-1)
    out=Counter(orbit(t,m)); deficit=Counter({x:1})
    for y in out:
        z,s=fold(t,add(y,rho))
        if s:deficit[z]-=s
    for z,k in deficit.items():
        if k:
            assert sq(z)<sq(x)
            for y,h in char(t,z,rho).items():out[y]+=k*h
    assert min(out.values())>=0
    return +out
def spec(t,top):
    r=int(t[1]); typ=t[0];L=defaultdict(list)
    if typ=='A':
        n=r+1
        for a in combinations(range(1,isqrt(2*top)+1),r):
            x=tuple(n*i-sum(a) for i in (*reversed(a),0))
            if sq(x)<=top*n*n:L[Q(sq(x),n*n)].append(x)
    else:
        for b in ([0] if typ=='C' else [0,1]):
            for a in combinations(range(b,isqrt(4*top)+1,2),r):
                if sq(a)>4*top:continue
                for h in ([1,-1] if a[0] and typ=='D' else [1]):
                    x=(*reversed(a[1:]),h*a[0])
                    if min(dot(x,v) for v in roots(t))>0:L[Q(sq(x),4)].append(x)
    return dict(sorted(L.items()))
j=arb('3.8317059702075123156')
assert j.bessel_j(1)>0 and (j+arb('1e-19')).bessel_j(1)<0
def ratio(t,c):
    r=int(t[1])
    V=(arb(r+1).sqrt()/factorial(r+1) if t[0]=='A' else
       arb(1)/576 if t[0]=='F' else arb(dict(B=2,D=4,C=1)[t[0]])/(2**r*factorial(r)))
    return V*(6*ball(c)*ball(c).sqrt()/pi if r==3 else 32*pi**2*ball(c)**2/j**4)
def candidates(t):
    top=dict(A4=146,B4=307,C4=438,D4=205,F4=569).get(t,400)
    L=spec(t,top); c0=min(L);rho=L[c0][0];n=1
    r=int(t[1]); w=pi**(r/arb(2))/(1+arb(r)/2).gamma()
    assert w**2*(pi if r==3 else j)**r*(1-(ball(c0)/top).sqrt())**r>(2*pi)**r
    for c,a in L.items():
        R=ratio(t,c)
        if R>=n or n<3:yield c,n,R,a,rho
        else:assert R<n
        n+=len(a)
def d_basis(c,weights,fs):
    out=[None]*6
    def tags(x):
        a,b,k,d=add(x,(6,4,2,0),-1)
        assert b==k
        return ((a-b)//2,(k+d)//2,(k-d)//2)
    tags0=[tags(x) for x in weights]
    for i in range(3):
        inds=[h for h,l in enumerate(tags0) if l[i]==(1 if c==39 else 0)]
        u,v=sorted(inds,key=lambda h:-tags0[h][(i+1)%3])
        out[i]=fs[u]+fs[v]
        out[i+3]={x:6*(fs[u][x]-fs[v][x]) for x in fs[u].keys()|fs[v].keys()}
    assert [sum(y*y for y in f.values()) for f in out]==[4*(640 if c==39 else 2752)]*3+[144*(16 if c==39 else 80)]*3
    return out
# A mode is a dictionary of integer frequencies and a flag (0 cosine,1 sine).
def series(t,c,a,rho):
    fs=[char(t,x,rho) for x in a]
    if t=='D4' and len(a)==6:fs=d_basis(c,a,fs)
    r=int(t[1]);den=2 if t[0]!='A' else r+1
    if t=='F4':den=2
    modes=[]
    for f in fs:
        g={tuple(-i for i in x):v for x,v in f.items()}
        if g!=f and min(g)<min(f): continue
        for s in range(1+(g!=f)):
            out=Counter()
            for x,k in f.items():
                y=x[:r]
                z=tuple(-i for i in y)
                out[max(y,z)]+=(-1 if s and z>y else 1)*k
            modes.append((s,{x:k for x,k in out.items() if k}))
    assert len(modes)==len(a),(t,c)
    # phases are 2 pi * x.t / den on ordered unit grid
    if t[0] in 'BCD':den=4
    return den,modes
