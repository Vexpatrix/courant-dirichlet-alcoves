"""Rational volume by coning nonincident facets to the first vertex."""
from roots import *
import numpy as np
import sympy as sp
@cache
def vertices(planes):
    rows=sp.Matrix(planes)
    a=rows[:,:4]
    if a.det()==0:return None
    return tuple(map(Q,a.inv()*rows[:,4]))
@cache
def clip(eq1,eq2,k,h):
    P=[(*e,v) for e,v in [([int(j==i)*s for j in range(4)],int(s>0)) for i in range(4) for s in (-1,1)]]
    if eq1:P.append((0,-1,1,0,0))
    if eq2:P.append((0,0,-1,1,0))
    if k<3:P.append((-1,1,1,1,k))
    if h<2:P.append((1,1,0,0,h))
    V=sorted({x for b in combinations(P,4) if (x:=vertices(b)) is not None and all(dot(p[:4],x)<=p[4] for p in P)})
    def fan(S,d):
        if not S:return
        v=min(S)
        if not d:
            assert len(S)==1
            yield [v]
            return
        done=set()
        for p in P:
            I=frozenset(x for x in S if dot(p[:4],x)==p[4])
            if v in I or len(I)<d or I in done:continue
            done.add(I)
            a=min(I)
            if sp.Matrix([add(x,a,-1) for x in I]).rank()!=d-1:continue
            for T in fan(I,d-1):yield [v]+T
    return sum(Q(abs(sp.Matrix([add(x,v,-1) for x in T]).det()),24) for v,*T in fan(V,4))
def cart(m):
    rows=[];values=[]
    for d,c,b in multisets(range(m//2+1),3):
        for a in range(b+c+d,m-b):
            v=clip(b==c,c==d,min(3,a-b-c-d),min(2,m-b-a))
            if v:
                rows.append((a,b,c,d));values.append(v)
    scale=lcm(*(v.denominator for v in set(values)))
    w=np.array([int(scale*v) for v in values],dtype=np.int32)
    assert int(w.sum())*576==scale*m**4
    return np.array(rows,np.int32),w
