"""Run with python -B verify.py from the directory containing the data."""
if not __debug__:raise RuntimeError("Enable assertions")
import sympy  # Check the F4 clipping dependency before starting any GPU work.
from walk import walk_grid
from grid import *
import sys,json
def charts(t,f,c):
    den,modes=f
    d=len(modes)
    for h in range(d):
        L=[-1.]*d;H=[1.]*d;L[h]=1.
        if t=='D4' and d==3:
            # all triples are permuted transitively by diagram automorphisms
            if h:continue
            if c%2:L=[1.,0.,0.]
        if t.startswith('B'):
            par=[]
            for s,g in modes:
                z={j%2 for x in g for j in x}
                assert len(z)==1
                par.append(z.pop())
            if len(set(par))>1:L[par.index(1-par[h])]=0.
        yield L,H
def skip(t,f,L,H):
    if t=='A4':
        for j,(s,g) in enumerate(f[1]):
            if s and next(iter(g))[0]%5:
                assert all(x[0]%5 for x in g)
                return 3*max(0,L[j],-H[j])>max(abs(L[j-1]),abs(H[j-1]))
    return False

boxes=json.loads(Path('boxes.json').read_text())
from six import load as proposals,run as verify_six
def triality():
    for c,n,r,A,rho in candidates('D4'):
        if len(A)==1:continue
        assert len(A) in (3,6)
        tags=[]
        for x in A:
            a,b,k,d=add(x,rho,-1)
            assert all(i%2==0 for i in (a-b,b-k,k-d,k+d))
            tags.append(((b-k)//2,((a-b)//2,(k+d)//2,(k-d)//2)))
        h,q=tags[0]
        assert set(tags)=={(h,p) for p in permutations(q)}
        if len(A)==6:assert h==0 and sorted(q)==[0,1,2 if c==39 else 3]
        if c%2 or c==51:
            assert {((p[0]+p[2])%2,(p[1]+p[2])%2) for _,p in tags}=={(0,1),(1,0),(1,1)}
    print('D4 diagram and charges checked')
def alternant(t,v):
    d={v:1};pending=[v]
    while pending:
        x=pending.pop()
        for a in roots(t):
            w=bounce(x,a)
            if w not in d:d[w]=-d[x];pending.append(w)
            assert d[w]==-d[x]
    return d
def exceptional():
    for c in [39,51]:
        f=alternant('F4',spec('F4',51)[Q(c)][0])
        assert len(f)==1152
        for t in ['B4','D4']:
            S=spec(t,51)[Q(c)]
            assert sum(len(orbit(t,v)) for v in S)==len(f)
            for x in S:
                assert all(f[y]==h*f[x] for y,h in alternant(t,x).items())
            print(t,c,[(x,f[x]) for x in S])
        rho=(6,4,2,0)
        W=d_basis(c,S,[char(t,x,rho) for x in S])[3:]
        g=Counter()
        for x in S:
            for y,v in char(t,x,rho).items():g[y]+=f[x]*v
        assert any(all(sum(u.get(x,0) for u in W)==6*h*g[x] for x in set(g).union(*W)) for h in [-1,1])
        if c==39:
            H=Counter()
            for signs in product((-1,1),repeat=4):
                for j in range(4):
                    for h in (-1,1):
                        x=tuple(2*s+2*h*(k==j) for k,s in enumerate(signs))
                        H[x]+=6*prod(signs)
            assert any(all(W[0].get(x,0)==h*H[x] for x in set(H)|set(W[0])) for h in [-1,1])
            print('W1 factorization checked')
rows=[]
def report(t,c,n,d,b,method,k=0):
    assert 0<b<=n,(t,c,n,d,b,method)
    rows.append([t,str(c),n,d,b,'yes' if b==n else 'no',method,k])
def tiles(t,c,n,f,R,tor=0,price=0):
    key=f"{t}_{c}"
    walk,rec=boxes.pop(key)
    assert rec and all(0<b<n and m>1 for m,L,H,b in rec)
    d=len(f[1])
    tree={(tuple(L),tuple(H)) for m,L,H,b in rec}
    assert len(tree)==len(rec)
    def descend(L,H,h=0):
        if skip(t,f,L,H):return
        z=tuple(L),tuple(H)
        if z in tree:tree.remove(z);return
        j=max(range(d),key=lambda j:H[j]-L[j])
        assert H[j]>L[j] and h<100,(key,L,H)
        U=H.copy();V=L.copy();U[j]=V[j]=(L[j]+H[j])/2
        assert Q(U[j])==(Q(L[j])+Q(H[j]))/2
        descend(L,U,h+1);descend(V,H,h+1)
    for L,H in charts(t,f,c):descend(L,H)
    assert not tree,key
    worst=0
    for mesh in sorted({r[0] for r in rec}):
        if walk:cb=walk_grid(t,c,f,R,tor,mesh,n)
        else:
            g=Grid(t,R,f,mesh,3 if t=='F4' else 2)
            g.price=price
            if tor:g.torus=tor
            cb=lambda L,H:g.basic(L,H,True)
        for m,L,H,b in rec:
            if m==mesh:
                v=cb(L,H)
                assert 0<v<n,(key,m,L,H,v)
                worst=max(worst,v)
        if not walk:del g
        del cb
    report(t,c,n,d,worst,'walk' if walk else 'volume',len(rec))
def main():
    triality()
    exceptional()
    for t in 'A3 B3 C3 A4 B4 C4 D4 F4'.split():
        for c,n,R,A,rho in candidates(t):
            if n<=2:report(t,c,n,len(A),n,'Courant')
            elif t=='D4' and len(A)==6:
                verify_six(int(c))
                q=proposals(int(c))
                v=[b['bound'] for r in q.values() for _,l,h,b in r]
                assert max(v)<n
                report(t,c,n,6,max(v),'six.py products',len(v))
            else:
                tiles(t,c,n,series(t,c,A,rho),R,Q(100*high(R)))
    assert not boxes
    assert len(set((r[0],r[1]) for r in rows))==len(rows)
    rows.sort(key=lambda r:(r[0],r[2]))
    for t,k in Counter(r[0] for r in rows).items():
        a=[r for r in rows if r[0]==t]
        print(t,k,sum(r[-1] for r in a),[(r[1],r[2]) for r in a if r[5]=='yes'])
    print('total',len(rows),sum(r[-1] for r in rows))
    assert len(rows)==189 and sum(r[-1] for r in rows)==13485
    if '--list' in sys.argv:
        for row in rows:print(*row)
if __name__=='__main__':main()
