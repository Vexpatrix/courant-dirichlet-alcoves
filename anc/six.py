from grid import *
import json,time
def load(c):
    data=json.loads(Path(f'd4-{c}.json').read_text())
    boxes={int(m):[(k,l,u,{'bound':b}) for k,l,u,b in q] for m,q in data.items()}
    return partition(boxes)
def partition(boxes):
    for rows in boxes.values():
        for k,l,u,_ in rows:
            assert k in (0,3) and len(l)==len(u)==5
            assert all(-1<=a<b<=1 and Q(a).denominator<=2**30 and Q(b).denominator<=2**30 for a,b in zip(l,u))
    def check(L,H,boxes):
        if L[1]>=H[0]:return
        assert boxes,(L,H)
        if any(all(a<=b and d<=e for a,b,d,e in zip(l,L,H,u)) for l,u in boxes):return
        for j in range(5):
            mid=(L[j]+H[j])/2
            if all(a[j]>=mid or b[j]<=mid for a,b in boxes):
                a=L.copy();b=H.copy();a[j]=b[j]=mid
                check(L,b,[(x,y) for x,y in boxes if y[j]<=mid])
                check(a,H,[(x,y) for x,y in boxes if x[j]>=mid])
                return
        raise AssertionError((L,H))
    for h in (0,3):
        allb=[(l,u) for q in boxes.values() for k,l,u,x in q if k==h]
        buckets=defaultdict(list)
        for l,u in allb:
            if h:l,u=l[3:]+l[:3],u[3:]+u[:3]
            buckets[tuple(int(v*2//1) for v in l)].append((l,u))
        for key in product(range(2),range(2),*([range(-2,2)]*3)):
            check([v/2 for v in key],[(v+1)/2 for v in key],buckets[key])
    return boxes
def run(c):
    boxes=load(c)
    _,n,R,a,rho=next(z for z in candidates("D4") if z[0]==c)
    f=series('D4',c,a,rho)
    for m,q in boxes.items():
        t=time.time()
        g=Grid('D4',R,f,m)
        if c in (39,51):
            # Recover the absolute sixth moment before cosine and sine products are combined.
            for idx,(_,F) in enumerate(f[1]):
                P=Counter();S=Counter()
                for w,b0 in F.items():
                    u=tuple(map(abs,w))
                    P[u]+=b0
                    if all(w):S[u]+=(-1)**(sum(v<0 for v in w)%2)*b0
                g.tails[idx]=(pi**2/(32*m*m))**3*sum((abs(P[u])+abs(S[u]))*sq(u)**3 for u in P)
        print(c,m,len(q),'grid',time.time()-t,flush=True)
        dif=0;worse=0;bad=[];worst=0
        for i,(k,l,u,x) in enumerate(q):
            def triple(l):
                return (1.,*l) if k==0 else (*l[:3],1.,*l[3:])
            b=g.basic(triple(l),triple(u))
            worst=max(b,worst)
            if b!=x['bound']:dif+=1
            if b>x['bound']:worse+=1
            if b>=n:bad.append([k,l,u])
            if (i+1)%500==0:print(i+1,dif,len(bad),time.time()-t,flush=True)
        print('result',c,m,i+1,'worst',worst,'different',dif,'worse',worse,'fails',len(bad),'seconds',time.time()-t,flush=True)
        assert not bad
        assert not dif
        del g
