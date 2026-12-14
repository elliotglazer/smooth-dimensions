"""Independent d5 certificate through internal degree 304.

Run python3 rank284.py data/fast.json
for the full check.
All coordinates run from zero in the Smith label order.
"""
import json
from pathlib import Path
from collections import defaultdict
import sys
if not __debug__:raise RuntimeError('Enable Python assertions.')

def i(n,s,k):return f"r{n}_{s}_{k}"
def a(x,y,m=1):
    for z,c in y.items():
        r=(x.get(z,0)+m*c)%3
        if r:x[z]=r
        elif z in x:del x[z]
    return x
def scale(x,m):return a({},x,m)

asum={'alpha1':(3,1),'beta1':(10,2),'beta2':(26,2),'beta33':(34,2)}
constant=('','')
proof=Path(__file__).with_name('rank284.txt')

class Table:
    def __init__(self,path,upper=304,depth=25):
        self.meta,self.prod=json.loads(Path(path).read_text(encoding='utf8'))
        self.g=defaultdict(list)
        self.upper=upper
        self.depth=depth
        for x,b in self.meta.items():
            n=b["s"]
            s=b["f"]
            assert (n+s)%4==0
            if s<2 or n+s>upper or s>depth: continue
            self.g[n,s].append(x)
            assert b['order']%3==0
            if s>=7:assert b['order']==3
        for (n,s),g in self.g.items():
            assert sorted(g)==sorted(i(n,s,k) for k in range(len(g)))
        self.eq={}
        for (n,s),g in sorted(self.g.items()):
            if n+s>upper-4 or s>depth-5:continue
            for op,(p,q) in asum.items():
                if n+s+p+q+4>upper or s+q+5>depth:continue
                for x in g:self.leibniz(x,n,s,op,p,q)
    def op(self,o,x):
        p,q=asum[o]
        w=self.prod[o][x]
        t=self.meta[x]
        assert all(v in self.g[t['s']+p,t['f']+q] for v in w)
        return scale(w,1)
    def leibniz(self,x,n,s,op,p,q):
        tg=self.g[n+p-1,s+q+5]
        if not tg:return
        v=self.op(op,x)
        w={}
        if op=='beta33':
            w={x:1}
            for o in ['beta1']*3+['alpha1']:
                z={}
                for t,r in w.items():a(z,self.op(o,t),r)
                w=z
        dx=[(y,self.op(op,y)) for y in self.g[n-1,s+5]]
        for y in tg:
            eq={(b,y):c for b,c in v.items()}
            if y in w:eq[constant]=(-w[y])%3
            for u,l in dx:
                if y in l:eq[x,u]=((-1)**(q+1)*l[y])%3
            if eq:self.eq[op,x,y]=eq

goals=[
    (285,3,0,0,0), (281,7,2,0,0), (281,7,2,1,0),
    (281,11,0,0,2),
    (280,16,1,2,1),(280,16,1,3,0),(280,16,2,3,1),
    (281,15,0,0,2),(281,15,0,2,0),(281,15,2,2,2),
    (280,20,0,0,2),
    (281,19,0,0,2),
]

def vector(g):
    n,s,k,l,v=g
    eq={(i(n,s,k),i(n-1,s+5,l)):1}
    if v:eq[constant]=(-v)%3
    return eq

def echelon(rows):
    # A nonzero constant alone is a contradiction. It sorts before all pairs.
    piv={}
    for row in rows:
        v=row.copy()
        while v:
            p=max(v)
            if p==constant:raise ValueError("Inconsistent Leibniz system")
            if p not in piv:
                piv[p]=scale(v,v[p])   # inverse equals itself over F3
                break
            a(v,piv[p],-v[p])
    # Set the free coordinates to zero and check the resulting assignment
    # on every original equation, independently of pivot choices.
    z={constant:1}
    for p in sorted(piv):
        z[p]=-sum(c*z.get(k,0) for k,c in piv[p].items())%3
    assert all(sum(c*z.get(k,0) for k,c in v.items())%3==0 for v in rows)
    return len(piv),z

def consistency(T):
    rows=list(T.eq.values())
    used=set().union(*rows)-{constant}
    rank,z=echelon(rows)
    assert (len(rows),len(used),rank)==(5272,2178,2136)
    assert all((i(n,s,k),i(n-1,s+5,l)) in used for n,s,k,l,v in goals)
    assert all(z.get((i(n,s,k),i(n-1,s+5,l)),0)==v for n,s,k,l,v in goals)
    print(len(rows),"Leibniz equations in",len(used),"active coordinates, rank",rank,"with verified solution.")
    # The free-zero assignment tests linear consistency. Four edits give
    # a separate witness also satisfying D^2=0 in the computed range.
    def square(v):
        for (n,s),xs in T.g.items():
            if not 2<=s<=15 or n+s>296:continue
            for x in xs:
                for y in T.g.get((n-2,s+10),()):
                    yield sum(v.get((x,t),0)*v.get((t,y),0)
                              for t in T.g.get((n-1,s+5),()))%3
    assert sum(bool(c) for c in square(z))==10
    w=z.copy()
    w[i(275,5,1),i(274,10,0)]=1
    w[i(285,7,3),i(284,12,2)]=1
    for l in (0,1):w[i(291,9,1),i(290,14,l)]=2
    assert all(sum(c*w.get(k,0) for k,c in row.items())%3==0 for row in rows)
    sq=list(square(w))
    assert len(sq)==1217 and not any(sq)
    print(len(sq),"square-zero conditions verified on a second witness.")
    # Require the first forced zero to equal one.
    try:echelon(rows+[vector((*goals[0][:4],1))])
    except ValueError:print("Contradictory differential value correctly rejected.")
    else:raise AssertionError("Contradiction accepted")

def check(T,lines):
    expected={(285,3):1,(284,8):1,(281,7):3,(280,12):2,(280,16):3,(280,20):3,(280,24):1}
    for b,r in expected.items():assert len(T.g[b])==r
    assert T.op("alpha1",i(281,7,2))=={i(284,8,0):1}
    # The target has filtration five. Check literal vanishing before reducing.
    assert T.prod["beta1"][i(285,3,0)]=={}
    assert T.op("beta1",i(284,8,0))=={i(294,10,0):1}
    seen=set()
    cert=[]
    for line in lines:
        if line.startswith(" "):
            c,*z=line.split()
            a(cert[-1],T.eq[tuple(z)],int(c))
            seen.add(tuple(z))
        else:
            n,s,k,l,v=goals[len(cert)]
            assert line.split()==[i(n,s,k),i(n-1,s+5,l),str(v)]
            cert.append({})
    assert len(seen)==207 and cert==[vector(g) for g in goals]
    print('All',len(cert),'d5 coordinates verified with',len(seen),'Leibniz equations.')
    print('Range of Leibniz inputs',min(T.meta[x]['s'] for op,x,y in seen),max(T.meta[x]['s'] for op,x,y in seen),min(T.meta[x]['f'] for op,x,y in seen),max(T.meta[x]['f'] for op,x,y in seen))
    print('Range of Leibniz outputs',min(T.meta[y]['s'] for op,x,y in seen),max(T.meta[y]['s'] for op,x,y in seen),min(T.meta[y]['f'] for op,x,y in seen),max(T.meta[y]['f'] for op,x,y in seen))

if __name__=='__main__':
    T=Table(sys.argv[1])
    lines=proof.read_text(encoding="utf8").splitlines()
    check(T,lines)
    consistency(T)
    c,op,x,y=lines[1].split()
    lines[1]=f"  {3-int(c)} {op} {x} {y}"
    try:check(T,lines)
    except AssertionError:print("Altered coefficient correctly rejected.")
    else:raise AssertionError("Altered coefficient accepted")
