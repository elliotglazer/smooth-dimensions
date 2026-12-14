"""Tests of integral products and of the rank argument for stem 208."""
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Enable Python assertions")

unit='[0-0]'
meta,prod=json.loads(Path(sys.argv[1]).read_text())

def group(n,s):
    return sorted(x for x,a in meta.items() if (a['s'],a['f'])==(n,s))

def act(op,v):
    ans={}
    for x,c in v.items():
        for y,d in prod[op][x].items():
            ans[y]=(ans.get(y,0)+c*d)%meta[y]['order']
    return {k:c for k,c in ans.items() if c}

def word(n,s,*ops,zero=False):
    z={unit:1}
    for k in reversed(ops):
        z=act('beta'+str(k),z)
    assert set(z)<=set(group(n,s))
    assert bool(z)!=zero
    print(n,s,ops,z)
    return z

def representatives():
    # Each triple gives the stem, beta operator suffix and coordinate.
    for n,k,c in [(10,1,2),(26,2,1),(34,33,2),(58,4,2),(74,5,1),
                  (82,63,2),(110,98,2),(170,11,1),(226,153,2),
                  (230,152,2),(254,188,1),(270,184,1),(278,182,2)]:
        g,=group(n,2)
        assert meta[g]['order']==3 and act('beta'+str(k),{unit:1})=={g:c}
    x,y=group(106,2)
    z,=group(216,4)
    assert all(meta[t]['order']==3 for t in (x,y,z))
    assert act('beta99',{unit:1})=={x:2} and act('beta7',{unit:1})=={y:2}
    assert act('beta98',{x:1})=={z:2} and act('beta98',{y:1})=={}
    print("E(34,2)=F3, beta33=2; all single beta lines verified.")
    print("E(106,2)=F3^2, beta99=(2,0), beta7=(0,2); "
          "beta98 to E(216,4)=F3 has row (2,0), kernel <beta7>.")

def calibration():
    # Ravenel 5.2.6(a,b), 5.4.5(a) at p=3, weight w=t/4.
    def split(m):
        i=0
        while m%3==0:
            m//=3
            i+=1
        return m,i
    def A(i):
        return 1 if i==0 else 4*3**(i-1)-1
    def orders(s):
        return sorted((b['s']+s,b['order']) for b in meta.values() if b['f']==s)
    first=[(4*w,3**(1+split(w)[1])) for w in range(1,77)]
    second=[]
    # j <= 4m/3 and 4m-j <= 76 give m <= 28.
    for m in range(1,29):
        h,i=split(m)
        for j in range(1,1+(3**i if h==1 else A(i))):
            if 4*m-j>76:continue
            k=max([0]+[r for r in range(1,i+1) if j%3**r==0 and j<=A(i-r)])
            second.append((4*(4*m-j),3**(1+k)))
    assert orders(1)==first and orders(2)==sorted(second)
    print("All",len(first),"Ext^1 and",len(second),"Ext^2 cyclic orders verified through t=304.")

def high_targets():
    x,=group(139,25)
    assert not group(187,25)
    y,=group(187,21)
    z,=group(207,25)
    assert all(meta[k]['order']==3 for k in (x,y,z))
    v=act('beta2',{unit:1})
    for _ in range(11):
        v=act('beta1',v)
    assert act('alpha1',v)=={x:2}
    assert act('beta1',act('beta1',{y:1}))=={z:1}
    print("Filtration 25 in stems 139, 187, 207: ranks 1,0,1 and both spanning products verified.")

calibration()
high_targets()
representatives()

word(166,6,5,1,63)
word(180,4,1,11)
word(196,4,2,11)
word(216,4,98,99)
word(216,4,98,7,zero=True)
word(230,2,152)
word(236,4,1,153)
word(254,2,188)
word(270,2,184)
word(278,2,182)
word(300,4,5,153)

for n,s,r in [(208,12,2),(209,7,1),(209,3,0),(207,17,1),(207,21,0),(234,14,2)]:
    g=group(n,s)
    assert len(g)==r and all(meta[x]['order']==3 for x in g)
x,y=group(208,12)
z,=group(209,7)
u,v=group(234,14)
assert act('beta2',{z:1})=={}
assert act('beta2',{x:1})=={u:1,v:1}
assert act('beta2',{y:1})=={v:1}
print("Stem 208 ranks verified.")

# A negative test targeted at a load-bearing multiplication.
gx,=prod['beta153'][unit]
assert prod['beta5'][gx]
prod['beta5'][gx]={}
try:
    word(300,4,5,153)
except AssertionError:
    print('Altered product correctly rejected.')
else:
    raise AssertionError('Accepted deleted product')
