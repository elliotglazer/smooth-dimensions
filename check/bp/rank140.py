"""Finite E2 input for stems 140 and 188. Run python3 rank140.py data/fast.json."""
from collections import defaultdict
from pathlib import Path
import hashlib
import json

if not __debug__:
    raise SystemExit("Run without -O so the checks are enabled.")
SHIFTS = {'a':(3,1), 'b':(10,2), 'c':(26,2), 'u':(34,2)}
KEYS = dict(a='alpha1', b='beta1', c='beta2', u='beta33')
T = 'abbb'

def check(path):
    data = Path(path).read_bytes()
    meta, products = json.loads(data)
    print(Path(path), hashlib.sha256(data).hexdigest())
    groups = defaultdict(list)
    deg = {x:(g['s'],g['f']) for x,g in meta.items()}
    for x,v in deg.items():
        groups[v].append(x)
    used = set()

    def group(v):
        # These particular groups are elementary. If an intermediate
        # product is computed, its nonzero coefficients must also be
        # carried by elementary cyclic summands.
        used.add(v)
        for x in groups[v]:
            assert products['three'][x] == {}, (v,x)
            assert meta[x]['order'] == 3, (v,x)
        return groups[v]

    def dim(n,f,k):
        assert len(group((n,f))) == k, (n,f,k,groups[(n,f)])

    def word(w, x):
        z = {x:1}
        n,f = deg[x]
        for letter in reversed(w):
            op = products[KEYS[letter]]
            m,r = SHIFTS[letter]
            n,f = n+m,f+r
            used.add((n,f))
            y = defaultdict(int)
            for i,c in z.items():
                for j,d in op[i].items():
                    assert deg[j] == (n,f), (w,i,j,n,f)
                    assert d in (1,2), (w,i,j,d)
                    assert products['three'][j] == {}, j
                    assert meta[j]['order'] == 3, j
                    y[j] = (y[j]+c*d)%3
            z = {k:c for k,c in y.items() if c}
        return z

    def nonzero(w,n,f):
        for x in group((n,f)):
            z = word(w,x)
            if z:
                print(w,x,z)
                return z
        raise AssertionError((w,n,f,'zero'))

    for triple in [(2,6,0),(9,7,0),(25,7,0),(74,10,1),(75,5,1),
                   (105,11,1),(106,6,1),(142,14,2),(143,9,1),
                   (140,4,2),(139,9,1),(139,13,2),(139,17,0),(139,21,0)]:
        dim(*triple)
    v = nonzero('u'+T,75,5)
    w = nonzero('uu',74,10)
    i,j = group((142,14))
    assert (v.get(i,0)*w.get(j,0)-v.get(j,0)*w.get(i,0)) % 3 != 0
    nonzero('uu',75,5)
    nonzero('au',106,6)
    nonzero(T,105,11)
    for triple in [(144,4,2),(152,12,1),(153,7,3),(188,4,2),
                   (187,9,2),(187,13,1),(187,17,0),(187,21,1)]:
        dim(*triple)
    nonzero('bbbcc',105,11)
    nonzero(T,153,7)
    nonzero(T+'b',144,4)
    print("Checked through internal degree",max(n+f for n,f in used),
          "and filtration",max(f for n,f in used))
    return sorted(used)

if __name__ == '__main__':
    import sys
    check(sys.argv[1])
