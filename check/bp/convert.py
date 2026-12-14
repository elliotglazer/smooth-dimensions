"""Convert graded integral output to the searchable product database."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
from pathlib import Path
def lab(t,r,i):return f'r{t-r}_{r}_{i}' if t else '[0-0]'
d=Path(sys.argv[1])
lines=(d/'coh.dat').read_text().splitlines()
assert lines[-1]=='ok'
meta={}
prod={'three':{}}
for line in lines[:-1]:
 k,*row=line.split()
 t,s,i,*data=map(int,row)
 x=lab(t,s,i)
 if k=='G':
    m,=data
    assert x not in meta
    # At (0,0) the free generator has the sentinel 1. Only its label is used.
    # 'order' and the auxiliary 'three' table are defined in positive degrees
    # only. At the unit the empty dictionary is padding, with no group meaning.
    assert t and m>1 or (t,s,m)==(0,0,1)
    meta[x]={'s':t-s,'f':s,'nov':0,'order':m}
    prod['three'][x]={x:3} if m>3 else {}
 else:
    h,r,*a=data
    assert len(a)%2==0 and x in meta
    z={lab(h,r,j):c for j,c in zip(a[::2],a[1::2])}
    assert all(y in meta and 0<c<meta[y]['order'] for y,c in z.items())
    assert len(z)*2==len(a) and x not in prod.get(k,{})
    prod.setdefault(k,{})[x]=z
suffix='fast'
(d/(suffix+'.json')).write_text(json.dumps([meta,prod],separators=(',',':')))
print('classes',len(meta),'operations',len(prod))
print('targets',[(x,b['order'])for x,b in meta.items() if b['s'] in (204,216,284,300)])
