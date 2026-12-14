"""Source-based survey. Python 3.10+, standard library, no network, no API.
Run python survey.py --check to verify the distributed CSVs, or python survey.py to regenerate.
This checks degrees, bounds, coverage, overlaps and labels. It does not formalize any proof.
"""
from collections import Counter, defaultdict
from pathlib import Path
import argparse, csv, io, re

HERE = Path(__file__).resolve().parent
DIMS = range(301, 1001)
EVEN = set(range(302, 1001, 2))
STATUS = {1:'Resolved in the literature', 2:'Preprint available',
          3:'Announced, no preprint', 4:'No claim found'}
BMQ = {2,6,8,10,14,18,20,22,26,28,32,34,40,42,46,50,52,54,58,60,66,68,70,74,80,
       82,90,98,100,102,104,106,110,114,116,118,122,124,128,130,136,138,142,146,
       148,150,154,156,162,164,170,178,186}
LMX = (16,30,38,62,64,78,86,88,112)
R = 'https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page='
HK = 'https://arxiv.org/pdf/2611.08406v1#page='
CD = 'https://arxiv.org/pdf/2506.20507v3#page='
AUTHOR = 'https://www.sas.rochester.edu/mth/sites/doug-ravenel/'
sources = {
'WX':(1,'Wang–Xu, Ann. of Math. 186 (2017), 501–580','https://doi.org/10.4007/annals.2017.186.2.3'),
'BMQ':(1,'Behrens–Mahowald–Quigley, Geom. Topol. 27 (2023), 2763–2831','https://doi.org/10.2140/gt.2023.27.2763'),
'MRW':(1,'Miller–Ravenel–Wilson, Ann. of Math. 106 (1977), 469–516','https://doi.org/10.2307/1971064'),
'R5':(1,'Ravenel, Complex Cobordism and Stable Homotopy Groups of Spheres, 2nd ed. (2003)','https://doi.org/10.1090/chel/347'),
'LR':(1,'Lee–Ravenel, Math. Proc. Cambridge Philos. Soc. 115 (1994), 483–488','https://doi.org/10.1017/S0305004100072248'),
'M79':(1,'Mahowald, Lecture Notes in Math. 763 (1979), 23–37','https://doi.org/10.1007/BFb0088076'),
'M81':(1,'Mahowald, Math. Z. 177 (1981), 381–393','https://doi.org/10.1007/BF01162070'),
'BS':(1,'Belmont–Shimomura, Algebr. Geom. Topol. 23 (2023), 4349–4378','https://doi.org/10.2140/agt.2023.23.4349'),
'CD3':(1,'Carrick–Davies, Adv. Math. 502 (2026), 111183','https://doi.org/10.1016/j.aim.2026.111183'),
'HKX':(2,'Hou–Kong–Xu, arXiv:2611.08406v1','https://arxiv.org/abs/2611.08406v1'),
'CD2':(2,'Carrick–Davies, arXiv:2506.20507v3','https://arxiv.org/abs/2506.20507v3'),
'BQ':(2,'Bobkova–Quigley, arXiv:2410.21181v3','https://arxiv.org/abs/2410.21181v3'),
'D3':(1,'J. M. Davies, Bull. London Math. Soc. 58 (2026), e70579, accepted text arXiv:2511.02324v2','https://doi.org/10.1112/blms.70579'),
'BB':(2,'Basu–Biswas, arXiv:2610.10070v1','https://arxiv.org/abs/2610.10070v1'),
'LMX':(3,'G. Li, S. Ma & Z. Xu, in preparation, as cited in Hou–Kong–Xu, arXiv:2611.08406v1',HK+'46'),
'Search':(4,'Search log and exclusions, 14 December 2026','Survey.md#search-log'),
}

def degree(p, s, j=1):
    return 2 * (p*p - 1) * s - 2*(p-1)*j - 2

def ordinary():
    # The first beta at the next prime, 23, has stem 1010.
    primes=[p for p in range(5,24) if all(p%d for d in range(2,p))]
    assert primes[-1]==23 and degree(23,1)>1000
    for p in primes:
        s=1
        while degree(p,s)<=1000:
            yield p,s,degree(p,s)
            s+=1

initial = {n for n in EVEN if n%192 not in BMQ and n%8!=2} - {n for _,_,n in ordinary()}
assert len(BMQ)==53 and set(range(2,192,8))<=BMQ
assert sum(n%192 in BMQ for n in EVEN)==193 and len(initial)==141

# Entries used beyond the initial sieve. The prefix u2, u3, u4 or u5 denotes
# Ravenel’s underlined operation, not scalar multiplication.
R5 = {
374: {304:'b1^8',344:'b1^2 b2 b4',364:'b1 b7',380:'b1^10',382:'b1^3 b2 b4'},
375: {420:'b1^4 b2 b4',440:'b1^3 b7',446:'b10/4',456:'b1^12',460:'b1 b9',462:'b10/2',
      476:'b1 b10/5',478:'b1^4 b7',524:'b2 b10/5',536:'b1^3 b9',552:'b1^2 u5 g2',
      556:'b1 b11',558:'a1 b1^3 g2',572:'b3 b10/5',574:'b1^4 b9'},
376: {620:'b4 b10/5',632:'b1^3 b11',652:'b1 b13',660:'b1^4 b2 b9',670:'b1^4 b11',
      702:'b15/2',716:'b1 b15/5'},
377: {728:'b1^3 b13',742:'b1^7 u5 g2',748:'b2 b14',756:'u2 b1^8 g2',764:'b2 b15/5',
      766:'b1^4 b13',768:'a1 x761',780:'b1^8 u5 g2',812:'b3 b15/5',816:'a1 b1 x771',
      824:'b1^2 b2 b14',840:'u3 b1^10 g2'},
378: {844:'b1 b17',856:'b1^11 b10/5',860:'b4 b15/5',862:'b1^3 b2 b14',876:'b10/5^2',
      894:'b1^12 b10/5',900:'b1^4 b2 b14',920:'b1^3 b17',926:'b20/4',928:'u2 b1^4 x761',
      934:'b20/3',940:'a1 g4',942:'b20/2'},
379: {952:'b1^6 x724',956:'b1 b20/5',958:'b1^4 b17',964:'u3 u4 b1^4 b16',
      972:'u5 g4',990:'b1^7 x724'},
}
def deg5(token):
    m=re.fullmatch(r'([abgux])([0-9]+)(?:/([0-9]+))?(?:\^([0-9]+))?',token)
    assert m,token
    typ=m[1]
    i,j,k=int(m[2]),int(m[3] or 1),int(m[4] or 1)
    if typ!='b': assert j==1 and k==1
    base={'b':degree(5,i,j),'g':248*i-48-8-3,'x':i,'a':8*i-1,'u':8*i-1}[typ]
    return k*base

def published(n, add):
    if n%2:
        add('WX','Geometric corollary, summarised in BMQ p. 2767','Odd dimension above 61')
        return
    k,r=divmod(n,192)
    if r in BMQ:
        add('BMQ','Cor. 1.5, p. 2768',f'{r} + 192 × {k}')
    for p,s,d in ordinary():
        if n==d:
            add('MRW','Thm. 2.12(b), pp. 478–479',f'p={p}, β_{s}, degree 2({p}²−1) × {s} − 2 × {p}')
    for p in (7,11,13,17,19):
        a,b=divmod(n,degree(p,1))
        if not b and 1<a<=p*p-p-1:
            add('LR','Theorem, p. 483',f'p={p}, β_1^{a}, {degree(p,1)} × {a}',
                AUTHOR+'mypapers/lee.pdf#page=1')
    for page,rows in R5.items():
        if n not in rows: continue
        word=rows[n]
        assert n in initial and sum(deg5(t) for t in word.split())==n
        correction={824:296,894:298}.get(n)
        place=f'Table A3.5, p. {page}'
        if correction:
            place+=f', label corrected from Thm. 7.6.5, p. {correction}'
        add('R5',place,'p=5, '+word,R+str((correction or page)+20))

    # The same indexes are used for both Mahowald statements here:
    # rho_k is in degree 8k-1. In the 1979 paper it is rho_(k-1).
    for j in (8,9):
        q,rem=divmod(n-(1<<j),8)
        if rem or not (1<q<=1<<(j-4)): continue
        label=f'p=2, η ρ_{q} η_{j}, 2^{j} + 8 × {q}'
        if q < 1<<(j-4):
            add('M79','Thm. 1, pp. 23, 26. Also Ravenel Thm. 5.4.10',label,
                AUTHOR+'otherpapers/Dupont-Madsen.pdf#page=30')
        else:
            add('M81','Thm. 1.6 and Lemma 4.5, pp. 383, 392 (inclusive bound)',label,
                'https://gdz.p.sub.uni-goettingen.de/download/pdf/PPN266833020_0177/LOG_0042.pdf#page=13')

    # All of the following witnesses are at the prime 3. No unlisted
    # product is inferred from the survival of its individual factors.
    t,r=divmod(n,144)
    def b(i,j=1):
        return 'β_'+str(i)+(f'/{j}' if j!=1 else '')
    for s,js in [(1,[1]),(2,[1]),(3,[1,2]),(5,[1]),(6,[1,2,3]),(9,range(1,9))]:
        i=s+9*t
        for j in js:
            if degree(3,i,j)==n:
                loc='p. 4350, citing Behrens–Pemmaraju' if s in (1,2,5) else 'Thm. 5.1, p. 4366'
                add('BS',loc,'p=3, '+b(i,j),
                    'https://msp.org/agt/2023/23-9/agt-v23-n9-p09-p.pdf#page='+('4' if s in (1,2,5) else '20'))
    def cd(a,i,j,loc):
        # The first factor in a is the index pair, the second the power.
        (h,l),power=a
        if n==degree(3,h,l)*power + degree(3,i,j):
            prefix=b(h,l)+(f'^{power}' if power>1 else '')
            add('CD3',loc,'p=3, '+prefix+' · '+b(i,j),
                'https://arxiv.org/pdf/2410.02564v3#page='+('5' if 'Thm. B' in loc else '4'))
    for h in (1,6):
        for power in (1,2,3):
            cd(((1,1),power),9*t+h,1 if h==1 else 3,'Thm. A (1.3)')
    for h in (2,5):
        cd(((1,1),1),9*t+h,1,'Thm. A (1.5)')
        # 82+74=156. For residue 12, t in the beta index drops by one.
        for u in (t-1,t):
            cd(((6,3),1),9*u+h,1,'Thm. A (1.5)')
    cd(((1,1),2),9*t+5,1,'Thm. B (1.8)')
    davies(n,add)

def other(n,add):
    if n%2: return
    k,r=divmod(n,192)
    if r in (48,72,120,144,168):
        place='Cor. B' if r in (72,144,168) else 'Thm. A and Table 1 (AN filtration ≥ 6)'
        add('CD2',place+', p. 3',f'p=2, row {r}, k={k}',CD+'3')
    if r==120:
        add('BQ','Thm. A and text before Cor. 1.5, pp. 2–3',f'p=2, 120 + 192 × {k}',
            'https://arxiv.org/pdf/2410.21181v3#page=3')
    if r in LMX:
        add('LMX','Hou–Kong–Xu §7.3, pp. 45–46, first nine rows, and [LMX] p. 61',
            f'p=2, sphere stem {r} + 192 × {k}')
    if r in (174,176,186):
        j=(190-r)//2
        assert n==192*(k+1)-2*j-2
        add('HKX','§7.3, pp. 46 and 53, last three rows',f'p=2, β_{32*(k+1)}/{j}',HK+'53')
    if n%144==106:
        t=(n+38)//144
        add('HKX','Prop. 8.3, p. 56',f'p=3, Ξ_{t}, 144 × {t} − 38',HK+'56')
    preprint_bb(n,add)

def davies(n,add):
    # Davies Thm. C (1.1) with at most one of the x_i from the 82-stem coset.
    for a,h in ((5,0),(2,2),(2,5)):
        for e in (0,1):
            d=(degree(3,h) if h else 0) + e*82 + (a-e)*10
            t,rem=divmod(n-d,144)
            if t>=0 and not rem:
                prefix=f'β_{h} · ' if h else ''
                if e: prefix+='β_6/3 · '
                expr=prefix+(f'β_1^{a-e-1} · ' if a-e>1 else '')+f'β_{1+9*t}'
                add('D3','Thm. C (1.1), p. 3','p=3, '+expr,'https://arxiv.org/pdf/2511.02324v2#page=3')

def preprint_bb(n,add):
    if n%72 in (10,20,40):
        add('BB','Thm. B(a), p. 3',f'p=3, {n%72} + 72 × {n//72}','https://arxiv.org/pdf/2610.10070v1#page=3')
    for p in (5,7,11,13,17,19):
        for h in range(1,p):
            top=h-1 if 2*h<=p-1 else h-2
            for u in range(1,top+1):
                if n==(h+u*p)*degree(p,1):
                    add('BB','Thm. B(b), p. 3',f'p={p}, r={h}, k={u}','https://arxiv.org/pdf/2610.10070v1#page=3')

def warnings(n):
    w=[]
    if n%48==0:
        w.append('See Survey.md on the obsolete period-eight maps in Mahowald 1981, Thm. 1.5.')
    if n in (824,894): w.append('For the class name use Ravenel Thm. 7.6.5, not the appendix label.')
    if n==384: w.append('The 1981 Lemma 4.5 has the inclusive endpoint and does not invoke Thm. 1.1.')
    if n==332: w.append('Adding the degrees of two permanent cycles does not establish their product.')
    return ' '.join(w)

def generate():
    rows=[]
    evidence=[]
    for n in DIMS:
        ev=[]
        def add(code,loc,witness,link=None):
            level,cite,url=sources[code]
            ev.append((n,level,STATUS[level],code,witness,loc,cite,url,link or url))
        published(n,add)
        other(n,add)
        if not ev:
            add('Search','See search log and exclusions','No matching valid public claim located')
        ev.sort(key=lambda line:line[1])
        level=ev[0][1]
        def ids(k):
            return ' '.join(dict.fromkeys(e[3] for e in ev if e[1]==k))
        row=(n,level,STATUS[level],ev[0][3],ev[0][4],ev[0][5],ev[0][8],
             ids(1),ids(2),ids(3),n%192,n%144,int(n in initial),warnings(n))
        rows.append(row)
        evidence.extend(ev)
    return rows,evidence

def render(header,rows):
    s=io.StringIO(newline='')
    w=csv.writer(s,lineterminator='\n')
    w.writerow(header.split())
    w.writerows(rows)
    return s.getvalue().encode('utf-8-sig')

# Page references were checked against the two printed lists, independently of the degrees.
def chapter_rows():
    pages={**{n:288 for n in (304,344,364,380,382,420)},**{n:290 for n in (440,446,456,460,462,476,478,524)},
             **{n:291 for n in (536,552,556,558,572,574)},**{n:292 for n in (620,632)},**{n:293 for n in (652,660,670,702)},
             **{n:294 for n in (716,728,742,748,756,764,766,768,780)},**{n:295 for n in (812,816)},
             **{n:296 for n in (824,840,844)},**{n:297 for n in (856,860,862,876)},**{n:298 for n in (894,900,920,926,928,934,940,942)},
             **{n:299 for n in (952,956,958,964,972,990)}}
    assert set(pages)=={n for vals in R5.values() for n in vals}
    out=[]
    for a,wits in R5.items():
        for n,word in wits.items():
            degs=[deg5(t) for t in word.split()]
            assert sum(degs)==n
            label='7.6.5' if n in (824,894) else 'A3.5'
            comment={440:'Use the appendix. The entry in 478 supplies a second check.',
                     476:'See also the continuation in the chapter.',
                     844:'Use the second class listed at this stem.',
                     856:'See the second 856 row in the chapter.',
                     824:'The middle beta index in the appendix gives the wrong degree.',
                     894:'The denominator in the appendix gives the wrong degree.'}.get(n,'')
            out.append((n,word,' + '.join(map(str,degs)),a,pages[n],label,
                        R+str(a+20),R+str(pages[n]+20),comment))
    assert len(out)==58
    return out

def main(check):
    rows,ev=generate()
    assert [r[0] for r in rows]==list(DIMS)
    assert len(ev)==len(set(ev))
    assert all(r[1]==1 for r in rows if r[0] not in initial)
    assert all(any(e[0]==r[0] and e[1]==r[1] and e[3]==r[3] for e in ev) for r in rows)
    hdr='n tier status source witness locator link published preprints announcements mod192 mod144 initial_141 notes'
    outputs={'dimensions.csv':render(hdr,rows),
             'Ravenel.csv':render('n class degrees appendix_page chapter_page label_from appendix_link chapter_link crosscheck',chapter_rows()),
             'initial-141.csv':render(hdr,[r for r in rows if r[0] in initial]),
             'beyond-published.csv':render(hdr,[r for r in rows if r[1]>1]),
             'evidence.csv':render('n tier status source witness locator citation reference link',ev)}
    for name,payload in outputs.items():
        p=HERE/name
        if check: assert p.read_bytes()==payload,p
        else: p.write_bytes(payload)
    print('All 700:',dict(sorted(Counter(r[1] for r in rows).items())))
    print('Initial 141:',dict(sorted(Counter(r[1] for r in rows if r[0] in initial).items())))
    print('Rows of evidence (including search records):',len(ev))
    for k in (2,3,4): print(STATUS[k],*[n for n,t,*_ in rows if t==k])
    print('Verified.' if check else 'Wrote five CSVs.')
if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable Python assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true')
    main(p.parse_args().check)
