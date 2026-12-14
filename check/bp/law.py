"""Exact Hazewinkel structure and Greek-letter input in weights q=t/4 <= 80, p=3.
Python 3.8+, no dependencies. Run 'python3 law.py' to write law.dat in the working directory.

Monomials are kept internally as base-256 exponents in the v, t and u slots. A
generator of index i has weight (3**i-1)//2. All intermediate polynomial products
are homogeneous of weight at most 80, hence there is no carry. Output uses mixed
radix coordinates (7,5,3,2 bits per slot). Parameters v are at the left unit.

Write L_i = 3**i l_i for Hazewinkel's logarithm, L_0=1. The recursion for the
logarithm and right unit gives the integral polynomials L_i, R_i = eta_R(L_i).
Solving R_i=L_i(eta_R(v)) gives eta_R; solving eta_R followed by eta_R on L_i
gives Delta(t_i). All divisions are exact and checked coefficient by coefficient.
The last operations are t1 and the mod-3 representatives of the first boundary
j_j(v2**n) calculated as (eta_R(v2**n)-v2**n)/v1**j. To obtain integral beta
classes apply the connecting map for multiplication by 3. There is no choice
of topological representative in this algebraic calculation.
"""
if not __debug__: raise SystemExit('Checks require normal Python without -O')
N=4
D=32
M=(1<<D)-1
V,T,U=[[0]+[1<<(D*j+8*i) for i in range(N)] for j in range(3)]
W=[0,1,4,13,40]
one={0:1}
def mon(x,c=1):return {x:c} if c else {}
def red(a,p=0,h=255):
 if not p:return {i:c for i,c in a.items() if c and i&255<h}
 return {i:v for i,c in a.items() if i&255<h and (v:=c%p)}
def axpy(a,b,k=1,p=0):
 for m,v in b.items():
  c=a.get(m,0)+k*v
  if p:c%=p
  if c:a[m]=c
  elif m in a:del a[m]
 return a
def poly(*pieces):
 a={}
 for k,x in pieces:axpy(a,x,k)
 return a
def divide(x,k):
 assert all(c%k==0 for c in x.values())
 return {m:c//k for m,c in x.items()}
def mul(a,b,p=0,h=255):
 z={}
 for i,c in a.items():
  for j,d in b.items():
   k=i+j
   if k&255<h:z[k]=z.get(k,0)+c*d
 return red(z,p)
def times(*args,p=0,h=255):
 z=one
 for a in sorted(args,key=len):z=mul(z,a,p,h)
 return z
def power(a,n,p=0,h=255):
 if n==0:return one
 if n==1:return red(a,p,h)
 if p==3 and n%3==0:return {i*3:c for i,c in power(a,n//3,p,h).items() if 3*(i&255)<h}
 t=power(a,n//2,p,h)
 b=mul(t,t,p,h)
 if n%2:b=mul(b,a,p,h)
 return b
def gen():
 L=[one];R=[one];eta=[one];delta=[one]
 for k in range(1,5):
  L.append(poly(*[(3**(k-1-i),mul(L[i],mon(V[k-i]*3**i))) for i in range(k)]))
  R.append(poly(*[(3**(k-i),mul(L[i],mon(T[k-i]*3**i))) for i in range(k+1)]))
  eta.append(divide(poly((1,R[k]),*[(-3**(k-1-i),mul(R[i],power(eta[k-i],3**i))) for i in range(1,k)]),3**(k-1)))
  delta.append(divide(poly(*[(3**(k-i),mul(L[i],mon(T[j-i]*3**i+U[k-j]*3**j))) for i in range(k) for j in range(i,k+1)],*[(-3**(k-i),mul(L[i],power(delta[k-i],3**i))) for i in range(1,k)]),3**k))
 return L,R,eta,delta
L,R,eta,delta=gen()
assert all(m & M or c%3==0 for poly in eta[1:] for m,c in poly.items())
def exp(e,j):return (e>>(8*(j-1)))&255
def weight(e):return sum(W[j]*exp(e,j) for j in range(1,5))

indices=((1, 1), (2, 1), (3, 3), (4, 1), (5, 1), (6, 3), (7, 1), (9, 9), (11, 1), (15, 3), (9, 8), (15, 2), (18, 8), (18, 4), (18, 2))

def encoded(m):
 assert 0<=m<1<<(3*D)
 k=0
 for a in range(3):
  for j,(shift,width) in enumerate(((0,7),(7,5),(12,3),(15,2)),1):
   e=exp(m>>(D*a),j)
   assert 0<=e<1<<width
   k|=e<<(17*a+shift)
 return k

def monweight(m):
 return sum(weight((m>>(D*k))&M) for k in range(3))

def beta(n,j):
 # At 3, v2**n itself is invariant mod (3, v1**j) when j <= 3**ord_3(n).
 assert n>0 and j>0 and 4*n<=80
 d=red(axpy(power(eta[2],n,3),mon(V[2]*n),-1),3)
 assert d and all((m&255)>=j and m>>D for m in d)
 return {m-j:c for m,c in d.items()}

def writepoly(stream,a,w):
 assert 0<w<=80 and a
 assert all(-(1<<63) <= c < (1<<63) for c in a.values())
 assert all(monweight(m)==w and type(c)==int and c for m,c in a.items())
 terms=sorted((encoded(m),c) for m,c in a.items())
 assert len(set(m for m,c in terms))==len(terms)
 print(len(terms),file=stream)
 for i,c in terms:print(i,c,file=stream)

def main():
 with open('law.dat','w',encoding='ascii',newline='\n') as stream:
  for array in (eta,delta):
   for i in range(1,5):writepoly(stream,array[i],W[i])
  writepoly(stream,mon(T[1]),1)
  for n,j in indices:writepoly(stream,beta(n,j),4*n-j)
if __name__=='__main__':main()
