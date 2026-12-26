"""Rational determinant tests for the gaps in the moved support.
Run with Python >=3.9 and assertions on. No third-party packages.
The interpolation formulas are tested against direct inversion in Q.
"""
from fractions import Fraction as F
from math import factorial as f,gcd,prod
from functools import cache
def product(n,a,b):
 return prod(n+j for j in range(a,b+1))
@cache
def binom(x,k):
 if k<0:return 0
 if k==0:return F(1)
 return binom(x,k-1)*(x-k+1)/k
def L(n,e,a,b):
 return sum(binom(a-1-n,a-1-k)*binom(b+n-e,b-1-k) for k in range(min(a,b)))
def sgn(t):return 1 if t%2==0 else -1
def entry(n,e,a,b,t):
 x=sgn(a+1)*L(n,e,a,b)/product(n,1-a,b-e)
 y=(F(sgn(b-e),f(a-1)*f(b-e))+F(sgn(a-e),f(b-1)*f(a-e)))/(a+b-e)
 z=sum(sgn(j-b)*binom(n-j,b-e)*binom(-n,a-j) for j in range(e,a+1))/product(n,1-b,a-e)
 w=x-t*y+t*t*z
 if not e:
  w+=F(t*(1-t*sgn(a))*(1-t*sgn(b)),(1-t)*f(a)*f(b))
 return w
def det(A):
 B=[row[:] for row in A]
 out=1
 for i in range(len(A)):
  r=next((r for r in range(i,len(A))if B[r][i]),None)
  if r is None:return 0
  if r!=i:B[r],B[i]=B[i],B[r];out=-out
  x=B[i][i]
  out*=x
  for j in range(i+1,len(A)):
   u=B[j][i]/x
   for k in range(i+1,len(A)):B[j][k]-=u*B[i][k]
 return out
def masks(c,e,d):
 nu=F(2*e-2*c-1,4)
 tables=[[[entry(nu,e,a,b,-t) for b in range(1,d+1)] for a in range(1,d+1)] for t in range(2*d+2)]
 for X in range(1,1<<d):
  A=[i for i in range(d) if X>>i&1]
  val=0
  for B in tables[:2*len(A)+2]:
   v=det([[B[i][j]for j in A] for i in A])
   if not val:assert v
   val=gcd(val, v.numerator)
   if val==1:break
  for k in range(2,2*(2*max(A)+2-e+c)+1):
   while val%k==0:val//=k
  if val>1:yield [2*i+2-e for i in A],val
def inv(A):
 N=len(A);A=[list(map(F,r))+[F(j==i) for j in range(N)]for i,r in enumerate(A)]
 for i in range(N):
  j=next(j for j in range(i,N)if A[j][i])
  A[i],A[j]=A[j],A[i]
  p=A[i][i];A[i]=[v/p for v in A[i]]
  for r in range(N):
   if r!=i:A[r]=[x-A[r][i]*y for x,y in zip(A[r],A[i])]
 return [a[N:] for a in A]
def test(n,e,t):
 N=n-e;M=n+N;q=sgn(N)*t
 def B(i,j):
  d=i+j-M
  if d<0:return F(0)
  return F(1,f(d))-q*(d==0)
 Q=inv([[B(i,j) for i in range(n,M+1)]for j in range(n,M+1)])
 def raw(a,b):
  s=sum(B(n-a,i)*Q[i-n][j-n]*B(j,n-b) for i in range(n,M+1)for j in range(n,M+1))
  return s*sgn(N)*F(f(n-a)*f(n-b),f(N+a)*f(N+b))
 for a in range(1,n+1):
  for b in range(1,n+1):
   v=entry(F(n),e,a,b,t)
   assert v==raw(a,b),(n,e,t,a,b,v,raw(a,b))

def prime_divs(n):
    d=2
    while d*d<=n:
        while n%d==0:
            yield d
            n//=d
        d+=1
    if n>1:yield n

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions are required")
    # Check the entire parametrized complement against the unreduced matrix.
    for n in range(1,10):
        for e in (0,1):
            for t in (0,-1,-2,-3,2):
                test(n,e,t)
    print("90 exact interpolation comparisons passed.")
    for c in (1,2):
        for a in (2,4):
            v=L(F(-2*c-1,4),0,a,a)*8**(2*a-2)
            assert v.denominator==1
            odd=v.numerator
            odd//=odd&-odd
            print('single gap',c,a,odd,list(prime_divs(odd)))
    exceptions=[]
    for c,e in [(1,0),(2,0),(1,1),(2,1)]:
        for distances,v in masks(c,e,5+e):
            print('block',c,e,distances,v,list(prime_divs(v)))
            for p in prime_divs(v):
                if (p//2-c)%2==e:
                    exceptions.append((p,c,e,distances))
    assert exceptions==[(5449,2,0,[4,8])]
    print("Remaining:",exceptions)
