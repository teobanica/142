"""Check uniqueness, row sums and classification of chirps at 5 directly."""
from itertools import permutations
from math import factorial
p=5
S=range(p)
all_forms=set()
valid=common=0
for tail in permutations(range(2,p)):
    x=(0,1)+tail
    for y in permutations(S):
        u=(y[1]-y[0])%p
        affine=all((j-u*i-y[0])%p==0 for i,j in zip(x,y))
        for a in range(1,p):
            for c in S:
                h=tuple(tuple((a*(i-j)**2+c)%p for j in y)for i in x)
                assert h not in all_forms
                all_forms.add(h)
                assert all(sorted(r)==sorted(h[0])for r in (*h,*zip(*h)))
                sym=all(h[i][j]==h[j][i]for i in S for j in S)
                t1=sum(h[i][i]for i in S)%p
                t2=[0]*p
                for i in S:
                    for j in S:t2[(h[i][j]+h[j][i])%p]+=1
                passed=(t1==0 and all((z-t2[0])%p==0 for z in t2))
                assert passed==affine and (not sym or affine)
                valid+=passed
                common+=sym
assert (len(all_forms),valid,common)==(factorial(p)**2,factorial(p)*p*(p-1),factorial(p)*(p+1))
print("Chirps at 5 (total, affine, symmetric)",len(all_forms),valid,common)
