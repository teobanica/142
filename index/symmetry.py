"""Mixed degree nine, reversal and dilations at p=29."""
from itertools import product,combinations,permutations
from check import det
p=29
h=[1,0]
for i in range(2,p):h.append(h[i-2]*(2*i-2)%p)
K=lambda R,C:[[h[9-i+j]for j in C]for i in R]
bad=[]
for n in range(1,5):
    for R in combinations(range(1,9,2),n):
        for C in combinations(range(2,9,2),n):
            a,b=det(K(R,C),p),det(K(C,R),p)
            if not a*b:bad.append((R,C,a,b))
assert bad==[((1,5,7),(2,4,8),0,17)]
print("Only balanced singular pattern at 9:",bad)
R=(1,5,7)
C=tuple(9-i for i in R)
A=K(R,C);B=K(C,R)
for u,v in product(range(1,p),repeat=2):
    w=(1,u,v)
    D=[[sum(A[i][k]*w[k]*B[k][j]*w[j] for k in range(3))%p
        for j in range(3)] for i in range(3)]
    if sum(D[i][i]for i in range(3))%p:continue
    assert sum(D[i][j]*D[j][i]for i in range(3)for j in range(3))%p
print("No reversing symmetry among the 784 weight ratios")
H=[i for i in range(1,p)if pow(i,7,p)==1]
pools=[]
for i in range(1,p):
    if not any(i in x for x in pools):pools.append([i*t%p for t in H])
n=first=second=0
shapes=[0,0]
for target in permutations(pools):
    for vals in product(*target):
        n+=1
        r=[0]*p
        for pool,y in zip(pools,vals):
            for j,t in zip(pool,H):r[j]=y*t%p
        if all(y==x*r[1]%p for x,y in enumerate(r)):continue
        a=[0]*p
        for i in range(p):a[(i-r[i])**2%p]+=1
        if a[0]!=1 or any(a[i*i%p]!=2 for i in range(1,p)):continue
        first+=1
        b=[0]*p
        for x,u in enumerate(r):
            for y,v in enumerate(r):b[((x-v)**2+(y-u)**2)%p]+=1
        if any((s-b[0])%p for s in b):continue
        second+=1
        S=tuple(j for j in range(1,7) if sum(pow(y,j,p)*pow(x,7-j,p) for x,y in enumerate(r))%p)
        assert S in ((),(1,2,3,4,5,6))
        shapes[bool(S)]+=1
assert (n,first,second,shapes)==(57624,18472,32,[8,24])
print("Dilation test",n,first,second,"empty and full supports",shapes)
