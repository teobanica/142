"""Verify the four exceptions to the three-trace test at 23 independently."""
from math import comb
p=23
Q={x*x%p for x in range(1,p)}
pairs={(9,13),(13,9),(16,18),(18,16)}
assert {(v,u) for u,v in pairs} == pairs

def permutation(u,v):
    return [i*(u if i in Q else v)%p for i in range(p)]

def check(r):
    assert sorted(r)==list(range(p))
    H=[[(i-r[j])**2%p for j in range(p)] for i in range(p)]
    P=[[[int(i==j and x==0) for x in range(p)] for j in range(p)] for i in range(p)]
    slopes=[]
    for k in range(1,5):
        # Matrix product in the cyclic integral group ring.
        T=[[[0]*p for j in range(p)] for i in range(p)]
        for i in range(p):
            for j in range(p):
                for l in range(p):
                    h=H[j][l]
                    for n,d in enumerate(P[i][j]):
                        T[i][l][(n+h)%p]+=d
        P=T
        tr=[sum(P[i][i][z] for i in range(p)) for z in range(p)]
        assert sum(tr)==p**k
        vals=[]
        for j in range(p-1):
            q=sum(comb(u,j)*(tr[u]-tr[-1]) for u in range(j,p-1))
            if q==0: continue
            v=j
            while q%p==0:
                v+=p-1
                q//=p
            vals.append(v)
        slopes.append(min(vals))
    return slopes
R=[permutation(*pair) for pair in sorted(pairs)]
for r in R:
    assert [r.index(i) for i in range(p)] in R
    result=check(r)
    assert result==[11,22,33,22]
    print("p=23, (u,v) =", (r[1],-r[-1]%p), "trace valuations", result)
