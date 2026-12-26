from itertools import combinations
def det(A,p):
    val=1
    n=len(A)
    for i in range(n):
        k=next((k for k in range(i,n) if A[k][i]%p),None)
        if k is None:return 0
        if i!=k:A[k],A[i]=A[i],A[k];val=-val
        d=A[i][i]%p;val=(val*d)%p
        for j in range(i+1,n):
            t=A[j][i]*pow(d,-1,p)%p
            A[j]=[(a-b*t)%p for a,b in zip(A[j],A[i])]
    return val%p
def test(p):
    expected={23:[2,22,22,16,22,8,17],29:[2,9,8,4,26,5,24,4]}[p]
    observed=[]
    h=[1,0]
    for i in range(2,p):h.append(h[i-2]*(2*i-2)%p)
    for d in range(2,(p+3)//3+1,2):
        prod=1
        for k in range(1,d//2+1):
            for S in combinations(range(1,d,2),k):
                prod=prod*det([[h[d-i+j] for j in S] for i in S],p)%p
        observed.append(prod)
    for d in (3,5,7):
        prod=1
        for k in range(1,(d-1)//2+1):
            for S in combinations(range(1,d,2),k):
                for T in combinations(range(2,d,2),k):
                    prod=prod*det([[h[d-i+j] for j in S+T] for i in S+T],p)%p
        observed.append(prod)
    assert observed==expected
    print(p,observed)
if __name__=="__main__":
    for p in [23,29]:test(p)
