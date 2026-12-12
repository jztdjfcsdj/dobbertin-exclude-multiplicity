"""Exact one-row Walsh bound and zero-input check for m=1,2,3,4."""
from collections import Counter
from fractions import Fraction
def run(m,r):
    q=2**m
    N=q**5
    d=q**4+q**3+q**2+q-1
    # table of powers of X in F2[X]/r, verifying primitivity
    a=1
    log=[-1]*N
    ex=[]
    for i in range(N-1):
        assert log[a]==-1 and a
        log[a]=i
        ex.append(a)
        a*=2
        if a>=N:a^=r
    assert a==1
    F=[0]+[ex[(d*log[x])%(N-1)] for x in range(1,N)]
    def walsh(A):
        for j in range(5*m):
            h=1<<j
            for i in range(0,N,2*h):
                for t in range(i,i+h):
                    A[t],A[t+h]=A[t]+A[t+h],A[t]-A[t+h]
    W=[0]*N
    A=[0]*N
    for x,y in enumerate(F):
        W[y]+=1-2*(x&1)
        A[y]+=1
    walsh(W)
    walsh(A)
    assert W[0]==0 and A[0]==N
    # upper bound for worst negative product by rearrangement, integer scaling
    residual=sorted(abs(x**3-2*N*x) for x in W)
    M=sum(a*b for a,b in zip(residual,sorted(map(abs,W))))
    loss=sum(x**3 for x in W)+sum(abs(x)**3 for x in A[1:])+4*N*N
    lower=Fraction(N**3-loss-M,N**3)
    if m<=2:
        C=[0]*N
        for x in range(N):
            for y in range(N):
                C[F[x]^F[y]^F[1^x^y]]+=1
        assert C[1]==3*N-2
        print('exact minimum T(1,b)',min(C[:1]+C[2:]))
        assert min(C[:1]+C[2:])*100>N
    else:
        assert lower>Fraction(1,100)
    g=1 if m%2 else 3
    counts=Counter()
    for t in range(2,N):
        y=1^F[t]^F[t^1]
        assert y
        counts[log[y]%g]+=1
    print('m',m,'W histogram',sorted(Counter(W).items()),'bound T/N',lower,'origin T',[g*counts[i] for i in range(g)],flush=True)
if __name__=='__main__':
    for m,r in enumerate([0,37,1033,32771,1048585]):
        if m:run(m,r)

