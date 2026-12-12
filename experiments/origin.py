"""Small explicit disjoint sets of t. Only NumPy, exact table arithmetic."""
import numpy as np

def run(m,r):
    h=5*m//2
    Q=2**h
    q=2**m
    d=q**4+q**3+q**2+q-1
    E=np.zeros(Q-1,dtype=np.int64)
    L=np.full(Q,-1,dtype=np.int64)
    x=1
    for i in range(Q-1):
        assert x and L[x]==-1
        E[i]=x
        L[x]=i
        x*=2
        if x>=Q:x^=r
    assert x==1
    def mul(a,b):
        return np.where((a==0)|(b==0),0,E[(L[a]+L[b])%(Q-1)])
    A=np.arange(Q,dtype=np.int64)
    possible=set((A^mul(A,A)).tolist())
    delta=next(i for i in range(1,Q) if i not in possible)
    # w^2 = w + delta
    def prod(x,y):
        a,b=x
        c,e=y
        return mul(a,c)^mul(delta,mul(b,e)),mul(a,e)^mul(b,c)^mul(b,e)
    def power(x,k):
        v=(1,0)
        while k:
            if k&1:v=prod(v,x)
            k//=2
            if k:x=prod(x,x)
        return v
    # for t=A+B*w evaluate F(t)=B^d F(A/B+w)
    P,R=power((A,1),d)
    seen=set()
    total=0
    for j in range(1,Q):
        O={(j*2**i)%(Q-1) for i in range(h)}
        if len(O)!=h or seen&O:continue
        seen.update(O)
        J=mul(A,E[-j])
        K=J^E[-j]
        z=E[(d*j)%(Q-1)]
        a=1^mul(P[J]^P[K],z)
        b=mul(R[J]^R[K],z)
        assert np.all((a|b)!=0)
        if m==8:
            # cube character factors through the quadratic norm
            norm=mul(a,a^b)^mul(delta,mul(b,b))
            assert np.all(norm)
            C=(L[norm]%3==0)
        else:
            u,v=power((a,b),(Q*Q-1)//3)
            C=(u==1)&(v==0)
        cnt=int(C.sum())
        total+=3*h*cnt
        print(m,'delta',delta,'logB',j,'cubes',cnt,'T lower',total,flush=True)
        if total*10000>Q*Q:break
    assert total*10000>Q*Q

if __name__=='__main__':
    run(6,32771)
    run(8,1048585)
