"""Exact rational certificates. Python 3.10+, no external modules."""
from fractions import Fraction as F
from math import comb, isqrt
from collections import Counter

def minorant():
    # In variable s: V_j = U_(2j)(s/2)
    def add(a,b,k=1):
        return [(a[i] if i<len(a) else 0)+k*(b[i] if i<len(b) else 0)
                for i in range(max(len(a),len(b)))]
    V=[[1],[-1,0,1]]
    for j in range(2,7):
        v=V[-1]
        V.append(add(add([0,0]+v,v,-2),V[-2],-1))
    c=[24000,83593,128880,140681,115422,68241,23532]
    P=[]
    for a,v in zip(c,V): P=add(P,v,-a)
    # Need -P_original >=0 up to 1.770
    # and square minus P_original >=0 from 1.770 to 2.
    H=add(P,[4,8,4,-4,-4,0,1],10**6)
    assert 1770**3-2*1770*10**6-2*10**9>0
    # coefficients of (1+x)^12 f((i+(i+1)x)/(1000(1+x))) * 1000^12
    def certify(poly,i):
        # first translate s=(i+t)/1000, then t=x/(1+x)
        B=[sum(poly[j]*comb(j,k)*i**(j-k)*1000**(12-j)
               for j in range(k,13)) for k in range(13)]
        return min(sum(B[k]*comb(12-k,l-k) for k in range(l+1)) for l in range(13))
    lo=min(certify(P if i<1770 else H,i) for i in range(2000))
    assert lo>=0
    print("minorant coefficient minimum",lo)
    print("weight",sum(c[j]*((j+1)//2) for j in range(1,7)))

def finite(m,r):
    q=2**m
    def mul(x,y):
        a=0
        while y:
            if y&1:a^=x
            y>>=1
            x*=2
            if x>=q:x^=r
        return a
    def pw(x,e):
        return 1 if e==0 else mul(pw(mul(x,x),e//2),x if e%2 else 1)
    inv=[0]+[pw(x,q-2) for x in range(1,q)]
    assert all(mul(x,inv[x])==1 for x in range(1,q))
    a=[0]+[1-2*(inv[i]&1) for i in range(1,q)]
    for k in range(m):
        for i in range(q):
            j=i^(1<<k)
            if j>i:a[i],a[j]=a[i]+a[j],a[i]-a[j]
    assert a[0]==-1 and sum(x*x for x in a)==q*(q-1)
    # Bound D - c*P. For the square-root branch round upwards.
    c=int(m%2==0)
    B=F(5*c,3)
    eps=F(1,q*isqrt(q)) + F(1,q**4)
    for x,num in Counter(a[1:]).items():
        t=F(x*x,q)
        w=t*(t-2)**2
        D=w if t<=2 or w<=4 else 4*F((isqrt((w.numerator*10**18)//w.denominator)+1),10**9)-4
        b=D-c*(2*t*t+t)/3
        B+=num*(b+eps*abs(b))/q
    assert B<F(98,100)
    print(m,"upper bound rounded up in millionths",(B*10**6).__ceil__())

if __name__=='__main__':
    minorant()
    for m,r in enumerate([37,67,131,285,529,1033,2053,4179],5):
        finite(m,r)

