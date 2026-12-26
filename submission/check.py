"""Exact parameter and spectral-weight checks. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb

def require(ok):
    if not ok:
        raise ValueError('check failed')

def b(t):
    return (1-F(6,5)*t)**2/(1+t)-t*(3+t)/(2+t)

def nonnegative(weights):
    require(all(w >= 0 for w in weights))

def bernstein(coeff, a, b):
    n = len(coeff)-1
    power = [sum(c*comb(i,j)*a**(i-j)*(b-a)**j
                 for i,c in enumerate(coeff) if i>=j) for j in range(n+1)]
    return [sum(F(comb(i,j),comb(n,j))*power[j] for j in range(i+1))
            for i in range(n+1)]

def check_parameter(error, pieces=128):
    # Direct expansion of (1+t)(2+t)(error - t b(t)).
    c = [2*error,3*error-2,error+F(34,5),F(88,25),-F(11,25)]
    require(b(F(0)) == 1 and b(F(3,11)) == -F(13,350))
    for i in range(5):
        x = F(i,20)
        require(sum(a*x**j for j,a in enumerate(c)) ==
                (x+1)*(x+2)*(error-x*b(x)))
    vals = []
    for i in range(pieces):
        vals.extend(bernstein(c,F(3*i,11*pieces),F(3*(i+1),11*pieces)))
    nonnegative(vals)
    return min(vals)

def budget(r,c,N):
    require(all(0<=a<=1 for a in r+c))
    require(all(x>=y for x,y in zip(r,r[1:])))
    require(len(r)==len(c) and sum(c)<=N)
    L = len(r)-N
    require(L>0)
    sigma = N-sum((1-a)*p for a,p in zip(r,c))
    require(sigma>=sum(r[L:]))
    # Independent split into three nonnegative terms.
    q = 1-r[L]
    u = q*(N-sum(c))
    v = sum((q-1+a)*p for a,p in zip(r[:L],c[:L]))
    w = sum((1-a-q)*(1-p) for a,p in zip(r[L:],c[L:]))
    nonnegative([u,v,w])
    require(u+v+w == sigma-sum(r[L:]))

def run():
    minimum = check_parameter(F(287,5000))
    print("Smallest of 640 Bernstein coefficients",minimum)
    # Multiaffine gap on two polytopes. Ordered r has step vertices,
    # and a unit box sliced by sum c <= integer N has binary vertices.
    count = 0
    for m in range(3,7):
        N = comb(m-1,2)
        k = comb(m,2)-1
        for j in range(k+1):
            r=[1]*j+[0]*(k-j)
            for c in product([0,1],repeat=k):
                if sum(c)<=N:
                    budget(r,list(c),N)
                    count+=1
    print("Budget vertex checks",count)
    for i in range(101):
        beta=F(i,100)
        t=(1-beta)/(3+beta)
        require((1+t)*(beta+t)==(1-t)**2)
        for h in (2,3,7,10000):
            y=1+t-1/(1+t/h)
            require(y>=t)
            if h==2 and t<=F(3,11):
                require(25*y>=36*t)
    bad=[lambda: check_parameter(F(573,10000)),
         lambda: check_parameter(F(0)),
         lambda: require(25*F(10,21)>=36*F(1,3)),
         lambda: budget([0,1],[0,1],1),
         lambda: budget([1,0],[1,1],1),
         lambda: budget([1,0],[2,-1],1)]
    for case in bad:
        try: case()
        except ValueError: continue
        raise RuntimeError("false certificate accepted")
    print("Rejected malformed or false controls",len(bad))

if __name__ == '__main__':
    run()
