"""Independent numerical stress tests. Requires NumPy. No proof uses sampling."""
import numpy as np
from math import comb
rng=np.random.default_rng(831943)
def sample(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def unitary(d):
    return np.linalg.qr(sample(d,d))[0]
def psd_sqrt_inverse(a):
    d,v=np.linalg.eigh(a)
    return (v*d**(-.5))@v.conj().T
def channels(m,n):
    # CPTP and co-CPTP mixtures obtained by splitting random Kraus arrays.
    a=sample(m,n,m)
    a=a@psd_sqrt_inverse(np.einsum('aij,aik->jk',a.conj(),a))
    x=np.einsum('aij,akl->jilk',a,a.conj())
    c=(x+x.transpose(2,1,0,3))/2
    if min(m,n)>=3:
        # A positive Choi map on 3 dimensions, with an input compression,
        # a prepare channel for the remaining levels and output filtering.
        z=np.zeros((m,n,m,n),complex)
        for i in range(3):
            z[i,i,i,i]=.5
            z[i,(i-1)%3,i,(i-1)%3]=.5
            for j in range(3):
                if j!=i: z[i,i,j,j]=-.5
        for i in range(3,m): z[i,:,i,:]=np.eye(n)/n
        b=sample(n,n)
        z=np.einsum('ab,ibjc,dc->iajd',b,z,b.conj(),optimize=True)
        h=psd_sqrt_inverse(np.einsum('iaja->ij',z))
        h=unitary(m)@h
        z=np.einsum('pi,iajb,qj->paqb',h,z,h.conj(),optimize=True)
        yield z.reshape(m*n,m*n)
        p=rng.random()
        c=p*z+(1-p)*c
    yield c.reshape(m*n,m*n)
    if m<=n:
        u=unitary(n)[:,:m]
        yield np.einsum('aj,bi->iajb',u,u.conj()).reshape(m*n,m*n)
def require(x):
    if not x: raise ValueError("numerical test failed")
def check(C,m,n,s):
    tol=2e-8
    require(np.linalg.norm(np.einsum('iaja->ij',C.reshape(m,n,m,n))-np.eye(m))<tol)
    N=comb(m-1,2)
    k=comb(m,2)-1
    diag=np.repeat(s,n)
    W=C*diag[:,None]*diag[None,:]
    val=-np.linalg.eigvalsh(W)[:k].sum()
    R=sum(sorted([x*y for i,x in enumerate(s) for y in s[:i]],reverse=True)[:k])
    b=s[-1]/s[-2] if s[-2] else 0
    scale=s[-2]**2
    err=(m-2)*b*(1-b)/(3+b)*scale
    require(val-R<=err+tol)
    if m==3: require(val-R<=.0574*scale+tol)
    # Direct spectrum at the reduced vector independently of the objective.
    d=np.ones(m*n)
    d[-n:]=b
    w,V=np.linalg.eigh(d[:,None]*C*d[None,:])
    mass=np.maximum(0,-np.linalg.eigvalsh(C[:-n,:-n])).sum()
    mu=4*b/(3+b)
    require(np.maximum(0,-w-mu).sum()<=(1-mu)*mass+tol)
    require(val-R<=scale*(1-b)/(3+b)*(b*(m-2)-3*(N-mass))+tol)
    require(val-R<=scale*(-w[:k].sum()-N-(m-2)*b)+tol)
    for A in (V[:,:k],np.linalg.qr(sample(m*n,k),mode='reduced')[0]):
        x,y=A[:-n],A[-n:]
        sigma=N+np.vdot(x,C[:-n,:-n]@x).real
        require(sigma+tol>=np.linalg.eigvalsh(y.conj().T@y)[:N].sum())
        z=A*d[:,None]
        actual=-np.vdot(z,C@z).real
        require(actual<=N+(m-2)*b+(m-2)*b*(1-b)/(3+b)-(1-b)**2*sigma+tol)
    return abs(val-R)<tol
def run():
    checks=ties=0
    for m,n in ((3,2),(3,3),(3,7),(4,2),(4,4),(5,3),(5,5),(6,3),(7,3),(8,4),(9,4)):
        for i in range(48):
            s=np.sort(rng.random(m))[::-1]
            if i%6==0: s[-2:]=0
            if i%6==1: s[-1]=0
            if i%6==2: s[-1]=s[-2]
            if i%6==3: s[:]=1
            if i%6==4: s[-1]=.47*s[-2]
            for C in channels(m,n):
                ties+=check(C,m,n,s)
                checks+=1
    print("Spectral tests",checks,"including equality within tolerance",ties)
    print("Projection tests",2*checks)
    # Invalid trace preservation, and a trace-preserving nonpositive block.
    for C in [np.eye(9),np.kron(np.eye(3),np.diag([10,-9,0]))]:
        try: check(C,3,3,np.ones(3))
        except ValueError: continue
        raise RuntimeError("invalid control accepted")
    print("Rejected numerical controls",2)
if __name__=='__main__': run()
