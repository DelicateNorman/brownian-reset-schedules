"""Exploratory cyclic words. The order can go backwards in log duration."""
import numpy as np
from scipy.special import erf,erfc
from scipy.optimize import minimize
def score(gaps,step=.18):
    m=len(gaps)
    L=sum(gaps)
    if L<.18:
        return 5+(.18-L),-np.ones(m)
    z=np.arange(-6,min(40,11+2.5*max(gaps)),step)
    x=np.exp(-.5*z)/2
    C=np.exp(z)*erf(x)+np.exp(z/2-x*x)/np.sqrt(np.pi)-.5*erfc(x)
    C[0]+=np.exp(z[0])/np.expm1(step)
    n=int(np.ceil((z[-1]+6+sum(abs(gaps)))/L))+1
    total=0.
    gradient=np.zeros(m)
    for i in range(m):
        order=(i-np.arange(m))%m
        shifts=(np.cumsum(gaps[order])[:,None]+L*np.arange(n)).T.ravel()
        shifts=shifts[shifts<z[-1]+6] if np.all(gaps>=0) else shifts
        t=np.exp(.5*shifts[:,None])*x
        S=erf(t)
        v=C*step*S.prod(axis=0)
        total+=sum(v)
        d=(t*np.exp(-t*t)/np.sqrt(np.pi)/S)@v
        gradient[order]+=np.bincount(np.arange(len(d))%m,d[::-1].cumsum()[::-1],minlength=m)
    return total/L,(gradient-total/L)/L
if __name__=='__main__':
    rng=np.random.default_rng(814)
    for m in [2,3,4,6,9,14]:
        best=np.inf
        worst=0
        for k in range(10):
            x=rng.normal(0,.85,m)
            x+=rng.uniform(.27,.95)-x.mean()
            a,g=score(x)
            v=rng.normal(size=m)
            assert abs((score(x+v*1e-6)[0]-score(x-v*1e-6)[0])/2e-6-g@v)<2e-6
            r=minimize(score,x,jac=True,method='L-BFGS-B',bounds=[(-3,3)]*m,options={'ftol':1e-13,'gtol':1e-9,'maxiter':120})
            if r.fun<best: best=r.fun; opt=r.x
            worst=max(worst,r.fun)
        print(m,best,worst,score(opt,.06)[0],np.round(opt,7),flush=True)
