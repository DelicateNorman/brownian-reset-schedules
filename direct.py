"""Independent forward accumulation by time integration. Diagnostics only."""
from math import erf,exp,sqrt
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

def duration(s):
    return quad(lambda u:erf(.5/sqrt(u)),0,s,epsabs=1e-13,epsrel=1e-12)[0]
def direct(h,phases=64):
    tot=0.
    for j in range(phases):
        survival=1.
        for i in range(-120,100):
            t=exp((i+(j+.5)/phases)*h)
            tot+=survival*duration(t)
            survival*=erf(.5/sqrt(t))
            if survival*t<1e-18 and t>1:break
    return tot/phases
if __name__=='__main__':
    h=.475250763968532
    for n in (24,64): print(n,direct(h,n))
    p=minimize_scalar(lambda t:duration(t)/(1-erf(.5/sqrt(t))),bounds=(.05,5),method='bounded')
    print('known-distance candidate',p.x,p.fun)
