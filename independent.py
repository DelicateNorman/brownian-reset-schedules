"""Independent checks on the lower integral and the real-domain gluing estimate."""
import mpmath as mp
import numpy as np
from scipy.special import erf,erfc
from scipy.integrate import quad

def primitive(a):
    # Swap expectation and the t-integral in C. No gamma moments or series.
    s = mp.mpf(a)
    cost = mp.quad(lambda z: s*(-mp.log(z))*mp.erf(1/(2*mp.sqrt(s*z))),[0,.1,.5,1])
    success = mp.quad(lambda z: mp.erfc(1/(2*mp.sqrt(s*z)))/z,[0,.1,.5,1])
    return cost-mp.mpf('1.6299')*success

def cost(ys,durations):
    prob=np.ones_like(ys)
    total=np.zeros_like(ys)
    for t in durations:
        s=t*np.exp(-ys)
        x=.5/np.sqrt(s)
        total+=prob*(s*erf(x)+np.sqrt(s/np.pi)*np.exp(-x*x)-.5*erfc(x))
        prob*=erf(x)
    return total

def glue(L,w):
    A=np.exp(L)
    ts=A*np.array(w)/sum(w)
    phase,weights=np.polynomial.legendre.leggauss(128)
    ys=(1+phase)*L/2
    avg=weights*L/2
    prefix=cost(ys,ts)
    g=4+10*cost(np.zeros(1),ts)[0]+avg@((1+4*np.exp((ys-L)/2))*prefix)
    batch=[t*np.exp(j*L) for j in range(-int(40/L)-1,int(30/L)+1)
           for t in [*ts,A,A,A]]
    assert avg@cost(ys,batch)<g
    return (avg@cost(ys,batch))/L,g/L

if __name__=='__main__':
    mp.mp.dps=58
    p=primitive('1.322')
    assert abs(p-mp.mpf('3.3509282501564595826142666289598e-5')) < mp.mpf('1e-35')
    print(p)
    for L in [.25,1,4,9]:
        for w in [[1],[1,1,1],[.0001,7,1,.1],[1.,.01,1.,1000.]]:
            print(L,w,*glue(L,w))
