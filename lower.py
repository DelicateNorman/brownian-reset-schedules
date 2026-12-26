"""Sign certificate for the integrated one-attempt inequality."""
from flint import arb, ctx

ctx.prec = 128


def stats(s, r):
    x = 1/(2*s.sqrt())
    F = x.erfc()
    g = (s/arb.pi()).sqrt()*(-x*x).exp()
    C = s*x.erf()+g-F/2
    # Entire alternating expansion of the integrated erf. Include
    # both adjacent truncations at degrees 59 and 61.
    assert 0 < x and x < 1
    v = arb(0)
    for j in range(31):
        term = 4*(-1)**j*x**(2*j+1)/((2*j+1)**2*arb.fac_ui(j)*arb.pi().sqrt())
        if j < 30:
            v += term
        else:
            v = v.union(v+term)
    B = s.log()-arb.const_euler()+v
    A = C+2*g-F-B/2
    return C-r*F, A-r*B


def verify(r):
    a, b = arb(1322)/1000, arb(1323)/1000
    da, J = stats(a,r)
    db, _ = stats(b,r)
    assert -arb(1)/1000 < da < 0 < db < arb(1)/1000
    assert J > arb(3)/100000
    assert stats(a.union(b),r)[0].abs_upper() < arb(1)/100
    assert J-(b-a)/(100*a)>0
    return da, db, J


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    print('endpoint signs and left primitive',*verify(arb(16299)/10000))
