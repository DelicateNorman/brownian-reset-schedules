"""Outward checks for the simple analytic inequalities in the proof."""
from flint import arb,ctx
ctx.prec=112


def main():
    pi=arb.pi()
    h=arb(1)/32
    s=3*h
    assert (1/(2*s.sqrt())).erfc() < arb('0.025')
    assert 3*arb('.975')*arb('.7') > 2
    assert (arb(1)/2).erf() > arb('.52')
    w=arb(5).exp()/4
    assert (-w).exp()/(1-(-w*5).exp()) < arb('.01')
    assert (4/pi.sqrt()*((arb(5)/2).exp()-1)-arb(5)/2)/10>2
    print('extreme log gaps give ratios above 2')
    c=arb('.6').cos()
    assert c>arb('.82') and 1/c.sqrt()<arb('1.11')
    assert arb('1.11').log()<arb('.11')
    assert c*arb(4).exp()/4>11
    assert arb('1.11')*arb(-11).exp()<arb('.001')
    B=arb('.11')*(1+4/h)+arb('.001')/(1-(-11*h).exp())
    assert B<15
    assert (1+B).exp()*(arb(5).exp()+2*(5*pi).sqrt()*arb(10).exp())<arb(28).exp()
    assert 2*arb(28).exp()/((arb('1.2')*pi*16).exp()-1)<arb('1e-13')
    print('strip norm and trapezoid error checked')
    w=arb(5).exp()/4
    assert w>37
    assert (-w).exp()*(1+1/(1-(-w*h).exp()))<arb('1e-15')
    # z >=12, h<=1/2. The derivative of z-(z-1/2)^2/2 is below -10.
    assert (arb(12)-arb('11.5')**2/2).exp()/16/(1-(-arb(10)/16).exp())<arb('1e-20')
    print('negative tail and positive grid tail checked')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    main()
