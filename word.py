"""Rigorous bounds for a repeated finite list of log durations."""
import json
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx


def rational(s):
    if type(s) != str:
        raise ValueError("use quoted rationals")
    q = Fraction(s)
    return arb(q.numerator)/q.denominator


def bounds(spec):
    if set(spec) != {'period', 'logs', 'bits', 'nodes', 'past', 'future'}:
        raise ValueError("unexpected or missing fields")
    for key in ('bits', 'nodes', 'past', 'future'):
        if type(spec[key]) != int or spec[key] < 1:
            raise ValueError(key)
    if type(spec['logs']) != list or not spec['logs']:
        raise ValueError("empty or invalid word")
    with ctx.workprec(spec['bits']):
        L = rational(spec['period'])
        a = list(map(rational, spec['logs']))
        if not L > 0:
            raise ValueError("period must be positive")
        n, p, q = (spec[key] for key in ('nodes','past','future'))
        m = len(a)
        pi = arb.pi()
        B = m*((1+4/L)*arb('0.11')+arb('0.001')/(1-(-11*L).exp()))
        norm = m/L*(1+B).exp()*(L.exp()+2*(pi*L).sqrt()*(2*L).exp())
        err = 2*norm/((arb('1.2')*pi*n/L).exp()-1)
        size = sum(t.exp() for t in a)
        past = size*(-p*L).exp()/(L.exp()-1)
        if not 2*past < 1:
            raise ValueError("increase past")
        # The chosen slot bounds the entire block's survival.
        anchor = max(range(m),key=lambda i:Fraction(spec['logs'][i]))
        lo = hi = arb(0)
        for i in range(n):
            y = i*L/n
            survival = arb(1)
            cost = arb(0)
            for j in range(-p,q+1):
                for t in a:
                    s = (t+j*L-y).exp()
                    x = 1/(2*s.sqrt())
                    S = x.erf()
                    C = s*S+(s/pi).sqrt()*(-1/(4*s)).exp()-x.erfc()/2
                    cost += survival*C
                    survival *= S
            z = (q+1)*L-y
            ratio = (L-(a[anchor]+z)/2).exp()
            if not ratio < 1:
                raise ValueError("increase future")
            future = survival*size*z.exp()/(1-ratio)
            lo += (1-2*past)*cost
            hi += past+cost+future
        return lo/n-err,hi/n+err


def verify(spec,target="1.78891248"):
    # The default target is a proved lower bound on all geometric schedules.
    lo,hi = bounds(spec)
    if not hi < rational(target):
        raise ValueError("strict upper comparison not certified")
    return lo,hi


if __name__ == '__main__':
    import sys
    sample = json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'sample.json').read_text())
    l,u = bounds(sample)
    with ctx.workprec(sample['bits']):
        print('lower',l,'upper',u)
        print('beats 1.78891248' if u < rational('1.78891248') else 'no strict separation certified')
