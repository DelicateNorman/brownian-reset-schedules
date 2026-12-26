"""Ball-arithmetic bounds for the complete one-gap search. See proof.pdf."""
from fractions import Fraction as Q
from functools import lru_cache
from flint import arb, ctx
import sys

ctx.prec = 112
step = Q(1, 16)
zs = [i*step for i in range(-80, 193)]
low = Q(178891248, 10**8)
high = Q(178891249, 10**8)
trial = Q(475251, 10**6)


def real(x):
    return arb(x.numerator)/x.denominator


def H(x):
    return ((-x/2).exp()/2).erf()


def C(x):
    s = x.exp()
    return s*H(x)+(s/arb.pi()).sqrt()*(-1/(4*s)).exp()-(1-H(x))/2


weights = [real(step)*C(real(z)) for z in zs]
left = real(step)*arb(-5).exp()/(real(step).exp()-1)
loss = arb('1e-15')
strip = arb('1e-13')


@lru_cache(maxsize=12)
def values(h):
    assert Q(1, 32) <= h <= 5
    dh = real(h)
    vals = []
    for z in zs:
        p = arb(1)
        u = real(z)
        for _ in range(int((z+5)//h)):
            u -= dh
            p *= H(u)
        assert p > 0
        vals.append(p)
    return vals


def J(p):
    return left+sum(a*b for a,b in zip(p, weights))


def interval(a,b,level=low):
    # Each P_h is log-concave in h. A lower affine interpolant at a
    # has increment >= 2 P_a (P_b - P_a)/(P_b+P_a).
    pa = [(1-loss)*t for t in values(a)]
    j = (1-loss)*left+sum(t*w for t,w in zip(pa,weights))-strip
    if not j > real(level*a):
        return False
    if j > real(level*b):
        return True
    pb = [(1-loss)*t for t in values(b)]
    delta = sum(w*2*x*(y-x)/(y+x) for x,y,w in zip(pa,pb,weights))
    return j+delta > real(level*b)


def cover(a,b,depth=0):
    if interval(a,b):
        yield b
    else:
        if depth >= 38:
            raise ValueError((a,b))
        m = (a+b)/2
        yield from cover(a,m,depth+1)
        yield from cover(m,b,depth+1)


def upper(h=trial):
    assert Q(1,32) <= h <= Q(1,2)
    return (J(values(h))+strip+arb('1e-20'))/real(h)


def verify(points, level=low):
    assert points[0]==Q(1,32) and points[-1]==5
    for a,b in zip(points,points[1:]):
        assert a < b and interval(a,b,level), (a,b)
    return len(points)-1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    from pathlib import Path
    path=Path('partition.txt')
    u=upper()
    print('one-gap upper expression',u,flush=True)
    assert u < real(high)
    if '--build' in sys.argv:
        mesh = [Q(1,32),*cover(Q(1,32),Q(5))]
        path.write_text(''.join(str(x)+'\n' for x in mesh))
        print('built',len(mesh)-1)
    else:
        mesh=list(map(Q,path.read_text().splitlines()))
        print('verified intervals',verify(mesh))
        print('global geometric bracket',float(low),float(high))
