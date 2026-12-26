"""Independent checks, rejection tests and equivalent representations."""
from fractions import Fraction as Q
from pathlib import Path
import json
from flint import arb, ctx
import geometric as g
import lower
import word


def reject(action):
    try:
        action()
    except (AssertionError,ValueError):
        return
    raise RuntimeError('bad certificate accepted')


def main():
    sample = json.loads(Path('sample.json').read_text())
    lo,hi = word.verify(sample,'1.78891249')
    assert lo > arb('1.78891248')
    reject(lambda: word.verify(sample))
    for update in [dict(period='0'),dict(period='-1'),dict(nodes=True),dict(logs=[]),
                   dict(past=0),dict(past=1),dict(future=1),dict(logs=[0]),dict(extra=2)]:
        reject(lambda: word.verify(dict(sample,**update),'2'))
    print('rejected nine malformed/insufficient inputs and one false separation')
    # Same word doubled, and a change of time units.
    spec = dict(sample,period='950502/1000000',logs=['19/100','665251/1000000'],
                nodes=36,past=57,future=19,bits=180)
    a,b=word.bounds(spec)
    assert a > lo and b < hi
    print('doubled and rescaled enclosure',a,b)
    # The first two logs decrease. Rotate by one slot, moving it to the next period.
    spec = dict(spec,period='7/5',logs=['1/4','0','7/10'])
    c,d=word.bounds(spec)
    e,f=word.bounds(dict(spec,logs=['0','7/10','33/20']))
    assert not (c > f or e > d)
    assert d-c < arb('1e-14') and f-e < arb('1e-14')
    print('nonmonotone cyclic check',c,d)
    points=list(map(Q,Path('partition.txt').read_text().splitlines()))
    reject(lambda:g.verify(points[1:]))
    reject(lambda:g.verify(points[:-1]))
    reject(lambda:g.verify([points[0],points[0],*points[1:]]))
    reject(lambda:g.verify([points[0],points[-1]]))
    reject(lambda:g.verify([Q(1,32),Q(5)],Q(2)))
    reject(lambda:lower.verify(arb('1.6300')))
    print('rejected four broken partitions and two excessive lower targets')
    # No log-mesh interpolation here. Trapezoid over the period itself.
    for a in ['475251/1000000','12/25','7/10','1/4']:
        h=Q(a)
        l,u=word.bounds(dict(sample,period=a,nodes=25,past=170,future=40))
        raw=g.J(g.values(h))/g.real(h)
        assert abs(raw-l)<arb('1e-12') and abs(raw-u)<arb('1e-12')
    print('four independent phase comparisons within 1e-12')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    main()
