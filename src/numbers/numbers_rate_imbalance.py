"""Number definitions for the difference between the two removal estimates in Figure 6."""
import math

IMBALANCE = 'rate_imbalance.json'


def sig2(x):
    """Two significant digits, keeping a trailing zero (0.0398 -> 0.040)."""
    places = max(0, 1 - int(math.floor(math.log10(abs(x)))))
    return f'{x:.{places}f}'


def span(group):
    def get(d):
        g = d['groups'][group]
        assert g['min'] > 0 and g['max'] >= g['min'] and g['n'] > 0
        return (g['min'], g['max'])
    return get


def text_range(v):
    lo, hi = v
    return f'{sig2(lo)}--{sig2(hi)}'


ENTRIES = [
    dict(name='nLfImbBulk', file=IMBALANCE, key=span('bulk'), fmt=text_range,
         note='Fig. 6(a) caption: change of the rate ratio of every bulk point of the panel when the budget imbalance counts as removal'),
    dict(name='nLfImbWall', file=IMBALANCE, key=span('wall'), fmt=text_range,
         note='Fig. 6(a) caption: change of the rate ratio of every heated-wall point of the panel when the budget imbalance counts as removal'),
]
