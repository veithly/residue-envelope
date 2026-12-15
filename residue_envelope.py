"""Integer bounds for sieving an arithmetic progression with unknown phase."""

from bisect import bisect_right
from math import gcd


def _integer(value, label):
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(label + " must be an integer")
    return value


def _ceil_div(a, b):
    return (a + b - 1) // b


def _remainder(length, rules, scale, extra):
    """A multiscale density interval, valid for every starting position."""
    if not length:
        return 0, 0
    levels = {1 << j for j in range(length.bit_length())}
    levels.add(length)
    levels.update(x for x in extra if x <= length)
    levels = sorted(levels)
    lo = [scale] * len(levels)
    hi = lo.copy()
    for modulus, banned in rules:
        # Descending order keeps child rates from the previous stage.
        for i in range(len(levels) - 1, -1, -1):
            n = levels[i]
            j = bisect_right(levels, n // modulus) - 1
            if j < 0:
                lo[i] = 0
                continue
            den = n * modulus
            debit = _ceil_div(hi[j] * banned * (n + modulus - 1), den)
            credit = lo[j] * banned * (n - modulus + 1) // den
            lo[i] = max(0, lo[i] - debit)
            hi[i] -= credit
    return _ceil_div(lo[-1] * length, scale), hi[-1] * length // scale


def bounds(length, rules, *, step=1, scale=1 << 36, extra=()):
    """Return inclusive bounds (lower, upper) for an unknown starting value.

    Each rule is a pair (modulus, iterable of forbidden residues). Residues
    are normalized and deduplicated within each rule. All moduli must be
    pairwise coprime, and each must be coprime to the (possibly signed)
    nonzero step. Optional extra thresholds are positive integers.
    """
    _integer(length, "length")
    _integer(step, "step")
    _integer(scale, "scale")
    if length < 0 or not step or scale < 1:
        raise ValueError("need nonnegative length, nonzero step and positive scale")
    extra = tuple(_integer(x, "extra threshold") for x in extra)
    if any(x < 1 for x in extra):
        raise ValueError("extra thresholds must be positive")
    period = good = 1
    active = []
    for modulus, residues in rules:
        _integer(modulus, "modulus")
        if modulus < 2 or gcd(period, modulus) != 1 or gcd(step, modulus) != 1:
            raise ValueError("moduli must exceed one and be coprime to one another and the step")
        size = len({_integer(x, "residue") % modulus for x in residues})
        period *= modulus
        good *= modulus - size
        if size:
            active.append((modulus, size))
    if not active or not good:
        exact = length if good else 0
        return exact, exact
    active.sort()
    cycles, rest = divmod(length, period)
    # Each full period has exactly 'good' survivors, whatever the phase.
    base = cycles * good
    if 2 * rest > period:
        a, b = _remainder(period - rest, active, scale, extra)
        return base + max(0, good - b), base + min(rest, good - a)
    a, b = _remainder(rest, active, scale, extra)
    return base + max(a, good - (period - rest)), base + min(b, good)
