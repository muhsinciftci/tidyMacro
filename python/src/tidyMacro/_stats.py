"""Distribution functions needed by the tests (no R twin; R uses pf/pchisq).

Regularized incomplete beta and gamma functions (continued fractions /
series, as in Numerical Recipes), accurate to about machine precision, so
the package needs no SciPy.
"""

from __future__ import annotations

import math

_EPS = 1e-16
_FPMIN = 1e-300
_MAXIT = 10000


def _betacf(a: float, b: float, x: float) -> float:
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < _FPMIN:
        d = _FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, _MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = _FPMIN if abs(d) < _FPMIN else d
        c = 1.0 + aa / c
        c = _FPMIN if abs(c) < _FPMIN else c
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = _FPMIN if abs(d) < _FPMIN else d
        c = 1.0 + aa / c
        c = _FPMIN if abs(c) < _FPMIN else c
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < _EPS:
            break
    return h


def betainc_reg(a: float, b: float, x: float) -> float:
    """I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbt = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
           + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbt) * _betacf(b, a, 1.0 - x) / b


def pf_upper(f: float, df1: float, df2: float) -> float:
    """R's pf(f, df1, df2, lower.tail = FALSE)."""
    if math.isnan(f):
        return math.nan
    if f <= 0.0:
        return 1.0
    if math.isinf(f):
        return 0.0
    return betainc_reg(df2 / 2.0, df1 / 2.0, df2 / (df2 + df1 * f))


def _gammainc_upper(a: float, x: float) -> float:
    """Q(a, x), the regularized upper incomplete gamma function."""
    if x <= 0.0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1.0:                       # series for P, then 1 - P
        ap, s = a, 1.0 / a
        de = s
        for _ in range(_MAXIT):
            ap += 1.0
            de *= x / ap
            s += de
            if abs(de) < abs(s) * _EPS:
                break
        return 1.0 - s * math.exp(-x + a * math.log(x) - gln)
    b = x + 1.0 - a                       # continued fraction for Q
    c = 1.0 / _FPMIN
    d = 1.0 / b
    h = d
    for i in range(1, _MAXIT + 1):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = _FPMIN if abs(d) < _FPMIN else d
        c = b + an / c
        c = _FPMIN if abs(c) < _FPMIN else c
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < _EPS:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def pchisq_upper(q: float, df: float) -> float:
    """R's pchisq(q, df, lower.tail = FALSE)."""
    if math.isnan(q):
        return math.nan
    return _gammainc_upper(df / 2.0, q / 2.0)


def pt_two_sided(t: float, df: float) -> float:
    """R's 2 * pt(abs(t), df, lower.tail = FALSE); df = Inf is the normal."""
    if math.isnan(t) or math.isnan(df):
        return math.nan
    t = abs(t)
    if math.isinf(df):
        return math.erfc(t / math.sqrt(2.0))
    if math.isinf(t):
        return 0.0
    return betainc_reg(df / 2.0, 0.5, df / (df + t * t))


def qt(p: float, df: float) -> float:
    """R's qt(p, df) for 0.5 <= p < 1 (upper quantiles, as used for bands);
    df = Inf is the normal quantile. Bisection on the incomplete beta."""
    from . import _core
    if math.isnan(p) or math.isnan(df):
        return math.nan
    if math.isinf(df):
        return _core.qnorm(p)
    if p == 0.5:
        return 0.0
    if not 0.5 < p < 1.0:
        raise ValueError("qt: p must lie in [0.5, 1).")
    target = 2.0 * (1.0 - p)                     # two-sided tail probability
    lo, hi = 0.0, 1.0
    while pt_two_sided(hi, df) > target:
        lo, hi = hi, hi * 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid in (lo, hi):
            break
        if pt_two_sided(mid, df) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
