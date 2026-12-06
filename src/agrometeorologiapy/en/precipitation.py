"""Precipitation and drought: probabilities, dry spells, SPI and SPEI.

Rainfall probabilities follow the mixed gamma distribution (zeros plus a
gamma distribution of the non-zero totals; Thom, 1958). The drought indices
are the Standardized Precipitation Index, SPI (McKee et al., 1993), and the
Standardized Precipitation-Evapotranspiration Index, SPEI
(Vicente-Serrano et al., 2010).
"""

import math
from statistics import NormalDist

import numpy as np
import pandas as pd

__all__ = [
    "gamma_parameters",
    "gamma_probability",
    "dependable_precipitation",
    "exceedance_probability",
    "dry_spells",
    "spi",
    "spei",
    "drought_category",
]

_EPS = 1e-12
_NORMAL = NormalDist()

# McKee et al. (1993), Table 1: (comparison, bound, class). Wet classes start
# at their lower bound; dry classes at their upper bound (-1.0 is moderately dry).
DROUGHT_CATEGORIES = [
    ('>=', 2.0, "Extremely wet"),
    ('>=', 1.5, "Very wet"),
    ('>=', 1.0, "Moderately wet"),
    ('>', -1.0, "Near normal"),
    ('>', -1.5, "Moderately dry"),
    ('>', -2.0, "Severely dry"),
    ('>=', -np.inf, "Extremely dry"),
]


def _gammainc(a, x):
    """Regularized lower incomplete gamma function P(a, x) (series for
    x < a + 1, continued fraction otherwise; Press et al., 2007, sec. 6.2)."""
    if x <= 0:
        return 0.0
    log_prefactor = -x + a * math.log(x) - math.lgamma(a)
    if x < a + 1:
        ap, term = a, 1.0 / a
        total = term
        for _ in range(1000):
            ap += 1
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return total * math.exp(log_prefactor)
    # Continued fraction for Q(a, x), modified Lentz method.
    tiny = 1e-300
    b = x + 1 - a
    c = 1 / tiny
    d = 1 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return 1.0 - math.exp(log_prefactor) * h


def _fit_gamma(x):
    """(alpha, beta, q) of the mixed gamma distribution; NaN if it cannot be fitted."""
    x = np.asarray(x, dtype=float)
    x = x[~np.isnan(x)]
    if x.size == 0:
        return np.nan, np.nan, np.nan
    positive = x[x > 0]
    q = 1 - positive.size / x.size
    if positive.size < 2:
        return np.nan, np.nan, q
    mean = positive.mean()
    A = math.log(mean) - np.log(positive).mean()
    if A <= 0:
        return np.nan, np.nan, q
    alpha = (1 + math.sqrt(1 + 4 * A / 3)) / (4 * A)
    return alpha, mean / alpha, q


def _gamma_cdf(x, alpha, beta, q):
    if np.isnan(x) or np.isnan(alpha) or np.isnan(beta):
        return np.nan
    return q + (1 - q) * _gammainc(alpha, x / beta) if x > 0 else q


def gamma_parameters(P):
    """
    Parameters of the mixed gamma distribution of precipitation totals
    (Thom, 1958): a probability `q` of zero totals plus a gamma distribution
    of the non-zero totals, fitted by Thom's approximation of the maximum
    likelihood estimates:

    A = ln(mean) - mean(ln x),  alpha = [1 + sqrt(1 + 4A/3)] / (4A),
    beta = mean / alpha

    Parameters
    ----------
    P : array_like
        Precipitation totals of one period (e.g. the January totals of each
        year, or the 10-day totals of one dekad), in mm. Zeros are allowed;
        NaN is ignored.

    Returns
    -------
    dict
        'alpha' (shape, dimensionless), 'beta' (scale, mm) and 'q'
        (probability of zero precipitation, 0-1). 'alpha' and 'beta' are NaN
        when there are fewer than two non-zero values (or all are equal).

    Examples
    --------
    >>> p = gamma_parameters([0, 52, 80, 95, 110, 140, 160, 210, 250, 330])
    >>> round(p['alpha'], 3), round(p['beta'], 2), round(p['q'], 2)
    (3.561, 44.53, 0.1)
    """
    alpha, beta, q = _fit_gamma(P)
    return {'alpha': float(alpha), 'beta': float(beta), 'q': float(q)}


def gamma_probability(x, alpha, beta, q=0.0):
    """
    Probability of precipitation less than or equal to `x`, by the mixed
    gamma distribution:

    F(x) = q + (1 - q) G(x; alpha, beta)

    where G is the gamma cumulative distribution function. The probability
    of exceeding `x` is 1 - F(x).

    Parameters
    ----------
    x : float or array_like
        Precipitation, in mm.
    alpha, beta : float
        Shape and scale (mm) of the gamma distribution (`gamma_parameters`).
    q : float, optional
        Probability of zero precipitation, 0-1. Default 0.

    Returns
    -------
    F : float or numpy.ndarray
        Non-exceedance probability, 0-1.

    Examples
    --------
    >>> round(gamma_probability(100, alpha=2.0, beta=50.0), 4)
    0.594
    """
    F = np.vectorize(_gamma_cdf, otypes=[float])(x, alpha, beta, q)
    return F.item() if F.ndim == 0 else F


def _gamma_quantile(F, alpha, beta, q):
    """x such that the mixed gamma non-exceedance probability is F."""
    if np.isnan(F) or np.isnan(alpha) or np.isnan(beta):
        return np.nan
    if F <= q:
        return 0.0
    if F >= 1:
        return np.inf
    target = (F - q) / (1 - q)
    lo, hi = 0.0, alpha * beta
    while _gammainc(alpha, hi / beta) < target:
        lo, hi = hi, 2 * hi
    for _ in range(200):
        mid = (lo + hi) / 2
        if _gammainc(alpha, mid / beta) < target:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-10 * max(hi, 1.0):
            break
    return (lo + hi) / 2


def dependable_precipitation(alpha, beta, q=0.0, probability=0.75):
    """
    Dependable precipitation: the amount equalled or exceeded with a given
    probability, by the mixed gamma distribution. It is the inverse of
    `gamma_probability` at F = 1 - probability. With probability 0.75 it is
    the precipitation expected in 3 years out of 4, the usual design value
    in irrigation and crop planning.

    Parameters
    ----------
    alpha, beta : float
        Shape and scale (mm) of the gamma distribution (`gamma_parameters`).
    q : float, optional
        Probability of zero precipitation, 0-1. Default 0.
    probability : float or array_like, optional
        Exceedance probability, 0-1. Default 0.75.

    Returns
    -------
    P : float or numpy.ndarray
        Dependable precipitation, in mm (0 when the exceedance probability is
        not greater than 1 - q).

    Examples
    --------
    >>> round(dependable_precipitation(alpha=2.0, beta=50.0, probability=0.75), 1)
    48.1
    """
    P = np.vectorize(_gamma_quantile, otypes=[float])(1 - np.asarray(probability, dtype=float), alpha, beta, q)
    return P.item() if P.ndim == 0 else P


def exceedance_probability(P):
    """
    Empirical exceedance probability of each value, by the Kimball (Weibull)
    plotting position:

    P(X >= x_m) = m / (n + 1)

    where m is the rank of the value in decreasing order (1 = largest) and
    n the number of values. Ties get the smallest rank of the group.

    Parameters
    ----------
    P : array_like or pandas.Series
        Precipitation totals, in mm (NaN is ignored and stays NaN).

    Returns
    -------
    probability : numpy.ndarray or pandas.Series
        Exceedance probability of each value (0-1), in the original order
        (a Series keeps its index).

    Examples
    --------
    >>> exceedance_probability([100, 300, 200]).round(2).tolist()
    [0.75, 0.25, 0.5]
    """
    s = pd.Series(P, dtype=float) if not isinstance(P, pd.Series) else P.astype(float)
    n = s.notna().sum()
    probability = s.rank(ascending=False, method='min') / (n + 1)
    return probability if isinstance(P, pd.Series) else probability.to_numpy()


def dry_spells(P, threshold=1.0, min_length=5):
    """
    Dry spells: runs of consecutive days with precipitation below
    `threshold`.

    Parameters
    ----------
    P : array_like or pandas.Series
        Daily precipitation, in mm, in chronological order. Missing days
        (NaN) end a spell and are not counted as dry.
    threshold : float, optional
        A day is dry when P < threshold, in mm. Default 1.0.
    min_length : int, optional
        Shortest spell returned, in days. Default 5 (shorter runs are
        rarely agronomically relevant; spells are often grouped into
        classes such as 5-7, 8-10, 11-15 and > 15 days).

    Returns
    -------
    spells : pandas.DataFrame
        One row per spell: 'start', 'end' (first and last dry day: index
        labels of a Series, or positions of an array) and 'length' (days).

    Examples
    --------
    >>> P = [10, 0, 0, 0.5, 0, 0, 0, 12, 0, 0, 3]
    >>> dry_spells(P, min_length=3)
       start  end  length
    0      1    6       6
    """
    s = pd.Series(P, dtype=float) if not isinstance(P, pd.Series) else P.astype(float)
    dry = (s < threshold).to_numpy()  # NaN < threshold is False
    edges = np.diff(np.concatenate(([0], dry.astype(int), [0])))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1) - 1
    lengths = ends - starts + 1
    keep = lengths >= min_length
    starts, ends, lengths = starts[keep], ends[keep], lengths[keep]
    labels = s.index if isinstance(P, pd.Series) else np.arange(len(s))
    return pd.DataFrame({'start': labels[starts], 'end': labels[ends], 'length': lengths})


def _accumulate(x, scale):
    """Moving sum over `scale` periods (NaN for the first scale - 1)."""
    out = np.full(x.shape, np.nan)
    if scale > x.size:
        return out
    c = np.convolve(x, np.ones(scale), mode='valid')
    out[scale - 1:] = c
    return out


def _months(P, start_month):
    if isinstance(P, pd.Series) and isinstance(P.index, pd.DatetimeIndex):
        return P.index.month.to_numpy()
    return (start_month - 1 + np.arange(len(P))) % 12 + 1


def _standardize(F):
    """Standard normal quantile of the probabilities F (NaN kept)."""
    F = np.clip(F, _EPS, 1 - _EPS)
    return np.array([np.nan if np.isnan(f) else _NORMAL.inv_cdf(f) for f in F])


def _output(index, P):
    return pd.Series(index, index=P.index, name=None) if isinstance(P, pd.Series) else index


def spi(P, scale=3, start_month=1):
    """
    Standardized Precipitation Index, SPI (McKee et al., 1993).

    The precipitation is summed over `scale` months; for each calendar
    month, the mixed gamma distribution (`gamma_parameters`) is fitted to
    the totals of all years, and the non-exceedance probability of each
    total is transformed to the standard normal variable. SPI < 0 is drier
    and SPI > 0 wetter than the median; see `drought_category`.

    The gamma distribution is fitted by Thom's approximation of the maximum
    likelihood estimates, as in McKee et al. (1993). The SPEI R package
    fits it by probability weighted moments by default, which gives
    slightly different values (typically a few hundredths).

    Parameters
    ----------
    P : array_like or pandas.Series
        Monthly precipitation, in mm, in chronological order. A Series with
        a DatetimeIndex gives the months; otherwise they come from
        `start_month`. Ideally 30 years or more.
    scale : int, optional
        Accumulation period, in months (e.g. 1, 3, 6, 12). Default 3.
    start_month : int, optional
        Calendar month of the first value (1-12), when `P` has no
        DatetimeIndex. Default 1.

    Returns
    -------
    SPI : numpy.ndarray or pandas.Series
        SPI of each month (dimensionless); NaN for the first scale - 1
        months and where the distribution cannot be fitted.

    Examples
    --------
    >>> import numpy as np
    >>> P = np.random.default_rng(1).gamma(2.0, 50.0, size=12 * 40)
    >>> index = spi(P, scale=3)
    >>> int(np.isnan(index).sum()), round(float(np.nanmean(index)), 1)
    (2, 0.0)
    """
    x = np.asarray(P, dtype=float)
    acc = _accumulate(x, scale)
    months = _months(P, start_month)
    F = np.full(x.shape, np.nan)
    for m in range(1, 13):
        sel = months == m
        alpha, beta, q = _fit_gamma(acc[sel])
        F[sel] = [_gamma_cdf(v, alpha, beta, q) for v in acc[sel]]
    return _output(_standardize(F), P)


def _fit_loglogistic(x):
    """(xi, alpha, k) of the three-parameter log-logistic distribution, in the
    generalized logistic form of Hosking (1986), from unbiased probability
    weighted moments (Begueria et al., 2014)."""
    x = np.sort(x[~np.isnan(x)])
    n = x.size
    if n < 3:
        return np.nan, np.nan, np.nan
    j = np.arange(n)
    b0 = x.mean()
    b1 = np.mean(j / (n - 1) * x)
    b2 = np.mean(j * (j - 1) / ((n - 1) * (n - 2)) * x)
    l2, l3 = 2 * b1 - b0, 6 * b2 - 6 * b1 + b0
    if not l2 > 0:
        return np.nan, np.nan, np.nan
    k = -l3 / l2
    if abs(k) < 1e-6:
        return b0, l2, 0.0
    alpha = l2 * math.sin(k * math.pi) / (k * math.pi)
    xi = b0 - alpha * (1 / k - math.pi / math.sin(k * math.pi))
    return xi, alpha, k


def _loglogistic_cdf(x, xi, alpha, k):
    if k == 0:
        y = (x - xi) / alpha
    else:
        with np.errstate(invalid='ignore', divide='ignore'):
            y = -np.log(1 - k * (x - xi) / alpha) / k
        # Beyond the bound of the distribution: F = 0 (k < 0) or 1 (k > 0).
        outside = 1 - k * (x - xi) / alpha <= 0
        y = np.where(outside, np.inf if k > 0 else -np.inf, y)
    with np.errstate(over='ignore'):
        return 1 / (1 + np.exp(-y))


def spei(P, PET, scale=3, start_month=1):
    """
    Standardized Precipitation-Evapotranspiration Index, SPEI
    (Vicente-Serrano et al., 2010).

    Like the SPI, but on the climatic water balance D = P - PET, summed over
    `scale` months. For each calendar month a three-parameter log-logistic
    distribution is fitted, and its non-exceedance probability is
    transformed to the standard normal variable. The distribution is used
    in the generalized logistic form of Hosking (1986), fitted by unbiased
    probability weighted moments (Begueria et al., 2014), as in the SPEI R
    package; this form also fits samples with negative skewness:

    F(x) = 1 / (1 + exp(-y)),  y = -ln[1 - k (x - xi) / alpha] / k

    with location xi, scale alpha and shape k from the L-moments
    (k = -tau3).

    Parameters
    ----------
    P, PET : array_like or pandas.Series
        Monthly precipitation and potential (or reference)
        evapotranspiration, in mm, in chronological order and of the same
        length. A Series `P` with a DatetimeIndex gives the months;
        otherwise they come from `start_month`.
    scale : int, optional
        Accumulation period, in months. Default 3.
    start_month : int, optional
        Calendar month of the first value (1-12), when `P` has no
        DatetimeIndex. Default 1.

    Returns
    -------
    SPEI : numpy.ndarray or pandas.Series
        SPEI of each month (dimensionless); NaN for the first scale - 1
        months and where the distribution cannot be fitted.

    Examples
    --------
    >>> import numpy as np
    >>> rng = np.random.default_rng(1)
    >>> P, PET = rng.gamma(2.0, 50.0, size=480), rng.normal(90.0, 15.0, size=480)
    >>> index = spei(P, PET, scale=6)
    >>> int(np.isnan(index).sum()), round(float(np.nanmean(index)), 1)
    (5, 0.0)
    """
    x = np.asarray(P, dtype=float)
    pet = np.asarray(PET, dtype=float)
    if x.shape != pet.shape:
        raise ValueError("P and PET must have the same length.")
    acc = _accumulate(x - pet, scale)
    months = _months(P, start_month)
    F = np.full(x.shape, np.nan)
    for m in range(1, 13):
        sel = months == m
        xi, alpha, k = _fit_loglogistic(acc[sel])
        F[sel] = np.nan if np.isnan(k) else _loglogistic_cdf(acc[sel], xi, alpha, k)
    return _output(_standardize(F), P)


def drought_category(index):
    """
    Class of an SPI or SPEI value (McKee et al., 1993): 'Extremely wet'
    (>= 2), 'Very wet' (1.5 to 1.99), 'Moderately wet' (1.0 to 1.49), 'Near
    normal' (-0.99 to 0.99), 'Moderately dry' (-1.0 to -1.49), 'Severely
    dry' (-1.5 to -1.99) and 'Extremely dry' (<= -2). As in the table, the
    value is first rounded to two decimals.

    Parameters
    ----------
    index : float or array_like
        SPI or SPEI value(s).

    Returns
    -------
    category : str or numpy.ndarray of str
        Class name ('' for NaN).

    Examples
    --------
    >>> drought_category(-1.7)
    'Severely dry'
    >>> drought_category([2.1, 0.3, -1.0]).tolist()
    ['Extremely wet', 'Near normal', 'Moderately dry']
    """
    v = np.round(np.asarray(index, dtype=float), 2)
    conditions = [v >= bound if op == '>=' else v > bound for op, bound, _ in DROUGHT_CATEGORIES]
    out = np.select(conditions, [name for _, _, name in DROUGHT_CATEGORIES], default='')
    return str(out) if out.ndim == 0 else out
