"""Air humidity.

Terminology and symbols follow FAO-56 (Allen et al., 1998, ch. 3).
"""

import math

import numpy as np

__all__ = [
    "saturation_vapour_pressure",
    "actual_vapour_pressure",
    "actual_vapour_pressure_rh",
    "vapour_pressure_deficit",
    "atmospheric_pressure",
    "absolute_humidity",
    "saturation_humidity",
    "relative_humidity",
    "dewpoint_temperature",
    "psychrometric_constant",
]


def saturation_vapour_pressure(T):
    """
    Saturation vapour pressure, e°(T), by the Tetens equation (FAO-56
    eq. 11).

    Parameters
    ----------
    T : float
        Air temperature, in °C.

    Returns
    -------
    es : float
        Saturation vapour pressure, in kPa.
    """
    return 0.6108 * 10 ** ((7.5 * T) / (237.3 + T))


def actual_vapour_pressure(es, RH):
    """
    Actual vapour pressure (ea) from the saturation vapour pressure and the
    relative humidity (FAO-56 eq. 10 solved for ea).

    Parameters
    ----------
    es : float
        Saturation vapour pressure, in kPa.
    RH : float
        Relative humidity, in % (e.g. 65).

    Returns
    -------
    ea : float
        Actual vapour pressure, in kPa.
    """
    return es * (RH / 100)


def actual_vapour_pressure_rh(Tmax, Tmin, RHmax, RHmin):
    """
    Actual vapour pressure (ea) from the daily extremes of temperature and
    relative humidity (FAO-56 eq. 17).

    ea = [e°(Tmin) RHmax/100 + e°(Tmax) RHmin/100] / 2

    Parameters
    ----------
    Tmax, Tmin : float or array_like
        Daily maximum and minimum air temperature, in °C.
    RHmax, RHmin : float or array_like
        Daily maximum and minimum relative humidity, in % (e.g. 84). RHmax
        is paired with Tmin (early morning) and RHmin with Tmax (early
        afternoon).

    Returns
    -------
    ea : float or array_like
        Actual vapour pressure, in kPa.

    Examples
    --------
    FAO-56, Example 18 (Brussels, 6 July):

    >>> round(actual_vapour_pressure_rh(21.5, 12.3, 84, 63), 3)
    1.409
    """
    return (saturation_vapour_pressure(Tmin) * (RHmax / 100)
            + saturation_vapour_pressure(Tmax) * (RHmin / 100)) / 2


def vapour_pressure_deficit(es, ea):
    """
    Vapour pressure deficit (es - ea): how far the air is from saturation,
    proportional to its evaporative demand.

    Parameters
    ----------
    es : float
        Saturation vapour pressure, in kPa.
    ea : float
        Actual vapour pressure, in kPa.

    Returns
    -------
    VPD : float
        Vapour pressure deficit, in kPa.
    """
    return es - ea


def atmospheric_pressure(z):
    """
    Atmospheric pressure (P) from the elevation (FAO-56 eq. 7), a
    simplification of the ideal gas law for a standard atmosphere at 20 °C.

    Parameters
    ----------
    z : float
        Elevation above sea level, in m.

    Returns
    -------
    Patm : float
        Atmospheric pressure, in kPa.
    """
    return 101.3 * ((293 - 0.0065 * z) / 293) ** 5.26


def absolute_humidity(ea, T):
    """
    Absolute humidity: mass of water vapour per unit volume of air.

    Parameters
    ----------
    ea : float
        Actual vapour pressure, in kPa.
    T : float
        Air temperature, in °C (converted to kelvin internally).

    Returns
    -------
    AH : float
        Absolute humidity, in g of H2O per m³ of air.
    """
    T_K = T + 273.15
    return 2168 * ea / T_K


def saturation_humidity(es, T):
    """
    Saturation (absolute) humidity: the maximum mass of water vapour per
    unit volume of air at a given temperature.

    Parameters
    ----------
    es : float
        Saturation vapour pressure, in kPa.
    T : float
        Air temperature, in °C.

    Returns
    -------
    SH : float
        Saturation humidity, in g of H2O per m³ of air.
    """
    T_K = T + 273.15
    return 2168 * es / T_K


def relative_humidity(ea, es):
    """
    Relative humidity (RH, FAO-56 eq. 10): ratio of the actual to the
    saturation vapour pressure.

    Parameters
    ----------
    ea : float
        Actual vapour pressure, in kPa.
    es : float
        Saturation vapour pressure, in kPa.

    Returns
    -------
    RH : float
        Relative humidity, in %.
    """
    return 100 * (ea / es)


def dewpoint_temperature(ea):
    """
    Dewpoint temperature (Tdew): the temperature to which the air must be
    cooled, at constant vapour content, to become saturated (inverse of the
    Tetens equation).

    Parameters
    ----------
    ea : float or array_like
        Actual vapour pressure, in kPa (> 0). Scalar, numpy array or pandas
        Series.

    Returns
    -------
    Tdew : float or array_like
        Dewpoint temperature, in °C, of the same type as `ea` (a Series
        keeps its index).

    Examples
    --------
    >>> round(dewpoint_temperature(1.409), 2)
    12.07
    >>> dewpoint_temperature(np.array([0.6108, 1.409])).round(2).tolist()
    [0.0, 12.07]
    """
    ratio = ea / 0.6108
    x = math.log10(ratio) if np.ndim(ratio) == 0 else np.log10(ratio)
    return (237.3 * x) / (7.5 - x)


def psychrometric_constant(Patm):
    """
    Psychrometric constant (γ, FAO-56 eq. 8).

    Parameters
    ----------
    Patm : float
        Atmospheric pressure, in kPa (see `atmospheric_pressure`).

    Returns
    -------
    gamma : float
        Psychrometric constant, in kPa °C-1.
    """
    return 0.665e-3 * Patm
