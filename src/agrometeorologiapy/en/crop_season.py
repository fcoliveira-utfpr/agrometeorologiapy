"""Crop season driven by daily weather: growth stages from thermal time,
FAO-56 single crop coefficient, root growth and daily root-zone depletion
balance (Allen et al., 1998), with optional irrigation, and the water
satisfaction index and relative yield of the season (FAO-33)."""

import numpy as np
import pandas as pd

from .crop_yield import attainable_yield, potential_yield
from .degree_days import growing_degree_days

__all__ = ["simulate_season", "simulate_seasons", "season_summary", "season_yield", "water_at_sowing"]

_STAGES = ("initial", "development", "mid-season", "late season")


def simulate_season(df, eto, sowing, TT=1500, Tb=10, Tu=None, Kc=(0.30, 1.20, 0.60),
                    stage_ends=(0.20, 0.47, 0.80, 1.0), AWC_per_m=130, root_depth=(0.15, 1.0),
                    p=0.55, water=1.0, irrigate=False, max_days=250, partial=False):
    """
    Daily soil water balance of a crop from sowing to maturity (FAO-56).

    The default values describe grain maize on a soil of medium to high
    water capacity.

    Parameters
    ----------
    df : pandas.DataFrame
        Daily weather with a DatetimeIndex and the columns Tmax, Tmin (°C)
        and P (mm).
    eto : pandas.Series
        Daily reference evapotranspiration (mm), with the same index.
    sowing : str or date
        Sowing date.
    TT, Tb : float, optional
        Thermal requirement from sowing to maturity (°C·day) and base
        temperature (°C).
    Tu : float, optional
        Upper temperature limit of the degree-days (°C). Default None.
    Kc : tuple, optional
        Crop coefficients of the initial, mid and end stages.
    stage_ends : tuple, optional
        Fraction of TT accumulated at the end of each of the four stages.
    AWC_per_m : float, optional
        Available water capacity per metre of soil (mm/m).
    root_depth : tuple, optional
        Rooting depth at sowing and from the mid-season on (m).
    p : float, optional
        Fraction of the available water that can be depleted without stress
        at ETc = 5 mm/day.
    water : float, optional
        Fraction of the available water in the soil at sowing (0 to 1).
    irrigate : bool, optional
        If True, refills the root zone whenever the depletion exceeds RAW.
    max_days : int, optional
        Longest season considered (days).
    partial : bool, optional
        If True, a season that has not reached maturity is returned up to
        the last day available; if False (default) the result is None.

    Returns
    -------
    days : pandas.DataFrame or None
        One row per day: stage, GDD (accumulated, °C·day), Kc, ETc, ETa,
        Ks, TAW, RAW, Dr (root-zone depletion), P, I (irrigation) and DP
        (percolation below the maximum rooting depth), in mm. None if the
        crop does not reach maturity.

    Notes
    -----
    There is no surface runoff: all the rain enters the soil. The soil below
    the roots is a second store, refilled by the water that drains from the
    root zone and explored as the roots deepen.

    Examples
    --------
    >>> idx = pd.date_range("2021-01-01", periods=120)
    >>> df = pd.DataFrame({"Tmax": 30.0, "Tmin": 20.0, "P": 0.0}, index=idx)
    >>> days = simulate_season(df, pd.Series(5.0, index=idx), "2021-01-01")
    >>> len(days), float(days["ETa"].sum()) < float(days["ETc"].sum())
    (100, True)
    """
    if not 0 <= water <= 1:
        raise ValueError("water must be between 0 and 1")
    sowing = pd.Timestamp(sowing)
    w = df.loc[sowing:sowing + pd.Timedelta(days=max_days)]
    if w.empty or w.index[0] != sowing:
        raise ValueError(f"no weather data on the sowing date ({sowing:%Y-%m-%d})")

    gdd = np.cumsum(growing_degree_days(w["Tmax"].values, w["Tmin"].values, Tb, Tu))
    mature = np.flatnonzero(gdd >= TT)
    if mature.size:
        n = int(mature[0]) + 1
    elif np.isnan(gdd[-1]):
        raise ValueError("missing values in Tmax or Tmin during the season")
    elif partial:
        n = len(w)
    else:
        return None
    gdd, w = gdd[:n], w.iloc[:n]
    rain_all, eto = w["P"].to_numpy(float), eto.reindex(w.index).to_numpy(float)
    if np.isnan(rain_all).any() or np.isnan(eto).any():
        raise ValueError("missing values in P or eto during the season")
    frac = gdd / TT

    # Kc: constant, rising linearly, constant, falling linearly (FAO-56 Fig. 25)
    e1, e2, e3, _ = stage_ends
    k_ini, k_mid, k_end = Kc
    limits = [frac <= e1, frac <= e2, frac <= e3]
    kc_day = np.select(limits, [k_ini, k_ini + (k_mid - k_ini) * (frac - e1) / (e2 - e1), k_mid],
                       k_mid + (k_end - k_mid) * (frac - e3) / (1 - e3))
    stage = np.select(limits, _STAGES[:3], _STAGES[3])
    # Roots deepen linearly in thermal time until the start of the mid-season
    zr = root_depth[0] + (root_depth[1] - root_depth[0]) * np.clip(frac / e2, 0, 1)

    # Two stores: the root zone (depletion dr) and the soil below it, down to
    # the maximum rooting depth (deficit below); both start with `water`
    rows, z = [], root_depth[0]
    dr = (1 - water) * AWC_per_m * root_depth[0]
    below = (1 - water) * AWC_per_m * (root_depth[1] - root_depth[0])
    for i in range(n):
        if zr[i] > z:                        # roots reach new soil and its deficit
            share = (zr[i] - z) / (root_depth[1] - z)
            dr, below, z = dr + share * below, (1 - share) * below, zr[i]
        etc = kc_day[i] * eto[i]
        taw = AWC_per_m * zr[i]
        raw = np.clip(p + 0.04 * (5 - etc), 0.1, 0.8) * taw     # FAO-56 Table 22 note
        rain, irr = rain_all[i], 0.0
        if irrigate and dr > raw:
            irr, dr = dr, 0.0                # refill to field capacity
        ks = 1.0 if dr <= raw else max((taw - dr) / (taw - raw), 0.0)
        eta = ks * etc
        dr_new = dr - rain + eta
        drain = max(-dr_new, 0.0)            # water beyond field capacity drains
        dr = min(max(dr_new, 0.0), taw)
        perc = max(drain - below, 0.0)       # and first refills the soil below
        below = max(below - drain, 0.0)
        rows.append((stage[i], gdd[i], kc_day[i], etc, eta, ks, taw, raw, dr, rain, irr, perc))
    return pd.DataFrame(rows, index=w.index,
                        columns=["stage", "GDD", "Kc", "ETc", "ETa", "Ks", "TAW", "RAW",
                                 "Dr", "P", "I", "DP"])


def water_at_sowing(df, eto, sowing, Kc_before=0.9, AWC=130, p=0.55):
    """
    Fraction of the available water in the soil on the sowing date.

    Runs a daily balance over the 365 days before sowing, under a cover of
    constant Kc, starting from a full soil.

    Parameters
    ----------
    df : pandas.DataFrame
        Daily weather with a DatetimeIndex and the column P (mm). A series
        that starts less than 365 days before sowing is used from its start.
    eto : pandas.Series
        Daily reference evapotranspiration (mm), with the same index.
    sowing : str or date
        Sowing date.
    Kc_before : float, optional
        Mean Kc of the land cover before sowing (about 0.9 after another
        crop, 0.3 for fallow or bare soil).
    AWC : float, optional
        Available water capacity of the soil (mm).
    p : float, optional
        Fraction of AWC that can be depleted without stress.

    Returns
    -------
    water : float
        From 0 (dry) to 1 (field capacity).

    Examples
    --------
    >>> idx = pd.date_range("2020-01-01", "2020-12-31")
    >>> df = pd.DataFrame({"P": 10.0}, index=idx)
    >>> float(water_at_sowing(df, pd.Series(5.0, index=idx), "2020-12-31"))
    1.0
    """
    sowing = pd.Timestamp(sowing)
    past = slice(sowing - pd.Timedelta(days=365), sowing - pd.Timedelta(days=1))
    rain_all = df.loc[past, "P"].to_numpy(float)
    etc_all = Kc_before * eto.loc[past].to_numpy(float)
    if len(rain_all) != len(etc_all):
        raise ValueError("df and eto must have the same days")
    if np.isnan(rain_all).any() or np.isnan(etc_all).any():
        raise ValueError("missing values in P or eto before sowing")
    dr, raw = 0.0, p * AWC
    for rain, etc in zip(rain_all, etc_all):
        ks = 1.0 if dr <= raw else max((AWC - dr) / (AWC - raw), 0.0)
        dr = min(max(dr - rain + ks * etc, 0.0), AWC)
    return 1 - dr / AWC


def simulate_seasons(df, eto, sowing, years, crop=None, water=None, Kc_before=0.9, irrigate=False):
    """
    The same crop and sowing day in many years (see `simulate_season`).

    Parameters
    ----------
    df, eto
        Daily weather and reference evapotranspiration, as in
        `simulate_season`.
    sowing : tuple
        Month and day of sowing, for example ``(3, 1)`` for 1 March.
    years : iterable of int
        Sowing years.
    crop : dict, optional
        Parameters of `simulate_season` that differ from its defaults, for
        example ``{"TT": 1350, "Kc": (0.40, 1.15, 0.50)}``.
    water : float, optional
        Fraction of the available water at sowing, the same in all years.
        If None (default), estimated for each year with `water_at_sowing`.
    Kc_before : float, optional
        Kc of the land cover before sowing, used when `water` is None.
    irrigate : bool, optional
        As in `simulate_season`.

    Returns
    -------
    seasons : dict
        {year: DataFrame of `simulate_season`}. Years in which the crop does
        not reach maturity are left out.
    """
    crop, seasons = dict(crop or {}), {}
    for year in years:
        day = pd.Timestamp(year, *sowing)
        w0 = water_at_sowing(df, eto, day, Kc_before) if water is None else water
        days = simulate_season(df, eto, day, water=w0, irrigate=irrigate, **crop)
        if days is not None:
            seasons[year] = days
    return seasons


def season_summary(days, ky=1.25):
    """
    Totals, water requirement satisfaction index and relative yield of a
    season.

    Parameters
    ----------
    days : pandas.DataFrame
        Result of `simulate_season`.
    ky : float, optional
        Yield response factor for the whole season (FAO-33). Default 1.25
        (maize).

    Returns
    -------
    dict
        days, ETc, ETa, P and I (mm), n_irrigations, WRSI (ETa/ETc),
        WRSI_ini and WRSI_mid (initial and mid-season stages; NaN if the
        season has not reached them) and relative_yield,
        1 - ky (1 - ETa/ETc), not less than 0.

    Examples
    --------
    >>> idx = pd.date_range("2021-01-01", periods=120)
    >>> df = pd.DataFrame({"Tmax": 30.0, "Tmin": 20.0, "P": 10.0}, index=idx)
    >>> s = season_summary(simulate_season(df, pd.Series(5.0, index=idx), "2021-01-01"))
    >>> s["days"], round(s["relative_yield"], 2)
    (100, 1.0)
    """
    etc, eta = float(days["ETc"].sum()), float(days["ETa"].sum())
    by_stage = days.groupby("stage")[["ETa", "ETc"]].sum()
    wrsi = (by_stage["ETa"] / by_stage["ETc"]).reindex(list(_STAGES))
    return {"days": len(days), "ETc": etc, "ETa": eta,
            "P": float(days["P"].sum()), "I": float(days["I"].sum()),
            "n_irrigations": int((days["I"] > 0).sum()), "WRSI": eta / etc,
            "WRSI_ini": float(wrsi["initial"]), "WRSI_mid": float(wrsi["mid-season"]),
            "relative_yield": max(1 - ky * (1 - eta / etc), 0.0)}


def season_yield(days, df, lat, pathway="C4", LAI=5.0, HI=0.45, moisture=13.0, ky=(0.4, 0.4, 1.5, 0.5)):
    """
    Potential and water-limited yield of a simulated season by the FAO
    Agro-Ecological Zone model.

    The potential yield comes from the daily temperature and radiation
    between sowing and maturity (`potential_yield`) and is reduced by the
    water deficit of each growth stage (`attainable_yield`). The default
    values describe grain maize.

    Parameters
    ----------
    days : pandas.DataFrame
        Result of `simulate_season`, up to maturity.
    df : pandas.DataFrame
        Daily weather with the columns Tmean (°C) and Rs (MJ m-2 day-1).
    lat : float
        Latitude, in decimal degrees (south negative).
    pathway : str, optional
        Photosynthetic pathway, 'C3' or 'C4'.
    LAI, HI, moisture : float, optional
        Maximum leaf area index, harvest index and grain moisture (%).
    ky : tuple, optional
        Yield response factors of the four stages (FAO-33).

    Returns
    -------
    Yp, Yw : float
        Potential and water-limited yield, in kg/ha.

    Examples
    --------
    >>> idx = pd.date_range("2021-01-01", periods=120)
    >>> df = pd.DataFrame({"Tmax": 30.0, "Tmin": 20.0, "Tmean": 25.0, "P": 10.0, "Rs": 20.0}, index=idx)
    >>> days = simulate_season(df, pd.Series(5.0, index=idx), "2021-01-01")
    >>> Yp, Yw = season_yield(days, df, lat=-23)
    >>> Yp == Yw > 5000
    True
    """
    Yp = potential_yield(df.loc[days.index, ["Tmean", "Rs"]], lat, pathway, LAI=LAI, HI=HI,
                         moisture=moisture, interval="d").attrs["Yp"]
    stage = days.groupby("stage")[["ETa", "ETc"]].sum().reindex(list(_STAGES))
    Yw = attainable_yield(Yp, stage["ETa"].values, stage["ETc"].values, list(ky)).attrs["Yw"]
    return Yp, Yw
