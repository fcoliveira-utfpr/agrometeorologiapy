"""Weather data from web services, ready for the other functions."""

import hashlib
import json
import os
import ssl
from datetime import date, timedelta
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

__all__ = ["get_nasa_power", "get_nasa_power_hourly", "quantile_map"]

_POWER_URL = "https://power.larc.nasa.gov/api/temporal/daily/point"
_POWER_HOURLY_URL = "https://power.larc.nasa.gov/api/temporal/hourly/point"

# Column of the result -> parameter of NASA POWER (community AG)
_POWER = {
    "Tmean": "T2M", "Tmax": "T2M_MAX", "Tmin": "T2M_MIN", "Tdew": "T2MDEW",
    "RH": "RH2M", "q": "QV2M", "P": "PRECTOTCORR", "u2": "WS2M", "u10": "WS10M",
    "Patm": "PS", "Rs": "ALLSKY_SFC_SW_DWN", "Rso": "CLRSKY_SFC_SW_DWN",
    "Rl_down": "ALLSKY_SFC_LW_DWN", "Ra": "TOA_SW_DWN",
}
_POWER_HOURLY = {
    "T": "T2M", "Tdew": "T2MDEW", "RH": "RH2M", "P": "PRECTOTCORR", "u2": "WS2M",
    "u10": "WS10M", "Patm": "PS", "Rs": "ALLSKY_SFC_SW_DWN",
}
_DEFAULT = ("Tmean", "Tmax", "Tmin", "Tdew", "RH", "P", "u2", "Rs")
_REVISION_DAYS = 120    # NASA replaces its near-real-time values after some months


def _cache_folder():
    folder = os.environ.get("AGROMETEOROLOGIAPY_CACHE")
    return Path(folder) if folder else Path.home() / ".cache" / "agrometeorologiapy"


def _is_final(downloaded, end):
    """A copy can be reused if made long after its last day, or made today."""
    downloaded = date.fromisoformat(downloaded)
    return downloaded == date.today() or downloaded - end > timedelta(days=_REVISION_DAYS)


def _request(url, query):
    """GET with the standard library, using the certificates of certifi if installed."""
    try:
        import certifi
        context = ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        context = ssl.create_default_context()
    request = Request(f"{url}?{urlencode(query)}", headers={"User-Agent": "agrometeorologiapy"})
    try:
        with urlopen(request, timeout=300, context=context) as response:
            return json.load(response)
    except HTTPError as error:
        if error.code in (400, 422):
            detail = error.read().decode("utf-8", "replace")[:300]
            raise ValueError(f"NASA POWER refused the request: {detail}") from error
        raise


def _power(url, names, lat, lon, start, end, variables, cache, time_format, **options):
    """Table of a NASA POWER point service, from the local copy or the internet."""
    variables = list(variables)
    unknown = [v for v in variables if v not in names]
    if unknown or not variables:
        raise ValueError(f"unknown variables {unknown}; choose from {list(names)}")
    if not (-90 <= lat <= 90 and -180 <= lon <= 180):
        raise ValueError("lat must be between -90 and 90, and lon between -180 and 180")
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    if start > end:
        raise ValueError("start must not be after end")

    query = {"parameters": ",".join(names[v] for v in variables), "community": "AG",
             "latitude": float(lat), "longitude": float(lon),
             "start": f"{start:%Y%m%d}", "end": f"{end:%Y%m%d}", "format": "JSON", **options}
    key = hashlib.sha256(json.dumps(query, sort_keys=True).encode()).hexdigest()[:20]
    path = _cache_folder() / f"nasa_power_{key}.json"

    saved = None
    if cache and path.exists():
        try:
            saved = json.loads(path.read_text(encoding="utf-8"))
            if not _is_final(saved["downloaded"], end.date()):
                saved = None
        except (ValueError, KeyError):          # damaged copy: download again
            saved = None
    if saved is None:
        saved = {"downloaded": date.today().isoformat(), "answer": _request(url, query)}
        if cache:
            path.parent.mkdir(parents=True, exist_ok=True)
            part = path.with_suffix(f".{os.getpid()}.part")
            part.write_text(json.dumps(saved), encoding="utf-8")
            part.replace(path)

    answer = saved["answer"]
    df = pd.DataFrame(answer["properties"]["parameter"])
    df = df[[names[v] for v in variables]].set_axis(variables, axis=1).astype(float)
    df = df.replace(answer["header"]["fill_value"], np.nan)
    df.index = pd.to_datetime(df.index, format=time_format)
    df.attrs = {"lat": lat, "lon": lon,
                "elevation": answer["geometry"]["coordinates"][2],
                "source": f"NASA POWER, {url.split('/')[-2]}, community AG",
                "downloaded": saved["downloaded"]}
    return df


def get_nasa_power(lat, lon, start, end, variables=None, cache=True):
    """
    Daily weather of any point of the globe from NASA POWER (community AG).

    The first call needs the internet; the answer is kept on the computer
    and later calls with the same arguments read that copy.

    Parameters
    ----------
    lat, lon : float
        Latitude and longitude, in decimal degrees (south and west negative).
    start, end : str or date
        First and last day, for example ``"1991-01-01"``.
    variables : list of str, optional
        Columns wanted, from: Tmean, Tmax, Tmin, Tdew (°C), RH (%),
        q (g/kg), P (mm/day), u2, u10 (m/s), Patm (kPa), Rs, Rso, Rl_down
        and Ra (MJ m-2 day-1). Default: Tmean, Tmax, Tmin, Tdew, RH, P, u2
        and Rs, enough for the reference evapotranspiration.
    cache : bool, optional
        If False, always downloads. Default True. The copies are in
        ``~/.cache/agrometeorologiapy``, or in the folder of the environment
        variable ``AGROMETEOROLOGIAPY_CACHE``.

    Returns
    -------
    df : pandas.DataFrame
        One row per day (DatetimeIndex ``date``); missing values are NaN.
        ``df.attrs`` has ``lat``, ``lon``, ``elevation`` (m, mean of the grid
        cell, not of the point), ``source`` and ``downloaded``.

    Notes
    -----
    Temperature, humidity, wind and rainfall come from the MERRA-2 reanalysis
    (0.5° x 0.625°) and radiation from CERES (1°). They describe the grid
    cell, not a field. NASA revises the last months of the series.

    Examples
    --------
    >>> df = get_nasa_power(-22.27, -54.82, "2021-01-01", "2021-12-31")  # doctest: +SKIP
    >>> round(df.attrs["elevation"])  # doctest: +SKIP
    428
    """
    df = _power(_POWER_URL, _POWER, lat, lon, start, end,
                _DEFAULT if variables is None else variables, cache, "%Y%m%d")
    return df.rename_axis("date")


def get_nasa_power_hourly(lat, lon, start, end, variables=("T", "RH"), cache=True):
    """
    Hourly weather of any point of the globe from NASA POWER (community AG),
    in local solar time.

    Works as `get_nasa_power`, including the copy kept on the computer. Ten
    years of two variables take about a minute the first time.

    Parameters
    ----------
    lat, lon : float
        Latitude and longitude, in decimal degrees (south and west negative).
    start, end : str or date
        First and last day; the service starts on 2001-01-01.
    variables : list of str, optional
        Columns wanted, from: T, Tdew (°C), RH (%), P (mm/h), u2, u10 (m/s),
        Patm (kPa) and Rs (MJ m-2 h-1). Default: T and RH.
    cache : bool, optional
        If False, always downloads. Default True.

    Returns
    -------
    df : pandas.DataFrame
        One row per hour (DatetimeIndex ``time``, the start of the hour in
        local solar time); missing values are NaN. ``df.attrs`` as in
        `get_nasa_power`.

    Examples
    --------
    >>> h = get_nasa_power_hourly(-22.27, -54.82, "2021-01-01", "2021-12-31")  # doctest: +SKIP
    >>> len(h)  # doctest: +SKIP
    8760
    """
    df = _power(_POWER_HOURLY_URL, _POWER_HOURLY, lat, lon, start, end, variables, cache,
                "%Y%m%d%H", **{"time-standard": "LST"})
    return df.rename_axis("time")


def quantile_map(series, reference, months=None):
    """
    Empirical quantile mapping of a gridded daily series to a station.

    Each value of `series` is replaced by the value with the same
    non-exceedance probability in `reference`, using the days in which both
    exist.

    Parameters
    ----------
    series : pandas.Series
        Daily series to correct (for example the grid minimum temperature),
        with a DatetimeIndex.
    reference : pandas.Series
        Daily observations at the station; may cover a shorter period.
    months : iterable of int, optional
        Months fitted and corrected together, for example ``(5, 6, 7, 8, 9)``;
        the others are left unchanged. Default None (the whole year).

    Returns
    -------
    corrected : pandas.Series
        Same index as `series`.

    Notes
    -----
    Uses 101 quantiles with linear interpolation. Values outside the range
    of the common period take its extreme values, so the correction does not
    extrapolate.

    Examples
    --------
    >>> idx = pd.date_range("2021-06-01", periods=5)
    >>> grid = pd.Series([4.0, 6.0, 8.0, 10.0, 12.0], index=idx)
    >>> quantile_map(grid, grid - 2).round(2).tolist()
    [2.0, 4.0, 6.0, 8.0, 10.0]
    """
    months = range(1, 13) if months is None else list(months)
    both = pd.concat([series.rename("grid"), reference.rename("obs")], axis=1).dropna()
    both = both[both.index.month.isin(months)]
    if both.empty:
        raise ValueError("series and reference have no day in common in these months")
    q = np.linspace(0, 1, 101)
    corrected, selected = series.astype(float).copy(), series.index.month.isin(months)
    corrected[selected] = np.interp(corrected[selected], np.quantile(both["grid"], q),
                                    np.quantile(both["obs"], q))
    return corrected
