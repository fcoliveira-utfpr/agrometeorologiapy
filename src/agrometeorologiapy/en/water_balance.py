"""Soil water balance by Thornthwaite & Mather (1955).

Terms: STO (soil water storage), APWL (accumulated potential water loss),
dSTO (change in storage), ETa (actual evapotranspiration), DEF (water
deficit), SUR (water surplus), AWC (available water capacity) and WRSI
(water requirement satisfaction index, ETa/ETc; Frère & Popov, 1979).
"""

import numpy as np

__all__ = [
    "climatic_water_balance",
    "climatic_water_balance_grid",
    "crop_water_balance",
    "sequential_water_balance_grid",
]


def _step(prev, P, PET, AWC):
    """One period of the Thornthwaite & Mather accounting, vectorized.

    `prev` is the storage at the end of the previous period (mm). If the
    AWC dropped below it (e.g. a shallower root zone in a crop calendar),
    the excess leaves the root zone as surplus before the period's balance;
    if the AWC rose, the storage is kept (the new layer enters dry). With
    AWC = 0 (bare rock) the storage is always 0, ETa = min(P, PET) and
    SUR = max(P - PET, 0).

    Returns (STO, ETa, SUR), with P = ETa + SUR + (STO - prev).
    """
    p_pet = P - PET
    transf = np.maximum(prev - AWC, 0.0)
    s = prev - transf
    wet = p_pet >= 0
    filled = s + p_pet
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        # Drying: STO = STO_prev * exp((P-PET) / AWC), i.e. AWC * exp(APWL / AWC).
        # With AWC = 0, (P-PET)/AWC = -inf and the exponential is 0.
        dry = s * np.exp(p_pet / AWC)
    sto = np.where(wet, np.minimum(filled, AWC), dry)
    eta = np.where(wet, PET, P + (s - sto))
    sur = transf + np.where(wet, np.maximum(filled - AWC, 0.0), 0.0)
    return sto, eta, sur


def _simulate(P, PET, AWC, sto_initial, awc_varies, carry_over_nan, keep=True):
    """Runs `_step` along the first axis of P and PET.

    AWC has shape (T, ...) if `awc_varies`, else the spatial shape. Where P,
    PET or AWC of a month is NaN, that month's outputs are NaN; with
    `carry_over_nan` the previous storage is kept for the next month (and a
    storage still undefined starts full at the first valid month),
    otherwise NaN propagates to the following months.

    Returns (last storage, dict of (T, ...) arrays or None).
    """
    T = P.shape[0]
    prev = np.array(np.broadcast_to(sto_initial, P.shape[1:]), dtype=float)
    prev_finite = bool(np.all(np.isfinite(prev)))
    out = None
    if keep:
        out = {k: np.empty(P.shape) for k in ("STO", "ETa", "DEF", "SUR", "dSTO", "STO_rel")}
        if not awc_varies:
            with np.errstate(divide="ignore"):
                inv_awc = np.where(AWC > 0, 1.0 / AWC, 0.0)
    for t in range(T):
        awc = AWC[t] if awc_varies else AWC
        p, pet = P[t], PET[t]
        ok = np.isfinite(p - pet + awc)
        if ok.all() and prev_finite:
            # Fast path (no missing data this month): no masking needed.
            sto, eta, sur = _step(prev, p, pet, awc)
            if keep:
                out["STO"][t] = sto
                out["ETa"][t] = eta
                out["DEF"][t] = pet - eta
                out["SUR"][t] = sur
                out["dSTO"][t] = sto - prev
                if awc_varies:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        out["STO_rel"][t] = np.where(awc > 0, sto / awc, 0.0)
                else:
                    out["STO_rel"][t] = sto * inv_awc
            prev = sto
            continue
        if carry_over_nan:
            prev = np.where(np.isnan(prev) & ok, awc, prev)
        else:
            ok &= np.isfinite(prev)
        sto, eta, sur = _step(prev, p, pet, awc)
        sto = np.where(ok, sto, np.nan)
        if keep:
            out["STO"][t] = sto
            out["ETa"][t] = np.where(ok, eta, np.nan)
            out["DEF"][t] = np.where(ok, pet - eta, np.nan)
            out["SUR"][t] = np.where(ok, sur, np.nan)
            out["dSTO"][t] = sto - prev
            with np.errstate(divide="ignore", invalid="ignore"):
                out["STO_rel"][t] = np.where(awc > 0, sto / awc, np.where(ok, 0.0, np.nan))
        prev = np.where(ok, sto, prev) if carry_over_nan else sto
        prev_finite = bool(np.all(np.isfinite(prev)))
    return prev, out


def _check_awc(AWC):
    if np.any(AWC < 0):  # NaN compares False: no data, not an error
        raise ValueError("AWC must be >= 0 (0 = bare rock; use NaN for locations without data).")


def climatic_water_balance_grid(P, PET, AWC=100.0, cyclic=True, tol=0.01, max_iter=100):
    """
    Climatic water balance of Thornthwaite & Mather (1955), vectorized for
    many locations at once (e.g. every pixel of a raster with the monthly
    climate normal).

    Parameters
    ----------
    P, PET : array_like, shape (12, ...)
        Monthly precipitation and potential evapotranspiration (mm/month),
        January to December on the first axis. The other dimensions are
        free (e.g. (12, rows, columns)).
    AWC : float or array_like, optional
        Available water capacity of the soil (mm), >= 0. Scalar or array
        with the shape of the spatial dimensions (broadcast). AWC = 0 (bare
        rock) gives STO = 0, ETa = min(P, PET), SUR = max(P - PET, 0) and
        DEF = max(PET - P, 0). NaN = location without data. Default 100.0.
    cyclic : bool, optional
        If True (default), the initial storage is the equilibrium of the
        annual cycle: the 12 months are repeated, with December's storage
        as the starting point of January, until convergence. This is the
        right choice for a climate normal, whatever month the dry season
        starts. If False, starts from a full soil (STO = AWC) before January.
    tol : float, optional
        Convergence tolerance of December's storage (mm). Default 0.01.
    max_iter : int, optional
        Maximum number of annual cycles. Default 100. Locations without any
        month with P > PET dry out asymptotically and may not reach `tol`;
        their storage is then already negligible (close to zero).

    Returns
    -------
    dict of numpy.ndarray, shape (12, ...)
        'P-PET', 'STO', 'APWL', 'dSTO', 'ETa', 'DEF', 'SUR' (mm/month; STO
        and APWL in mm). A NaN in P, PET or AWC makes that month and the
        following ones NaN.

    See Also
    --------
    sequential_water_balance_grid : the same balance over a monthly time
        series of any length (instead of the 12-month normal).

    Examples
    --------
    >>> import numpy as np
    >>> P = np.array([200, 190, 190, 120, 15, 5, 2, 5, 20, 100, 220, 230.0])
    >>> PET = np.full(12, 110.0)
    >>> wb = climatic_water_balance_grid(P, PET, AWC=100.0)
    >>> bool(np.isclose(P.sum(), wb['ETa'].sum() + wb['SUR'].sum()))
    True
    """
    P = np.asarray(P, dtype=float)
    PET = np.asarray(PET, dtype=float)
    if P.shape != PET.shape or P.ndim == 0 or P.shape[0] != 12:
        raise ValueError("P and PET must have the same shape, with 12 months on the first axis.")
    AWC = np.broadcast_to(np.asarray(AWC, dtype=float), P.shape[1:])
    _check_awc(AWC)

    sto_initial = AWC.copy()
    if cyclic:
        for _ in range(max_iter):
            end, _ = _simulate(P, PET, AWC, sto_initial, False, False, keep=False)
            if not np.any(np.abs(end - sto_initial) > tol):  # NaN counts as converged
                break
            sto_initial = end
    _, wb = _simulate(P, PET, AWC, sto_initial, False, False)

    sto = wb["STO"]
    with np.errstate(divide="ignore", invalid="ignore"):
        apwl = np.where(sto < AWC, AWC * np.log(sto / AWC), 0.0)
    apwl = np.where(np.isnan(sto), np.nan, apwl)

    return {
        "P-PET": P - PET,
        "STO": sto,
        "APWL": apwl,
        "dSTO": wb["dSTO"],
        "ETa": wb["ETa"],
        "DEF": wb["DEF"],
        "SUR": wb["SUR"],
    }


def sequential_water_balance_grid(P, PET, AWC=100.0, sto_initial=None, spinup_years=3,
                                  tol=0.1, max_iter=100):
    """
    Sequential water balance of Thornthwaite & Mather (1955) over a monthly
    time series of any length (e.g. 760 months of a historical series),
    vectorized for many locations at once (loop only over time).

    Same equations as `climatic_water_balance_grid` (exponential drying),
    but the storage runs on from one month to the next along the whole
    series instead of closing a 12-month cycle.

    Parameters
    ----------
    P, PET : array_like, shape (T, ...)
        Monthly precipitation and potential evapotranspiration (mm/month),
        time on the first axis; the other dimensions are free (e.g.
        (T, rows, columns) or (T, pixels)).
    AWC : float or array_like, optional
        Available water capacity of the soil (mm), >= 0. Either fixed per
        location (scalar or shape (...), broadcast to the spatial
        dimensions) or varying in time (shape (T, ...), same number of
        dimensions as P, broadcast; e.g. a crop calendar). When the AWC
        drops below the storage, the excess leaves the root zone as surplus
        (SUR); when it rises, the storage is kept (the new layer enters
        dry). AWC = 0 (bare rock): STO = 0, ETa = min(P, PET),
        SUR = max(P - PET, 0), DEF = max(PET - P, 0). Default 100.0.
    sto_initial : float or array_like, optional
        Storage before the first month (mm), scalar or shape (...). Values
        above the AWC of the first month drain as surplus in that month. If
        None (default), a spin-up is run: starting from STO = AWC, the first
        `spinup_years` years are repeated, each run starting from the
        storage at the end of the previous one, until it changes by less
        than `tol` everywhere.
    spinup_years : int, optional
        Years (12 months each) repeated in the spin-up. Default 3. If the
        series is shorter, the whole series is used; 0 starts from STO = AWC.
    tol : float, optional
        Convergence tolerance of the spin-up (mm). Default 0.1.
    max_iter : int, optional
        Maximum number of spin-up repetitions. Default 100.

    Returns
    -------
    dict of numpy.ndarray, shape (T, ...)
        'STO' (mm, end of month), 'ETa', 'DEF', 'SUR', 'dSTO' (mm/month) and
        'STO_rel' (STO / AWC, 0 to 1; 0 where AWC = 0). Each month,
        P = ETa + SUR + dSTO and PET = ETa + DEF.

    Notes
    -----
    Missing data: where P, PET or AWC of a month is NaN, all outputs of
    that month are NaN and the storage of the previous month is carried
    over to the next one, so the series goes on. A location whose storage
    is still undefined (e.g. no valid month yet) starts full at its first
    valid month.

    Memory: the six outputs take 6 x 8 bytes per pixel and month (about
    3.6 GB for 1e5 pixels x 760 months); process large rasters in blocks of
    pixels.

    Examples
    --------
    >>> import numpy as np
    >>> P = np.zeros(3)
    >>> PET = np.full(3, 50.0)
    >>> wb = sequential_water_balance_grid(P, PET, AWC=100.0, sto_initial=100.0)
    >>> np.round(wb['STO'], 2)
    array([60.65, 36.79, 22.31])
    """
    P = np.asarray(P, dtype=float)
    PET = np.asarray(PET, dtype=float)
    if P.shape != PET.shape or P.ndim == 0:
        raise ValueError("P and PET must have the same shape, with time on the first axis.")
    T, space = P.shape[0], P.shape[1:]
    AWC = np.asarray(AWC, dtype=float)
    awc_varies = AWC.ndim == P.ndim
    try:
        AWC = np.broadcast_to(AWC, P.shape if awc_varies else space)
    except ValueError:
        raise ValueError(f"AWC of shape {AWC.shape} fits neither the spatial shape {space} "
                         f"nor the shape (T, ...) = {P.shape}.") from None
    _check_awc(AWC)
    if int(spinup_years) != spinup_years or spinup_years < 0:
        raise ValueError("spinup_years must be an integer >= 0.")

    if sto_initial is not None:
        start = np.broadcast_to(np.asarray(sto_initial, dtype=float), space)
        if np.any(start < 0):
            raise ValueError("sto_initial must be >= 0.")
    else:
        start = np.array(AWC[0] if awc_varies else AWC)
        n = min(T, 12 * int(spinup_years))
        if n > 0 and T > 0:
            awc_spin = AWC[:n] if awc_varies else AWC
            for _ in range(max_iter):
                end, _ = _simulate(P[:n], PET[:n], awc_spin, start, awc_varies, True, keep=False)
                changed = ~(np.abs(end - start) <= tol) & np.isfinite(end)
                start = end
                if not np.any(changed):
                    break

    _, wb = _simulate(P, PET, AWC, start, awc_varies, True)
    return wb


def climatic_water_balance(df, AWC=100.0, cyclic=True):
    """
    Climatic water balance by Thornthwaite & Mather (1955), from monthly
    precipitation (P) and potential evapotranspiration (PET).

    Parameters
    ----------
    df : pandas.DataFrame
        12 rows (January to December). Required columns: 'P (mm/month)' and
        'PET (mm/month)' (a 'month' column, if present, is kept).
    AWC : float, optional
        Available water capacity of the soil, in mm. Default 100.0.
    cyclic : bool, optional
        If True (default), uses the equilibrium storage of the annual cycle
        (December's storage feeds January). If False, starts from a full
        soil before January. See `climatic_water_balance_grid`.

    Returns
    -------
    df_wb : pandas.DataFrame
        Copy of the input with the added columns 'AWC', 'P-PET',
        'STO (mm/month)', 'APWL (mm)', 'dSTO (mm/month)', 'ETa (mm/month)',
        'DEF (mm/month)' and 'SUR (mm/month)'.
    """
    df_wb = df.copy()
    wb = climatic_water_balance_grid(
        df_wb['P (mm/month)'].to_numpy(), df_wb['PET (mm/month)'].to_numpy(), AWC, cyclic=cyclic
    )

    df_wb['AWC'] = AWC
    df_wb['P-PET'] = wb['P-PET']
    df_wb['STO (mm/month)'] = wb['STO']
    df_wb['APWL (mm)'] = wb['APWL']
    df_wb['dSTO (mm/month)'] = wb['dSTO']
    df_wb['ETa (mm/month)'] = wb['ETa']
    df_wb['DEF (mm/month)'] = wb['DEF']
    df_wb['SUR (mm/month)'] = wb['SUR']

    return df_wb


def crop_water_balance(df):
    """
    Crop water balance by Thornthwaite & Mather, from a DataFrame with
    precipitation, crop evapotranspiration and available water capacity
    per period.

    Independent of the time step (daily, dekadal, monthly...): the user
    computes 'ETc' (= Kc x ETo, for the crop phenological phase) and 'AWC'
    (= root depth x available water, following root growth) at the chosen
    time step; this function only does the period-by-period accounting.

    The soil starts full (storage = AWC of the first period), so dSTO of the
    first period is measured from that storage. When the AWC drops from one
    period to the next, the storage above the new AWC leaves the root zone
    as surplus (SUR); when it rises, the storage is kept (the new layer
    enters dry). AWC = 0 (bare rock) gives STO = 0, ETa = min(P, ETc) and
    SUR = max(P - ETc, 0). In every period, P = ETa + SUR + dSTO.

    Parameters
    ----------
    df : pandas.DataFrame
        Required columns: 'P' (precipitation, mm/period), 'ETc' (mm/period)
        and 'AWC' (available water capacity in the period, mm, >= 0), in
        chronological order.

    Returns
    -------
    df_wb : pandas.DataFrame
        Copy of the input with the added columns 'P-ETc', 'STO', 'dSTO',
        'ETa', 'DEF', 'SUR' and 'WRSI' (water requirement satisfaction
        index, ETa/ETc).
    """
    df_wb = df.copy()

    P = df_wb['P'].to_numpy(dtype=float)
    ETc = df_wb['ETc'].to_numpy(dtype=float)
    AWC = df_wb['AWC'].to_numpy(dtype=float)
    _check_awc(AWC)

    df_wb['P-ETc'] = P - ETc
    sto_initial = AWC[0] if len(AWC) else 0.0  # soil full at the AWC of the first period
    _, wb = _simulate(P, ETc, AWC, sto_initial, True, False)

    df_wb['STO'] = wb['STO']
    df_wb['dSTO'] = wb['dSTO']
    df_wb['ETa'] = wb['ETa']
    df_wb['DEF'] = wb['DEF']
    df_wb['SUR'] = wb['SUR']
    with np.errstate(divide="ignore", invalid="ignore"):
        df_wb['WRSI'] = wb['ETa'] / ETc

    return df_wb
