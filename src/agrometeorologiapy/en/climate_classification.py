"""Climate classification: Köppen-Geiger, Thornthwaite (1948), Camargo (1991)
modified by Maluf (2000) and Holdridge life zones.

Each method has two versions:

- `<method>_classification(...)`: one location (lists/arrays of 12 months).
- `<method>_classification_grid(...)`: many locations at once (e.g. every
  pixel of a raster), with the 12 months on the first axis, shape (12, ...).

Locations without data (NaN in any month) get id 0 and class ''.
"""

import numpy as np

from .water_balance import climatic_water_balance_grid

__all__ = [
    "koppen_classification",
    "koppen_classification_grid",
    "thornthwaite_classification",
    "thornthwaite_classification_grid",
    "camargo_classification",
    "camargo_classification_grid",
    "holdridge_classification",
    "holdridge_classification_grid",
]


# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------
def _monthly(x, name):
    x = np.asarray(x, dtype=float)
    if x.shape[0] != 12:
        raise ValueError(f"{name} must have 12 months on the first axis (shape (12, ...)).")
    return x


def _spatial(x, shape):
    return np.broadcast_to(np.asarray(x, dtype=float), shape)


def _bands(x, limits, codes):
    """Band code [limits[i], limits[i+1]) of x; NaN -> 0."""
    idx = np.digitize(np.nan_to_num(x, nan=0.0), limits)
    out = np.asarray(codes, dtype=np.uint8)[idx]
    return np.where(np.isfinite(x), out, 0).astype(np.uint8)


def _labels(code, legend):
    """Array of integer codes -> array of strings (0 -> '')."""
    table = np.array([''] + [legend[k] for k in range(1, max(legend) + 1)], dtype=object)
    return np.asarray(table[code], dtype=object)


def _scalar(out):
    """Converts the output of a _grid function for a single location into scalars."""
    return {k: (v.item() if isinstance(v, np.ndarray) else v) for k, v in out.items()}


def _single_site(*monthly):
    for x in monthly:
        if x is not None and np.ndim(x) != 1:
            raise ValueError("For many locations use the _grid version.")


# Weighted astronomical seasons (southern hemisphere; index 0 = January):
# summer = 1/3 Dec + Jan + Feb + 2/3 Mar; autumn = 1/3 Mar + Apr + May + 2/3 Jun;
# winter = 1/3 Jun + Jul + Aug + 2/3 Sep; spring = 1/3 Sep + Oct + Nov + 2/3 Dec.
# In the northern hemisphere, summer <-> winter and autumn <-> spring.
_SOUTH_WEIGHTS = {
    'summer': {11: 1 / 3, 0: 1, 1: 1, 2: 2 / 3},
    'autumn': {2: 1 / 3, 3: 1, 4: 1, 5: 2 / 3},
    'winter': {5: 1 / 3, 6: 1, 7: 1, 8: 2 / 3},
    'spring': {8: 1 / 3, 9: 1, 10: 1, 11: 2 / 3},
}
_OPPOSITE = {'summer': 'winter', 'winter': 'summer', 'autumn': 'spring', 'spring': 'autumn'}


def _weights(season):
    w = np.zeros(12)
    for m, p in _SOUTH_WEIGHTS[season].items():
        w[m] = p
    return w


def _season_sum(x, season, north):
    """Weighted sum of x (12, ...) over the season, switching hemisphere where north."""
    extra = (1,) * (x.ndim - 1)
    south = (x * _weights(season).reshape((12,) + extra)).sum(0)
    nor = (x * _weights(_OPPOSITE[season]).reshape((12,) + extra)).sum(0)
    return np.where(north, nor, south)


# ---------------------------------------------------------------------------
# Köppen-Geiger (Alvares et al., 2013; seasonality of Kottek et al., 2006)
# ---------------------------------------------------------------------------
KOPPEN_CLASSES = {
    1: "Af", 2: "Am", 3: "As", 4: "Aw",
    5: "BSh", 6: "BSk", 7: "BWh", 8: "BWk",
    9: "Cfa", 10: "Cfb", 11: "Cfc",
    12: "Csa", 13: "Csb", 14: "Csc",
    15: "Cwa", 16: "Cwb", 17: "Cwc",
    18: "Dfa", 19: "Dfb", 20: "Dfc", 21: "Dfd",
    22: "Dsa", 23: "Dsb", 24: "Dsc", 25: "Dsd",
    26: "Dwa", 27: "Dwb", 28: "Dwc", 29: "Dwd",
    30: "ET", 31: "EF",
}

# Half-years Oct-Mar and Apr-Sep (index 0 = January).
_OCT_MAR = [9, 10, 11, 0, 1, 2]
_APR_SEP = [3, 4, 5, 6, 7, 8]


def koppen_classification_grid(T, P, lat):
    """
    Köppen-Geiger climate classification for many locations, following
    Alvares et al. (2013), with the f/s/w seasonality of groups C and D of
    Kottek et al. (2006).

    Summer is the Oct-Mar half-year in the southern hemisphere and Apr-Sep
    in the northern.

    In group A (coldest month >= 18 °C) the tests follow this order, with
    P_dry the precipitation of the driest month and P_ann the annual total:

    - Af: P_dry >= 60 mm;
    - Am: P_dry < 60 mm and P_dry >= 100 - P_ann/25 (monsoon);
    - As or Aw: P_dry < 60 mm and P_dry < 100 - P_ann/25. It is As when
      the driest month falls in summer (high sun) and Aw when it falls in
      winter.

    Am and As/Aw are mutually exclusive: the season of the dry period is
    only tested below the monsoon threshold, so a monsoon climate never
    becomes As. This is the definition of Peel et al. (2007, Table 1), where
    Am and Aw are the two sides of the 100 - P_ann/25 threshold, with the As
    of Alvares et al. (2013) split off within the Aw branch.

    Parameters
    ----------
    T : array_like, shape (12, ...)
        Monthly mean air temperature, in °C (January to December).
    P : array_like, shape (12, ...)
        Monthly precipitation, in mm/month.
    lat : float or array_like
        Latitude, in degrees (negative in the southern hemisphere); scalar
        or with the shape of the spatial dimensions.

    Returns
    -------
    dict of numpy.ndarray
        'id' (1-31, see KOPPEN_CLASSES; 0 = no data) and 'class' (e.g. 'Cfa').

    References
    ----------
    Alvares, C. A.; Stape, J. L.; Sentelhas, P. C.; Gonçalves, J. L. M.;
    Sparovek, G. (2013). Köppen's climate classification map for Brazil.
    Meteorologische Zeitschrift, 22(6), 711-728.
    https://doi.org/10.1127/0941-2948/2013/0507

    Kottek, M.; Grieser, J.; Beck, C.; Rudolf, B.; Rubel, F. (2006). World
    map of the Köppen-Geiger climate classification updated.
    Meteorologische Zeitschrift, 15(3), 259-263.
    https://doi.org/10.1127/0941-2948/2006/0130

    Peel, M. C.; Finlayson, B. L.; McMahon, T. A. (2007). Updated world map
    of the Köppen-Geiger climate classification. Hydrology and Earth System
    Sciences, 11(5), 1633-1644. https://doi.org/10.5194/hess-11-1633-2007
    """
    T = _monthly(T, "T")
    P = _monthly(P, "P")
    if T.shape != P.shape:
        raise ValueError("T and P must have the same shape.")
    shape = T.shape[1:]
    north = _spatial(lat, shape) > 0
    valid = np.all(np.isfinite(T), axis=0) & np.all(np.isfinite(P), axis=0)

    tann = T.mean(0)
    tcold = T.min(0)
    thot = T.max(0)
    tmon10 = (T > 10).sum(0)
    rann = P.sum(0)
    rdry = P.min(0)

    om, aset = P[_OCT_MAR], P[_APR_SEP]
    p_summer = np.where(north, aset.sum(0), om.sum(0))
    p_winter = np.where(north, om.sum(0), aset.sum(0))
    psdry = np.where(north, aset.min(0), om.min(0))
    pwdry = np.where(north, om.min(0), aset.min(0))
    pswet = np.where(north, aset.max(0), om.max(0))
    pwwet = np.where(north, om.max(0), aset.max(0))

    with np.errstate(divide="ignore", invalid="ignore"):
        pct_summer = np.where(rann > 0, p_summer / rann, 0.0)
        pct_winter = np.where(rann > 0, p_winter / rann, 0.0)

    # Aridity threshold (group B), in cm: 2T + 14, 2T (winter rain) or 2T + 28 (summer rain).
    p_th = 2 * tann + 14
    p_th = np.where(pct_winter >= 0.7, 2 * tann, p_th)
    p_th = np.where(pct_summer >= 0.7, 2 * tann + 28, p_th)

    group_a = tcold >= 18
    group_c = (thot > 10) & (tcold > -3) & (tcold < 18)
    group_d = (thot > 10) & (tcold <= -3)
    group_e = thot <= 10
    group_b = rann < 10 * p_th

    # A: f, m, s, w
    am_lim = 100 - rann / 25
    a_dry = group_a & (rdry < 60) & (rdry < am_lim)

    # C and D: s (dry summer), w (dry winter) and f (neither s nor w)
    is_s = (psdry < pwdry) & (pwwet > 3 * psdry) & (psdry < 40)
    is_w = (pwdry < psdry) & (pswet > 10 * pwdry)
    is_f = ~is_s & ~is_w
    hot = thot >= 22
    temperate = ~hot & (tmon10 >= 4)
    short = ~hot & ~temperate & (tmon10 >= 1)
    very_cold = tcold < -38

    code = np.zeros(shape, dtype=np.uint8)
    rules = [
        (group_a & (rdry >= 60), 1),
        (group_a & (rdry < 60) & (rdry >= am_lim), 2),
        (a_dry & (psdry < pwdry), 3),
        (a_dry & (psdry >= pwdry), 4),
    ]
    for group, base in ((group_c, 9), (group_d, 18)):
        step = 3 if base == 9 else 4
        for k, season_type in enumerate((is_f, is_s, is_w)):
            b = base + k * step
            rules += [(group & season_type & hot, b), (group & season_type & temperate, b + 1),
                       (group & season_type & short, b + 2)]
            if base == 18:
                rules.append((group & season_type & very_cold, b + 3))
    rules += [
        (group_e & (thot > 0), 30),
        (group_e & (thot <= 0), 31),
        # B last: overrides any other group.
        (group_b & (rann >= 5 * p_th) & (tann >= 18), 5),
        (group_b & (rann >= 5 * p_th) & (tann < 18), 6),
        (group_b & (rann < 5 * p_th) & (tann >= 18), 7),
        (group_b & (rann < 5 * p_th) & (tann < 18), 8),
    ]
    for cond, c in rules:
        code[cond] = c
    code[~valid] = 0
    return {'id': code, 'class': _labels(code, KOPPEN_CLASSES).astype(str)}


def koppen_classification(T, P, lat):
    """
    Köppen-Geiger climate classification of one location (Alvares et al.,
    2013; Kottek et al., 2006; Peel et al., 2007). See
    `koppen_classification_grid`, which describes the order of the group A
    tests and lists the references.

    Parameters
    ----------
    T : list or array of 12 values
        Monthly mean air temperature (Jan-Dec), in °C.
    P : list or array of 12 values
        Monthly precipitation (Jan-Dec), in mm/month.
    lat : float
        Latitude, in degrees (negative in the southern hemisphere).

    Returns
    -------
    dict
        'id' (int) and 'class' (str, e.g. 'Cfa').
    """
    _single_site(T, P)
    return _scalar(koppen_classification_grid(T, P, lat))


# ---------------------------------------------------------------------------
# Thornthwaite (1948)
# ---------------------------------------------------------------------------
TH_MOISTURE = {1: "A", 2: "B4", 3: "B3", 4: "B2", 5: "B1", 6: "C2", 7: "C1", 8: "D", 9: "E"}
TH_MOISTURE_NAMES = {1: "Perhumid", 2: "Humid", 3: "Humid", 4: "Humid", 5: "Humid",
                     6: "Moist subhumid", 7: "Dry subhumid", 8: "Semiarid", 9: "Arid"}
TH_SUBTYPE = {1: "r", 2: "s", 3: "w", 4: "s2", 5: "w2",   # humid (Im >= 0), by the deficit
              6: "d", 7: "s", 8: "w", 9: "s2", 10: "w2"}  # dry (Im < 0), by the surplus
TH_THERMAL = {1: "A'", 2: "B'4", 3: "B'3", 4: "B'2", 5: "B'1", 6: "C'2", 7: "C'1", 8: "D'", 9: "E'"}
TH_THERMAL_NAMES = {1: "Megathermal", 2: "Mesothermal", 3: "Mesothermal", 4: "Mesothermal",
                    5: "Mesothermal", 6: "Microthermal", 7: "Microthermal", 8: "Tundra",
                    9: "Frost"}
TH_CONCENTRATION = {1: "a'", 2: "b'4", 3: "b'3", 4: "b'2", 5: "b'1", 6: "c'2", 7: "c'1", 8: "d'"}


def thornthwaite_classification_grid(P, PET, lat, AWC=100.0):
    """
    Thornthwaite (1948) climate classification for many locations, from the
    climatic water balance of Thornthwaite & Mather (1955).

    Tables of Aparecido et al. (2016), with three corrections from the
    original Thornthwaite (1948): B'3/B'2 limit at 855 mm (the paper has
    885); in dry climates, s2/w2 from Ih >= 20 (the paper has 33.3); and a
    larger surplus in summer = w, in winter = s (the paper has it reversed).

    Indices (%): Ih = 100 SUR/PET, Ia = 100 DEF/PET, Im = Ih - 0.6 Ia.
    Summer concentration: summer PET (1/3 Dec + Jan + Feb + 2/3 Mar, in the
    southern hemisphere) as % of the annual PET.

    Parameters
    ----------
    P, PET : array_like, shape (12, ...)
        Monthly precipitation and potential evapotranspiration, in mm/month.
    lat : float or array_like
        Latitude, in degrees (sets the hemisphere for summer and winter).
    AWC : float or array_like, optional
        Available water capacity of the soil, in mm. Default 100.

    Returns
    -------
    dict of numpy.ndarray
        'class' (e.g. "B1rA'a'"), 'moisture', 'subtype', 'thermal',
        'concentration' (integer codes, 0 = no data), 'Ih', 'Ia', 'Im',
        'PET_annual', 'DEF_annual', 'SUR_annual' (mm) and 'PET_summer_pct'.
    """
    P = _monthly(P, "P")
    PET = _monthly(PET, "ETP")
    shape = P.shape[1:]
    north = _spatial(lat, shape) > 0
    AWC = _spatial(AWC, shape)
    valid = (np.all(np.isfinite(P), axis=0) & np.all(np.isfinite(PET), axis=0)
              & np.isfinite(AWC) & (AWC > 0))

    wb = climatic_water_balance_grid(P, PET, np.where(valid, AWC, 1.0))
    pet_annual = PET.sum(0)
    pet_safe = np.maximum(pet_annual, 1e-9)
    def_annual, sur_annual = wb['DEF'].sum(0), wb['SUR'].sum(0)
    ih = 100 * sur_annual / pet_safe
    ia = 100 * def_annual / pet_safe
    im = ih - 0.6 * ia
    petr = 100 * _season_sum(PET, 'summer', north) / pet_safe

    moisture = _bands(im, [-40, -20, 0, 20, 40, 60, 80, 100], [9, 8, 7, 6, 5, 4, 3, 2, 1])

    def_s, def_w = _season_sum(wb['DEF'], 'summer', north), _season_sum(wb['DEF'], 'winter', north)
    sur_s, sur_w = _season_sum(wb['SUR'], 'summer', north), _season_sum(wb['SUR'], 'winter', north)
    humid, dry = im >= 0, im < 0
    def_summer, sur_summer = def_s > def_w, sur_s > sur_w
    subtype = np.zeros(shape, dtype=np.uint8)
    for cond, c in [
        (humid & (ia < 16.7), 1),
        (humid & (ia >= 16.7) & (ia < 33.3) & def_summer, 2),
        (humid & (ia >= 16.7) & (ia < 33.3) & ~def_summer, 3),
        (humid & (ia >= 33.3) & def_summer, 4),
        (humid & (ia >= 33.3) & ~def_summer, 5),
        (dry & (ih < 10), 6),
        (dry & (ih >= 10) & (ih < 20) & ~sur_summer, 7),
        (dry & (ih >= 10) & (ih < 20) & sur_summer, 8),
        (dry & (ih >= 20) & ~sur_summer, 9),
        (dry & (ih >= 20) & sur_summer, 10),
    ]:
        subtype[cond] = c

    thermal = _bands(pet_annual, [142, 285, 427, 570, 712, 855, 997, 1140], [9, 8, 7, 6, 5, 4, 3, 2, 1])
    concentration = _bands(petr, [48, 51.9, 56.3, 61.6, 68, 76.3, 88], [1, 2, 3, 4, 5, 6, 7, 8])

    for c in (moisture, subtype, thermal, concentration):
        c[~valid] = 0
    klass = (_labels(moisture, TH_MOISTURE) + _labels(subtype, TH_SUBTYPE)
              + _labels(thermal, TH_THERMAL) + _labels(concentration, TH_CONCENTRATION))
    klass = np.where(valid, klass, '').astype(str)

    nan = np.where(valid, 1.0, np.nan)
    return {
        'class': klass,
        'moisture': moisture, 'subtype': subtype, 'thermal': thermal, 'concentration': concentration,
        'Ih': ih * nan, 'Ia': ia * nan, 'Im': im * nan,
        'PET_annual': pet_annual * nan, 'DEF_annual': def_annual * nan, 'SUR_annual': sur_annual * nan,
        'PET_summer_pct': petr * nan,
    }


def thornthwaite_classification(P, PET, lat, AWC=100.0):
    """
    Thornthwaite (1948) climate classification of one location. See
    `thornthwaite_classification_grid`.

    Parameters
    ----------
    P, PET : list or array of 12 values
        Monthly precipitation and potential evapotranspiration (Jan-Dec), in mm/month.
    lat : float
        Latitude, in degrees (negative in the southern hemisphere).
    AWC : float, optional
        Available water capacity of the soil, in mm. Default 100.

    Returns
    -------
    dict
        'class' (e.g. "B1rA'a'"), 'description', codes and indices (Ih, Ia, Im...).
    """
    _single_site(P, PET)
    out = _scalar(thornthwaite_classification_grid(P, PET, lat, AWC))
    if out['class']:
        out['description'] = (f"{TH_MOISTURE_NAMES[out['moisture']]}, "
                              f"{TH_THERMAL_NAMES[out['thermal']].lower()}")
    else:
        out['description'] = ''
    return out


# ---------------------------------------------------------------------------
# Camargo (1991) modified by Maluf (2000)
# ---------------------------------------------------------------------------
CAMARGO_THERMAL = {1: 'GL', 2: 'FR', 3: 'CO', 4: 'TE', 5: 'STE', 6: 'ST', 7: 'TR', 8: 'EQ'}
CAMARGO_THERMAL_NAMES = {1: 'Glacial', 2: 'Cold', 3: 'Moderately cold', 4: 'Temperate',
                         5: 'Subtemperate', 6: 'Subtropical', 7: 'Tropical', 8: 'Equatorial'}
CAMARGO_MOISTURE = {1: 'DE', 2: 'AR', 3: 'SE', 4: 'MO', 5: 'SB', 6: 'UM', 7: 'PU', 8: 'SU'}
CAMARGO_MOISTURE_NAMES = {1: 'Desert', 2: 'Arid', 3: 'Dry', 4: 'Monsoonal', 5: 'Subhumid',
                          6: 'Humid', 7: 'Perhumid', 8: 'Extremely humid'}
CAMARGO_DRY_SEASON = {1: 'v', 2: 'o', 3: 'i', 4: 'p'}  # Portuguese initials of summer, autumn, winter, spring

_ZERO_MM = 0.05  # DEF and SUR below this count as zero (they round to 0.0 mm)


def camargo_classification_grid(T, P, PET, lat, AWC=100.0, thermal_table='consistent'):
    """
    Camargo (1991) climate classification modified by Maluf (2000), for
    many locations (Tables 6-8 of Aparecido et al., 2016).

    Thermal class from the annual mean temperature (Ty) and that of the
    coldest month (Tcold); moisture class from the annual deficit (DEF) and
    surplus (SUR) of the climatic water balance; letter of the season with
    the largest deficit (v, o, i, p: Portuguese initials of summer, autumn,
    winter and spring) in classes SE, MO, SB and UM.

    Table 6 of the paper is ambiguous for Tcold > 20 °C. With
    `thermal_table='consistent'` (default), Tcold only subdivides the range
    18 < Ty <= 22 (STE <= 13 < ST <= 20 < TR) and Ty > 25 is always EQ. With
    'literal', Tcold > 20 °C gives TR in any case (as in the GEE script of
    the climas_brasil repository), and class EQ practically never occurs.

    Table 7 does not cover 0 < DEF <= 150 mm with SUR = 0, nor DEF = 0 with
    SUR <= 200 mm; those cases go to SB (0 <= DEF <= 150 and 0 <= SUR <= 200).

    Parameters
    ----------
    T : array_like, shape (12, ...)
        Monthly mean air temperature, in °C.
    P, PET : array_like, shape (12, ...)
        Monthly precipitation and potential evapotranspiration, in mm/month.
    lat : float or array_like
        Latitude, in degrees (sets the hemisphere of the seasons).
    AWC : float or array_like, optional
        Available water capacity of the soil, in mm. Default 100.
    thermal_table : {'consistent', 'literal'}, optional
        Reading of Table 6 (see above). Default 'consistent'.

    Returns
    -------
    dict of numpy.ndarray
        'class' (e.g. 'ST-UMi'), 'thermal', 'moisture', 'dry_season'
        (integer codes, 0 = no data/no letter), 'T_annual', 'T_coldest',
        'DEF_annual' and 'SUR_annual'.
    """
    if thermal_table not in ('consistent', 'literal'):
        raise ValueError("thermal_table must be 'consistent' or 'literal'.")
    T = _monthly(T, "T")
    P = _monthly(P, "P")
    PET = _monthly(PET, "ETP")
    shape = T.shape[1:]
    north = _spatial(lat, shape) > 0
    AWC = _spatial(AWC, shape)
    valid = (np.all(np.isfinite(T), axis=0) & np.all(np.isfinite(P), axis=0)
              & np.all(np.isfinite(PET), axis=0) & np.isfinite(AWC) & (AWC > 0))

    ty = T.mean(0)
    tcold = T.min(0)
    wb = climatic_water_balance_grid(P, PET, np.where(valid, AWC, 1.0))
    def_annual, sur_annual = wb['DEF'].sum(0), wb['SUR'].sum(0)
    DEF = np.where(def_annual < _ZERO_MM, 0.0, def_annual)
    SUR = np.where(sur_annual < _ZERO_MM, 0.0, sur_annual)

    thermal = np.zeros(shape, dtype=np.uint8)
    for cond, c in [
        (ty <= 3, 1),
        ((ty > 3) & (ty <= 7), 2),
        ((ty > 7) & (ty <= 12), 3),
        ((ty > 12) & (ty <= 18), 4),
        ((ty > 18) & (ty <= 22) & (tcold <= 13), 5),
        ((ty > 18) & (ty <= 22) & (tcold > 13) & (tcold <= 20), 6),
        ((ty > 18) & (ty <= 22) & (tcold > 20), 7),
        ((ty > 22) & (ty <= 25), 7),
        (ty > 25, 8),
    ]:
        thermal[cond] = c
    if thermal_table == 'literal':
        thermal[tcold > 20] = 7

    moisture = np.zeros(shape, dtype=np.uint8)
    for cond, c in [
        ((DEF > 800) & (SUR == 0), 1),
        ((DEF > 150) & (DEF <= 800) & (SUR == 0), 2),
        ((DEF > 150) & (SUR > 0) & (SUR <= 200), 3),
        ((DEF > 150) & (SUR > 200), 4),
        ((DEF <= 150) & (SUR <= 200), 5),
        ((DEF > 0) & (DEF <= 150) & (SUR > 200), 6),
        ((DEF == 0) & (SUR > 200) & (SUR <= 1000), 7),
        ((DEF == 0) & (SUR > 1000), 8),
    ]:
        moisture[cond] = c

    def_seasons = np.stack([_season_sum(wb['DEF'], e, north)
                             for e in ('summer', 'autumn', 'winter', 'spring')])
    with_letter = np.isin(moisture, [3, 4, 5, 6]) & (def_seasons.max(0) >= _ZERO_MM)
    dry_season = np.where(with_letter, def_seasons.argmax(0) + 1, 0).astype(np.uint8)

    for c in (thermal, moisture, dry_season):
        c[~valid] = 0
    klass = (_labels(thermal, CAMARGO_THERMAL) + '-' + _labels(moisture, CAMARGO_MOISTURE)
              + _labels(dry_season, CAMARGO_DRY_SEASON))
    klass = np.where(valid, klass, '').astype(str)

    nan = np.where(valid, 1.0, np.nan)
    return {
        'class': klass, 'thermal': thermal, 'moisture': moisture, 'dry_season': dry_season,
        'T_annual': ty * nan, 'T_coldest': tcold * nan,
        'DEF_annual': def_annual * nan, 'SUR_annual': sur_annual * nan,
    }


def camargo_classification(T, P, PET, lat, AWC=100.0, thermal_table='consistent'):
    """
    Camargo (1991) mod. Maluf (2000) climate classification of one
    location. See `camargo_classification_grid`.

    Parameters
    ----------
    T : list or array of 12 values
        Monthly mean air temperature (Jan-Dec), in °C.
    P, PET : list or array of 12 values
        Monthly precipitation and potential evapotranspiration, in mm/month.
    lat : float
        Latitude, in degrees (negative in the southern hemisphere).
    AWC : float, optional
        Available water capacity of the soil, in mm. Default 100.
    thermal_table : {'consistent', 'literal'}, optional
        Reading of Table 6 of Aparecido et al. (2016). Default 'consistent'.

    Returns
    -------
    dict
        'class' (e.g. 'ST-UMi'), 'description', codes and annual variables.
    """
    _single_site(T, P, PET)
    out = _scalar(camargo_classification_grid(T, P, PET, lat, AWC, thermal_table))
    if out['class']:
        out['description'] = (f"{CAMARGO_THERMAL_NAMES[out['thermal']]} "
                              f"{CAMARGO_MOISTURE_NAMES[out['moisture']].lower()}")
    else:
        out['description'] = ''
    return out


# ---------------------------------------------------------------------------
# Holdridge life zones (Holdridge, 1967; Lugo et al., 1999)
# ---------------------------------------------------------------------------
# Zones of the life zone chart, numbered from the polar region to the tropics and,
# within each latitudinal region, from desert to rain forest. Each hexagon is
# given by the lower guideline values of its biotemperature (°C), annual
# precipitation (mm) and PET ratio; its centre lies half a log2 unit above
# each of them (e.g. tropical moist forest: BT 24-48, P 2000-4000, PET/P 0.5-1).
_HOLDRIDGE_HEXAGONS = {
    # id: (name, BT_min, P_min, PET_ratio_min)
    2: ("Subpolar dry tundra", 1.5, 62.5, 1), 3: ("Subpolar moist tundra", 1.5, 125, 0.5),
    4: ("Subpolar wet tundra", 1.5, 250, 0.25), 5: ("Subpolar rain tundra", 1.5, 500, 0.125),
    6: ("Boreal desert", 3, 62.5, 2), 7: ("Boreal dry scrub", 3, 125, 1),
    8: ("Boreal moist forest", 3, 250, 0.5), 9: ("Boreal wet forest", 3, 500, 0.25),
    10: ("Boreal rain forest", 3, 1000, 0.125),
    11: ("Cool temperate desert", 6, 62.5, 4), 12: ("Cool temperate desert scrub", 6, 125, 2),
    13: ("Cool temperate steppe", 6, 250, 1), 14: ("Cool temperate moist forest", 6, 500, 0.5),
    15: ("Cool temperate wet forest", 6, 1000, 0.25),
    16: ("Cool temperate rain forest", 6, 2000, 0.125),
    17: ("Warm temperate desert", 12, 62.5, 8), 18: ("Warm temperate desert scrub", 12, 125, 4),
    19: ("Warm temperate thorn steppe", 12, 250, 2), 20: ("Warm temperate dry forest", 12, 500, 1),
    21: ("Warm temperate moist forest", 12, 1000, 0.5),
    22: ("Warm temperate wet forest", 12, 2000, 0.25),
    23: ("Warm temperate rain forest", 12, 4000, 0.125),
    24: ("Subtropical desert", 12, 62.5, 8), 25: ("Subtropical desert scrub", 12, 125, 4),
    26: ("Subtropical thorn woodland", 12, 250, 2), 27: ("Subtropical dry forest", 12, 500, 1),
    28: ("Subtropical moist forest", 12, 1000, 0.5), 29: ("Subtropical wet forest", 12, 2000, 0.25),
    30: ("Subtropical rain forest", 12, 4000, 0.125),
    31: ("Tropical desert", 24, 62.5, 16), 32: ("Tropical desert scrub", 24, 125, 8),
    33: ("Tropical thorn woodland", 24, 250, 4), 34: ("Tropical very dry forest", 24, 500, 2),
    35: ("Tropical dry forest", 24, 1000, 1), 36: ("Tropical moist forest", 24, 2000, 0.5),
    37: ("Tropical wet forest", 24, 4000, 0.25), 38: ("Tropical rain forest", 24, 8000, 0.125),
}
HOLDRIDGE_ZONES = {1: "Polar desert", **{k: v[0] for k, v in _HOLDRIDGE_HEXAGONS.items()}}

HOLDRIDGE_PET_FACTOR = 58.93     # mm/year per °C of biotemperature (Holdridge, 1967)
HOLDRIDGE_POLAR_LINE = 1.5       # °C of biotemperature; below it, polar desert
HOLDRIDGE_CRITICAL_LINE = 12 * 2 ** 0.5  # frost or critical temperature line, ~16.97 °C

# Warm temperate and subtropical zones share the same hexagons (BT 12-24 °C); the
# frost (critical temperature) line decides between them. The distance is
# computed over the warm temperate ids; the subtropical id is id + 7.
_HOLDRIDGE_IDS = np.array([k for k in _HOLDRIDGE_HEXAGONS if not 24 <= k <= 30])
_HOLDRIDGE_CENTRES = np.log2(np.array([_HOLDRIDGE_HEXAGONS[k][1:] for k in _HOLDRIDGE_IDS],
                                      dtype=float)) + 0.5
_HOLDRIDGE_HEX_METHODS = ('bands', 'nearest_centroid')
_HOLDRIDGE_REGION_BY = ('corrected', 'thermal')



# Latitudinal regions and altitudinal belts (Holdridge, 1967; Lugo et al., 1999).
# Both use the same scale of biotemperature rows; the 12-24 °C row is split by
# frost or by the critical temperature line.
HOLDRIDGE_REGIONS = {1: "Polar", 2: "Subpolar", 3: "Boreal", 4: "Cool temperate",
                     5: "Warm temperate", 6: "Subtropical", 7: "Tropical"}
HOLDRIDGE_BELTS = {0: "basal", 1: "nival", 2: "alpine", 3: "subalpine", 4: "montane",
                   5: "lower montane", 6: "premontane"}
HOLDRIDGE_LAPSE_RATE = 6.0  # °C per km of elevation (Holdridge, 1967)
# Region limits (°C of biotemperature): original guidelines and the "fuzzy" ones of
# Lugo et al. (1999, Table 1), at the lowest vertex of each row of hexagons.
_HOLDRIDGE_REGION_LIMITS = [1.5, 3.0, 6.0, 12.0, 24.0]
_HOLDRIDGE_FUZZY_LIMITS = [1.68, 3.36, 6.72, 13.44, 26.89]
# hex_method='bands': fuzzy only in the cold rows; subtropical/tropical at BT0 >= 24 °C.
_HOLDRIDGE_FUZZY_LIMITS_BANDS = [1.68, 3.36, 6.72, 13.44, 24.0]
_HOLDRIDGE_REGION_OF_ZONE = {1: 1, **{k: (2 if k <= 5 else 3 if k <= 10 else 4 if k <= 16 else
                                          5 if k <= 23 else 6 if k <= 30 else 7)
                                      for k in _HOLDRIDGE_HEXAGONS}}
_HOLDRIDGE_ROW_OF_ID = np.array([_HOLDRIDGE_REGION_OF_ZONE[k] for k in _HOLDRIDGE_IDS])
# Vegetation type of each zone: its name without the region (e.g. 'moist forest').
HOLDRIDGE_TYPES = {k: HOLDRIDGE_ZONES[k][len(HOLDRIDGE_REGIONS[r]) + 1:]
                   for k, r in _HOLDRIDGE_REGION_OF_ZONE.items()}


def _holdridge_biotemperature(T, alat, correction_threshold):
    """Mean annual biotemperature from monthly temperatures (Holdridge, 1967)."""
    correction = 3 * alat / 100 * (T - 24) ** 2
    if correction_threshold is not None:
        correction = np.where(T > correction_threshold, correction, 0.0)
    tbio = T - correction
    return np.where((tbio >= 0) & (tbio <= 30), tbio, 0.0).mean(0)


def _holdridge_thermal_biotemperature(T):
    """Thermal biotemperature: mean of the monthly temperatures limited to 0-30 °C
    (below 0 counts as 0, above 30 as 30), without the latitude correction.
    Monotonic in T, so the region (at sea level) and the belt use the same scale."""
    return np.clip(T, 0.0, 30.0).mean(0)


def _holdridge_monotonic_biotemperature(T, alat):
    """Biotemperature with a monotonic latitude correction: above 24 °C,
    f = 24 + x - 0.03|lat| x^2 with x = min(t - 24, 1/(0.06|lat|)), so the curve
    stays flat after the peak of Holdridge's parabola instead of going down;
    months limited to 0-30 °C. Equal to the thermal biotemperature at lat 0."""
    t = np.maximum(T, 0.0)
    a = 0.03 * alat
    with np.errstate(divide='ignore'):
        x_peak = np.where(a > 0, 1 / (2 * np.where(a > 0, a, 1.0)), np.inf)
    x = np.minimum(np.maximum(t - 24.0, 0.0), x_peak)
    f = np.where(t > 24.0, 24.0 + x - a * x ** 2, t)
    return np.clip(f, 0.0, 30.0).mean(0)


def _holdridge_row(bt, limits, warm_temperate):
    """Row of biotemperature, 1 (polar) to 7 (tropical); the 12-24 °C row is
    5 where `warm_temperate` and 6 otherwise."""
    row = np.digitize(bt, limits) + 1  # 1-6, 5 = 12-24 °C, 6 = tropical
    return np.where(row == 6, 7, np.where((row == 5) & ~warm_temperate, 6, row)).astype(np.uint8)


def _holdridge_class_names(zone, region, belt):
    """Zone name with region and altitudinal belt (e.g. 'Tropical premontane moist forest')."""
    names = np.full(zone.shape, '', dtype=object)
    for z, r, b in set(zip(zone.ravel().tolist(), region.ravel().tolist(), belt.ravel().tolist())):
        if z == 0:
            continue
        if b == 0:
            name = HOLDRIDGE_ZONES[z]
        elif b == 1:
            name = f"{HOLDRIDGE_REGIONS[r]} nival"
        else:
            name = f"{HOLDRIDGE_REGIONS[r]} {HOLDRIDGE_BELTS[b]} {HOLDRIDGE_TYPES[z]}"
        names[(zone == z) & (region == r) & (belt == b)] = name
    return names.astype(str)


def holdridge_classification_grid(T, P, lat, PET=None, correction_threshold=24.0, frost=None,
                                  elevation=None, fuzzy=True, hex_method='bands',
                                  region_by='corrected'):
    """
    Holdridge life zones (38 zones) for many locations: the row of hexagons
    of the life zone chart given by the temperature and, in that row, the
    hexagon whose centre is nearest to the location in the logarithmic space
    of annual precipitation and PET ratio (Holdridge, 1967; Lugo et al.,
    1999). With `elevation`, also the latitudinal region and the altitudinal
    belt.

    Biotemperature (BT): monthly temperatures corrected for latitude,
    t - 3|lat|/100 (t - 24)^2 in the months with t > `correction_threshold`
    (Holdridge, 1967); months outside 0-30 °C count as 0 and the sum is
    divided by 12. PET = 58.93 x BT (mm/year) and PET ratio = PET/P.

    Thermal biotemperature (BTt), with `hex_method='bands'` (default): mean
    of the monthly temperatures limited to 0-30 °C (below 0 counts as 0,
    above 30 as 30), without the latitude correction. BT0t is the same with
    the monthly temperatures raised by 6 °C per km of `elevation` (T0).

    Corrected sea-level biotemperature (BT0c): Holdridge's correction is
    not monotonic (above the peak of the parabola a warmer lowland gets a
    lower BT), so BT0c uses a monotonic version of it: for T0 > 24 °C,
    x = min(T0 - 24, 1/(0.06|lat|)) and f = 24 + x - 0.03|lat| x^2, which
    stays flat after the peak; f is limited to 0-30 °C and BT0c is the mean
    of the 12 values. At lat 0, BT0c = BT0t. The effective biotemperature,
    BTef = BT0c - (BT0t - BTt), is only a diagnostic output (without
    `elevation`, T0 = T).

    With 'bands', BT0c decides the region, BTt the belt and the row of
    hexagons, and the corrected BT only enters PET and the PET ratio.

    Region (with or without `elevation`): row of BT0c (polar < 1.5,
    subpolar 1.5-3, boreal 3-6, cool temperate 6-12, warm temperate or
    subtropical 12-24, tropical >= 24 °C). With `fuzzy` (default), BT0c only
    moves the region to a warmer row (up to the 12-24 °C row) when it
    reaches 1.68, 3.36, 6.72 or 13.44 °C (lowest vertex of each row of
    hexagons), so a small elevation does not change the name; the fuzzy
    rule never puts the region below the row of BTt when BT0c reaches that
    row. Warm temperate and subtropical share the 12-24 °C rows: subtropical
    if there is no frost (`frost`) or, without frost data, at or above the
    critical temperature line, 12 x sqrt(2) = 16.97 °C (of BT0c for the
    region, of BTt for the belt).

    Row of hexagons and altitudinal belt (Lugo et al., 1999), with
    `hex_method='bands'`: if the row of BTt is the row of the region or a
    warmer one, the belt is basal and the row of hexagons is that of the
    region (e.g. Chaco: BTt 24.4 °C, but a subtropical region, so basal
    subtropical). Otherwise the row of hexagons is that of BTt and the belt
    is nival (< 1.5), alpine (< 3), subalpine (< 6), montane (< 12), lower
    montane (< 16.97 or with frost; frost only adds, it never removes) or
    premontane (< 24 °C, only in the tropical region). With `frost` given,
    in the warm temperate and subtropical regions frost alone decides, so
    BTt of 12-24 °C is basal there. At elevation 0 the belt is always basal, and a higher
    elevation never gives a warmer belt. The row 1 (polar) is polar desert.
    Otherwise the zone is the hexagon of the row with the smallest Euclidean
    distance between (log2 P, log2 PET/P) and its centre, which lies half a
    log2 unit above the lower guideline values of the hexagon (e.g. tropical
    moist forest: P 2000-4000 mm, PET/P 0.5-1). With `region_by='thermal'`,
    BT0t takes the place of BT0c (version 1.4.0).

    With `hex_method='nearest_centroid'`, everything is as in version 1.3.0:
    the corrected BT decides the row, the zone is the hexagon nearest in the
    3D space (log2 BT, log2 P, log2 PET/P), which near the border between
    rows may belong to another row than BT, BT0 is the corrected BT at sea
    level and the fuzzy tropical limit is 26.89 °C.

    Parameters
    ----------
    T : array_like, shape (12, ...)
        Monthly mean air temperature, in °C.
    P : array_like, shape (12, ...)
        Monthly precipitation, in mm/month.
    lat : float or array_like
        Latitude, in degrees (0 turns the latitude correction off).
    PET : array_like, shape (12, ...), optional
        Monthly PET, in mm/month (e.g. Penman-Monteith). If None (default),
        uses Holdridge's PET: 58.93 x biotemperature (mm/year).
    correction_threshold : float or None, optional
        Monthly temperature (°C) above which the latitude correction is
        applied. Default 24 (Holdridge, 1967). None applies it to every month.
    frost : bool or array_like of bool, optional
        True where frost occurs (e.g. mean of one or more frost days per year,
        as in Lugo et al., 1999). Separates warm temperate (frost) from
        subtropical (no frost). If None (default), uses the critical
        temperature line, 16.97 °C of biotemperature (of BT0, for the region).
    elevation : float or array_like, optional
        Elevation, in m. If given, adds the latitudinal region, the
        altitudinal belt and the sea-level biotemperature, and 'class' gets
        the full name (e.g. 'Tropical premontane moist forest').
    fuzzy : bool, optional
        Fuzzy rule of Lugo et al. (1999) for the region. Default True.
    hex_method : {'bands', 'nearest_centroid'}, optional
        'bands' (default): row of hexagons, region and belt by the thermal
        biotemperature, hexagon in the row by P and PET/P, so the zone,
        region and belt always agree. 'nearest_centroid': as in version
        1.3.0 (for sensitivity analysis and comparison with the maps of
        Leemans and Elsen).
    region_by : {'corrected', 'thermal'}, optional
        With 'bands': 'corrected' (default) takes the region from BT0c;
        'thermal' takes it from BT0t, without the latitude correction
        (version 1.4.0, for sensitivity analysis).

    Returns
    -------
    dict of numpy.ndarray
        'id' (1-38, see HOLDRIDGE_ZONES; 0 = no data), 'class' (zone name,
        Holdridge, 1967), 'biotemperature' (°C), 'P_annual' and
        'PET_annual' (mm) and 'PET_ratio' (PET/P); with
        `hex_method='bands'`, also 'thermal_biotemperature' (BTt, °C) and
        'effective_biotemperature' (BTef, °C, diagnostic only). With `elevation`, also
        'region' (1-7, see HOLDRIDGE_REGIONS), 'belt' (0-6, see
        HOLDRIDGE_BELTS; 0 = basal) and 'sea_level_biotemperature' (BT0t with
        'bands', corrected BT0 with 'nearest_centroid'; °C), and, with
        'bands', 'corrected_sea_level_biotemperature' (BT0c, °C).
    """
    if hex_method not in _HOLDRIDGE_HEX_METHODS:
        raise ValueError(f"hex_method must be one of {_HOLDRIDGE_HEX_METHODS}, "
                         f"not {hex_method!r}")
    if region_by not in _HOLDRIDGE_REGION_BY:
        raise ValueError(f"region_by must be one of {_HOLDRIDGE_REGION_BY}, "
                         f"not {region_by!r}")
    bands = hex_method == 'bands'
    T = _monthly(T, "T")
    P = _monthly(P, "P")
    shape = T.shape[1:]
    alat = np.abs(_spatial(lat, shape))
    valid = np.all(np.isfinite(T), axis=0) & np.all(np.isfinite(P), axis=0)

    # Corrected BT (Holdridge, 1967): output, PET and PET ratio. With 'bands', BT0c
    # (monotonic latitude correction at sea level) decides the region and the thermal BT
    # the belt and the row of hexagons, which is never warmer than the region.
    biotemp = _holdridge_biotemperature(T, alat, correction_threshold)
    if elevation is not None:
        elev = _spatial(elevation, shape)
        valid &= np.isfinite(elev)
        t0 = T + HOLDRIDGE_LAPSE_RATE * np.nan_to_num(elev) / 1000
    else:
        t0 = T
    if bands:
        bt_thermal = _holdridge_thermal_biotemperature(T)
        bt0_thermal = _holdridge_thermal_biotemperature(t0)
        if region_by == 'corrected':
            bt0c = _holdridge_monotonic_biotemperature(t0, alat)
        else:
            bt0c = bt0_thermal
        bt_effective = bt0c - (bt0_thermal - bt_thermal)  # diagnostic only
    has_frost = None if frost is None else np.broadcast_to(np.asarray(frost, dtype=bool), shape)
    if fuzzy:
        limits0 = _HOLDRIDGE_FUZZY_LIMITS_BANDS if bands else _HOLDRIDGE_FUZZY_LIMITS
    else:
        limits0 = _HOLDRIDGE_REGION_LIMITS
    if bands:
        subtropical = (bt_thermal >= HOLDRIDGE_CRITICAL_LINE if has_frost is None
                       else ~has_frost)
        row_thermal = _holdridge_row(bt_thermal, _HOLDRIDGE_REGION_LIMITS, ~subtropical)
        warm0 = bt0c < HOLDRIDGE_CRITICAL_LINE if has_frost is None else has_frost
        row0 = _holdridge_row(bt0c, limits0, warm0)
        # Region: row of BT0c; the fuzzy rule only delays a warmer region, it never
        # puts the region below the row of BTt when BT0c (without margin) reaches it.
        region = np.maximum(row0, np.minimum(
            row_thermal, _holdridge_row(bt0c, _HOLDRIDGE_REGION_LIMITS, warm0)))
        # Belt: lower montane below the critical line or with frost (frost only adds).
        # In the 12-24 °C regions, with `frost` given, frost alone splits warm temperate
        # and subtropical, so the 12-24 °C belt rows are the row of the region (basal).
        row_belt = _holdridge_row(bt_thermal, _HOLDRIDGE_REGION_LIMITS,
                                  (bt_thermal < HOLDRIDGE_CRITICAL_LINE) if has_frost is None
                                  else (bt_thermal < HOLDRIDGE_CRITICAL_LINE) | has_frost)
        if has_frost is not None:
            row_belt = np.where(np.isin(region, (5, 6)) & np.isin(row_belt, (5, 6)),
                                region, row_belt)
        # Lock: BTt in the row of the region or warmer -> basal, row of the region.
        row = np.minimum(row_belt, region)
        belt = np.where(row_belt < region, row_belt, 0)
        subtropical = row == 6
    else:
        subtropical = biotemp >= HOLDRIDGE_CRITICAL_LINE if has_frost is None else ~has_frost
        row = _holdridge_row(biotemp, _HOLDRIDGE_REGION_LIMITS, ~subtropical)

    p_annual = P.sum(0)
    if PET is None:
        pet_annual = HOLDRIDGE_PET_FACTOR * biotemp
    else:
        PET = _monthly(PET, "ETP")
        pet_annual = PET.sum(0)
        valid &= np.all(np.isfinite(PET), axis=0)
    p_safe = np.maximum(p_annual, 1.0)
    ratio = pet_annual / p_safe

    # Distance to each hexagon centre in log2 space (BT, P, PET/P).
    tiny = 1e-6
    point = np.stack([np.log2(np.maximum(biotemp, tiny)), np.log2(p_safe),
                      np.log2(np.maximum(ratio, tiny))], axis=-1)
    point = np.where(np.isfinite(point), point, 0.0)
    if bands:
        # Only the hexagons of the row: distance in (log2 P, log2 PET/P).
        dist = ((point[..., None, 1:] - _HOLDRIDGE_CENTRES[:, 1:]) ** 2).sum(-1)
        # (the subtropical row 6 uses the warm temperate hexagons, row 5, then id + 7)
        dist = np.where(_HOLDRIDGE_ROW_OF_ID == np.where(row == 6, 5, row)[..., None],
                        dist, np.inf)
    else:
        dist = ((point[..., None, :] - _HOLDRIDGE_CENTRES) ** 2).sum(-1)
    zone = _HOLDRIDGE_IDS[np.argmin(dist, axis=-1)].astype(np.uint8)

    zone = np.where((zone >= 17) & (zone <= 23) & subtropical, zone + 7, zone)
    zone = np.where(row == 1, 1, zone).astype(np.uint8)

    extra = {}
    if elevation is not None:
        if bands:
            bt0 = bt0_thermal
        else:
            bt0 = _holdridge_biotemperature(t0, alat, correction_threshold)
            warm0 = bt0 < HOLDRIDGE_CRITICAL_LINE if has_frost is None else has_frost
            region = np.maximum(row, _holdridge_row(bt0, limits0, warm0))
            belt = np.where(region > row, row, 0)
        region = np.where(valid, region, 0).astype(np.uint8)
        belt = np.where(valid, belt, 0).astype(np.uint8)
        zone = np.where(valid, zone, 0).astype(np.uint8)
        nan = np.where(valid, 1.0, np.nan)
        extra = {'region': region, 'belt': belt,
                 'sea_level_biotemperature': bt0 * nan}
        if bands:
            extra['corrected_sea_level_biotemperature'] = bt0c * nan
        names = _holdridge_class_names(zone, region, belt)
    else:
        zone = np.where(valid, zone, 0).astype(np.uint8)
        names = _labels(zone, HOLDRIDGE_ZONES).astype(str)

    nan = np.where(valid, 1.0, np.nan)
    thermal = ({'thermal_biotemperature': bt_thermal * nan,
                'effective_biotemperature': bt_effective * nan} if bands else {})
    return {
        'id': zone, 'class': names, 'biotemperature': biotemp * nan, **thermal,
        'P_annual': p_annual * nan, 'PET_annual': pet_annual * nan, 'PET_ratio': ratio * nan,
        **extra,
    }


def holdridge_classification(T, P, lat, PET=None, correction_threshold=24.0, frost=None,
                             elevation=None, fuzzy=True, hex_method='bands',
                             region_by='corrected'):
    """
    Holdridge life zone of one location. See `holdridge_classification_grid`.

    Parameters
    ----------
    T : list or array of 12 values
        Monthly mean air temperature (Jan-Dec), in °C.
    P : list or array of 12 values
        Monthly precipitation, in mm/month.
    lat : float
        Latitude, in degrees.
    PET : list or array of 12 values, optional
        Monthly PET, in mm/month. If None, uses 58.93 x biotemperature.
    correction_threshold : float or None, optional
        Threshold (°C) of the latitude correction. Default 24.
    frost : bool, optional
        True if the location has frost (warm temperate), False if not
        (subtropical). If None, uses the critical temperature line (16.97 °C).
    elevation : float, optional
        Elevation, in m. If given, adds 'region', 'belt' and
        'sea_level_biotemperature', and 'class' gets the full name.
    fuzzy : bool, optional
        Fuzzy rule of Lugo et al. (1999) for the region. Default True.
    hex_method : {'bands', 'nearest_centroid'}, optional
        'bands' (default) or 'nearest_centroid' (version 1.3.0).
    region_by : {'corrected', 'thermal'}, optional
        'corrected' (default) or 'thermal' (version 1.4.0), with 'bands'.

    Returns
    -------
    dict
        'id', 'class' (zone name), 'biotemperature', 'thermal_biotemperature'
        and 'effective_biotemperature' (with 'bands'), 'P_annual',
        'PET_annual' and 'PET_ratio' (and, with `elevation`, 'region', 'belt',
        'sea_level_biotemperature' and, with 'bands',
        'corrected_sea_level_biotemperature').

    Examples
    --------
    Example of Lugo et al. (1999): BT = 5.95 °C at 17 m, where BT0 = 6.05 °C.
    The fuzzy rule keeps the location in the boreal region (basal belt):

    >>> r = holdridge_classification([5.95] * 12, [500 / 12] * 12, 0, elevation=17)
    >>> r['class'], r['belt']
    ('Boreal moist forest', 0)
    >>> holdridge_classification([5.95] * 12, [500 / 12] * 12, 0, elevation=17,
    ...                          fuzzy=False)['class']
    'Cool temperate subalpine moist forest'
    """
    _single_site(T, P, PET)
    return _scalar(holdridge_classification_grid(T, P, lat, PET, correction_threshold, frost,
                                                 elevation, fuzzy, hex_method, region_by))
