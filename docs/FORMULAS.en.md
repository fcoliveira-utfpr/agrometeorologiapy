# Agrometeorology Formulas — Function Reference

*[🇧🇷 Versão em português](FORMULAS.md)*

Mathematical documentation for every public function in `agrometeorologiapy`:
the original formula, what each variable means, and the expected unit. For
installation and usage examples, see the [README](../README.md); for a
runnable walkthrough, see
[`examples/tutorial_colab_en.ipynb`](../examples/tutorial_colab_en.ipynb).

> ℹ️ **Note on naming:** this document describes the English API,
> `agrometeorologiapy.en` (`from agrometeorologiapy import en as agm`), the
> core implementation of the package. Every function is also available with
> a Portuguese name at the top level (`import agrometeorologiapy as amp`),
> shown next to each heading as "pt: ...". Terms and symbols follow FAO-56
> (Allen et al., 1998) wherever they exist. See [API_PT_EN.md](API_PT_EN.md)
> for the full name mapping.

**Primary source:** Pereira, Angelocci & Sentelhas (2002) — *Agrometeorologia:
fundamentos e aplicações práticas* ("Agrometeorology: fundamentals and
practical applications"), ESALQ/USP, complemented by Allen et al. (1998,
FAO-56) for the evapotranspiration methods.

> ⚠️ **Angle convention:** every trigonometric function in the package
> (`sind`, `cosd`, `tand`, `acosd`, and by extension any function that
> computes angles) works in **degrees**, not radians.

## Contents

- [1. Trigonometry helper functions](#1-trigonometry-helper-functions)
- [2. Solar Radiation](#2-solar-radiation)
- [3. Temperature](#3-temperature)
- [4. Air Humidity](#4-air-humidity)
- [5. Energy Balance](#5-energy-balance)
- [6. Evapotranspiration](#6-evapotranspiration)
- [7. Growing Degree Days](#7-growing-degree-days)
- [8. Water Balance](#8-water-balance)
- [9. Climate Classification](#9-climate-classification)
- [10. Potential and Attainable Yield](#10-potential-and-attainable-yield)
- [11. Precipitation and Drought](#11-precipitation-and-drought)
- [12. Agroclimatic Risks](#12-agroclimatic-risks)
- [13. Model Evaluation](#13-model-evaluation)
- [14. Crop Season](#14-crop-season)
- [15. Weather Data](#15-weather-data)

---

## 1. Trigonometry helper functions

Module `agrometeorologiapy._trig`. Shortcuts used internally by almost every
other function, to avoid manual degree↔radian conversions.

### `sind(x)`

```math
\text{sind}(x) = \sin\left(x \cdot \frac{\pi}{180}\right)
```

**Where:** `x` — angle, in degrees.

### `cosd(x)`

```math
\text{cosd}(x) = \cos\left(x \cdot \frac{\pi}{180}\right)
```

**Where:** `x` — angle, in degrees.

### `tand(x)`

```math
\text{tand}(x) = \tan\left(x \cdot \frac{\pi}{180}\right)
```

**Where:** `x` — angle, in degrees.

### `acosd(x)`

```math
\text{acosd}(x) = \arccos(x) \cdot \frac{180}{\pi}
```

**Where:** `x` — cosine of an angle, dimensionless (between -1 and 1).
Returns the corresponding angle in degrees.

---

## 2. Solar Radiation

Module `agrometeorologiapy.en.radiation` (Portuguese API:
`agrometeorologiapy.radiacao`; names in parentheses). Terms and symbols
follow FAO-56 (Allen et al., 1998, ch. 3).

### `day_of_year(day, month, year=2023)` · pt: `nda`
Ordinal position of the day within the year (J; January 1st = 1, December
31st = 365 or 366). Computed via `datetime.timetuple().tm_yday`, no closed
formula.

**Where:**
- `day` — day of the month, integer (1–31)
- `month` — month, integer (1–12)
- `year` — year, integer (default 2023, non-leap)
- $J$ (return) — day of the year, integer (1–366)

### `solar_declination(doy)` · pt: `declinacao_solar`
Sinusoidal approximation of solar declination δ, resulting from the tilt of
Earth's rotation axis (23.45°):

```math
\delta = 23{.}45 \cdot \sin\left(\frac{360 (J - 80)}{365}\right) \quad [\text{degrees}]
```

**Where:**
- $\delta$ (return) — solar declination for the day, in degrees
- $J$ (`doy`) — day of the year (1–366)

### `hour_angle(hour, minute=0)` · pt: `angulo_horario`

```math
\omega = (\text{hour} + \tfrac{\text{minute}}{60} - 12) \times 15 \quad [\text{degrees}]
```

(15°/hour, zero at local solar noon, negative in the morning, positive in
the afternoon)

**Where:**
- $\omega$ (return) — hour angle, in degrees
- `hour` — hour of the day, integer (0–23)
- `minute` — minute of the hour, integer (0–59)

### `solar_zenith_angle(lat, declination)` · pt: `angulo_zenital`
Solar zenith angle at local solar noon ($\omega = 0°$):

```math
\cos Z = \sin(\varphi)\sin(\delta) + \cos(\varphi)\cos(\delta)
```

```math
Z = \arccos(\cos Z)
```

($\cos Z$ is clamped to $[-1, 1]$ before the arc-cosine, to avoid a domain
error from rounding)

**Where:**
- $Z$ (return) — zenith angle, in degrees
- $\varphi$ (`lat`) — latitude of the location, in degrees (negative in the
  southern hemisphere)
- $\delta$ (`declination`) — solar declination for the day, in degrees

### `solar_azimuth(lat, declination, zenith)` · pt: `azimute_solar`
Horizontal direction of the Sun relative to the North-South line:

```math
\cos \alpha = \frac{\sin(\varphi)\cos(Z) - \sin(\delta)}{\cos(\varphi)\sin(Z)}
```

```math
\alpha = \arccos(\cos \alpha)
```

**Where:**
- $\alpha$ (return) — solar azimuth, in degrees
- $\varphi$ (`lat`) — latitude of the location, in degrees
- $\delta$ (`declination`) — solar declination for the day, in degrees
- $Z$ (`zenith`) — zenith angle, in degrees (previous equation)

### `shadow_length(height, zenith)` · pt: `comprimento_sombra`
Length of the shadow cast by an object of height $d$:

```math
S = d \cdot \tan(Z)
```

**Where:**
- $S$ (return) — shadow length, in the same unit as `height`
- $d$ (`height`) — height of the object, e.g. in meters
- $Z$ (`zenith`) — zenith angle at the instant considered, in degrees

### `daylight_hours(ws)` · pt: `fotoperiodo`
Daylight hours, the maximum possible duration of sunshine (FAO-56 eq. 34,
with $\omega_s$ in degrees):

```math
N = \frac{2 \, \omega_s}{15} \quad [\text{hours}]
```

**Where:**
- $N$ (return) — daylight hours, in hours
- $\omega_s$ (`ws`) — sunset hour angle, in degrees

### `sunset_hour_angle(lat, declination)` · pt: `angulo_horario_nascer`
Obtained by setting $Z = 90°$ (cos Z = 0) in the general zenith-angle
equation (FAO-56 eq. 25). By symmetry, it equals the sunrise hour angle in
absolute value:

```math
\omega_s = \arccos(-\tan(\varphi)\tan(\delta))
```

**Where:**
- $\omega_s$ (return) — sunset hour angle, in degrees
- $\varphi$ (`lat`) — latitude of the location, in degrees
- $\delta$ (`declination`) — solar declination for the day, in degrees

### `inverse_relative_distance(doy)` · pt: `fator_correcao_distancia`
Inverse relative distance Earth-Sun (FAO-56 eq. 23), the correction
$(d/D)^2$ for the eccentricity of Earth's orbit:

```math
d_r = 1 + 0{.}033 \cdot \cos\left(\frac{360 \cdot J}{365}\right)
```

**Where:**
- $d_r$ (return) — inverse relative distance Earth-Sun, dimensionless
- $J$ (`doy`) — day of the year (1–366)

### `extraterrestrial_radiation(lat, declination, ws, dr)` · pt: `irradiancia_extraterrestre`
Daily extraterrestrial radiation on a horizontal surface at the top of the
atmosphere (FAO-56 eq. 21, with $37{.}6 \approx 24 \cdot 60 \cdot 0{.}0820/\pi$):

```math
R_a = 37{.}6 \cdot d_r \cdot \left[ \omega_{s,\text{rad}} \sin(\varphi)\sin(\delta) + \cos(\varphi)\cos(\delta)\sin(\omega_s) \right] \quad [\text{MJ m}^{-2}\text{day}^{-1}]
```

**Where:**
- $R_a$ (return) — extraterrestrial radiation, in MJ m⁻² day⁻¹
- $\varphi$ (`lat`) — latitude of the location, in degrees
- $\delta$ (`declination`) — solar declination for the day, in degrees
- $\omega_s$ (`ws`) — sunset hour angle, in degrees; $\omega_{s,\text{rad}}$
  is the same value in radians, used only in that term
- $d_r$ (`dr`) — inverse relative distance Earth-Sun, dimensionless

### `sunshine_duration(N, Tmax, Tmin, lat, k=0.19)` · pt: `insolacao`
Estimate of the actual duration of sunshine (n) from the daily temperature
range:

```math
n = \frac{N}{0{.}52} \cdot \left[ k \sqrt{T_{max} - T_{min}} - 0{.}29 \cos(\varphi) \right] \quad [\text{hours}]
```

**Where:**
- $n$ (return) — estimated actual duration of sunshine, in hours
- $N$ — daylight hours, in hours
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — daily maximum and minimum
  temperatures, in °C
- $\varphi$ (`lat`) — latitude of the location, in degrees
- $k$ — empirical coefficient, dimensionless (0.16 for inland regions, 0.19
  — the function's default — for coastal regions)

### `solar_radiation_angstrom(n, N, Ra, lat, b=0.52, a=None)` · pt: `Qg_angstrom`
Angstrom formula (FAO-56 eq. 35), by default in the Glover-McCulloch variant:

```math
a = 0{.}29 \cos(\varphi)
```

```math
R_s = R_a \cdot \left( a + b \cdot \frac{n}{N} \right) \quad [\text{MJ m}^{-2}\text{day}^{-1}]
```

**Where:**
- $R_s$ (return) — solar radiation, in MJ m⁻² day⁻¹
- $n$ — actual duration of sunshine for the day, in hours
- $N$ — daylight hours, in hours
- $R_a$ (`Ra`) — extraterrestrial radiation, in MJ m⁻² day⁻¹
- $\varphi$ (`lat`) — latitude of the location, in degrees
- $a$ — intercept, dimensionless (default `None`: $0{.}29 \cos\varphi$);
  the FAO-56 standard is `a=0.25` with `b=0.50`
- $b$ — empirical regression coefficient, dimensionless (default 0.52)

### `relative_sunshine_duration(Rs, Ra, lat, b=0.52, a=None, clip=True)` · pt: `relacao_n_N`
The same Angstrom formula as `solar_radiation_angstrom`, solved for the
relative sunshine duration — for when there is $R_s$ (pyranometer or
gridded data such as BR-DWGD) but no sunshine recorder:

```math
\frac{n}{N} = \frac{R_s / R_a - a}{b}, \qquad a = 0{.}29 \cos(\varphi)
```

**Where:**
- $n/N$ (return) — relative sunshine duration, dimensionless; with
  `clip=True` (default), clipped to 0–1
- $R_s$ (`Rs`) — solar radiation, in MJ m⁻² day⁻¹
- $R_a$ (`Ra`) — extraterrestrial radiation, in MJ m⁻² day⁻¹
- $\varphi$ (`lat`) — latitude of the location, in degrees
- $b$ — empirical regression coefficient, dimensionless (default 0.52)
- $a$ — intercept, dimensionless (default `None`: $0{.}29 \cos\varphi$)

### `solar_radiation_hargreaves(Tmax, Tmin, Ra, k=0.16)` · pt: `Qg_hargreaves`
Hargreaves' radiation formula (FAO-56 eq. 50), without requiring sunshine
data:

```math
R_s = k_{Rs} \sqrt{T_{max} - T_{min}} \cdot R_a \quad [\text{MJ m}^{-2}\text{day}^{-1}]
```

**Where:**
- $R_s$ (return) — solar radiation, in MJ m⁻² day⁻¹
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — daily maximum and minimum
  temperatures, in °C
- $R_a$ (`Ra`) — extraterrestrial radiation, in MJ m⁻² day⁻¹
- $k_{Rs}$ (`k`) — adjustment coefficient, dimensionless (0.16 — the
  function's default — for inland regions, 0.19 for coastal regions)

### `clear_sky_radiation(Ra, z)` · pt: `Qg_ceu_claro`
Clear-sky solar radiation (FAO-56 eq. 37), used in `net_longwave_radiation`:

```math
R_{so} = (0{.}75 + 2 \times 10^{-5} z) \cdot R_a \quad [\text{MJ m}^{-2}\text{day}^{-1}]
```

**Where:**
- $R_{so}$ (return) — clear-sky solar radiation, in MJ m⁻² day⁻¹
- $R_a$ (`Ra`) — extraterrestrial radiation, in MJ m⁻² day⁻¹
- $z$ — elevation above sea level, in m

---


## 3. Temperature

Module `agrometeorologiapy.en.temperature` (Portuguese API:
`agrometeorologiapy.temperatura`).

### `mean_temperature(Tmax, Tmin)` · pt: `temp_media_extremos`
Mean daily air temperature (FAO-56 eq. 9):

```math
T_{mean} = \frac{T_{max} + T_{min}}{2}
```

**Where:**
- $T_{mean}$ (return) — estimated daily mean temperature, in °C
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — daily maximum and minimum
  temperatures, in °C

### `mean_temperature_observations(temperatures)` · pt: `temp_media_estacao_automatica`
Simple arithmetic mean of $n$ observations over the period:

```math
T_{mean} = \frac{1}{n}\sum_{i=1}^{n} T_i
```

**Where:**
- $T_{mean}$ (return) — mean temperature for the period, in °C
- $T_i$ (`temperatures`) — each temperature observation, in °C
- $n$ — number of observations in the list

---

## 4. Air Humidity

Module `agrometeorologiapy.en.humidity` (Portuguese API:
`agrometeorologiapy.umidade`).

### `saturation_vapour_pressure(T)` · pt: `es_tetens`
Tetens equation (FAO-56 eq. 11):

```math
e_s = 0{.}6108 \cdot 10^{\frac{7{.}5 \, T}{237{.}3 + T}} \quad [\text{kPa}]
```

**Where:**
- $e_s$ (return) — saturation vapour pressure, in kPa
- $T$ (`T`) — air temperature, in °C

### `actual_vapour_pressure(es, RH)` · pt: `ea_umidade`

```math
e_a = e_s \cdot \frac{RH}{100}
```

**Where:**
- $e_a$ (return) — actual vapour pressure, in kPa
- $e_s$ (`es`) — saturation vapour pressure, in kPa
- $RH$ (`RH`) — relative humidity, in % (e.g. 65)

### `actual_vapour_pressure_rh(Tmax, Tmin, RHmax, RHmin)` · pt: `ea_umidade_extremos`
From the daily extremes of temperature and relative humidity (FAO-56 eq. 17):

```math
e_a = \frac{e_s(T_{min}) \dfrac{RH_{max}}{100} + e_s(T_{max}) \dfrac{RH_{min}}{100}}{2}
```

**Where:**
- $e_a$ (return) — actual vapour pressure, in kPa
- $e_s(T)$ — saturation vapour pressure at $T$ (`saturation_vapour_pressure`), in kPa
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — daily maximum and minimum
  temperatures, in °C
- $RH_{max}$, $RH_{min}$ (`RHmax`, `RHmin`) — daily maximum and minimum
  relative humidity, in %

### `vapour_pressure_deficit(es, ea)` · pt: `deficit_saturacao`

```math
\Delta e = e_s - e_a
```

**Where:**
- $\Delta e$ (return) — vapour pressure deficit, in kPa
- $e_s$ (`es`) — saturation vapour pressure, in kPa
- $e_a$ (`ea`) — actual vapour pressure, in kPa

### `atmospheric_pressure(z)` · pt: `patm_altitude`
Atmospheric pressure as a function of elevation (FAO-56 eq. 7):

```math
P_{atm} = 101{.}3 \cdot \left( \frac{293 - 0{.}0065 z}{293} \right)^{5{.}26} \quad [\text{kPa}]
```

**Where:**
- $P_{atm}$ (return) — atmospheric pressure, in kPa
- $z$ (`z`) — elevation above sea level, in m

### `absolute_humidity(ea, T)` · pt: `umidade_absoluta`

```math
AH = \frac{2168 \cdot e_a}{T + 273{.}15} \quad [\text{g of H}_2\text{O / m}^3]
```

**Where:**
- $AH$ (return) — absolute humidity, in g of H₂O per m³ of air
- $e_a$ (`ea`) — actual vapour pressure, in kPa
- $T$ (`T`) — air temperature, in °C (converted internally to kelvin,
  $T + 273{.}15$)

### `saturation_humidity(es, T)` · pt: `umidade_saturacao`

```math
SH = \frac{2168 \cdot e_s}{T + 273{.}15} \quad [\text{g of H}_2\text{O / m}^3]
```

**Where:**
- $SH$ (return) — saturation humidity, in g of H₂O per m³ of air
- $e_s$ (`es`) — saturation vapour pressure, in kPa
- $T$ (`T`) — air temperature, in °C

### `relative_humidity(ea, es)` · pt: `umidade_relativa`
FAO-56 eq. 10:

```math
RH = 100 \cdot \frac{e_a}{e_s} \quad [\%]
```

**Where:**
- $RH$ (return) — relative humidity, in %
- $e_a$ (`ea`) — actual vapour pressure, in kPa
- $e_s$ (`es`) — saturation vapour pressure, in kPa

### `dewpoint_temperature(ea)` · pt: `ponto_orvalho`
Algebraic inversion of the Tetens equation:

```math
x = \log_{10}\left(\frac{e_a}{0{.}6108}\right)
```

```math
T_{dew} = \frac{237{.}3 \, x}{7{.}5 - x} \quad [°C]
```

**Where:**
- $T_{dew}$ (return) — dewpoint temperature, in °C
- $e_a$ (`ea`) — actual vapour pressure, in kPa (scalar, array or Series)
- $x$ — auxiliary variable (logarithm of the ratio $e_a/0{.}6108$),
  dimensionless

### `psychrometric_constant(Patm)` · pt: `constante_psicrometrica`
FAO-56 eq. 8:

```math
\gamma = 0{.}665 \times 10^{-3} \cdot P_{atm} \quad [\text{kPa}/°C]
```

**Where:**
- $\gamma$ (return) — psychrometric constant, in kPa/°C
- $P_{atm}$ (`Patm`) — atmospheric pressure, in kPa

---

## 5. Energy Balance

Module `agrometeorologiapy.en.energy` (Portuguese API:
`agrometeorologiapy.energia`).

> ℹ️ **Sign convention:** the package returns the net longwave radiation as
> a negative value (net loss) and computes $R_n = R_{ns} + R_{nl}$. FAO-56
> writes $R_{nl}$ as a positive outgoing flux and $R_n = R_{ns} - R_{nl}$;
> the net radiation is the same.

### `net_shortwave_radiation(Rs, albedo=0.25)` · pt: `boc_saldo`
Incoming solar radiation minus the reflected fraction (FAO-56 eq. 38):

```math
R_{ns} = R_s (1 - \alpha)
```

**Where:**
- $R_{ns}$ (return) — net shortwave radiation, in the same unit as $R_s$
- $R_s$ (`Rs`) — solar radiation incident on the surface, in
  MJ m⁻² day⁻¹ (or W/m²)
- $\alpha$ (`albedo`) — surface albedo, dimensionless (0–1; default 0.25,
  typical for grass; 0.23 for the FAO-56 reference crop)

### `net_longwave_radiation(Tmax, Tmin, ea, Rs, Rso)` · pt: `bol_saldo`
Stefan-Boltzmann law corrected for humidity and cloudiness (FAO-56 eq. 39).
`Tmax`/`Tmin` are received in °C (consistent with the rest of the package)
and converted internally to kelvin, because the Stefan-Boltzmann term
requires absolute temperature:

```math
T_{max,K} = T_{max} + 273{.}15, \qquad T_{min,K} = T_{min} + 273{.}15
```

```math
R_{nl} = -\left[ 4{.}903 \times 10^{-9} \cdot \frac{T_{max,K}^4 + T_{min,K}^4}{2} \right] \cdot \left[ 0{.}34 - 0{.}14\sqrt{e_a} \right] \cdot \left[ 1{.}35 \frac{R_s}{R_{so}} - 0{.}35 \right]
```

**Where:**
- $R_{nl}$ (return) — net longwave radiation, in MJ m⁻² day⁻¹ (negative:
  net energy loss through terrestrial emission)
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — daily maximum and minimum
  temperatures, in °C; $T_{max,K}$, $T_{min,K}$ are the same in kelvin
- $e_a$ (`ea`) — actual vapour pressure, in kPa
- $R_s$ (`Rs`) — measured/estimated solar radiation for the day, in
  MJ m⁻² day⁻¹
- $R_{so}$ (`Rso`) — clear-sky solar radiation, in MJ m⁻² day⁻¹
- $4{.}903 \times 10^{-9}$ — Stefan-Boltzmann constant, in MJ K⁻⁴ m⁻² day⁻¹

> 🐛 **Note:** the original source notebook applied this term directly to
> Tmax/Tmin in °C (without converting to kelvin), which underestimated it
> by several orders of magnitude. This was fixed in this library — see the
> [CHANGELOG](../CHANGELOG.md).

### `net_radiation(Rns, Rnl)` · pt: `saldo_radiacao`
FAO-56 eq. 40, with the sign convention above:

```math
R_n = R_{ns} + R_{nl} \quad [\text{MJ m}^{-2}\text{day}^{-1}]
```

**Where:**
- $R_n$ (return) — net radiation, in MJ m⁻² day⁻¹ (or W/m²)
- $R_{ns}$ (`Rns`) — net shortwave radiation, same unit as $R_n$
- $R_{nl}$ (`Rnl`) — net longwave radiation (negative), same unit as $R_n$

---

## 6. Evapotranspiration

Module `agrometeorologiapy.en.evapotranspiration` (Portuguese API:
`agrometeorologiapy.evapotranspiracao`).

### `pet_thornthwaite(df, col_T='T_mean_C', lat=None)` · pt: `thornthwaite_mensal`
Thornthwaite (1948) method, monthly. For each of the 12 months:

```math
i = \left(\frac{T}{5}\right)^{1{.}514} \quad \text{if } T > 0, \text{ else } 0
```

```math
I = \sum_{m=1}^{12} i_m \qquad \text{(annual heat index)}
```

```math
a = 6{.}75 \times 10^{-7} I^3 - 7{.}71 \times 10^{-5} I^2 + 1{.}792 \times 10^{-2} I + 0{.}49239
```

```math
PET_{u} = 16 \left( \frac{10 T}{I} \right)^{a} \quad \text{(unadjusted, mm/month of 30 days and 12h of sunlight)}
```

For $T \ge 26{.}5$ °C the original method uses a table instead of the equation above:

```math
PET_{u} = -415{.}85 + 32{.}24\,T - 0{.}43\,T^2
```

Adjusted by the month's daylight hours (via the solar declination for the
month's mean day of the year) and by the actual number of days in the
month:

```math
K = \frac{N}{12} \cdot \frac{\text{days}_{\text{month}}}{30}
```

```math
PET = PET_{u} \cdot K \quad [\text{mm/month}]
```

**Where:**
- $PET$ (return, column `PET_mm_month`) — adjusted potential
  evapotranspiration, in mm/month
- $T$ (`col_T` column of `df`) — mean temperature for each month, in °C
- $i$ — monthly heat index, dimensionless; $I$ — sum of the 12 monthly
  indices (annual heat index), dimensionless
- $a$ — empirical exponent, a function of $I$, dimensionless
- $PET_{u}$ — unadjusted potential evapotranspiration, in mm/month
- $N$ — daylight hours for the month (computed internally from `lat` and
  the solar declination for the month's mean day of the year), in hours
- $\text{days}_{\text{month}}$ — actual number of days in the month (28–31)

### `pet_camargo(df, col_T='T_mean_C', lat=None)` · pt: `camargo_maluf_mensal`
Camargo (1971) method, with the F coefficient modified by Maluf (Camargo
et al., 1999). Self-contained function: it recomputes the monthly
extraterrestrial radiation internally ($R_a$, from the solar declination
for the month's mean day of the year) and converts it to evaporation
equivalent:

```math
R_{a,mm} = 0{.}408 \cdot R_{a}
```

The F coefficient depends on the **annual** mean temperature
($\bar{T}_{annual}$):

- $F = 0{.}0100$ if $\bar{T}_{annual} < 23°C$
- $F = 0{.}0105$ if $23°C \le \bar{T}_{annual} < 24°C$
- $F = 0{.}0110$ if $\bar{T}_{annual} \ge 24°C$

```math
PET = F \cdot R_{a,mm} \cdot \max(T, 0) \cdot \text{days}_{\text{month}} \quad [\text{mm/month}]
```

**Where:**
- $PET$ (return, column `PET_mm_month`) — monthly potential
  evapotranspiration, in mm/month
- $R_a$ (column `Ra_MJ_m2day`) — monthly extraterrestrial radiation, in
  MJ m⁻² day⁻¹; $R_{a,mm}$ (column `Ra_mm_day`) — the same, in evaporation
  equivalent, mm/day
- $F$ — empirical coefficient, dimensionless, chosen from the annual mean
  temperature
- $\bar{T}_{annual}$ — annual mean temperature (mean of the 12 input
  monthly temperatures), in °C
- $T$ (`col_T` column of `df`) — mean temperature for each month, in °C
  (below 0 °C, $PET = 0$)
- $\text{days}_{\text{month}}$ — actual number of days in the month (28–31)

### `pet_hargreaves_samani(Ra, Tmax, Tmin, Tmean)` · pt: `etp_hargreaves_samani`
Hargreaves & Samani (1985) (FAO-56 eq. 52):

```math
R_{a,mm} = 0{.}408 \cdot R_a
```

```math
PET = 0{.}0023 \cdot R_{a,mm} \cdot \sqrt{T_{max} - T_{min}} \cdot (T_{mean} + 17{.}8) \quad [\text{mm/day}]
```

**Where:**
- $PET$ (return) — potential evapotranspiration, in mm/day
- $R_a$ (`Ra`) — extraterrestrial radiation, in MJ m⁻² day⁻¹; $R_{a,mm}$ —
  the same, in evaporation equivalent, mm/day
- $T_{max}$, $T_{min}$, $T_{mean}$ (`Tmax`, `Tmin`, `Tmean`) — maximum,
  minimum and mean air temperatures, in °C

### `slope_vapour_pressure_curve(T)` · pt: `declive_pressao_vapor`
Derivative of the Tetens equation with respect to temperature (FAO-56
eq. 13):

```math
\Delta = \frac{4098 \cdot e_s(T)}{(T + 237{.}3)^2} \quad [\text{kPa}/°C]
```

**Where:**
- $\Delta$ (return) — slope of the saturation vapour pressure curve, in
  kPa/°C
- $T$ (`T`) — air temperature, in °C (typically the daily mean
  temperature)
- $e_s(T)$ — saturation vapour pressure at temperature $T$
  (`saturation_vapour_pressure`), in kPa

### `pet_priestley_taylor(Rn, G, Delta, gamma, alpha=1.26)` · pt: `etp_priestley_taylor`

```math
PET = \alpha \cdot \frac{\Delta}{\Delta + \gamma} \cdot \frac{R_n - G}{\lambda} \quad [\text{mm/day}]
```

**Where:**
- $PET$ (return) — potential evapotranspiration, in mm/day
- $R_n$ (`Rn`) — net radiation, in MJ m⁻² day⁻¹
- $G$ — soil heat flux, in MJ m⁻² day⁻¹ (usually $G = 0$ on a daily scale)
- $\Delta$ (`Delta`) — slope of the saturation vapour pressure curve, in
  kPa/°C
- $\gamma$ (`gamma`) — psychrometric constant, in kPa/°C
- $\lambda = 2{.}45$ — latent heat of vaporization, in MJ/kg (fixed constant
  in the code)
- $\alpha$ (`alpha`) — Priestley-Taylor coefficient, dimensionless (default
  1.26)

### `wind_speed_2m(uz, z)` · pt: `vento_2m`
Converts wind speed measured at any height to 2 m, using the logarithmic
wind profile (FAO-56 eq. 47):

```math
u_2 = u_z \cdot \frac{4{.}87}{\ln(67{.}8 \, z - 5{.}42)} \quad [\text{m/s}]
```

**Where:**
- $u_2$ (return) — wind speed at 2 m height, in m/s
- $u_z$ (`uz`) — wind speed measured at height $z$, in m/s
- $z$ (`z`) — measurement height above the ground, in m

### `eto_penman_monteith(Rn, G, Tmean, u2, es, ea, Delta, gamma)` · pt: `eto_penman_monteith_fao56`
FAO Penman-Monteith equation (FAO-56 eq. 6; Allen et al., 1998), for the
hypothetical reference crop (grass, 0.12 m, albedo 0.23):

```math
ET_o = \frac{0{.}408 \, \Delta (R_n - G) + \gamma \cdot \frac{900}{T_{mean}+273} \cdot u_2 \cdot (e_s - e_a)}{\Delta + \gamma (1 + 0{.}34 \, u_2)} \quad [\text{mm/day}]
```

**Where:**
- $ET_o$ (return) — reference evapotranspiration, in mm/day
- $R_n$ (`Rn`) — net radiation, in MJ m⁻² day⁻¹
- $G$ — soil heat flux, in MJ m⁻² day⁻¹ ($G = 0$ on a daily scale)
- $T_{mean}$ (`Tmean`) — daily mean air temperature, in °C
- $u_2$ (`u2`) — wind speed at 2 m height, in m/s
- $e_s$ (`es`) — saturation vapour pressure, in kPa
- $e_a$ (`ea`) — actual vapour pressure, in kPa
- $\Delta$ (`Delta`) — slope of the saturation vapour pressure curve, in
  kPa/°C
- $\gamma$ (`gamma`) — psychrometric constant, in kPa/°C

### `daily_eto(df, lat, z)` · pt: `eto_diaria`
The equation above, for a daily weather table (Tmax, Tmin, Tdew, u2, Rs), with
$T_{mean} = (T_{max} + T_{min})/2$, $e_s$ as the mean of $e_s(T_{max})$ and
$e_s(T_{min})$, $e_a = e_s(T_{dew})$, albedo 0.23, clear-sky radiation from the
elevation (eq. 37) and $G = 0$. Without Tdew, $e_a = e_s \, RH/100$ (eq. 19).

---

## 7. Growing Degree Days

Module `agrometeorologiapy.en.degree_days` (Portuguese API:
`agrometeorologiapy.grau_dias`).

### `growing_degree_days(Tmax, Tmin, Tb, Tu=None)` · pt: `graus_dia`
Daily growing degree days (GDD) by the triangle method, vectorized. The same
rule is used by `maturity_date` and `sowing_date`:

- $GDD = 0$, if $T_{max} \le T_b$
- $GDD = T_{mean} - T_b$, if $T_b < T_{min}$
- $GDD = \dfrac{(T_{max} - T_b)^2}{2(T_{max} - T_{min})}$, if $T_b \ge T_{min}$

**Where:**
- $GDD$ — daily growing degree days for the period (day, dekad or month),
  in °C·day
- $T_{mean}$, $T_{max}$, $T_{min}$ — mean, maximum and minimum temperatures
  for the period, in °C
- $T_b$ — crop base temperature (below which there is no development), in
  °C
- $T_u$ (`Tu`, optional) — upper threshold temperature, in °C; when given,
  $T_{max}$ and $T_{min}$ are limited to $T_u$ before the calculation

In `growing_degree_days`, $T_{mean} = (T_{max} + T_{min})/2$. In
`maturity_date` and `sowing_date`, $T_{mean}$ is the `Tmean` column of `df`,
as given, and there is no $T_u$.

### `maturity_date(df, Tb, TT, sowing_day, sowing_month, interval='d', year=2023, verbose=True)` · pt: `data_maturacao_fisiologica`
Starting from the sowing date, accumulates $GDD \times n_{period}$ period
by period (daily, dekadal or monthly) until the sum reaches the thermal
time requirement of the cycle:

```math
\sum GDD \cdot n_{period} \ge TT
```

Returns the date on which that happens — physiological maturity. In the
last period only the days needed to complete `TT` are counted
($\lceil (TT - GDD_{previous}) / GDD \rceil$), so the last row of the
DataFrame is the maturity date itself. The year rolls over when the cycle
crosses December → January. The result has one row per period with the
columns `month` (abbreviated), `date`, `Tmean`, `GDD` (daily degree days),
`GDD_period` ($GDD \times$ days counted in the period) and `GDD_cycle`
(cycle accumulation). With `verbose=True` (default), the sowing and
maturity dates are printed.

**Where:**
- `df` — climate series (columns `day`, `month`, `Tmean`, `Tmax`, `Tmin`),
  in chronological order
- `Tb` — crop base temperature, in °C
- `TT` — thermal time requirement of the cycle, in °C·day
- `sowing_day`, `sowing_month` — sowing date, integers
- `interval` — `'d'` (daily), `'dekad'` (dekadal, 10 days) or `'M'`
  (monthly)
- $n_{period}$ — number of days in the period (1 for daily, 10 for
  dekadal, days in the month for monthly)
- `year` — reference year, integer (default 2023, non-leap)

### `sowing_date(df, Tb, TT, maturity_day, maturity_month, interval='d', year=2023, verbose=True)` · pt: `data_semeadura`
The same growing degree day accumulation, but walking the calendar
**backwards** from a known maturity date (e.g. a target harvest date),
until `TT` is accumulated — returning the required sowing date.

**Where:** same parameters as `maturity_date`, swapping
`sowing_day`/`sowing_month` (known starting date) for
`maturity_day`/`maturity_month` (reference date from which the calendar is
walked backwards).

---

## 8. Water Balance

Module `agrometeorologiapy.en.water_balance` (Portuguese API:
`agrometeorologiapy.balanco_hidrico`). The functions implement the
sequential accounting method of Thornthwaite & Mather (1955).

**Rules shared by all functions:**
- **Decreasing AWC** (only in the crop and in the sequential balance with
  a time-varying AWC): before the period's balance, the storage above the
  new AWC leaves the root zone as surplus —
  $`transf = \max(STO_{i-1} - AWC_i, 0)`$, the period's balance starts
  from $STO_{i-1} - transf$, and $SUR_i = transf + \ldots$. When the AWC
  rises, the storage is kept (the new layer enters dry). So, in every
  period, $P_i = ETa_i + SUR_i + \Delta STO_i$, with
  $\Delta STO_i = STO_i - STO_{i-1}$ taken before the clipping.
- **AWC = 0** (bare rock): $STO = 0$, $ETa = \min(P, PET)$,
  $SUR = \max(P - PET, 0)$ and $DEF = \max(PET - P, 0)$. A negative AWC
  is an error; NaN means a location without data.

### `climatic_water_balance(df, AWC=100.0, cyclic=True)` · pt: `balanco_hidrico_climatologico`
For each period (month) $i$:

```math
P - PET
```

- If $P - PET < 0$ (deficit): accumulate the potential water loss and
  recompute soil water storage through the exponential model —

  $`\displaystyle APWL_i = APWL_{i-1} + (P - PET)`$

  $`\displaystyle STO_i = AWC \cdot e^{\,APWL_i / AWC}`$

- If $P - PET \ge 0$ (recharge): the soil receives water up to a maximum
  of `AWC` —

  $`\displaystyle STO_i = \min(STO_{i-1} + (P - PET),\; AWC)`$

  and, if $STO_i < AWC$, APWL is recomputed by inversion:

  $`\displaystyle APWL_i = AWC \cdot \ln(STO_i / AWC)`$

From soil water storage, the following are derived:

```math
\Delta STO_i = STO_i - STO_{i-1}
```

- $ETa_i = P_i + |\Delta STO_i|$, if $P_i - PET_i < 0$
- $ETa_i = PET_i$, otherwise

```math
DEF_i = PET_i - ETa_i
```

- $SUR_i = (P_i - PET_i) - \Delta STO_i$, if $P_i - PET_i > 0$ and $STO_i = AWC$
- $SUR_i = 0$, otherwise

**Where:**
- `df` — columns `P (mm/month)` (precipitation) and `PET (mm/month)`
  (potential evapotranspiration); a `month` column, if present, is kept
- `AWC` — available water capacity of the soil, in mm (default 100.0)
- $P_i$, $PET_i$ — precipitation and potential evapotranspiration for
  period $i$, in mm/month
- $STO_i$ (column `STO (mm/month)`) — soil water storage at the end of
  period $i$, in mm; $i-1$ is the previous period. With `cyclic=True`
  (default), the storage before January is December's storage at the
  annual-cycle equilibrium (the 12 months are repeated until December's STO
  converges); with `cyclic=False`, it starts from $STO = AWC$ (full soil)
- $APWL_i$ (column `APWL (mm)`) — accumulated potential water loss, an
  auxiliary variable in mm, used in the exponential drying model
- $\Delta STO_i$ (column `dSTO (mm/month)`) — change in storage between
  periods, in mm
- $ETa_i$ (column `ETa (mm/month)`) — actual evapotranspiration, in mm/month
- $DEF_i$ (column `DEF (mm/month)`) — water deficit, in mm/month
- $SUR_i$ (column `SUR (mm/month)`) — water surplus, in mm/month

### `climatic_water_balance_grid(P, PET, AWC=100.0, cyclic=True, tol=0.01, max_iter=100)` · pt: `balanco_hidrico_climatologico_grade`
Same equations as `climatic_water_balance`, vectorized with numpy for many
locations at once (e.g. every pixel of a raster with the monthly climate
normal).

**Where:**
- `P`, `PET` — arrays of shape `(12, ...)`, in mm/month, January to
  December along the first axis
- `AWC` — scalar or array with the shape of the spatial dimensions, in mm
  (≥ 0; 0 = bare rock; use NaN for locations without data)
- `cyclic` — equilibrium initial storage of the annual cycle (default) or
  full soil before January
- `tol`, `max_iter` — tolerance (mm) and maximum number of annual cycles
  in the search for equilibrium
- return — `dict` of `(12, ...)` arrays: `P-PET`, `STO`, `APWL`, `dSTO`,
  `ETa`, `DEF`, `SUR`

### `crop_water_balance(df)` · pt: `balanco_hidrico_cultura`
The same method, applied to a specific crop with `P`, `ETc` and `AWC`
pre-computed by the user for each period (same formulas for `STO`, `dSTO`,
`ETa`, `DEF` and `SUR` as above, with $PET \to$ `ETc`), plus the water
requirement satisfaction index (Frère & Popov, 1979):

```math
WRSI = \frac{ETa}{ETc}
```

**Where:**
- `df` — columns `P` (precipitation, mm/period), `ETc` (crop
  evapotranspiration, mm/period) and `AWC` (available water capacity for
  the period, mm), in chronological order
- `ETc` — crop evapotranspiration, mm/period; pre-computed by the user as
  $K_c \times ET_o$ (crop coefficient × reference evapotranspiration),
  already accounting for the phenological stage
- `AWC` — available water capacity for the period, mm; pre-computed by the
  user as root depth × available water of the soil, already accounting for
  root growth
- $WRSI$ (return, column `WRSI`) — water requirement satisfaction index,
  dimensionless (0–1: the closer to 1, the lower the crop's water stress)
- the soil starts full, $STO_0 = AWC_1$ (AWC of the first period); $\Delta
  STO$ of the first period is measured from it

### `sequential_water_balance_grid(P, PET, AWC=100.0, sto_initial=None, spinup_years=3, tol=0.1, max_iter=100)` · pt: `balanco_hidrico_sequencial_grade`
Sequential water balance over a monthly time series of any length (e.g.
760 months), vectorized with numpy for many locations (loop only over
time). Same equations as `climatic_water_balance` (exponential drying
$STO_i = STO_{i-1} \cdot e^{(P_i - PET_i)/AWC_i}$), with the storage
running on from one month to the next along the whole series, and the
shared rules above (decreasing AWC and AWC = 0).

**Where:**
- `P`, `PET` — arrays of shape `(T, ...)`, in mm/month, time along the
  first axis
- `AWC` — fixed per location (scalar or shape `(...)`) or varying in time
  (shape `(T, ...)`, e.g. a crop calendar), in mm (≥ 0)
- `sto_initial` — storage before the first month, in mm; if `None`,
  spin-up: starts from $STO = AWC$ and repeats the first `spinup_years`
  years, each run starting from the final storage of the previous one,
  until it changes by less than `tol` (mm), with at most `max_iter` runs
- missing data — where P, PET or AWC of a month is NaN, that month's
  outputs are NaN and the previous storage is carried over to the next
  month
- return — `dict` of `(T, ...)` arrays: `STO`, `ETa`, `DEF`, `SUR`, `dSTO`
  and `STO_rel` $= STO / AWC$ (0 where AWC = 0)

---

## 9. Climate Classification

Module `agrometeorologiapy.en.climate_classification` (Portuguese API:
`agrometeorologiapy.classificacao_climatica`). Each method has two
versions: one for **a single site** (lists of 12 months, Jan–Dec) and a
`_grid` one for **many sites** (e.g. every pixel of a raster), with the 12
months on the first axis, shape `(12, ...)`. Sites with NaN in any month get
code 0 and class `''`. The class codes (`Cfa`, `B1rA'a'`, `ST-UMi`...) are
the same in both APIs; names and descriptions are in English here and in
Portuguese in the Portuguese API.

**Seasons** (Thornthwaite and Camargo): astronomical, weighted by the
fraction of each month in the season (southern hemisphere; in the north,
summer ↔ winter and autumn ↔ spring):

| Season | Months |
|---|---|
| Summer | ⅓ Dec + Jan + Feb + ⅔ Mar |
| Autumn | ⅓ Mar + Apr + May + ⅔ Jun |
| Winter | ⅓ Jun + Jul + Aug + ⅔ Sep |
| Spring | ⅓ Sep + Oct + Nov + ⅔ Dec |

> Table 1 of Aparecido et al. (2016) has ⅓ Jun in autumn and ⅔ Jun in
> winter; here June follows the astronomical calendar (winter starts on 21 June).

### `koppen_classification(T, P, lat)` · `koppen_classification_grid(T, P, lat)` · pt: `classificacao_koppen`
Köppen-Geiger following Alvares et al. (2013), with the f/s/w seasonality of
groups C and D from Kottek et al. (2006). Variables: $T_{ann}$ (annual mean),
$T_{cold}$ and $T_{hot}$ (coldest and warmest month), $P_{ann}$ and $P_{dry}$
(annual total and driest month); summer = Oct–Mar in the southern hemisphere.

- **A** (tropical): $T_{cold} \ge 18$ °C — Af if $P_{dry} \ge 60$ mm; Am if
  $P_{dry} \ge 100 - P_{ann}/25$; otherwise As (dry summer) or Aw (dry winter)
  (see the order of the tests below)
- **B** (arid, overrides all others): $P_{ann} < 10 P_{th}$, with
  $P_{th} = 2T_{ann} + 14$ (or $2T_{ann}$ if ≥ 70% of rain falls in winter;
  $2T_{ann} + 28$ if ≥ 70% falls in summer) — BW if $P_{ann} < 5 P_{th}$,
  otherwise BS; h if $T_{ann} \ge 18$ °C, otherwise k
- **C**: $-3 < T_{cold} < 18$ °C and $T_{hot} > 10$ °C; **D**: $T_{cold} \le -3$ °C;
  **E**: $T_{hot} \le 10$ °C (ET if $T_{hot} > 0$, otherwise EF)
- C/D — s: dry summer ($P_{s,dry} < P_{w,dry}$, $P_{w,wet} > 3P_{s,dry}$ and
  $P_{s,dry} < 40$ mm); w: dry winter ($P_{w,dry} < P_{s,dry}$ and
  $P_{s,wet} > 10P_{w,dry}$); f: neither s nor w. a: $T_{hot} \ge 22$ °C;
  b: ≥ 4 months above 10 °C; c: 1–3 months; d: $T_{cold} < -38$ °C

**Where:**
- `T` — monthly mean temperature, in °C
- `P` — monthly precipitation, in mm/month
- `lat` — latitude, in degrees (negative in the southern hemisphere)
- return — `id` (1–31) and `class` (e.g. `'Cfa'`)

**Order of the group A tests.** Am and As/Aw are mutually exclusive:

| Class | Condition (with $T_{cold} \ge 18$ °C) |
|---|---|
| Af | $P_{dry} \ge 60$ mm |
| Am | $P_{dry} < 60$ mm and $P_{dry} \ge 100 - P_{ann}/25$ |
| As | $P_{dry} < 60$ mm, $P_{dry} < 100 - P_{ann}/25$ and driest month in summer (high sun) |
| Aw | $P_{dry} < 60$ mm, $P_{dry} < 100 - P_{ann}/25$ and driest month in winter |

The season of the dry period is only tested below the monsoon threshold, so a
monsoon climate never becomes As. This is the definition of Peel et al.
(2007, Table 1), where Am and Aw are the two sides of the $100 - P_{ann}/25$
threshold, with the As of Alvares et al. (2013) split off within the Aw
branch. A map that tests the dry summer inside the monsoon branch classifies
part of the monsoon pixels as As (in Brazil, mostly in the North and
Northeast) and does not follow this definition.

### `thornthwaite_classification(P, PET, lat, AWC=100)` · `thornthwaite_classification_grid(...)` · pt: `classificacao_thornthwaite`
Thornthwaite (1948), from the climatic water balance
(`climatic_water_balance_grid`):

```math
I_h = 100\,\frac{SUR}{PET} \qquad I_a = 100\,\frac{DEF}{PET} \qquad I_m = I_h - 0{.}6\,I_a
```

```math
PET_{summer}\,(\%) = 100\,\frac{PET_{summer}}{PET_{annual}}
```

Class = moisture ($I_m$) + subtype + thermal efficiency ($PET_{annual}$) +
summer concentration ($PET_{summer}$, %), e.g. `B1rA'a'`.

| $I_m$ | Moisture | | $PET_{annual}$ (mm) | Thermal |
|---|---|---|---|---|
| ≥ 100 | A (perhumid) | | ≥ 1140 | A' (megathermal) |
| 80–100 / 60–80 / 40–60 / 20–40 | B4 / B3 / B2 / B1 (humid) | | 997–1140 / 855–997 / 712–855 / 570–712 | B'4 / B'3 / B'2 / B'1 (mesothermal) |
| 0–20 | C2 (moist subhumid) | | 427–570 / 285–427 | C'2 / C'1 (microthermal) |
| −20–0 | C1 (dry subhumid) | | 142–285 | D' (tundra) |
| −40– −20 | D (semiarid) | | < 142 | E' (frost) |
| < −40 | E (arid) | | | |

- **Subtype, humid climates** ($I_m \ge 0$), by deficit: r ($I_a < 16{.}7$);
  s/w ($16{.}7 \le I_a < 33{.}3$); s2/w2 ($I_a \ge 33{.}3$) — s if the summer
  DEF exceeds the winter DEF, otherwise w
- **Subtype, dry climates** ($I_m < 0$), by surplus: d ($I_h < 10$); s/w
  ($10 \le I_h < 20$); s2/w2 ($I_h \ge 20$) — w if the summer SUR exceeds the
  winter SUR, otherwise s
- **Summer concentration** ($PET_{summer}$, %): a' < 48; b'4 < 51.9;
  b'3 < 56.3; b'2 < 61.6; b'1 < 68; c'2 < 76.3; c'1 < 88; d' ≥ 88

> Tables from Aparecido et al. (2016), corrected against the original
> Thornthwaite (1948) at three points where the paper has typos: B'3/B'2
> limit = 855 mm (paper: 885); dry s2/w2 with $I_h \ge 20$ (paper: 33.3); dry
> climates with larger summer surplus = w (paper: s).

**Where:**
- `P`, `PET` — monthly precipitation and potential evapotranspiration, in mm/month
- `lat` — latitude, in degrees (sets summer and winter)
- `AWC` — available water capacity of the soil, in mm (default 100)
- return — `class`, codes (`moisture`, `subtype`, `thermal`,
  `concentration`), `Ih`, `Ia`, `Im`, `PET_annual`, `DEF_annual`,
  `SUR_annual`, `PET_summer_pct` (plus `description` in the single-site
  version, e.g. `'Humid, mesothermal'`)

### `camargo_classification(T, P, PET, lat, AWC=100, thermal_table='consistent')` · `camargo_classification_grid(...)` · pt: `classificacao_camargo`
Camargo (1991) as modified by Maluf (2000), Tables 6–8 of Aparecido et al.
(2016). Class = thermal + `-` + moisture + dry-season letter, e.g. `ST-UMi`.

| $T_{ann}$ (°C) | $T_{cold}$ (°C) | Thermal |
|---|---|---|
| ≤ 3 | | GL (glacial) |
| 3–7 | | FR (cold) |
| 7–12 | | CO (moderately cold) |
| 12–18 | | TE (temperate) |
| 18–22 | ≤ 13 | STE (subtemperate) |
| 18–22 | 13–20 | ST (subtropical) |
| 18–22 | > 20 | TR (tropical) |
| 22–25 | | TR (tropical) |
| > 25 | | EQ (equatorial) |

| Annual DEF (mm) | Annual SUR (mm) | Moisture |
|---|---|---|
| > 800 | 0 | DE (desert) |
| 150–800 | 0 | AR (arid) |
| > 150 | 0–200 | SE (dry) |
| > 150 | > 200 | MO (monsoonal) |
| 0–150 | 0–200 | SB (subhumid) |
| 0–150 (> 0) | > 200 | UM (humid) |
| 0 | 200–1000 | PU (perhumid) |
| 0 | > 1000 | SU (extremely humid) |

For classes SE, MO, SB and UM, the letter of the season with the largest
deficit is appended — Portuguese initials: v (*verão*, summer), o (*outono*,
autumn), i (*inverno*, winter) or p (*primavera*, spring). The codes are
those of the original system.

> **Reading Table 6.** The paper has "22 < $T_{ann}$ ≤ 25 **or**
> $T_{cold}$ > 20 → TR", which, read literally, rules out EQ wherever the
> coldest month exceeds 20 °C (nearly the whole equatorial region). The
> default `thermal_table='consistent'` uses $T_{cold}$ only to split the
> 18–22 °C range (table above); `'literal'` applies the rule $T_{cold} > 20 \rightarrow TR$ in
> every case, as in the `climas_brasil` repository script.
>
> **Cases outside Table 7.** The paper does not cover 0 < DEF ≤ 150 mm with
> SUR = 0, nor DEF = 0 with SUR ≤ 200 mm; here they fall into SB. DEF and SUR
> below 0.05 mm count as zero.

**Where:**
- `T` — monthly mean temperature, in °C
- `P`, `PET` — monthly precipitation and potential evapotranspiration, in mm/month
- `lat` — latitude, in degrees
- `AWC` — available water capacity of the soil, in mm (default 100)
- `thermal_table` — `'consistent'` (default) or `'literal'`
- return — `class`, codes (`thermal`, `moisture`, `dry_season`),
  `T_annual`, `T_coldest`, `DEF_annual`, `SUR_annual` (plus `description` in
  the single-site version, e.g. `'Subtropical perhumid'`)

### `holdridge_classification(T, P, lat, PET=None, correction_threshold=24, frost=None, elevation=None, fuzzy=True, hex_method='bands', region_by='corrected')` · `holdridge_classification_grid(...)` · pt: `classificacao_holdridge`
Holdridge (1967) life zones: the 38 zones of the original chart, the polar
one and 37 hexagons: temperature gives the row of hexagons and, in it, the
zone is the nearest hexagon (Lugo et al., 1999). Holdridge biotemperature,
corrected for latitude:

```math
t^*_m = t_m - \frac{3\,|\phi|}{100}\,(t_m - 24)^2 \;\;(\text{if } t_m > 24\ °C), \qquad BT = \frac{1}{12}\sum_{m=1}^{12} \begin{cases} t^*_m & 0 \le t^*_m \le 30 \\ 0 & \text{otherwise} \end{cases}
```

```math
PET_{annual} = 58{.}93 \cdot BT \qquad R = \frac{PET_{annual}}{P_{annual}}
```

With `hex_method='bands'` (default), everything thermal (row of the
hexagon, region and belt) comes from biotemperatures that are monotonic in
temperature. The **thermal biotemperature** $BT_t$ has no latitude
correction and limits the months to 0–30 °C; $BT_{0t}$ is the same with the
temperatures taken to sea level (6 °C per km of elevation $z$;
Holdridge, 1967):

```math
BT_t = \frac{1}{12}\sum_{m=1}^{12} \min\left(\max(t_m,\,0),\,30\right), \qquad t_{0,m} = t_m + 6{.}0 \cdot \frac{z}{1000}, \qquad BT_{0t} = \frac{1}{12}\sum_{m=1}^{12} \min\left(\max(t_{0,m},\,0),\,30\right)
```

Holdridge's correction of the warm months caps $BT$ near 25 °C and is not
monotonic: past the peak of the parabola a warmer lowland gets a lower $BT$
(at latitude 10°, 27 °C gives 24.43 °C and 28 °C gives 23.20 °C). Without
any correction, however, subtropical areas away from the equator (Chaco,
northern Mexico) fall in the tropical region. So the region uses the
**corrected sea-level biotemperature** $BT_{0c}$, with the monotonic
correction, which stays flat after the peak:

```math
x_m = \min\left(t_{0,m} - 24,\; \frac{1}{0{.}06\,|\phi|}\right), \qquad f_m = \begin{cases} 24 + x_m - 0{.}03\,|\phi|\,x_m^2 & t_{0,m} > 24 \\ \max(t_{0,m},\,0) & t_{0,m} \le 24 \end{cases}, \qquad BT_{0c} = \frac{1}{12}\sum_{m=1}^{12} \min(f_m,\,30)
```

Without `elevation`, $t_{0,m} = t_m$; at $\phi = 0$, $BT_{0c} = BT_{0t}$.
E.g. at latitude 10° and 28 °C at sea level, $BT_{0c}$ = 24.83 °C
(tropical). The **region** comes from the row of $BT_{0c}$; the **row of
the hexagon** and the **altitudinal belt** come from $BT_t$, with a lock:
if the row of $BT_t$ is that of the region or a warmer one, the belt is
basal and the row of the hexagon is that of the region. E.g. in the Chaco
$BT_t$ = 24.4 °C but the region is subtropical, so the location is basal
subtropical. The monotonic correction flattens $BT_{0c}$ just above 24 °C
in tropical lowlands; so the belt does not come from it but from $BT_t$,
which keeps the basal–premontane transition at ~500–700 m in Costa Rica.
The `effective_biotemperature` output, $BT_{0c} - (BT_{0t} - BT_t)$, is a
diagnostic only. With `region_by='thermal'`, $BT_{0t}$ takes the place of
$BT_{0c}$ (as in version 1.4.0). $BT$ is still the `biotemperature`
output and only enters PET and $R$, that is, the choice of the hexagon
within the row (moisture).

In row 1 (< 1.5 °C) the zone is polar desert. Otherwise each hexagon $k$ of
the chart is given by the lower limits of its biotemperature ($BT_k$: 1.5;
3; 6; 12; 24 °C), precipitation ($P_k$: 62.5; 125; …; 8000 mm) and ratio
($R_k$: 0.125; 0.25; …; 16) ranges. With `hex_method='bands'`,
the row (1.5–3; 3–6; 6–12; 12–24; ≥ 24 °C) comes from $BT_t$ with the lock above and the zone is, among
the hexagons of that row, the one with the nearest centre in the log₂ space
of precipitation and ratio:

```math
d_k^2 = \left(\log_2 P_{annual} - \log_2 P_k - \tfrac12\right)^2 + \left(\log_2 R - \log_2 R_k - \tfrac12\right)^2
```

So the hexagon, the region and the altitudinal belt never disagree. With
`hex_method='nearest_centroid'` (behaviour up to version 1.3.0),
everything comes from $BT$ (polar desert with $BT < 1.5$ °C), the distance
includes biotemperature, $\left(\log_2 BT - \log_2 BT_k - \tfrac12\right)^2$,
and all hexagons compete; near the border between rows, the chosen hexagon may belong to
another row than $BT$ (e.g. subtropical wet forest with $BT$ = 24.4 °C).

E.g. tropical moist forest has $BT_k = 24$, $P_k = 2000$ and $R_k = 0.5$
(ranges 24–48 °C, 2000–4000 mm and 0.5–1). The transitional triangles of
the chart go to the nearest hexagon. Warm temperate and subtropical share
the same hexagons (12–24 °C): a location is subtropical if it has no frost
(`frost=False`) or, without frost data, if $BT_t \ge 12\sqrt{2} = 16.97$ °C
(critical temperature line; $BT_{0c}$ for the region, $BT$ with `'nearest_centroid'`).

Zones (`HOLDRIDGE_ZONES`), with the ranges of each hexagon (the centre
lies in the middle of each range, in log₂; warm temperate and subtropical
are split by frost or by the 16.97 °C line):

| id | Zone | BT (°C) | P (mm) | PET/P |
|---|---|---|---|---|
| 1 | Polar desert | < 1.5 | — | — |
| 2 | Subpolar dry tundra | 1.5–3 | 62.5–125 | 1–2 |
| 3 | Subpolar moist tundra | 1.5–3 | 125–250 | 0.5–1 |
| 4 | Subpolar wet tundra | 1.5–3 | 250–500 | 0.25–0.5 |
| 5 | Subpolar rain tundra | 1.5–3 | 500–1000 | 0.125–0.25 |
| 6 | Boreal desert | 3–6 | 62.5–125 | 2–4 |
| 7 | Boreal dry scrub | 3–6 | 125–250 | 1–2 |
| 8 | Boreal moist forest | 3–6 | 250–500 | 0.5–1 |
| 9 | Boreal wet forest | 3–6 | 500–1000 | 0.25–0.5 |
| 10 | Boreal rain forest | 3–6 | 1000–2000 | 0.125–0.25 |
| 11 | Cool temperate desert | 6–12 | 62.5–125 | 4–8 |
| 12 | Cool temperate desert scrub | 6–12 | 125–250 | 2–4 |
| 13 | Cool temperate steppe | 6–12 | 250–500 | 1–2 |
| 14 | Cool temperate moist forest | 6–12 | 500–1000 | 0.5–1 |
| 15 | Cool temperate wet forest | 6–12 | 1000–2000 | 0.25–0.5 |
| 16 | Cool temperate rain forest | 6–12 | 2000–4000 | 0.125–0.25 |
| 17 | Warm temperate desert | 12–24 | 62.5–125 | 8–16 |
| 18 | Warm temperate desert scrub | 12–24 | 125–250 | 4–8 |
| 19 | Warm temperate thorn steppe | 12–24 | 250–500 | 2–4 |
| 20 | Warm temperate dry forest | 12–24 | 500–1000 | 1–2 |
| 21 | Warm temperate moist forest | 12–24 | 1000–2000 | 0.5–1 |
| 22 | Warm temperate wet forest | 12–24 | 2000–4000 | 0.25–0.5 |
| 23 | Warm temperate rain forest | 12–24 | 4000–8000 | 0.125–0.25 |
| 24 | Subtropical desert | 12–24 | 62.5–125 | 8–16 |
| 25 | Subtropical desert scrub | 12–24 | 125–250 | 4–8 |
| 26 | Subtropical thorn woodland | 12–24 | 250–500 | 2–4 |
| 27 | Subtropical dry forest | 12–24 | 500–1000 | 1–2 |
| 28 | Subtropical moist forest | 12–24 | 1000–2000 | 0.5–1 |
| 29 | Subtropical wet forest | 12–24 | 2000–4000 | 0.25–0.5 |
| 30 | Subtropical rain forest | 12–24 | 4000–8000 | 0.125–0.25 |
| 31 | Tropical desert | 24–48 | 62.5–125 | 16–32 |
| 32 | Tropical desert scrub | 24–48 | 125–250 | 8–16 |
| 33 | Tropical thorn woodland | 24–48 | 250–500 | 4–8 |
| 34 | Tropical very dry forest | 24–48 | 500–1000 | 2–4 |
| 35 | Tropical dry forest | 24–48 | 1000–2000 | 1–2 |
| 36 | Tropical moist forest | 24–48 | 2000–4000 | 0.5–1 |
| 37 | Tropical wet forest | 24–48 | 4000–8000 | 0.25–0.5 |
| 38 | Tropical rain forest | 24–48 | 8000–16000 | 0.125–0.25 |

**Altitudinal belts** (with `elevation`; Lugo et al., 1999). The
latitudinal region comes from $BT_{0c}$ and the altitudinal belt from
$BT_t$, on the same scale of rows, with the lock (row of $BT_t$ equal to
that of the region or warmer → basal). So the belt is always basal at sea
level, and a higher elevation never gives a warmer belt. The premontane
belt only exists in the tropical region. In the belt, lower montane holds
with $BT_t < 16.97$ °C **or** with frost: frost only adds, it never
removes (e.g. $BT_t$ = 15 °C without frost is lower montane, not
premontane). In the region, with `frost` given, frost alone decides
between warm temperate and subtropical (Lugo et al., 1999), and in those
regions a $BT_t$ of 12–24 °C is basal. The fuzzy rule never puts the
region below the row of $BT_t$ when $BT_{0c}$ reaches it. With `hex_method='nearest_centroid'`, the region comes from
$BT_0$ (the corrected $BT$ of the temperatures $t_{0,m}$) and the belt from
$BT$, as in version 1.3.0.

| Row | $BT$ (°C) | Latitudinal region ($BT_0$) | Altitudinal belt ($BT$) |
|---|---|---|---|
| 1 | < 1.5 | polar | nival |
| 2 | 1.5–3 | subpolar | alpine |
| 3 | 3–6 | boreal | subalpine |
| 4 | 6–12 | cool temperate | montane |
| 5 | 12–24, with frost or < 16.97 | warm temperate | lower montane |
| 6 | 12–24, no frost or ≥ 16.97 | subtropical | premontane |
| 7 | ≥ 24 | tropical | — |

If the row of $BT_0$ is warmer than that of $BT$, the name joins region,
belt and vegetation type (from the hexagon), e.g. "Tropical premontane
moist forest" or "Subtropical lower montane moist forest"; in row 1 the
name is the region + "nival". If both rows match, the belt is basal and the
name is that of the zone. With `fuzzy=True` (default), $BT_{0c}$ only moves
to the next row when it reaches 1.68, 3.36, 6.72 or 13.44 °C (lowest vertex
of each cold row of hexagons; Lugo et al., 1999, Table 1); the
subtropical/tropical border is at $BT_{0c} \ge 24$ °C, with no margin (with
`hex_method='nearest_centroid'`, 26.89 °C, as in 1.3.0). So a location
with $BT$ = 5.95 °C at 17 m ($BT_0$ = 6.05 °C) stays "Boreal moist forest"
instead of "Cool temperate subalpine moist forest". The `id` is always that
of the hexagon.

**Where:**
- `T` — monthly mean temperature, in °C
- `P` — monthly precipitation, in mm/month
- `lat` — latitude ($\phi$), in degrees
- `PET` — monthly PET, in mm/month (optional; if `None`, uses $58{.}93 \cdot BT$)
- `correction_threshold` — monthly temperature above which the latitude
  correction applies, in °C (default 24; `None` corrects every month)
- `frost` — `True` where frost occurs (warm temperate), `False` where it
  does not (subtropical); `None` uses the 16.97 °C critical line
- `elevation` — elevation ($z$), in m (optional; turns on the altitudinal
  belts)
- `fuzzy` — fuzzy rule of Lugo et al. (1999) for the region (default `True`)
- `hex_method` — `'bands'` (default: region by $BT_{0c}$, row and belt by
  $BT_t$ with the lock, hexagon in the row by $P$ and $R$) or `'nearest_centroid'` (as
  in version 1.3.0: nearest hexagon in 3D, region and belt by the corrected
  $BT$)
- `region_by` — with `'bands'`: `'corrected'` (default; $BT_{0c}$ and
  $BT_t$) or `'thermal'` ($BT_{0t}$ and $BT_t$, as in version 1.4.0, for
  sensitivity analysis)
- return — `id` (1–38), `class` (zone name, as in the source),
  `biotemperature` ($BT$, °C), `thermal_biotemperature` ($BT_t$, °C) and
  `effective_biotemperature` ($BT_{0c} - (BT_{0t} - BT_t)$, °C, diagnostic only), these two only with
  `'bands'`, `P_annual`, `PET_annual` (mm) and `PET_ratio`; with
  `elevation`, also `region` (1–7), `belt` (0 = basal, 1–6 as in the
  table), `sea_level_biotemperature` ($BT_{0t}$, or $BT_0$ with
  `'nearest_centroid'`; °C) and, with `'bands'`,
  `corrected_sea_level_biotemperature` ($BT_{0c}$, °C).
  The Portuguese API returns `classe` (name in Portuguese) and `classe_en`

**References:** Alvares, C. A.; Stape, J. L.; Sentelhas, P. C.; Gonçalves,
J. L. M.; Sparovek, G. (2013) Köppen's climate classification map for Brazil,
*Meteorol. Z.* 22(6):711–728, doi:[10.1127/0941-2948/2013/0507](https://doi.org/10.1127/0941-2948/2013/0507) ·
Kottek, M. et al. (2006) *Meteorol. Z.* 15(3):259–263,
doi:[10.1127/0941-2948/2006/0130](https://doi.org/10.1127/0941-2948/2006/0130) ·
Peel, M. C.; Finlayson, B. L.; McMahon, T. A. (2007) Updated world map of the
Köppen-Geiger climate classification, *Hydrol. Earth Syst. Sci.* 11(5):1633–1644,
doi:[10.5194/hess-11-1633-2007](https://doi.org/10.5194/hess-11-1633-2007) · Thornthwaite, C. W. (1948)
*Geogr. Rev.* 38:55–94 · Camargo, A. P. (1991) · Maluf, J. R. T. (2000)
*Rev. Bras. Agrometeorol.* 8:141–150 · Aparecido, L. E. O. et al. (2016)
*Ciênc. Agrotec.* 40:405–417 · Holdridge, L. R. (1967) *Life zone ecology* ·
Lugo, A. E.; Brown, S. L.; Dodson, R.; Smith, T. S.; Shugart, H. H. (1999)
The Holdridge life zones of the conterminous United States in relation to
ecosystem mapping, *J. Biogeogr.* 26(5):1025–1038,
doi:[10.1046/j.1365-2699.1999.00329.x](https://doi.org/10.1046/j.1365-2699.1999.00329.x)

---

## 10. Potential and Attainable Yield

Module `agrometeorologiapy.en.crop_yield` (Portuguese API:
`agrometeorologiapy.produtividade`). FAO Agro-Ecological Zone model
(Doorenbos & Kassam, 1979), with the temperature corrections of Barbieri &
Tuon (1992), in Pereira et al. (2002). Constants and tabulated values default
to the usual values, but all of them are function parameters. Names follow
the yield gap literature (van Ittersum et al., 2013): $Y_p$ is the potential
yield and $Y_w$ the attainable (water-limited) yield — not $Y_a$, which there
denotes the actual (observed) yield.

### n/N
Without a sunshine recorder, the relative sunshine duration comes from
`relative_sunshine_duration` (section 2), the inverted Angstrom formula.
`potential_yield` uses it when the df has `Rs` instead of `nN`.

### `temperature_correction_overcast(T, pathway, T_threshold=16.5)` · `temperature_correction_clear(...)` · pt: `cTn`, `cTc`
Temperature corrections of photosynthesis for overcast ($cT_o$) and clear
($cT_c$) sky, clipped at zero.

**C3** (soybean, wheat, bean, sunflower):

```math
cT_o = -0.0425 + 0.035\,T + 0.00325\,T^2 - 0.0000925\,T^3
```

```math
cT_c = 0.583 + 0.014\,T + 0.0013\,T^2 - 0.000037\,T^3
```

**C4** (maize, sorghum, sugarcane):

| Condition | $cT_o$ | $cT_c$ |
|---|---|---|
| $T \ge 16.5$ °C | $-1.064 + 0.173 T - 0.0029 T^2$ | $-4.16 + 0.4325 T - 0.00725 T^2$ |
| $T < 16.5$ °C | $-4.16 + 0.4325 T - 0.00725 T^2$ | $-9.32 + 0.865 T - 0.0145 T^2$ |

**Where:**
- `T` — mean air temperature of the period, °C
- `pathway` — photosynthetic pathway, `'C3'` or `'C4'` (required)
- `T_threshold` — polynomial switch for C4 crops, °C (default 16.5)

### `gross_potential_productivity(Ra, nN, cTc, cTo, a_c=107.2, b_c=8.604, a_o=31.7, b_o=5.234)` · pt: `PPBp`
Gross potential productivity of the standard crop (LAI = 5):

```math
GP_c = (107.2 + 8.604\,R_a)\, cT_c\, \frac{n}{N} \qquad GP_o = (31.7 + 5.234\,R_a)\, cT_o \left(1 - \frac{n}{N}\right)
```

```math
GP = GP_c + GP_o
```

**Where:**
- `Ra` — extraterrestrial radiation, MJ m⁻² day⁻¹
- `nN` — relative sunshine duration
- $GP$ (return) — kg DM ha⁻¹ day⁻¹
- the coefficients are Doorenbos & Kassam's (0.36 and 0.219, with $R_a$ in
  cal cm⁻² day⁻¹) converted to MJ m⁻² day⁻¹

### `lai_correction(LAI, LAI_standard=5.0)` · `respiration_correction(T, T_threshold=20.0, CR_cool=0.6, CR_warm=0.5)` · pt: `CIAF`, `CR`
Leaf area index correction and maintenance respiration correction:

```math
LAI_{corr} = 0.0093 + 0.185\,LAI - 0.0175\,LAI^2 \;\;(LAI < 5), \qquad LAI_{corr} = 0.5 \;\;(LAI \ge 5)
```

```math
CR = 0.6 \;\;(T < 20\ °C), \qquad CR = 0.5 \;\;(T \ge 20\ °C)
```

### `potential_yield(df, lat, pathway, LAI=5.0, HI=0.35, moisture=13.0, interval='dekad', sowing=None, cycle=None, ...)` · pt: `produtividade_potencial`
Accumulates the potential yield period by period over the crop cycle:

```math
Y_p = \frac{\sum_{p} GP_p \cdot ND_p \cdot LAI_{corr} \cdot CR_p \cdot HI}{1 - 0.01\,moisture}
```

**Where:**
- `df` — one row per period: `Tmean` (°C); radiation as `nN`, as `n` and
  `N`, or as `Rs` (MJ m⁻² day⁻¹); `Ra` (optional, computed from `lat` and the
  dates); dates in `date`, a DatetimeIndex or `day` and `month` (+ `year`);
  `ND` (optional)
- `interval` — time step: `'d'` (daily), `'dekad'` (calendar 10-day period:
  1–10, 11–20 and 21–end of month, 8 to 11 days) or `'M'` (monthly)
- $ND_p$ — days of the period with the crop in the field. With `sowing`
  (sowing date) and `cycle` (days, counting the sowing day), the first and
  last periods are partial and periods outside the cycle are dropped
- `LAI`, `HI`, `moisture` — maximum LAI, harvest index and moisture content
  of the product, %
- return — DataFrame with `ND`, `Ra`, `nN`, `cTo`, `cTc`, `GPc`, `GPo`,
  `GP`, `CR`, `Yp_period` and `Yp_cum` (kg ha⁻¹); `attrs['Yp']`

### `attainable_yield(Yp, ETa, ETc, ky, phase=None, method='product')` · pt: `produtividade_atingivel`
Water-deficit penalty:

```math
1 - \frac{Y_w}{Y_p} = k_y \left(1 - \frac{ETa}{ETc}\right)
```

- **Product** (`'product'`, Battisti et al., 2013), phase by phase in sequence:

  $`\displaystyle Y_w = Y_p \cdot \prod_i \left[1 - k_{y,i}\left(1 - \frac{ETa_i}{ETc_i}\right)\right]`$

- **Single step** (`'single'`), with the whole-cycle $k_y$:

  $`\displaystyle Y_w = Y_p \cdot \left[1 - k_{y,cycle}\left(1 - \frac{\sum ETa}{\sum ETc}\right)\right]`$

```math
CE = \frac{Y_w}{Y_p}
```

**Where:**
- `ETa`, `ETc` — mm, per phase or per period (e.g. output of
  `crop_water_balance`); with `phase`, they are summed per phase
- `ky` — one per phase (sequence or dict `{phase: ky}`) or the whole-cycle value
- each factor is clipped at zero; phases with $ETc = 0$ are not penalized
- return — one row per phase with `ETc`, `ETa`, `ETa/ETc`, `ky`, `factor`,
  `Yw_start`, `Yw_end`, `loss` and `CE` (climatic efficiency);
  `attrs['Yw']` and `attrs['CE']`

**References:** Doorenbos, J.; Kassam, A. H. (1979) *Yield response to water*,
FAO Irrigation and Drainage Paper 33 · Barbieri, V.; Tuon, R. L. (1992) ESALQ/USP ·
Pereira, A. R.; Angelocci, L. R.; Sentelhas, P. C. (2002) *Agrometeorologia* ·
Battisti, R. et al. (2013) *Ciência Rural* 43:390–396 · van Ittersum, M. K.
et al. (2013) *Field Crops Res.* 143:4–17

---

## 11. Precipitation and Drought

Module `agrometeorologiapy.en.precipitation` (Portuguese API:
`agrometeorologiapy.precipitacao`). Rainfall probabilities by the mixed gamma
distribution (Thom, 1958), dry spells and the drought indices SPI (McKee et
al., 1993) and SPEI (Vicente-Serrano et al., 2010).

### `gamma_parameters(P)` · pt: `parametros_gama`
Mixed gamma distribution: a probability $q$ of zero totals plus a gamma
distribution of the non-zero totals, fitted by Thom's approximation of the
maximum likelihood estimates:

```math
A = \ln \bar{x} - \overline{\ln x}, \qquad \alpha = \frac{1 + \sqrt{1 + 4A/3}}{4A}, \qquad \beta = \frac{\bar{x}}{\alpha}, \qquad q = \frac{n_0}{n}
```

**Where:**
- `P` — totals of one period (e.g. the January totals of each year), in mm
- $\bar{x}$, $\overline{\ln x}$ — means of the non-zero totals and of their logarithms
- $n_0$ — number of zero totals; $n$ — number of totals
- return — `{'alpha', 'beta' (mm), 'q'}`

### `gamma_probability(x, alpha, beta, q=0.0)` · `dependable_precipitation(alpha, beta, q=0.0, probability=0.75)` · pt: `probabilidade_gama`, `chuva_provavel`

```math
F(x) = q + (1 - q)\, \frac{\gamma(\alpha,\, x/\beta)}{\Gamma(\alpha)}
```

$F(x)$ is the probability of not exceeding `x`; the dependable precipitation
is the $x$ with $1 - F(x) =$ `probability` (0 when `probability`
$\le 1 - q$). With 0.75, it is the amount equalled or exceeded in 3 years out
of 4.

### `exceedance_probability(P)` · pt: `probabilidade_excedencia`
Kimball (Weibull) plotting position, with $m$ the rank in decreasing order:

```math
P(X \ge x_m) = \frac{m}{n + 1}
```

### `dry_spells(P, threshold=1.0, min_length=5)` · pt: `veranicos`
Runs of consecutive days with $P <$ `threshold` (mm) and at least
`min_length` days. Missing days end a spell. Return: a DataFrame with
`start`, `end` and `length` (days).

### `spi(P, scale=3, start_month=1)` · pt: `spi`
Monthly precipitation is summed over `scale` months; for each calendar month
the mixed gamma distribution (`gamma_parameters`) is fitted and the
probability is transformed to the standard normal variable:

```math
SPI = \Phi^{-1}\left[F\left(\textstyle\sum_{scale} P\right)\right]
```

### `spei(P, PET, scale=3, start_month=1)` · pt: `spei`
Like the SPI, on the accumulated $D = P - PET$, with the three-parameter
log-logistic distribution in the generalized logistic form (Hosking, 1986),
fitted by unbiased probability weighted moments (Beguería et al., 2014), as
in the SPEI R package:

```math
F(x) = \frac{1}{1 + e^{-y}}, \qquad y = -\frac{1}{k} \ln\left[1 - \frac{k\,(x - \xi)}{\alpha}\right], \qquad SPEI = \Phi^{-1}[F(D)]
```

**Where:** $\xi$, $\alpha$ and $k$ — location, scale and shape, from the
L-moments ($k = -\tau_3$, $\alpha = \lambda_2 \sin(k\pi) / (k\pi)$,
$\xi = \lambda_1 - \alpha\,[1/k - \pi / \sin(k\pi)]$).

### `drought_category(index)` · pt: `categoria_seca`

| SPI / SPEI | Class |
|---|---|
| $\ge 2.0$ | Extremely wet |
| 1.5 to 1.99 | Very wet |
| 1.0 to 1.49 | Moderately wet |
| −0.99 to 0.99 | Near normal |
| −1.0 to −1.49 | Moderately dry |
| −1.5 to −1.99 | Severely dry |
| $\le -2.0$ | Extremely dry |

**References:** Thom, H. C. S. (1958) *Mon. Wea. Rev.* 86:117–122 · McKee,
T. B.; Doesken, N. J.; Kleist, J. (1993) *8th Conf. Applied Climatology*, AMS,
179–184 · Hosking, J. R. M. (1986) IBM Research Report RC12210 ·
Vicente-Serrano, S. M.; Beguería, S.; López-Moreno, J. I. (2010) *J. Climate*
23:1696–1718 · Beguería, S. et al. (2014) *Int. J. Climatol.* 34:3001–3023

---

## 12. Agroclimatic Risks

Module `agrometeorologiapy.en.climate_risk` (Portuguese API:
`agrometeorologiapy.riscos`).

### `frost_probability(Tmin, threshold=3.0, method='normal')` · `return_period(probability)` · pt: `probabilidade_geada`, `periodo_retorno`
From the annual absolute minimum temperatures:

```math
P(T_{min} \le T_c) = \Phi\left(\frac{T_c - \bar{T}_{min}}{s}\right) \;\; \text{('normal')}, \qquad P = \frac{n(T_{min} \le T_c)}{n} \;\; \text{('empirical')}
```

```math
TR = \frac{1}{P}
```

**Where:**
- $T_c$ — `threshold`, in °C (default 3.0: shelter minimum associated with frost at grass level)
- $s$ — sample standard deviation; $TR$ — return period, in years

### `temperature_humidity_index(T, RH)` · `thi_category(THI)` · pt: `indice_temperatura_umidade`, `categoria_itu`

```math
THI = (1.8\,T + 32) - (0.55 - 0.0055\,RH)(1.8\,T - 26)
```

| THI | Class (LCI, 1970) |
|---|---|
| < 75 | Normal |
| 75 to 78 | Alert |
| 79 to 83 | Danger |
| $\ge 84$ | Emergency |

### `heat_stress_days(Tmax, Tcrit)` · `heat_stress_degree_days(Tmax, Tcrit)` · pt: `dias_estresse_calor`, `graus_dia_estresse_calor`

```math
N = \sum_i [T_{max,i} > T_{crit}], \qquad HDD = \sum_i \max(T_{max,i} - T_{crit},\, 0)
```

### `leaf_wetness_duration(RH, threshold=90.0, interval=1.0)` · pt: `duracao_molhamento_foliar`
Number of hours with relative humidity at or above the threshold (NHRH):

```math
LWD = \Delta t \sum_i [RH_i \ge RH_{threshold}]
```

**Where:** $\Delta t$ — `interval` between observations, in hours.

### `infection_days(T, RH, threshold=90.0, min_hours=6, T_range=(15, 28), start_hour=12)` · pt: `dias_infeccao`
A day is favourable to infection if LWD $\ge$ `min_hours` and the mean
temperature of the wet hours is in `T_range`. The day starts at `start_hour` of
the day before.

**References:** NRC (1971) *A guide to environmental research on animals* ·
LCI (1970) *Patterns of transit losses*, Livestock Conservation Institute ·
Sentelhas, P. C. et al. (2008) *Agric. For. Meteorol.* 148:392–400

---

## 13. Model Evaluation

Module `agrometeorologiapy.en.model_evaluation` (Portuguese API:
`agrometeorologiapy.avaliacao_modelos`). In every function, $O$ are the
observed values (`obs`) and $P$ the predicted ones (`pred`; `est` in
Portuguese); pairs with NaN are left out.

### `mbe`, `mae`, `rmse`, `pearson_r` · pt: `mbe`, `mae`, `rmse`, `r_pearson`

```math
MBE = \frac{1}{n}\sum (P_i - O_i), \qquad MAE = \frac{1}{n}\sum |P_i - O_i|, \qquad RMSE = \sqrt{\frac{1}{n}\sum (P_i - O_i)^2}
```

### `willmott_d(obs, pred)` · `confidence_index(obs, pred)` · `confidence_index_category(c)` · pt: `d_willmott`, `indice_confianca`, `categoria_indice_confianca`

```math
d = 1 - \frac{\sum (P_i - O_i)^2}{\sum \left(|P_i - \bar{O}| + |O_i - \bar{O}|\right)^2}, \qquad c = r \cdot d
```

| c | Performance (Camargo & Sentelhas, 1997) |
|---|---|
| > 0.85 | Excellent (ótimo) |
| 0.76 to 0.85 | Very good (muito bom) |
| 0.66 to 0.75 | Good (bom) |
| 0.61 to 0.65 | Fair (mediano) |
| 0.51 to 0.60 | Poor (sofrível) |
| 0.41 to 0.50 | Bad (mau) |
| $\le 0.40$ | Very bad (péssimo) |

### `nse(obs, pred)` · `kge(obs, pred, version=2009)` · pt: `nse`, `kge`

```math
NSE = 1 - \frac{\sum (O_i - P_i)^2}{\sum (O_i - \bar{O})^2}
```

```math
KGE = 1 - \sqrt{(r - 1)^2 + (a - 1)^2 + (b - 1)^2}, \qquad b = \frac{\bar{P}}{\bar{O}}
```

**Where:** $a = \sigma_P / \sigma_O$ (`version=2009`, Gupta et al.) or
$a = CV_P / CV_O$ (`version=2012`, Kling et al.).

### `evaluate_model(obs, pred)` · pt: `avaliar_modelo`
Dictionary with `n`, `MBE`, `MAE`, `RMSE`, `r`, `d`, `c`, `NSE` and `KGE`.

**References:** Nash, J. E.; Sutcliffe, J. V. (1970) *J. Hydrol.* 10:282–290 ·
Willmott, C. J. (1981) *Phys. Geogr.* 2:184–194 · Camargo, A. P.; Sentelhas,
P. C. (1997) *Rev. Bras. Agrometeorol.* 5:89–97 · Gupta, H. V. et al. (2009)
*J. Hydrol.* 377:80–91 · Kling, H.; Fuchs, M.; Paulin, M. (2012) *J. Hydrol.*
424–425:264–277 · Knoben, W. J. M.; Freer, J. E.; Woods, R. A. (2019)
*Hydrol. Earth Syst. Sci.* 23:4323–4331

---

## 14. Crop Season

### `simulate_season(df, eto, sowing, TT=1500, Tb=10, ...)` · `simulate_seasons(df, eto, sowing, years, ...)` · pt: `simular_safra`, `simular_safras`
Daily root-zone depletion balance from sowing to maturity (FAO-56, chap. 8).
Maturity is the day on which the degree-days (`growing_degree_days`) reach
`TT`; the stages end at the fractions `stage_ends` of `TT`. $K_c$ is constant
in the initial and mid stages and linear in between; the roots deepen linearly
in thermal time until the start of the mid-season.

```math
TAW = AWC_m \, Z_r, \qquad RAW = p \, TAW, \qquad p = p_{tab} + 0{.}04 \, (5 - ET_c)
```

```math
K_s = \begin{cases} 1 & D_r \le RAW \\ \dfrac{TAW - D_r}{TAW - RAW} & D_r > RAW \end{cases}, \qquad ET_a = K_s \, K_c \, ET_o
```

```math
D_{r,i} = D_{r,i-1} - P_i - I_i + ET_{a,i}, \qquad 0 \le D_{r,i} \le TAW
```

**Where:** $AWC_m$ (`AWC_per_m`) — available water per metre of soil, in mm/m;
$Z_r$ — rooting depth, in m; $p$ limited to 0.1–0.8 and $ET_c$ in mm/day; $D_r$
— root-zone depletion, in mm. Water beyond field capacity first refills the soil
below the roots, down to the maximum rooting depth; the rest is the percolation
DP. With `irrigate=True`, $I = D_r$ whenever $D_r > RAW$. There is no surface
runoff.

### `water_at_sowing(df, eto, sowing, Kc_before=0.9, AWC=130, p=0.55)` · pt: `agua_na_semeadura`
The same balance over the 365 days before sowing, with constant $K_c$ and
$TAW$ = `AWC`, from a full soil. Returns $1 - D_r / AWC$.

### `season_yield(days, df, lat, pathway="C4", ...)` · pt: `produtividade_safra`
$Y_p$ is the `potential_yield` accumulated from sowing to maturity and $Y_w$
the `attainable_yield` with ETa and $ET_c$ of each stage:

```math
Y_w = Y_p \prod_{stages} \left[ 1 - k_y \left( 1 - \frac{ET_a}{ET_c} \right) \right]
```

### `season_summary(days, ky=1.25)` · pt: `resumo_safra`

```math
WRSI = \frac{\sum ET_a}{\sum ET_c}, \qquad \frac{Y_a}{Y_m} = 1 - k_y \, (1 - WRSI)
```

**References:** Allen, R. G. et al. (1998) FAO-56 · Doorenbos, J.; Kassam, A. H.
(1979) FAO-33 · Frère, M.; Popov, G. F. (1979) FAO Plant Production and
Protection Paper 17

---

## 15. Weather Data

### `get_nasa_power(lat, lon, start, end, variables=None, cache=True)` · pt: `obter_nasa_power`
Daily weather of any point of the globe from the NASA POWER service
(https://power.larc.nasa.gov, community AG), with the symbols and units of this
library: temperature, humidity, wind and rainfall from MERRA-2, radiation from
CERES. `df.attrs["elevation"]` is the mean elevation of the grid cell, in m. A
copy of each answer is kept on the computer.

### `get_nasa_power_hourly(lat, lon, start, end, variables=("T", "RH"), cache=True)` · pt: `obter_nasa_power_horario`
Hourly data of the same service, in local solar time, from 2001 on.

### `quantile_map(series, reference, months=None)` · pt: `mapear_quantis`

```math
x_c = F_{obs}^{-1} \left[ F_{grid}(x) \right]
```

**Where:** $F_{grid}$ and $F_{obs}$ — empirical distributions (101 quantiles) of
the grid and of the station on the days in which both exist.

