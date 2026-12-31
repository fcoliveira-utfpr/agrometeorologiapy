# Nomes da API: português ↔ inglês

*Function names: Portuguese ↔ English*

O `agrometeorologiapy` tem **uma única implementação**, em inglês
(`agrometeorologiapy.en`), e duas APIs com o mesmo comportamento:

```python
import agrometeorologiapy as amp          # português
from agrometeorologiapy import en as agm  # English

amp.relacao_n_N(Qg=22.5, Qo=42.96, lat=-24.86)            # 0.501
agm.relative_sunshine_duration(Rs=22.5, Ra=42.96, lat=-24.86)  # 0.501
```

A API em português é permanente (não será descontinuada). Cada função em
português chama a função em inglês correspondente, traduzindo os parâmetros,
as colunas de DataFrame e as opções em texto.

## Convenções

- **Funções:** inglês, em `snake_case`, com os termos da FAO-56 (Allen et al.,
  1998) sempre que existem.
- **Parâmetros e colunas:** os símbolos da FAO-56 na grafia original (`Ra`,
  `Rs`, `Rso`, `Rn`, `G`, `N`, `n`, `Tmax`, `Tmin`, `Tmean`, `es`, `ea`, `u2`,
  `RH`). Na API em português continuam os símbolos de Pereira, Angelocci &
  Sentelhas (2002): `Qo`, `Qg`, `Tmed`, `UR` etc.
- **Ortografia:** a da FAO-56 ("vapour").
- `sind`, `cosd`, `tand` e `acosd` têm o mesmo nome nas duas APIs.

**Fontes da terminologia:** Allen et al. (1998), FAO-56, cap. 3 (radiação,
umidade, pressão, vento, ETo); Thornthwaite & Mather (1955) e Thornthwaite
(1948) (balanço hídrico e classificação); Frère & Popov (1979) (WRSI);
Doorenbos & Kassam (1979), FAO-33 (ky, produtividade), e van Ittersum et al.
(2013) (Yp, Yw); Battisti et al. (2013) e Battisti & Sentelhas (artigos em
inglês sobre o modelo da Zona Agroecológica no Brasil); Kassam (1977) (FAO
Agro-Ecological Zones).

**Situação:** ✅ implementado · ✅ proposto (aguardando aprovação)

---

## Radiação solar — `radiacao` → `en.radiation` ✅

| Português | Inglês | Parâmetros (pt → en) | Termo de referência |
|---|---|---|---|
| `nda(dia, mes, ano=2023)` | `day_of_year(day, month, year=2023)` | dia → day, mes → month, ano → year | day of the year, J (FAO-56) |
| `declinacao_solar(NDA)` | `solar_declination(doy)` | NDA → doy | solar declination, δ (eq. 24) |
| `angulo_horario(hora, minuto=0)` | `hour_angle(hour, minute=0)` | hora → hour, minuto → minute | hour angle, ω |
| `angulo_zenital(lat, declinacao)` | `solar_zenith_angle(lat, declination)` | declinacao → declination | solar zenith angle (ao meio-dia) |
| `azimute_solar(lat, declinacao, Z)` | `solar_azimuth(lat, declination, zenith)` | Z → zenith | solar azimuth |
| `comprimento_sombra(d, Z)` | `shadow_length(height, zenith)` | d → height, Z → zenith | — |
| `fotoperiodo(Hn)` | `daylight_hours(ws)` | Hn → ws | daylight hours, N (eq. 34) |
| `angulo_horario_nascer(lat, declinacao)` | `sunset_hour_angle(lat, declination)` | — | sunset hour angle, ωs (eq. 25)¹ |
| `fator_correcao_distancia(NDA)` | `inverse_relative_distance(doy)` | NDA → doy | inverse relative distance Earth-Sun, dr (eq. 23) |
| `irradiancia_extraterrestre(lat, declinacao, Hn, dD2)` | `extraterrestrial_radiation(lat, declination, ws, dr)` | Hn → ws, dD2 → dr | extraterrestrial radiation, Ra (eq. 21) |
| `insolacao(N, Tmax, Tmin, lat, k=0.19)` | `sunshine_duration(N, Tmax, Tmin, lat, k=0.19)` | — | actual duration of sunshine, n |
| `Qg_angstrom(insolacao, N, Qo, lat, b=0.52, a=None)` | `solar_radiation_angstrom(n, N, Ra, lat, b=0.52, a=None)` | insolacao → n, Qo → Ra | solar radiation, Rs; Angstrom formula (eq. 35) |
| `relacao_n_N(Qg, Qo, lat, b=0.52, a=None, limitar=True)` | `relative_sunshine_duration(Rs, Ra, lat, b=0.52, a=None, clip=True)` | Qg → Rs, Qo → Ra, limitar → clip | relative sunshine duration, n/N (eq. 35) |
| `Qg_hargreaves(Tmax, Tmin, Qo, k=0.16)` | `solar_radiation_hargreaves(Tmax, Tmin, Ra, k=0.16)` | Qo → Ra | Hargreaves' radiation formula, kRs (eq. 50) |
| `Qg_ceu_claro(Qo, A)` | `clear_sky_radiation(Ra, z)` | Qo → Ra, A → z | clear-sky solar radiation, Rso (eq. 37) |

¹ Em português, "nascer" (Pereira et al., 2002); na FAO-56, "sunset". O valor é
o mesmo, por simetria.

## Temperatura — `temperatura` → `en.temperature` ✅

| Português | Inglês | Parâmetros | Termo |
|---|---|---|---|
| `temp_media_extremos(Tmax, Tmin)` | `mean_temperature(Tmax, Tmin)` | — | mean daily air temperature, Tmean (eq. 9) |
| `temp_media_estacao_automatica(temperaturas)` | `mean_temperature_observations(temperatures)` | temperaturas → temperatures | — |

## Umidade do ar — `umidade` → `en.humidity` ✅

| Português | Inglês | Parâmetros | Termo |
|---|---|---|---|
| `es_tetens(T_ar)` | `saturation_vapour_pressure(T)` | T_ar → T | saturation vapour pressure, e°(T) (eq. 11) |
| `ea_umidade(es, UR)` | `actual_vapour_pressure(es, RH)` | UR → RH | actual vapour pressure, ea |
| `ea_umidade_extremos(Tmax, Tmin, URmax, URmin)` | `actual_vapour_pressure_rh(Tmax, Tmin, RHmax, RHmin)` | URmax → RHmax, URmin → RHmin | actual vapour pressure, ea (eq. 17) |
| `deficit_saturacao(es, ea)` | `vapour_pressure_deficit(es, ea)` | — | vapour pressure deficit, es − ea |
| `patm_altitude(A)` | `atmospheric_pressure(z)` | A → z | atmospheric pressure, P (eq. 7) |
| `umidade_absoluta(ea, T_ar_C)` | `absolute_humidity(ea, T)` | T_ar_C → T | absolute humidity |
| `umidade_saturacao(es, T_ar_C)` | `saturation_humidity(es, T)` | T_ar_C → T | saturation (absolute) humidity |
| `umidade_relativa(ea, es)` | `relative_humidity(ea, es)` | — | relative humidity, RH (eq. 10) |
| `ponto_orvalho(ea)` | `dewpoint_temperature(ea)` | — | dewpoint temperature, Tdew |
| `constante_psicrometrica(Patm)` | `psychrometric_constant(Patm)` | — | psychrometric constant, γ (eq. 8) |

## Balanço de energia — `energia` → `en.energy` ✅

| Português | Inglês | Parâmetros | Termo |
|---|---|---|---|
| `boc_saldo(Qg, r=0.25)` | `net_shortwave_radiation(Rs, albedo=0.25)` | Qg → Rs, r → albedo | net shortwave radiation, Rns (eq. 38) |
| `bol_saldo(Tmax, Tmin, ea, Qg, Qg_cs)` | `net_longwave_radiation(Tmax, Tmin, ea, Rs, Rso)` | Qg → Rs, Qg_cs → Rso | net longwave radiation, Rnl (eq. 39)² |
| `saldo_radiacao(BOC, BOL)` | `net_radiation(Rns, Rnl)` | BOC → Rns, BOL → Rnl | net radiation, Rn (eq. 40)² |

² O sinal segue o pacote: o BOL é negativo (perda) e Rn = BOC + BOL. Na FAO-56,
Rnl é positivo e Rn = Rns − Rnl. A docstring em inglês deixa isso explícito.

## Evapotranspiração — `evapotranspiracao` → `en.evapotranspiration` ✅

| Português | Inglês | Parâmetros / colunas | Termo |
|---|---|---|---|
| `thornthwaite_mensal(df, col_T='T_media_C', lat=None)` | `pet_thornthwaite(df, col_T='T_mean_C', lat=None)` | coluna de saída ETP_mm_mes → PET_mm_month | potential evapotranspiration, PET (Thornthwaite, 1948) |
| `camargo_maluf_mensal(df, col_T='T_media_C', lat=None)` | `pet_camargo(df, col_T='T_mean_C', lat=None)` | Qo_MJ_m2dia → Ra_MJ_m2day, Qo_mm_dia → Ra_mm_day, ETP_mm_mes → PET_mm_month | — |
| `etp_hargreaves_samani(Qo, Tmax, Tmin, Tmed)` | `pet_hargreaves_samani(Ra, Tmax, Tmin, Tmean)` | Qo → Ra, Tmed → Tmean | Hargreaves equation (FAO-56 eq. 52) |
| `declive_pressao_vapor(T_ar)` | `slope_vapour_pressure_curve(T)` | T_ar → T | slope of saturation vapour pressure curve, Δ (eq. 13) |
| `etp_priestley_taylor(Rn, G, Delta, gamma, alfa=1.26)` | `pet_priestley_taylor(Rn, G, Delta, gamma, alpha=1.26)` | alfa → alpha | Priestley-Taylor (1972) |
| `vento_2m(uz, z)` | `wind_speed_2m(uz, z)` | — | wind speed at 2 m, u2 (eq. 47) |
| `eto_penman_monteith_fao56(Rn, G, Tmed, u2, es, ea, Delta, gamma)` | `eto_penman_monteith(Rn, G, Tmean, u2, es, ea, Delta, gamma)` | Tmed → Tmean | FAO Penman-Monteith, ETo (eq. 6) |
| `eto_diaria(df, lat, A)` | `daily_eto(df, lat, z)` | A → z; colunas To → Tdew, UR → RH, Qg → Rs | daily ETo from a weather table (eqs. 6 to 40) |

## Graus-dia — `grau_dias` → `en.degree_days` ✅

| Português | Inglês | Parâmetros |
|---|---|---|
| `graus_dia(Tmax, Tmin, Tb, Tu=None)` | `growing_degree_days(Tmax, Tmin, Tb, Tu=None)` | — |
| `data_maturacao_fisiologica(df, Tb, CT, dia_semeadura, mes_semeadura, intervalo='d', ano=2023)` | `maturity_date(df, Tb, TT, sowing_day, sowing_month, interval='d', year=2023)` | CT → TT (thermal time, °C·day) |
| `data_semeadura(df, Tb, CT, dia_maturacao, mes_maturacao, intervalo='d', ano=2023)` | `sowing_date(df, Tb, TT, maturity_day, maturity_month, interval='d', year=2023)` | — |

- `intervalo`: `'d'`, `'dec'`, `'M'` → `interval`: `'d'`, `'dekad'`, `'M'`
  ("dekad" é o termo da FAO/OMM para o decêndio).
- Colunas de entrada: dia, mes, Tmed, Tmax, Tmin → day, month, Tmean, Tmax, Tmin.
- Colunas de saída: Meses, data, Tmed, GDi, GDA_mes, GDA_ciclo → month, date,
  Tmean, GDD, GDD_period, GDD_cycle (growing degree days).
- As funções em inglês têm o parâmetro `verbose=True`, que imprime as datas em
  inglês. A API em português não tem esse parâmetro: imprime sempre as suas
  mensagens, em português, como antes.

## Balanço hídrico — `balanco_hidrico` → `en.water_balance` ✅

| Português | Inglês | Parâmetros |
|---|---|---|
| `balanco_hidrico_climatologico(df, CAD=100.0, ciclico=True)` | `climatic_water_balance(df, AWC=100.0, cyclic=True)` | CAD → AWC (available water capacity) |
| `balanco_hidrico_climatologico_grade(P, ETP, CAD=100.0, ciclico=True, tol=0.01, max_iter=100)` | `climatic_water_balance_grid(P, PET, AWC=100.0, cyclic=True, tol=0.01, max_iter=100)` | ETP → PET |
| `balanco_hidrico_cultura(df)` | `crop_water_balance(df)` | — |
| `balanco_hidrico_sequencial_grade(P, ETP, CAD=100.0, arm_inicial=None, anos_spinup=3, tol=0.1, max_iter=100)` | `sequential_water_balance_grid(P, PET, AWC=100.0, sto_initial=None, spinup_years=3, tol=0.1, max_iter=100)` | arm_inicial → sto_initial, anos_spinup → spinup_years |

Colunas (Thornthwaite & Mather, 1955; Frère & Popov, 1979):

| Português | Inglês | Termo |
|---|---|---|
| Meses, P (mm/mês), ETP (mm/mês) | month, P (mm/month), PET (mm/month) | precipitation, potential evapotranspiration |
| Chuva | P | precipitation |
| CAD | AWC | available water capacity |
| P-ETP | P-PET | — |
| ARM | STO | soil water storage |
| ARM_rel | STO_rel | relative soil water storage (STO/AWC) |
| NEG.ACUM | APWL | accumulated potential water loss |
| ALT | dSTO | change in soil water storage |
| ETR | ETa | actual evapotranspiration |
| DEF | DEF | water deficit |
| EXC | SUR | water surplus |
| ISNA | WRSI | water requirement satisfaction index (ETa/ETc) |

## Classificação climática — `classificacao_climatica` → `en.climate_classification` ✅

| Português | Inglês | Parâmetros |
|---|---|---|
| `classificacao_koppen(T, P, lat)` (+ `_grade`) | `koppen_classification(T, P, lat)` (+ `_grid`) | — |
| `classificacao_thornthwaite(P, ETP, lat, CAD=100.0)` (+ `_grade`) | `thornthwaite_classification(P, PET, lat, AWC=100.0)` (+ `_grid`) | — |
| `classificacao_camargo(T, P, ETP, lat, CAD=100.0, tabela_termica='coerente')` (+ `_grade`) | `camargo_classification(T, P, PET, lat, AWC=100.0, thermal_table='consistent')` (+ `_grid`) | 'coerente' → 'consistent', 'literal' → 'literal' |
| `classificacao_holdridge(T, P, lat, ETP=None, limiar_correcao=24.0, geada=None, altitude=None, regra_difusa=True, metodo_hexagono='faixas', regiao_por='corrigida')` (+ `_grade`) | `holdridge_classification(T, P, lat, PET=None, correction_threshold=24.0, frost=None, elevation=None, fuzzy=True, hex_method='bands', region_by='corrected')` (+ `_grid`) | — |

- Chaves do resultado: classe → class, descricao → description, umidade →
  moisture, subtipo → subtype, termica → thermal, concentracao →
  concentration, hidrica → moisture, estacao_seca → dry_season, T_anual →
  T_annual, T_mes_frio → T_coldest, ETP_anual → PET_annual, DEF_anual →
  DEF_annual, EXC_anual → SUR_annual, ETP_verao_pct → PET_summer_pct,
  biotemperatura → biotemperature, P_anual → P_annual, razao_ETP → PET_ratio,
  regiao → region, faixa → belt, biotemperatura_nivel_mar →
  sea_level_biotemperature, biotemperatura_termica → thermal_biotemperature,
  biotemperatura_efetiva → effective_biotemperature,
  biotemperatura_nivel_mar_corrigida → corrected_sea_level_biotemperature.
- Os códigos das classes (Cfa, B2rB'4a', ST-PU...) não mudam. As descrições
  (`description`) ficam em inglês no núcleo e em português na API em
  português, com os termos de Thornthwaite (1948) (Perhumid, Humid, Moist
  subhumid, Dry subhumid, Semiarid, Arid; Megathermal, Mesothermal,
  Microthermal, Tundra, Frost) e, no Camargo, Glacial, Cold, Moderately cold,
  Temperate, Subtemperate, Subtropical, Tropical, Equatorial / Desert, Arid,
  Dry, Monsoonal, Subhumid, Humid, Perhumid, Extremely humid.
- No Holdridge, `class` é o nome original em inglês (Holdridge, 1967).
  A API em português continua devolvendo `classe` (em português) e
  `classe_en`. Parâmetros: geada → frost, altitude → elevation,
  regra_difusa → fuzzy, metodo_hexagono → hex_method ('faixas' → 'bands',
  'centroide' → 'nearest_centroid'), regiao_por → region_by ('corrigida' →
  'corrected', 'termica' → 'thermal'). Regiões e faixas: `HOLDRIDGE_REGIOES` /
  `HOLDRIDGE_REGIONS` e `HOLDRIDGE_FAIXAS` / `HOLDRIDGE_BELTS`.
- As constantes públicas do módulo em português (`KOPPEN_CLASSES`,
  `TH_UMIDADE`, `HOLDRIDGE_ZONAS` etc.) continuam disponíveis.

## Produtividade — `produtividade` → `en.crop_yield` ✅

| Português | Inglês | Parâmetros |
|---|---|---|
| `cTn(T, rota, T_limiar=16.5)` | `temperature_correction_overcast(T, pathway, T_threshold=16.5)` | rota → pathway ('C3'/'C4') |
| `cTc(T, rota, T_limiar=16.5)` | `temperature_correction_clear(T, pathway, T_threshold=16.5)` | — |
| `PPBp(Qo, nN, cTc, cTn, a_c, b_c, a_n, b_n)` | `gross_potential_productivity(Ra, nN, cTc, cTo, a_c, b_c, a_o, b_o)` | Qo → Ra; n (nublado) → o (overcast) |
| `CIAF(IAF, IAF_padrao=5.0)` | `lai_correction(LAI, LAI_standard=5.0)` | IAF → LAI |
| `CR(T, T_limiar=20.0, CR_frio=0.6, CR_quente=0.5)` | `respiration_correction(T, T_threshold=20.0, CR_cool=0.6, CR_warm=0.5)` | — |
| `produtividade_potencial(df, lat, rota, IAF=5.0, Cc=0.35, U=13.0, intervalo='dec', semeadura=None, ciclo=None, ...)` | `potential_yield(df, lat, pathway, LAI=5.0, HI=0.35, moisture=13.0, interval='dekad', sowing=None, cycle=None, ...)` | Cc → HI (harvest index), U → moisture |
| `produtividade_atingivel(PPf, ETR, ETc, ky, fase=None, metodo='produtorio')` | `attainable_yield(Yp, ETa, ETc, ky, phase=None, method='product')` | 'produtorio' → 'product', 'etapa_unica' → 'single' |

Colunas e `attrs`:

| Português | Inglês | Termo |
|---|---|---|
| data, dia, mes, ano | date, day, month, year | — |
| Tmed, Qg, Qo, nN, n, N | Tmean, Rs, Ra, nN, n, N | FAO-56 |
| ND | ND | days of the period in the field |
| cTn, cTc | cTo, cTc | temperature corrections, overcast/clear |
| PPBn, PPBc, PPBp | GPo, GPc, GP | gross potential productivity (standard crop) |
| CR, CIAF | CR, LAI_corr | — |
| PPf_periodo, PPf_acum, PPf | Yp_period, Yp_cum, Yp | potential yield, Yp |
| ETR, ETR/ETc, fator | ETa, ETa/ETc, factor | — |
| PA_inicial, PA_final, PA, perda | Yw_start, Yw_end, Yw, loss | attainable (water-limited) yield, Yw³ |
| EC | CE | climatic efficiency (Yw/Yp) |

³ Na literatura de *yield gap* (van Ittersum et al., 2013), Ya é a produtividade
**real** (observada). A produtividade atingível pelo déficit hídrico é a
water-limited yield, Yw; por isso PA → Yw, e não Ya.

## Precipitação e seca — `precipitacao` → `en.precipitation` ✅

| Português | Inglês | Parâmetros | Termo |
|---|---|---|---|
| `parametros_gama(P)` | `gamma_parameters(P)` | chave de saída alfa → alpha | mixed gamma distribution (Thom, 1958) |
| `probabilidade_gama(x, alfa, beta, q=0.0)` | `gamma_probability(x, alpha, beta, q=0.0)` | alfa → alpha | non-exceedance probability |
| `chuva_provavel(alfa, beta, q=0.0, probabilidade=0.75)` | `dependable_precipitation(alpha, beta, q=0.0, probability=0.75)` | probabilidade → probability | dependable rainfall |
| `probabilidade_excedencia(P)` | `exceedance_probability(P)` | — | Kimball (Weibull) plotting position |
| `veranicos(P, limiar=1.0, duracao_minima=5)` | `dry_spells(P, threshold=1.0, min_length=5)` | limiar → threshold, duracao_minima → min_length; colunas inicio, fim, duracao → start, end, length | dry spells |
| `spi(P, escala=3, mes_inicial=1)` | `spi(P, scale=3, start_month=1)` | escala → scale, mes_inicial → start_month | Standardized Precipitation Index (McKee et al., 1993) |
| `spei(P, ETP, escala=3, mes_inicial=1)` | `spei(P, PET, scale=3, start_month=1)` | ETP → PET | Standardized Precipitation-Evapotranspiration Index (Vicente-Serrano et al., 2010) |
| `categoria_seca(indice)` | `drought_category(index)` | indice → index; classes traduzidas (`CATEGORIAS_SECA`) | SPI classes (McKee et al., 1993) |

## Riscos agroclimáticos — `riscos` → `en.climate_risk` ✅

| Português | Inglês | Parâmetros | Termo |
|---|---|---|---|
| `probabilidade_geada(Tmin, limiar=3.0, metodo='normal')` | `frost_probability(Tmin, threshold=3.0, method='normal')` | 'empirico' → 'empirical' | frost probability |
| `periodo_retorno(probabilidade)` | `return_period(probability)` | — | return period |
| `indice_temperatura_umidade(T, UR)` | `temperature_humidity_index(T, RH)` | UR → RH | temperature-humidity index, THI (NRC, 1971) |
| `categoria_itu(ITU)` | `thi_category(THI)` | ITU → THI; classes traduzidas (`CATEGORIAS_ITU`) | Livestock Weather Safety Index (LCI, 1970) |
| `dias_estresse_calor(Tmax, Tcrit)` | `heat_stress_days(Tmax, Tcrit)` | — | heat stress days |
| `graus_dia_estresse_calor(Tmax, Tcrit)` | `heat_stress_degree_days(Tmax, Tcrit)` | — | heat stress degree days |
| `duracao_molhamento_foliar(UR, limiar=90.0, intervalo=1.0)` | `leaf_wetness_duration(RH, threshold=90.0, interval=1.0)` | intervalo → interval | leaf wetness duration, NHRH (Sentelhas et al., 2008) |
| `dias_infeccao(T, UR, limiar=90.0, horas_min=6, faixa_T=(15, 28), hora_inicio=12)` | `infection_days(T, RH, threshold=90.0, min_hours=6, T_range=(15, 28), start_hour=12)` | horas_min → min_hours, faixa_T → T_range, hora_inicio → start_hour; colunas DPM → LWD, T_molhado → T_wet, favoravel → favourable | infection-favourable days |

## Avaliação de modelos — `avaliacao_modelos` → `en.model_evaluation` ✅

Em todas as funções: `obs, est` → `obs, pred` (valores observados e
estimados). As siglas das estatísticas são as internacionais nas duas APIs.

| Português | Inglês | Termo |
|---|---|---|
| `mbe(obs, est)` | `mbe(obs, pred)` | mean bias error |
| `mae(obs, est)` | `mae(obs, pred)` | mean absolute error |
| `rmse(obs, est)` | `rmse(obs, pred)` | root mean square error |
| `r_pearson(obs, est)` | `pearson_r(obs, pred)` | Pearson's correlation coefficient |
| `d_willmott(obs, est)` | `willmott_d(obs, pred)` | index of agreement (Willmott, 1981) |
| `indice_confianca(obs, est)` | `confidence_index(obs, pred)` | confidence index c (Camargo & Sentelhas, 1997) |
| `categoria_indice_confianca(c)` | `confidence_index_category(c)` | classes traduzidas (`CATEGORIAS_INDICE_CONFIANCA`) |
| `nse(obs, est)` | `nse(obs, pred)` | Nash-Sutcliffe efficiency |
| `kge(obs, est, versao=2009)` | `kge(obs, pred, version=2009)` | Kling-Gupta efficiency (2009; 2012) |
| `avaliar_modelo(obs, est)` | `evaluate_model(obs, pred)` | chaves iguais: n, MBE, MAE, RMSE, r, d, c, NSE, KGE |

## Safra — `safra` → `en.crop_season` ✅

| Português | Inglês | Parâmetros / colunas | Termo |
|---|---|---|---|
| `simular_safra(df, eto, semeadura, CT=1500, Tb=10, Tu=None, Kc=(0.30, 1.20, 0.60), fim_fases=(0.20, 0.47, 0.80, 1.0), CAD_por_m=130, prof_raiz=(0.15, 1.0), p=0.55, agua=1.0, irrigar=False, dias_max=250, parcial=False)` | `simulate_season(df, eto, sowing, TT=1500, Tb=10, Tu=None, Kc=(0.30, 1.20, 0.60), stage_ends=(0.20, 0.47, 0.80, 1.0), AWC_per_m=130, root_depth=(0.15, 1.0), p=0.55, water=1.0, irrigate=False, max_days=250, partial=False)` | semeadura → sowing, CT → TT, fim_fases → stage_ends, CAD_por_m → AWC_per_m, prof_raiz → root_depth, agua → water, irrigar → irrigate, dias_max → max_days, parcial → partial; colunas fase → stage, GD → GDD, ETR → ETa, CAD → TAW, AFD → RAW, Chuva → P, Irrig → I; fases traduzidas (`FASES`) | root-zone depletion balance (FAO-56, chap. 8) |
| `simular_safras(df, eto, semeadura, anos, cultura=None, agua=None, Kc_antes=0.9, irrigar=False)` | `simulate_seasons(df, eto, sowing, years, crop=None, water=None, Kc_before=0.9, irrigate=False)` | anos → years, cultura → crop, Kc_antes → Kc_before | — |
| `resumo_safra(dias, ky=1.25)` | `season_summary(days, ky=1.25)` | dias → days; chaves n_irrigacoes → n_irrigations, ISNA → WRSI, ISNA_inicial → WRSI_ini, ISNA_media → WRSI_mid, produtividade_relativa → relative_yield | WRSI (Frère & Popov, 1979); relative yield (FAO-33) |
| `produtividade_safra(dias, df, lat, rota='C4', IAF=5.0, Cc=0.45, U=13.0, ky=(0.4, 0.4, 1.5, 0.5))` | `season_yield(days, df, lat, pathway='C4', LAI=5.0, HI=0.45, moisture=13.0, ky=(0.4, 0.4, 1.5, 0.5))` | rota → pathway, IAF → LAI, Cc → HI, U → moisture | potential (Yp) and water-limited (Yw) yield |
| `agua_na_semeadura(df, eto, semeadura, Kc_antes=0.9, CAD=130, p=0.55)` | `water_at_sowing(df, eto, sowing, Kc_before=0.9, AWC=130, p=0.55)` | CAD → AWC | initial soil water |

## Dados climáticos — `dados_clima` → `en.weather_data` ✅

| Português | Inglês | Parâmetros / colunas | Termo |
|---|---|---|---|
| `obter_nasa_power(lat, lon, inicio, fim, variaveis=None, cache=True)` | `get_nasa_power(lat, lon, start, end, variables=None, cache=True)` | inicio → start, fim → end, variaveis → variables; colunas Tmed → Tmean, To → Tdew, UR → RH, Chuva → P, Qg → Rs, Qg_cs → Rso, OL_desc → Rl_down, Qo → Ra; attrs altitude → elevation, fonte → source, baixado_em → downloaded | NASA POWER, daily, community AG |
| `obter_nasa_power_horario(lat, lon, inicio, fim, variaveis=('T', 'UR'), cache=True)` | `get_nasa_power_hourly(lat, lon, start, end, variables=('T', 'RH'), cache=True)` | como `obter_nasa_power` | NASA POWER, hourly, local solar time |
| `mapear_quantis(serie, referencia, meses=None)` | `quantile_map(series, reference, months=None)` | serie → series, referencia → reference, meses → months | empirical quantile mapping |
