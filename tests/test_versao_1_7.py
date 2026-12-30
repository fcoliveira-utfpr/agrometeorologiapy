"""Correções e funções novas da 1.7.0, em inglês e em português.

FAO-56, Exemplo 18 (Bruxelas, 6 de julho): lat 50,8° N, 100 m, Tmax 21,5 °C,
Tmin 12,3 °C, URmax 84 %, URmin 63 %, n 9,25 h, N 16,1 h, Ra 41,09 MJ/m² dia.
"""

import warnings

import numpy as np
import pandas as pd
import pytest

import agrometeorologiapy as amp
from agrometeorologiapy import en as agm

T_FRIO = [-8.0, -5.0, 0.0, 6.0, 12.0, 17.0, 20.0, 19.0, 14.0, 8.0, 1.0, -6.0]
ETP = [(agm.pet_thornthwaite, 'T_mean_C', 'PET_mm_month'),
       (amp.thornthwaite_mensal, 'T_media_C', 'ETP_mm_mes')]
CAMARGO = [(agm.pet_camargo, 'T_mean_C', 'PET_mm_month'),
           (amp.camargo_maluf_mensal, 'T_media_C', 'ETP_mm_mes')]


# ---------------------------------------------------------------- 1. ponto de orvalho
@pytest.mark.parametrize("f", [agm.dewpoint_temperature, amp.ponto_orvalho])
def test_ponto_orvalho_escalar_array_e_series(f):
    T = [5.0, 12.5, 25.0]
    ea = [float(agm.saturation_vapour_pressure(t)) for t in T]
    assert type(f(ea[0])) is float and f(ea[0]) == pytest.approx(5.0)
    assert type(f(np.float64(ea[0]))) is float
    arr = f(np.array(ea))
    assert isinstance(arr, np.ndarray) and arr == pytest.approx(T)
    assert f(np.array([ea, ea])).shape == (2, 3)
    s = f(pd.Series(ea, index=['a', 'b', 'c']))
    assert isinstance(s, pd.Series) and s.index.tolist() == ['a', 'b', 'c']
    assert s.tolist() == pytest.approx(T)


# ---------------------------------------------------------------- 2. Camargo
@pytest.mark.parametrize("f,col_T,col_ETP", CAMARGO)
def test_camargo_nao_da_etp_negativa(f, col_T, col_ETP):
    r = f(pd.DataFrame({col_T: T_FRIO}), lat=50.8)[col_ETP]
    T = np.array(T_FRIO)
    assert (r[T <= 0] == 0).all() and (r[T > 0] > 0).all()
    # Um mês sem dado continua NaN, não zero.
    sem_dado = f(pd.DataFrame({col_T: [np.nan] + T_FRIO[1:]}), lat=50.8)[col_ETP]
    assert np.isnan(sem_dado.iloc[0])


# ---------------------------------------------------------------- 3. Thornthwaite
@pytest.mark.parametrize("f,col_T,col_ETP", ETP)
@pytest.mark.parametrize("T", [T_FRIO, [-3.0] * 12])
def test_thornthwaite_sem_aviso_em_meses_frios(f, col_T, col_ETP, T):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        r = f(pd.DataFrame({col_T: T}), lat=50.8)[col_ETP]
    T = np.array(T)
    assert (r[T <= 0] == 0).all() and (r[T > 0] > 0).all()


# ---------------------------------------------------------------- 4. Angström
@pytest.mark.parametrize("f", [agm.solar_radiation_angstrom, amp.Qg_angstrom])
def test_angstrom_com_coeficientes_da_fao56(f):
    assert f(9.25, 16.1, 41.09, 50.8, a=0.25, b=0.50) == pytest.approx(22.07, abs=0.01)
    a = 0.29 * agm.cosd(50.8)
    padrao = f(9.25, 16.1, 41.09, 50.8)
    assert padrao == 41.09 * (a + 0.52 * 9.25 / 16.1)
    assert f(9.25, 16.1, 41.09, 50.8, 0.52, a) == padrao    # b continua o 5º argumento


# ---------------------------------------------------------------- 5. céu claro
@pytest.mark.parametrize("f", [agm.clear_sky_radiation, amp.Qg_ceu_claro])
def test_radiacao_de_ceu_claro(f):
    assert f(41.09, 100) == pytest.approx(30.90, abs=0.005)
    assert f(np.array([41.09, 20.0]), 0) == pytest.approx([30.8175, 15.0])


# ---------------------------------------------------------------- 6. ea pelos extremos
@pytest.mark.parametrize("f", [agm.actual_vapour_pressure_rh, amp.ea_umidade_extremos])
def test_ea_pelos_extremos(f):
    assert f(21.5, 12.3, 84, 63) == pytest.approx(1.409, abs=0.0005)
    s = f(pd.Series([21.5, 25.0], index=['a', 'b']), 12.3, 84, 63)
    assert s.index.tolist() == ['a', 'b'] and s['a'] == pytest.approx(1.409, abs=0.0005)


# ---------------------------------------------------------------- 7. graus-dia
GDD = pytest.mark.parametrize("f", [agm.growing_degree_days, amp.graus_dia])


@GDD
def test_graus_dia_casos(f):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert f(5, 0, 10) == 0.0                                 # Tmax < Tb
        assert f(10, 10, 10) == 0.0                               # Tmax = Tmin = Tb
        assert f(30, 20, 10) == 15.0                              # Tb < Tmin
        assert f(20, 5, 10) == pytest.approx(100 / 30)            # Tmin < Tb < Tmax
        assert f(20, 10, 10) == 5.0                               # Tb = Tmin
        assert f(12, 12, 10) == 2.0                               # Tmax = Tmin
        assert type(f(30, 20, 10)) is float


@GDD
def test_graus_dia_temperatura_superior(f):
    assert f(38, 26, 10, Tu=32) == 19.0                           # (32 + 26)/2 - 10
    assert f(38, 34, 10, Tu=32) == 22.0                           # as duas limitadas: Tu - Tb
    assert f(38, 6, 10, Tu=32) == pytest.approx(22 ** 2 / (2 * 26))
    assert f(30, 20, 10, Tu=32) == f(30, 20, 10)
    with pytest.raises(ValueError, match="Tu must be above Tb"):
        f(30, 20, 10, Tu=10)


@GDD
def test_graus_dia_arrays_series_e_nan(f):
    assert f([5, 30, 20], [0, 20, 5], 10) == pytest.approx([0, 15, 100 / 30])
    datas = pd.date_range('2023-01-01', periods=3)
    s = f(pd.Series([5, 30, np.nan], index=datas), pd.Series([0, 20, 5], index=datas), 10)
    assert isinstance(s, pd.Series) and s.index.equals(datas)
    assert s.tolist()[:2] == [0, 15] and np.isnan(s.iloc[2])
    assert np.isnan(f(np.array([5.0]), np.array([np.nan]), 10)).all()
    # Series de índices em outra ordem são casadas pelo índice; índice repetido é aceito.
    r = f(pd.Series([30, 5], index=['a', 'b']), pd.Series([0, 20], index=['b', 'a']), 10)
    assert r.to_dict() == {'a': 15.0, 'b': 0.0}
    assert f(pd.Series([30, 5], index=[1, 1]), pd.Series([20, 0], index=[1, 1]), 10).tolist() == [15, 0]


def _ano(Tmean_offset=0.0):
    datas = pd.date_range('2023-01-01', '2023-12-31')
    rng = np.random.default_rng(1)
    Tmin = 8 + 10 * np.cos(2 * np.pi * np.arange(1, 366) / 365) + rng.normal(0, 2, 365)
    Tmax = Tmin + rng.uniform(2, 14, 365)
    return pd.DataFrame({'day': datas.day, 'month': datas.month,
                         'Tmean': (Tmax + Tmin) / 2 + Tmean_offset, 'Tmax': Tmax, 'Tmin': Tmin})


def test_maturidade_e_semeadura_usam_a_mesma_regra():
    df = _ano()
    esperado = agm.growing_degree_days(df['Tmax'], df['Tmin'], 10)
    assert (esperado == 0).any() and (df['Tmin'] > 10).any()      # passa pelos três ramos
    m = agm.maturity_date(df, 10, 1500, 1, 1, verbose=False)
    assert m['GDD'].to_numpy() == pytest.approx(esperado.iloc[:len(m)].to_numpy(), abs=0.00501)
    s = agm.sowing_date(df, 10, 1000, 31, 12, verbose=False)
    assert s['GDD'].to_numpy() == pytest.approx(esperado.iloc[::-1].iloc[:len(s)].to_numpy(), abs=0.00501)


def test_maturidade_mantem_a_coluna_tmean():
    df, desloc = _ano(), _ano(1.0)
    acima = (df['Tmin'] > 10).to_numpy()
    n = 40                                                        # janeiro e fevereiro, quentes
    a = agm.maturity_date(df, 10, 1500, 1, 1, verbose=False)['GDD'].to_numpy()[:n]
    b = agm.maturity_date(desloc, 10, 1500, 1, 1, verbose=False)['GDD'].to_numpy()[:n]
    assert (b - a) == pytest.approx(np.where(acima[:n], 1.0, 0.0), abs=0.0101)
    pt = desloc.rename(columns={'day': 'dia', 'month': 'mes', 'Tmean': 'Tmed'})
    assert amp.data_maturacao_fisiologica(pt, 10, 1500, 1, 1)['GDi'].to_numpy()[:n] == pytest.approx(b)
