import numpy as np
import pandas as pd
import pytest

import agrometeorologiapy as amp
from agrometeorologiapy import en as agm

# Série mensal determinística (30 anos), com 16 meses sem chuva.
_i = np.arange(360)
P = np.clip(110 + 70 * np.sin(2 * np.pi * _i / 12) + 60 * np.sin(1.7 * _i ** 1.1), 0, None).round(1)
ETP = (95 + 35 * np.cos(2 * np.pi * _i / 12) + 10 * np.sin(0.9 * _i)).round(1)


def test_parametros_gama_thom():
    p = amp.parametros_gama([0, 52, 80, 95, 110, 140, 160, 210, 250, 330, np.nan])
    # MLE exata (scipy.stats.gamma.fit, floc=0): alfa 3.5598, beta 44.540
    assert p['alfa'] == pytest.approx(3.5609857, rel=1e-6)
    assert p['beta'] == pytest.approx(44.525748, rel=1e-6)
    assert p['q'] == pytest.approx(0.1)
    assert np.isnan(amp.parametros_gama([0, 0, 10])['alfa'])


def test_probabilidade_gama_e_chuva_provavel():
    # scipy.stats.gamma.cdf(100, 2, scale=50) e gamma.ppf(0.25, 2, scale=50)
    assert amp.probabilidade_gama(100, 2.0, 50.0) == pytest.approx(0.5939941502901616, abs=1e-12)
    assert amp.chuva_provavel(2.0, 50.0) == pytest.approx(48.06393815573885, rel=1e-8)
    # Com zeros: F = q + (1 - q) G; o inverso devolve o mesmo x.
    F = amp.probabilidade_gama(80.0, 2.0, 50.0, q=0.1)
    assert amp.chuva_provavel(2.0, 50.0, q=0.1, probabilidade=1 - F) == pytest.approx(80.0, rel=1e-8)
    assert amp.chuva_provavel(2.0, 50.0, q=0.1, probabilidade=0.95) == 0.0
    assert amp.probabilidade_gama(0, 2.0, 50.0, q=0.1) == pytest.approx(0.1)
    v = amp.chuva_provavel(2.0, 50.0, probabilidade=[0.25, 0.5, 0.75])
    assert v.shape == (3,) and np.all(np.diff(v) < 0)


def test_probabilidade_excedencia():
    s = pd.Series([100.0, 300.0, np.nan, 200.0, 200.0], index=list('abcde'))
    p = amp.probabilidade_excedencia(s)
    assert p.index.tolist() == list('abcde')
    assert p.tolist()[:2] == [pytest.approx(0.8), pytest.approx(0.2)]
    assert np.isnan(p['c']) and p['d'] == p['e'] == pytest.approx(0.4)


def test_veranicos():
    P_dia = pd.Series([10, 0, 0, 0.5, 0, 0, 0, 12, 0, 0, 3, 0, 0, np.nan, 0],
                      index=pd.date_range('2024-01-01', periods=15))
    v = amp.veranicos(P_dia, duracao_minima=2)
    assert v.columns.tolist() == ['inicio', 'fim', 'duracao']
    assert v['duracao'].tolist() == [6, 2, 2]
    assert v['inicio'].iloc[0] == pd.Timestamp('2024-01-02')
    assert v['fim'].iloc[0] == pd.Timestamp('2024-01-07')
    assert amp.veranicos(P_dia)['duracao'].tolist() == [6]   # padrão: >= 5 dias
    assert amp.veranicos(P_dia, limiar=5)['duracao'].tolist() == [6, 5]
    en = agm.dry_spells(P_dia.to_numpy(), min_length=2)
    assert en.columns.tolist() == ['start', 'end', 'length'] and en['start'].tolist() == [1, 8, 11]


def test_spi_igual_ao_calculo_com_scipy():
    s = amp.spi(P, escala=3)
    assert np.isnan(s[:2]).all() and not np.isnan(s[2:]).any()
    # Thom + scipy.stats.gamma.cdf + scipy.stats.norm.ppf, mês a mês
    assert s[[2, 50, 200, 359]] == pytest.approx([0.83579525, 0.58818619, -0.85892745, -0.94636707], abs=1e-7)
    assert np.allclose(s, agm.spi(P, scale=3), equal_nan=True)


def test_spei_igual_ao_pacote_R():
    # SPEI::spei 1.8.1, distribuição log-logística e PWM não viesados (padrão)
    s3 = amp.spei(P, ETP, escala=3)
    assert s3[[2, 3, 49, 119, 199, 359]] == pytest.approx(
        [0.3517828734, -0.6944399078, -0.6165011990, -0.2396012254, 0.4114805161, -1.4122189761], abs=1e-9)
    s12 = amp.spei(P, ETP, escala=12)
    assert s12[[11, 99, 358]] == pytest.approx([-0.8164775443, 1.6018808312, 0.6395972870], abs=1e-9)
    assert np.isnan(s12[:11]).all()


def test_spi_spei_com_series_e_mes_inicial():
    datas = pd.date_range('1991-01-01', periods=360, freq='MS')
    s = amp.spi(pd.Series(P, index=datas), escala=6)
    assert isinstance(s, pd.Series) and s.index.equals(datas)
    # O mesmo resultado com um array começando em julho (meses deslocados)
    deslocado = amp.spi(P[6:], escala=6, mes_inicial=7)
    s_jul = amp.spi(pd.Series(P[6:], index=datas[6:]), escala=6)
    assert np.allclose(deslocado, s_jul.to_numpy(), equal_nan=True)
    e = amp.spei(pd.Series(P, index=datas), pd.Series(ETP, index=datas))
    assert isinstance(e, pd.Series)
    with pytest.raises(ValueError, match="same length"):
        amp.spei(P, ETP[:-1])


def test_categoria_seca():
    assert amp.categoria_seca(-1.0) == 'Moderadamente seco'
    assert amp.categoria_seca(-0.99) == 'Próximo ao normal'
    assert amp.categoria_seca(-2.0) == 'Extremamente seco'
    assert amp.categoria_seca(1.0) == 'Moderadamente úmido'
    c = amp.categoria_seca(np.array([[2.5, np.nan], [-1.6, 1.7]]))
    assert c.shape == (2, 2) and c.tolist() == [['Extremamente úmido', ''], ['Severamente seco', 'Muito úmido']]
    assert agm.drought_category(-1.6) == 'Severely dry'
