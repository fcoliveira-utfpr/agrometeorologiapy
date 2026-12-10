import numpy as np
import pandas as pd
import pytest

import agrometeorologiapy as amp


def test_aplicacao_10_balanco_hidrico_climatologico():
    dados_bhc = {
        'Meses': ['jan', 'fev', 'mar', 'abr', 'maio', 'jun', 'jul', 'ago', 'set', 'out', 'nov', 'dez'],
        'P (mm/mês)': [203.400000, 189.533333, 196.266667, 116.933333, 14.033333, 3.333333,
                       1.300000, 4.366667, 18.033333, 99.466667, 223.733333, 234.966667],
        'ETP (mm/mês)': [128.730000, 106.286667, 117.300000, 109.263333, 106.800000, 102.033333,
                          114.986667, 134.523333, 141.426667, 149.146667, 118.616667, 119.960000],
    }
    df_ini = pd.DataFrame(dados_bhc)
    df_bh = amp.balanco_hidrico_climatologico(df_ini, CAD=100.0)

    esperado_arm = [100.0, 100.0, 100.0, 100.0, 39.548, 14.739, 4.729, 1.287, 0.375, 0.228, 100.0, 100.0]
    esperado_etr = [128.73, 106.287, 117.3, 109.263, 74.486, 28.142, 11.31, 7.809, 18.945, 99.613, 118.617, 119.96]
    esperado_def = [0.0, 0.0, 0.0, 0.0, 32.314, 73.892, 103.676, 126.715, 122.481, 49.533, 0.0, 0.0]
    esperado_exc = [74.67, 83.247, 78.967, 7.67, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5.345, 115.007]

    assert df_bh['ARM (mm/mês)'].round(3).tolist() == pytest.approx(esperado_arm, abs=1e-2)
    assert df_bh['ETR (mm/mês)'].round(3).tolist() == pytest.approx(esperado_etr, abs=1e-2)
    assert df_bh['DEF (mm/mês)'].round(3).tolist() == pytest.approx(esperado_def, abs=1e-2)
    assert df_bh['EXC (mm/mês)'].round(3).tolist() == pytest.approx(esperado_exc, abs=1e-2)


# Semiárido nordestino (tipo Petrolina): janeiro é seco e a estação chuvosa
# é fev-abr, então partir do solo cheio em janeiro não serve.
P_SEMIARIDO = np.array([40.0, 80, 110, 70, 20, 10, 5, 2, 3, 8, 20, 35])
ETP_SEMIARIDO = np.array([170.0, 145, 150, 135, 125, 110, 120, 150, 170, 190, 185, 180])
P_UMIDO = np.array([203.4, 189.53, 196.27, 116.93, 14.03, 3.33, 1.3, 4.37, 18.03, 99.47, 223.73, 234.97])
ETP_UMIDO = np.array([128.73, 106.29, 117.3, 109.26, 106.8, 102.03, 114.99, 134.52, 141.43, 149.15, 118.62, 119.96])


def test_bhc_grade_igual_ao_dataframe():
    df_ini = pd.DataFrame({'Meses': range(1, 13), 'P (mm/mês)': P_UMIDO, 'ETP (mm/mês)': ETP_UMIDO})
    df_bh = amp.balanco_hidrico_climatologico(df_ini, CAD=100.0)
    bh = amp.balanco_hidrico_climatologico_grade(P_UMIDO, ETP_UMIDO, CAD=100.0)
    for chave, coluna in [('ARM', 'ARM (mm/mês)'), ('ETR', 'ETR (mm/mês)'),
                          ('DEF', 'DEF (mm/mês)'), ('EXC', 'EXC (mm/mês)')]:
        assert bh[chave] == pytest.approx(df_bh[coluna].to_numpy())


def test_bhc_grade_varios_pixels_e_cad_por_pixel():
    # 2 x 3 pixels: cada coluna é um clima; cada linha, uma CAD diferente.
    P = np.stack([P_UMIDO, P_SEMIARIDO, P_UMIDO], axis=1)[:, np.newaxis, :].repeat(2, axis=1)
    ETP = np.stack([ETP_UMIDO, ETP_SEMIARIDO, ETP_UMIDO], axis=1)[:, np.newaxis, :].repeat(2, axis=1)
    CAD = np.array([[100.0, 100.0, 100.0], [50.0, 150.0, 200.0]])
    bh = amp.balanco_hidrico_climatologico_grade(P, ETP, CAD)
    assert bh['ARM'].shape == (12, 2, 3)
    for i in range(2):
        for j in range(3):
            um = amp.balanco_hidrico_climatologico_grade(P[:, i, j], ETP[:, i, j], CAD[i, j])
            for chave in ('ARM', 'ETR', 'DEF', 'EXC'):
                # Com vários pixels o laço segue até todos convergirem: diferenças < tol.
                assert bh[chave][:, i, j] == pytest.approx(um[chave], abs=0.02)


def test_bhc_ciclico_fecha_o_ano_e_conserva_agua():
    CAD = 100.0
    bh = amp.balanco_hidrico_climatologico_grade(P_SEMIARIDO, ETP_SEMIARIDO, CAD)
    # O ARM de dezembro, aplicado a janeiro, reproduz o ARM de janeiro.
    p_etp_jan = P_SEMIARIDO[0] - ETP_SEMIARIDO[0]
    assert bh['ARM'][0] == pytest.approx(bh['ARM'][-1] * np.exp(p_etp_jan / CAD), abs=0.05)
    # Em equilíbrio a soma das variações de armazenamento é ~0: P = ETR + EXC e ETP = ETR + DEF.
    assert bh['ALT'].sum() == pytest.approx(0.0, abs=0.05)
    assert P_SEMIARIDO.sum() == pytest.approx(bh['ETR'].sum() + bh['EXC'].sum(), abs=0.05)
    assert ETP_SEMIARIDO.sum() == pytest.approx(bh['ETR'].sum() + bh['DEF'].sum())
    # Nesse clima o solo nunca enche: sem excedente e armazenamento bem abaixo da CAD.
    assert bh['EXC'].sum() == 0.0
    assert bh['ARM'].max() < 0.5 * CAD


def test_bhc_nao_ciclico_parte_do_solo_cheio():
    CAD = 100.0
    bh = amp.balanco_hidrico_climatologico_grade(P_SEMIARIDO, ETP_SEMIARIDO, CAD, ciclico=False)
    arm_jan = CAD * np.exp((P_SEMIARIDO[0] - ETP_SEMIARIDO[0]) / CAD)
    assert bh['ARM'][0] == pytest.approx(arm_jan)
    # ALT de janeiro conta a saída de água a partir do solo cheio (não é zerado).
    assert bh['ALT'][0] == pytest.approx(arm_jan - CAD)
    assert bh['ETR'][0] == pytest.approx(P_SEMIARIDO[0] + CAD - arm_jan)


def test_bhc_grade_valida_entradas():
    with pytest.raises(ValueError):
        amp.balanco_hidrico_climatologico_grade(np.ones(11), np.ones(11))
    with pytest.raises(ValueError):
        amp.balanco_hidrico_climatologico_grade(np.ones(12), np.ones(12), CAD=-1.0)


def test_aplicacao_11_balanco_hidrico_cultura():
    dados_bhc_cultura = {
        'Chuva': [45.2, 38.7, 22.4, 15.1, 8.3, 5.6, 4.2, 9.8, 18.5, 35.9, 48.3, 52.1],
        'ETc':   [17.6, 23.93, 33.9, 44.46, 54.16, 53.47, 52.78, 49.28, 41.04, 34.0, 28.42, 24.54],
        'CAD':   [22.5, 37.5, 52.5, 67.5, 82.5, 90.0, 90.0, 90.0, 90.0, 90.0, 90.0, 90.0],
    }
    df_ini = pd.DataFrame(dados_bhc_cultura)
    df_bhc = amp.balanco_hidrico_cultura(df_ini)

    esperado_arm = [22.5, 37.27, 29.938, 19.379, 11.115, 6.53, 3.806, 2.455, 1.911, 3.811, 23.691, 51.251]
    esperado_etr = [17.6, 23.93, 29.732, 25.66, 16.564, 10.185, 6.924, 11.152, 19.044, 34.0, 28.42, 24.54]
    esperado_def = [0.0, 0.0, 4.168, 18.8, 37.596, 43.285, 45.856, 38.128, 21.996, 0.0, 0.0, 0.0]
    esperado_exc = [27.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    esperado_isna = [1.0, 1.0, 0.877, 0.577, 0.306, 0.19, 0.131, 0.226, 0.464, 1.0, 1.0, 1.0]

    assert df_bhc['ARM'].round(3).tolist() == pytest.approx(esperado_arm, abs=1e-2)
    assert df_bhc['ETR'].round(3).tolist() == pytest.approx(esperado_etr, abs=1e-2)
    assert df_bhc['DEF'].round(3).tolist() == pytest.approx(esperado_def, abs=1e-2)
    assert df_bhc['EXC'].round(3).tolist() == pytest.approx(esperado_exc, abs=1e-2)
    assert df_bhc['ISNA'].round(3).tolist() == pytest.approx(esperado_isna, abs=1e-2)


# ---------------------------------------------------------------------------
# Balanço de cultura: 1º período seco e CAD que diminui
# ---------------------------------------------------------------------------

def test_bhc_cultura_primeiro_periodo_seco_parte_do_solo_cheio():
    df = amp.balanco_hidrico_cultura(pd.DataFrame({'Chuva': [0.0, 0.0], 'ETc': [50.0, 50.0],
                                                    'CAD': [100.0, 100.0]}))
    etr0 = 100 - 100 * np.exp(-0.5)
    assert df['ETR'][0] == pytest.approx(etr0, abs=1e-3)          # 39,347
    assert df['DEF'][0] == pytest.approx(50 - etr0, abs=1e-3)     # 10,653
    assert df['ALT'][0] == pytest.approx(df['ARM'][0] - 100.0)    # medido a partir da CAD[0]
    assert df['ARM'][1] == pytest.approx(100 * np.exp(-1.0))


def test_bhc_cultura_cad_diminui_em_periodo_seco():
    df = amp.balanco_hidrico_cultura(pd.DataFrame({'Chuva': [100.0, 0.0], 'ETc': [50.0, 5.0],
                                                    'CAD': [100.0, 20.0]}))
    # O ARM é recortado à nova CAD (o excesso, 80 mm, sai como EXC) antes de secar.
    assert df['ARM'][1] == pytest.approx(20 * np.exp(-5 / 20))
    assert df['ARM'][1] <= 20.0
    assert df['ETR'][1] == pytest.approx(20 - 20 * np.exp(-5 / 20))
    assert df['ETR'][1] <= 5.0
    assert df['DEF'][1] >= 0.0
    assert df['EXC'].tolist() == pytest.approx([50.0, 80.0])
    fechamento = df['Chuva'].sum() - (df['ETR'].sum() + df['EXC'].sum() + df['ARM'].iloc[-1] - 100.0)
    assert fechamento == pytest.approx(0.0, abs=1e-9)
    assert (df['Chuva'] - df['ETR'] - df['EXC'] - df['ALT']).abs().max() < 1e-9


def test_bhc_cultura_invariantes_com_cad_variavel():
    rng = np.random.default_rng(42)
    n = 120
    cad = np.tile([20.0, 40, 60, 90, 90, 90, 60, 30, 10, 0, 0, 20], n // 12)
    df = amp.balanco_hidrico_cultura(pd.DataFrame({'Chuva': rng.gamma(0.8, 30, n),
                                                    'ETc': rng.uniform(10, 50, n), 'CAD': cad}))
    assert np.all(df['ARM'] <= df['CAD'] + 1e-9)
    assert np.all(df['ETR'] <= df['ETc'] + 1e-9)
    assert np.all(df['DEF'] >= -1e-9) and np.all(df['EXC'] >= 0)
    assert np.all(df['ARM'][df['CAD'] == 0] == 0)
    fechamento = df['Chuva'].sum() - (df['ETR'].sum() + df['EXC'].sum() + df['ARM'].iloc[-1] - cad[0])
    assert abs(fechamento) < 1e-6


# ---------------------------------------------------------------------------
# CAD = 0 (afloramento rochoso)
# ---------------------------------------------------------------------------

P_ROCHA = np.array([200.0, 150, 120, 80, 30, 10, 0, 5, 40, 100, 160, 220])
ETP_ROCHA = np.full(12, 100.0)


def _confere_rocha(arm, etr, exc, defi, P, ETP):
    assert np.all(arm == 0)
    assert etr == pytest.approx(np.minimum(P, ETP))
    assert exc == pytest.approx(np.maximum(P - ETP, 0))
    assert defi == pytest.approx(np.maximum(ETP - P, 0))


def test_cad_zero_nas_tres_funcoes():
    bh = amp.balanco_hidrico_climatologico_grade(P_ROCHA, ETP_ROCHA, CAD=0.0)
    _confere_rocha(bh['ARM'], bh['ETR'], bh['EXC'], bh['DEF'], P_ROCHA, ETP_ROCHA)
    assert np.all(bh['NEG.ACUM'] == 0) and np.all(np.isfinite(bh['ALT']))

    df = amp.balanco_hidrico_cultura(pd.DataFrame({'Chuva': P_ROCHA, 'ETc': ETP_ROCHA, 'CAD': 0.0}))
    _confere_rocha(df['ARM'].to_numpy(), df['ETR'].to_numpy(), df['EXC'].to_numpy(),
                   df['DEF'].to_numpy(), P_ROCHA, ETP_ROCHA)

    P, ETP = np.tile(P_ROCHA, 5), np.tile(ETP_ROCHA, 5)
    sq = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD=0.0)
    _confere_rocha(sq['ARM'], sq['ETR'], sq['EXC'], sq['DEF'], P, ETP)
    assert np.all(sq['ARM_rel'] == 0)


def test_cad_negativa_continua_erro():
    with pytest.raises(ValueError):
        amp.balanco_hidrico_cultura(pd.DataFrame({'Chuva': [10.0], 'ETc': [5.0], 'CAD': [-1.0]}))
    with pytest.raises(ValueError):
        amp.balanco_hidrico_sequencial_grade(np.ones(24), np.ones(24), CAD=-1.0)
    # NaN continua significando "sem dado" (não é erro)
    bh = amp.balanco_hidrico_climatologico_grade(np.ones((12, 2)), np.ones((12, 2)), CAD=[np.nan, 50.0])
    assert np.all(np.isnan(bh['ARM'][:, 0])) and np.all(np.isnan(bh['ETR'][:, 0]))
    assert np.all(np.isfinite(bh['ARM'][:, 1]))


# ---------------------------------------------------------------------------
# Balanço hídrico sequencial (série histórica)
# ---------------------------------------------------------------------------

def _serie(n_meses, n_pixels, semente=0):
    """Série sintética com sazonalidade (verão chuvoso), mm/mês."""
    rng = np.random.default_rng(semente)
    mes = np.arange(n_meses) % 12
    sazonal = 1 + 0.9 * np.cos(2 * np.pi * mes / 12)
    P = rng.gamma(1.5, 1.0, (n_meses, n_pixels)) * (90 * sazonal)[:, None]
    ETP = (100 + 30 * np.cos(2 * np.pi * mes / 12))[:, None] * rng.uniform(0.8, 1.2, (n_meses, n_pixels))
    return P, ETP


def _confere_massa(bh, P, ETP, CAD, arm_inicial):
    assert np.all(bh['ARM'] <= CAD + 1e-9)
    assert np.all(bh['ETR'] <= ETP + 1e-9)
    assert np.all(bh['DEF'] >= -1e-9) and np.all(bh['EXC'] >= 0)
    assert np.abs(P - bh['ETR'] - bh['EXC'] - bh['ALT']).max() < 1e-9
    assert np.abs(ETP - bh['ETR'] - bh['DEF']).max() < 1e-9
    fechamento = P.sum(0) - (bh['ETR'].sum(0) + bh['EXC'].sum(0) + bh['ARM'][-1] - arm_inicial)
    assert np.abs(fechamento).max() < 1e-6


def test_sequencial_fecha_massa_com_cad_fixa():
    CAD = np.array([0.0, 25, 100, 600, 2500])
    P, ETP = _serie(760, CAD.size)
    bh = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD, arm_inicial=CAD)
    assert bh['ARM'].shape == (760, 5)
    _confere_massa(bh, P, ETP, CAD, CAD)
    # Com spin-up, o ARM inicial é interno, mas a soma das ALT fecha do mesmo jeito.
    bh = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD)
    assert np.all(bh['ARM'] <= CAD + 1e-9)
    assert np.abs(P.sum(0) - bh['ETR'].sum(0) - bh['EXC'].sum(0) - bh['ALT'].sum(0)).max() < 1e-6


def test_sequencial_fecha_massa_com_cad_variavel():
    P, ETP = _serie(760, 3, semente=1)
    calendario = np.array([96.0] * 6 + [36.0] * 3 + [96.0] * 3)        # jan–jun, jul–set, out–dez
    CAD = np.tile(calendario, 760 // 12 + 1)[:760, None]                # (T, 1): igual em todos os pixels
    bh = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD, arm_inicial=96.0)
    _confere_massa(bh, P, ETP, CAD, 96.0)
    assert bh['ARM_rel'] == pytest.approx(bh['ARM'] / CAD)
    # Em julho, quando a CAD cai de 96 para 36, o ARM nunca passa de 36.
    assert np.all(bh['ARM'][6::12] <= 36.0 + 1e-9)


def test_sequencial_serie_umida():
    CAD = np.array([25.0, 100.0, 600.0])
    P, ETP = np.full((48, 3), 200.0), np.full((48, 3), 100.0)
    bh = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD)
    assert bh['ARM'] == pytest.approx(np.broadcast_to(CAD, (48, 3)))
    assert bh['ETR'] == pytest.approx(100.0)
    assert bh['EXC'] == pytest.approx(100.0)
    assert bh['DEF'] == pytest.approx(0.0)
    assert bh['ARM_rel'] == pytest.approx(1.0)


def test_sequencial_secagem_exponencial():
    bh = amp.balanco_hidrico_sequencial_grade(np.zeros(8), np.full(8, 50.0), CAD=100.0, arm_inicial=100.0)
    t = np.arange(1, 9)
    assert bh['ARM'] == pytest.approx(100 * np.exp(-50 * t / 100))
    assert bh['ETR'] == pytest.approx(-bh['ALT'])


@pytest.mark.parametrize("P_normal,ETP_normal", [(P_UMIDO, ETP_UMIDO), (P_SEMIARIDO, ETP_SEMIARIDO)])
def test_sequencial_reproduz_a_normal_ciclica(P_normal, ETP_normal):
    CAD = np.array([25.0, 100.0, 300.0])
    P = np.repeat(np.tile(P_normal, 60)[:, None], 3, axis=1)
    ETP = np.repeat(np.tile(ETP_normal, 60)[:, None], 3, axis=1)
    sq = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD)
    bh = amp.balanco_hidrico_climatologico_grade(P[:12], ETP[:12], CAD, ciclico=True)
    for chave in ('ARM', 'ETR', 'DEF', 'EXC', 'ALT'):
        assert np.abs(sq[chave][-12:] - bh[chave]).max() < 0.1


def test_sequencial_invariante_ao_spinup():
    CAD = np.array([25.0, 100.0, 600.0, 25.0, 100.0, 600.0])
    P, ETP = _serie(240, 6, semente=3)
    P[:, 3:] *= 0.2                                     # metade dos pixels semiárida
    resultados = [amp.balanco_hidrico_sequencial_grade(P, ETP, CAD, arm_inicial=CAD),
                  amp.balanco_hidrico_sequencial_grade(P, ETP, CAD, arm_inicial=0.0),
                  amp.balanco_hidrico_sequencial_grade(P, ETP, CAD)]
    for chave in ('ARM', 'ETR', 'DEF', 'EXC'):
        for r in resultados[1:]:
            assert np.abs(r[chave][120:] - resultados[0][chave][120:]).max() < 0.1


def test_sequencial_cad_variavel_constante_igual_a_cad_fixa():
    CAD = np.array([[0.0, 50.0], [120.0, 400.0]])
    P, ETP = _serie(120, 4, semente=5)
    P, ETP = P.reshape(120, 2, 2), ETP.reshape(120, 2, 2)
    fixa = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD)
    variavel = amp.balanco_hidrico_sequencial_grade(P, ETP, np.broadcast_to(CAD, (120, 2, 2)))
    for chave in fixa:
        np.testing.assert_allclose(variavel[chave], fixa[chave], rtol=0, atol=1e-12)


@pytest.mark.parametrize("onde", ['P', 'ETP', 'CAD'])
def test_sequencial_nan_no_meio_nao_contamina(onde):
    CAD = np.array([60.0, 150.0])
    P, ETP = _serie(60, 2, semente=7)
    CAD_t = np.broadcast_to(CAD, P.shape).copy()
    k = 30
    {'P': P, 'ETP': ETP, 'CAD': CAD_t}[onde][k, 0] = np.nan
    bh = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD_t, arm_inicial=CAD)
    for chave in bh:
        assert np.isnan(bh[chave][k, 0])
        assert np.all(np.isfinite(bh[chave][k + 1:, 0]))
        assert np.all(np.isfinite(bh[chave][:, 1]))
    # O mês com falha é pulado: o ARM do mês anterior alimenta o seguinte.
    sem_k = amp.balanco_hidrico_sequencial_grade(np.delete(P[:, 0], k), np.delete(ETP[:, 0], k),
                                                 CAD[0], arm_inicial=CAD[0])
    for chave in ('ARM', 'ETR', 'DEF', 'EXC', 'ALT'):
        assert bh[chave][:k, 0] == pytest.approx(sem_k[chave][:k])
        assert bh[chave][k + 1:, 0] == pytest.approx(sem_k[chave][k:])


def test_sequencial_valida_entradas():
    with pytest.raises(ValueError):
        amp.balanco_hidrico_sequencial_grade(np.ones(24), np.ones(23))
    with pytest.raises(ValueError):
        amp.balanco_hidrico_sequencial_grade(np.ones((24, 3)), np.ones((24, 3)), CAD=np.ones(4))
    with pytest.raises(ValueError):
        amp.balanco_hidrico_sequencial_grade(np.ones(24), np.ones(24), arm_inicial=-1.0)
    with pytest.raises(ValueError):
        amp.balanco_hidrico_sequencial_grade(np.ones(24), np.ones(24), anos_spinup=1.5)


def test_sequencial_api_inglesa_igual():
    from agrometeorologiapy import en as agm
    P, ETP = _serie(36, 2)
    pt = amp.balanco_hidrico_sequencial_grade(P, ETP, CAD=80.0, anos_spinup=2)
    en = agm.sequential_water_balance_grid(P, ETP, AWC=80.0, spinup_years=2)
    for k_pt, k_en in [('ARM', 'STO'), ('ETR', 'ETa'), ('DEF', 'DEF'), ('EXC', 'SUR'),
                       ('ALT', 'dSTO'), ('ARM_rel', 'STO_rel')]:
        np.testing.assert_array_equal(pt[k_pt], en[k_en])
