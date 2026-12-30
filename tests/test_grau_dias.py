import datetime

import pandas as pd
import pytest

import agrometeorologiapy as amp

MESES = list(range(1, 13))
TMED = [24.7, 24.7, 23.4, 22.5, 18.9, 17.6, 17.6, 19.6, 21.4, 23.1, 23.9, 24.8]
TMIN = [20.4, 20.4, 18.6, 17.4, 13.9, 12.7, 12.0, 13.4, 15.5, 17.6, 18.5, 19.9]
TMAX = [29.7, 30.0, 29.3, 28.0, 24.9, 23.5, 23.8, 25.9, 26.9, 28.0, 28.9, 29.6]


def test_aplicacao_8_data_maturacao_fisiologica():
    dia_semeadura, mes_semeadura = 12, 11
    df = pd.DataFrame({
        'dia': [1] * dia_semeadura,
        'mes': MESES,
        'Tmed': TMED,
        'Tmax': TMAX,
        'Tmin': TMIN,
    })
    resultado = amp.data_maturacao_fisiologica(df, Tb=14, CT=1030,
                                                dia_semeadura=dia_semeadura,
                                                mes_semeadura=mes_semeadura,
                                                intervalo='M')
    assert resultado['data'].tolist() == [datetime.date(2023, 11, 12), datetime.date(2023, 12, 1),
                                          datetime.date(2024, 1, 1), datetime.date(2024, 2, 18)]
    assert resultado['GDA_ciclo'].tolist() == pytest.approx([178.2, 513.0, 844.7, 1037.3])
    assert resultado.columns.tolist() == ['Meses', 'data', 'Tmed', 'GDi', 'GDA_mes', 'GDA_ciclo']
    assert resultado['Meses'].tolist() == ['nov', 'dez', 'jan', 'fev']
    assert resultado['GDi'].tolist() == pytest.approx([9.9, 10.8, 10.7, 10.7])
    # nov: 18 dias após a semeadura; fev: só os 18 dias necessários para completar CT
    assert resultado['GDA_mes'].tolist() == pytest.approx([178.2, 334.8, 331.7, 192.6])


def test_aplicacao_9_data_semeadura():
    dia_maturacao, mes_maturacao = 22, 6
    df = pd.DataFrame({
        'dia': [1] * 12,
        'mes': MESES,
        'Tmed': TMED,
        'Tmax': TMAX,
        'Tmin': TMIN,
    })
    resultado = amp.data_semeadura(df, Tb=10, CT=800,
                                    dia_maturacao=dia_maturacao,
                                    mes_maturacao=mes_maturacao,
                                    intervalo='M')
    assert resultado['data'].tolist() == [datetime.date(2023, 6, 22), datetime.date(2023, 5, 1),
                                          datetime.date(2023, 4, 1)]
    assert resultado['GDA_ciclo'].tolist() == pytest.approx([167.2, 443.1, 805.6])
    assert resultado['Meses'].tolist() == ['jun', 'mai', 'abr']
    assert resultado['GDA_mes'].tolist() == pytest.approx([167.2, 275.9, 362.5])


def test_semeadura_e_maturacao_mensal_sao_inversas():
    df = pd.DataFrame({'dia': [1] * 12, 'mes': MESES, 'Tmed': TMED, 'Tmax': TMAX, 'Tmin': TMIN})
    sem = amp.data_semeadura(df, Tb=10, CT=800, dia_maturacao=22, mes_maturacao=6, intervalo='M')
    d = sem['data'].tolist()[-1]
    mat = amp.data_maturacao_fisiologica(df, Tb=10, CT=800, dia_semeadura=d.day,
                                          mes_semeadura=d.month, intervalo='M')
    assert mat['data'].tolist()[-1] == datetime.date(2023, 6, 22)


def test_maturacao_diaria_cruza_ano():
    datas = pd.date_range('2023-01-01', '2023-12-31')
    df = pd.DataFrame({'dia': datas.day, 'mes': datas.month,
                       'Tmed': 24.0, 'Tmax': 30.0, 'Tmin': 18.0})
    resultado = amp.data_maturacao_fisiologica(df, Tb=14, CT=100,
                                                dia_semeadura=25, mes_semeadura=12)
    # 10 °C·dia por dia -> 10 dias contando o dia da semeadura
    assert resultado['data'].tolist()[-1] == datetime.date(2024, 1, 3)
    assert resultado['GDA_ciclo'].tolist()[-1] == pytest.approx(100.0)


def test_maturacao_decendial():
    df = pd.DataFrame({'dia': [1, 11, 21] * 12,
                       'mes': [m for m in MESES for _ in range(3)],
                       'Tmed': 24.0, 'Tmax': 30.0, 'Tmin': 18.0})
    resultado = amp.data_maturacao_fisiologica(df, Tb=14, CT=250, dia_semeadura=1,
                                                mes_semeadura=3, intervalo='dec')
    # 100 + 100 + 50 -> 5º dia do 3º decêndio
    assert resultado['data'].tolist()[-1] == datetime.date(2023, 3, 25)
    assert resultado['GDA_ciclo'].tolist()[-1] == pytest.approx(250.0)


def test_dia_com_tmax_abaixo_da_base_nao_soma():
    # Tmax 5, Tmin 0 e Tb 10: a fórmula do triângulo daria 2,5 °C·dia
    datas = pd.date_range('2023-01-01', '2023-12-31')
    frio = datas.month <= 2
    df = pd.DataFrame({'dia': datas.day, 'mes': datas.month,
                       'Tmed': [2.5 if f else 20.0 for f in frio],
                       'Tmax': [5.0 if f else 25.0 for f in frio],
                       'Tmin': [0.0 if f else 15.0 for f in frio]})
    r = amp.data_maturacao_fisiologica(df, Tb=10, CT=100, dia_semeadura=20, mes_semeadura=2)
    assert r['GDi'].iloc[:9].eq(0).all()                # 20 a 28 de fevereiro
    assert r['data'].iloc[-1] == datetime.date(2023, 3, 10)
    s = amp.data_semeadura(df, Tb=10, CT=100, dia_maturacao=5, mes_maturacao=3)
    assert s['GDA_ciclo'].iloc[5:60].eq(50.0).all()     # janeiro e fevereiro não somam
