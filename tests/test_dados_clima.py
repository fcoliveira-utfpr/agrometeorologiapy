"""NASA POWER e ETo diária. Nenhum teste usa a internet: a resposta é simulada."""

from datetime import date

import numpy as np
import pandas as pd
import pytest

import agrometeorologiapy as amp
from agrometeorologiapy import en as agm
from agrometeorologiapy.en import weather_data


@pytest.fixture
def power(monkeypatch, tmp_path):
    """Troca o serviço por uma resposta fixa, conta os pedidos e usa um cache temporário."""
    pedidos = []

    def resposta(url, query):
        pedidos.append(query)
        dias = pd.date_range(query["start"], query["end"]).strftime("%Y%m%d")
        valores = {p: {d: 10.0 + i for i, d in enumerate(dias)} for p in query["parameters"].split(",")}
        if "PRECTOTCORR" in valores:
            valores["PRECTOTCORR"][dias[1]] = -999.0
        return {"header": {"fill_value": -999.0}, "geometry": {"coordinates": [-54.8, -22.3, 427.65]},
                "properties": {"parameter": valores}}

    monkeypatch.setenv("AGROMETEOROLOGIAPY_CACHE", str(tmp_path))
    monkeypatch.setattr(weather_data, "_request", resposta)
    return pedidos


def test_tabela(power):
    df = agm.get_nasa_power(-22.27, -54.82, "2021-01-01", "2021-01-03")
    assert df.columns.tolist() == ["Tmean", "Tmax", "Tmin", "Tdew", "RH", "P", "u2", "Rs"]
    assert df.index[0] == pd.Timestamp("2021-01-01") and len(df) == 3
    assert np.isnan(df["P"].iloc[1]) and df.attrs["elevation"] == 427.65


def test_cache(power):
    args = (-22.27, -54.82, "2021-01-01", "2021-01-03")
    a, b = agm.get_nasa_power(*args), agm.get_nasa_power(*args)
    assert len(power) == 1
    pd.testing.assert_frame_equal(a, b)
    agm.get_nasa_power(*args, cache=False)
    agm.get_nasa_power(*args, variables=["P"])
    assert len(power) == 3


def test_copia_recente_e_renovada():
    """Uma cópia feita logo depois do último dia é trocada, porque a NASA revisa os valores."""
    assert weather_data._is_final("2022-01-01", date(2021, 1, 3))
    assert not weather_data._is_final("2021-01-10", date(2021, 1, 3))


def test_argumentos_invalidos(power):
    for args, kw in [((-95, 0, "2021-01-01", "2021-01-03"), {}),
                     ((0, 0, "2021-01-03", "2021-01-01"), {}),
                     ((0, 0, "2021-01-01", "2021-01-03"), {"variables": ["rain"]})]:
        with pytest.raises(ValueError):
            agm.get_nasa_power(*args, **kw)
    assert not power


def test_portugues(power):
    df = amp.obter_nasa_power(-22.27, -54.82, inicio="2021-01-01", fim="2021-01-03", variaveis=["Chuva", "Qg"])
    assert df.columns.tolist() == ["Chuva", "Qg"] and df.attrs["altitude"] == 427.65
    assert power[0]["parameters"] == "PRECTOTCORR,ALLSKY_SFC_SW_DWN"


def test_eto_diaria():
    """FAO-56, exemplo 18 (Uccle, 6 de julho): 3,9 mm/dia, com ea = 1,409 kPa."""
    df = pd.DataFrame({"Tmax": [21.5], "Tmin": [12.3], "Tdew": [agm.dewpoint_temperature(1.409)],
                       "u2": [2.078], "Rs": [22.07]}, index=pd.to_datetime(["2023-07-06"]))
    eto = agm.daily_eto(df, 50.8, 100)
    assert eto.iloc[0] == pytest.approx(3.88, abs=0.05) and eto.name == "ETo"
    pt = df.rename(columns={"Tdew": "To", "Rs": "Qg"})
    assert amp.eto_diaria(pt, lat=50.8, A=100).iloc[0] == eto.iloc[0]
    es = (agm.saturation_vapour_pressure(21.5) + agm.saturation_vapour_pressure(12.3)) / 2
    com_ur = df.drop(columns="Tdew").assign(RH=100 * 1.409 / es)
    assert agm.daily_eto(com_ur, 50.8, 100).iloc[0] == pytest.approx(eto.iloc[0])
    with pytest.raises(ValueError, match="Rs, Tdew"):
        agm.daily_eto(df[["Tmax", "Tmin", "u2"]], 50.8, 100)


def test_horario(monkeypatch, tmp_path):
    pedidos = []

    def resposta(url, query):
        pedidos.append((url, query))
        horas = pd.date_range(query["start"], periods=24, freq="60min").strftime("%Y%m%d%H")
        return {"header": {"fill_value": -999.0}, "geometry": {"coordinates": [-54.8, -22.3, 400.0]},
                "properties": {"parameter": {p: {h: 20.0 for h in horas} for p in query["parameters"].split(",")}}}

    monkeypatch.setenv("AGROMETEOROLOGIAPY_CACHE", str(tmp_path))
    monkeypatch.setattr(weather_data, "_request", resposta)
    h = agm.get_nasa_power_hourly(-22.27, -54.82, "2021-01-01", "2021-01-01")
    assert h.columns.tolist() == ["T", "RH"] and len(h) == 24 and h.index[5] == pd.Timestamp("2021-01-01 05:00")
    assert "hourly" in pedidos[0][0] and pedidos[0][1]["time-standard"] == "LST"
    pt = amp.obter_nasa_power_horario(-22.27, -54.82, "2021-01-01", "2021-01-01", variaveis=["UR", "Qg"])
    assert pt.columns.tolist() == ["UR", "Qg"] and pt.attrs["fonte"] == "NASA POWER, hourly, community AG"


def test_mapear_quantis():
    """Ajuste e correção só nos meses pedidos, sem extrapolar o período comum."""
    idx = pd.date_range("2020-01-01", "2021-12-31")
    grade = pd.Series(np.random.default_rng(1).normal(12, 5, len(idx)), index=idx)
    est = (grade - 3).loc["2021"]
    r = agm.quantile_map(grade, est, months=(6, 7))
    inverno = idx.month.isin((6, 7))
    assert (r[~inverno] == grade[~inverno]).all()
    assert np.allclose(r.loc["2021-06":"2021-07"], est.loc["2021-06":"2021-07"], atol=0.15)
    assert r[inverno].min() >= est.loc["2021-06":"2021-07"].min() - 1e-9
    pd.testing.assert_series_equal(r, amp.mapear_quantis(grade, est, meses=(6, 7)))
    with pytest.raises(ValueError):
        agm.quantile_map(grade.loc["2020"], est)


def test_dias_infeccao():
    """Uma noite úmida das 20 h às 5 h: um dia favorável com o dia do meio-dia ao meio-dia,
    dois dias de menos de 6 h quando a noite é cortada à meia-noite."""
    hora = pd.date_range("2021-01-01 12:00", periods=24, freq="60min")
    UR = pd.Series(np.where((hora.hour >= 19) | (hora.hour < 5), 95.0, 60.0), index=hora)
    T = pd.Series(22.0, index=hora)
    d = agm.infection_days(T, UR)
    assert d["LWD"].tolist() == [10] and d["favourable"].all() and d.index[0] == pd.Timestamp("2021-01-02")
    assert agm.infection_days(T, UR, start_hour=0)["LWD"].tolist() == [5, 5]
    assert not agm.infection_days(T + 10, UR)["favourable"].any()
    assert amp.dias_infeccao(T, UR).columns.tolist() == ["DPM", "T_molhado", "favoravel"]
