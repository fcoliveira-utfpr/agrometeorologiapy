import numpy as np
import pandas as pd
import pytest

import agrometeorologiapy as amp
from agrometeorologiapy import en as agm

IDX = pd.date_range("2020-01-01", "2021-12-31")
ETO = pd.Series(5.0, index=IDX)


def clima(chuva=0.0, tmax=30.0, tmin=20.0):
    return pd.DataFrame({"Tmax": tmax, "Tmin": tmin, "P": chuva}, index=IDX)


def test_ciclo_e_kc():
    """15 °C·dia por dia: 1500 °C·dia em 100 dias; Kc nos patamares da FAO-56."""
    d = agm.simulate_season(clima(10.0), ETO, "2021-01-01")
    assert len(d) == 100 and d["GDD"].iloc[-1] == pytest.approx(1500)
    assert d["Kc"].iloc[0] == 0.30 and d["Kc"].iloc[60] == 1.20 and d["Kc"].iloc[-1] == pytest.approx(0.60)
    assert d["stage"].unique().tolist() == ["initial", "development", "mid-season", "late season"]
    assert (d["ETa"] == d["ETc"]).all()                     # sem estresse com chuva diária


def test_conservacao_de_agua():
    """P + I = ETa + DP + variação da água no perfil, com o perfil todo explorado desde o início."""
    rng = np.random.default_rng(1)
    df = clima(rng.gamma(0.3, 15, len(IDX)))
    for irrigar in (False, True):
        d = agm.simulate_season(df, ETO, "2021-01-01", water=0.6, irrigate=irrigar, root_depth=(1.0, 1.0))
        assert (d["Dr"] >= 0).all() and (d["Dr"] <= d["TAW"] + 1e-9).all()
        entrada, saida = (d["P"] + d["I"]).sum(), (d["ETa"] + d["DP"]).sum()
        assert entrada - saida == pytest.approx(0.4 * 130 - d["Dr"].iloc[-1], abs=1e-6)


def test_primeiro_dia_a_mao():
    """Solo seco e sem chuva: ETa = 0. Solo cheio: sem estresse no primeiro dia."""
    assert agm.simulate_season(clima(), ETO, "2021-01-01", water=0.0)["ETa"].sum() == pytest.approx(0, abs=1e-9)
    d = agm.simulate_season(clima(), ETO, "2021-01-01").iloc[0]
    zr = 0.15 + 0.85 * (15 / 1500) / 0.47
    assert d["ETc"] == 1.5 and d["Ks"] == 1 and d["TAW"] == pytest.approx(130 * zr)
    assert d["RAW"] == pytest.approx((0.55 + 0.04 * 3.5) * 130 * zr)


def test_irrigacao_evita_estresse():
    s = agm.season_summary(agm.simulate_season(clima(), ETO, "2021-01-01", irrigate=True))
    assert s["relative_yield"] == pytest.approx(1.0) and s["n_irrigations"] > 0 and s["I"] > 0


def test_safra_incompleta_e_falhas():
    frio = clima(5.0, tmax=9.0, tmin=2.0)
    assert agm.simulate_season(frio, ETO, "2021-01-01") is None
    assert agm.simulate_seasons(frio, ETO, (1, 1), [2021]) == {}
    parcial = agm.simulate_season(clima(5.0), ETO, "2021-12-01", partial=True)
    assert len(parcial) == 31 and np.isnan(agm.season_summary(parcial)["WRSI_mid"])
    for coluna in ("Tmax", "P"):
        df = clima(5.0)
        df.loc["2021-01-20", coluna] = np.nan
        with pytest.raises(ValueError, match="missing values"):
            agm.simulate_season(df, ETO, "2021-01-01")
    with pytest.raises(ValueError, match="sowing date"):
        agm.simulate_season(clima(), ETO, "2030-01-01")
    with pytest.raises(ValueError, match="between 0 and 1"):
        agm.simulate_season(clima(), ETO, "2021-01-01", water=80)


def test_agua_na_semeadura():
    assert agm.water_at_sowing(clima(10.0), ETO, "2020-12-31") == 1.0
    assert 0 <= agm.water_at_sowing(clima(), ETO, "2020-12-31") < 0.01
    um_dia = agm.water_at_sowing(clima(), ETO, "2020-01-02")          # 1 dia: 0,9 x 5 mm de 130
    assert um_dia == pytest.approx(1 - 4.5 / 130)


def test_api_em_portugues():
    df = clima(np.tile([0, 0, 0, 12.0], len(IDX))[:len(IDX)])
    pt = df.rename(columns={"P": "Chuva"})
    en, br = agm.simulate_season(df, ETO, "2021-01-01"), amp.simular_safra(pt, ETO, "2021-01-01")
    assert br.columns.tolist() == ["fase", "GD", "Kc", "ETc", "ETR", "Ks", "CAD", "AFD", "Dr",
                                   "Chuva", "Irrig", "DP"]
    assert np.array_equal(en["ETa"], br["ETR"]) and set(br["fase"]) == set(amp.safra.FASES.values())
    s, r = agm.season_summary(en, ky=1.1), amp.resumo_safra(br, ky=1.1)
    assert r["ISNA_media"] == s["WRSI_mid"] and r["produtividade_relativa"] == s["relative_yield"]
    assert br["fase"].iloc[0] == "inicial"                          # a entrada não é alterada
    fases = (0.15, 0.37, 0.81, 1.0)
    a = agm.simulate_seasons(df, ETO, (1, 1), [2021], crop={"TT": 1350, "stage_ends": fases})
    b = amp.simular_safras(pt, ETO, (1, 1), [2021], cultura={"CT": 1350, "fim_fases": fases})
    assert np.array_equal(a[2021]["ETa"], b[2021]["ETR"]) and b[2021]["fase"].iloc[0] == "inicial"
    assert amp.agua_na_semeadura(pt, ETO, "2021-01-01") == agm.water_at_sowing(df, ETO, "2021-01-01")


def test_produtividade_safra():
    """Sem estresse Yw = Yp; com seca, Yw = Yp vezes o produto de 1 - ky (1 - ETR/ETc) das fases."""
    df = clima(10.0).assign(Tmean=25.0, Rs=20.0)
    Yp, Yw = agm.season_yield(agm.simulate_season(df, ETO, "2021-01-01"), df, lat=-23)
    assert Yp == Yw
    dias = agm.simulate_season(clima(), ETO, "2021-01-01")
    Yp2, Yw2 = agm.season_yield(dias, df, lat=-23, ky=(0.4, 0.4, 1.5, 0.5))
    f = dias.groupby("stage")[["ETa", "ETc"]].sum()
    f = 1 - (1 - f["ETa"] / f["ETc"]) * pd.Series({"initial": 0.4, "development": 0.4, "mid-season": 1.5,
                                                    "late season": 0.5})
    assert Yp2 == pytest.approx(Yp) and Yw2 == pytest.approx(Yp * f.clip(lower=0).prod(), rel=1e-3)
    pt = df.rename(columns={"P": "Chuva", "Tmean": "Tmed", "Rs": "Qg"})
    assert amp.produtividade_safra(amp.simular_safra(pt, ETO, "2021-01-01"), pt, lat=-23) == (Yp, Yw)
