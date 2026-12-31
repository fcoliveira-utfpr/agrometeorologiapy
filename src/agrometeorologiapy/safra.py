"""Safra simulada com o clima diário: fases pelo tempo térmico, Kc simples,
crescimento das raízes e balanço diário da depleção de água na zona
radicular (FAO-56), com irrigação opcional, e ISNA e produtividade relativa
da safra (FAO-33).

API em português. A implementação está no núcleo em inglês,
`agrometeorologiapy.en.crop_season`; aqui ficam só os nomes, a tradução
dos parâmetros, colunas e fases e a documentação em português.
"""

from ._i18n import tradutor
from .en import crop_season as _en

FASES = {'initial': 'inicial', 'development': 'desenvolvimento', 'mid-season': 'média',
         'late season': 'final'}

_PARAMETROS = {'semeadura': 'sowing', 'CT': 'TT', 'fim_fases': 'stage_ends', 'CAD_por_m': 'AWC_per_m',
               'prof_raiz': 'root_depth', 'agua': 'water', 'irrigar': 'irrigate', 'dias_max': 'max_days',
               'parcial': 'partial'}
_ENTRADA = {'Chuva': 'P'}
_SAIDA = {'stage': 'fase', 'GDD': 'GD', 'ETa': 'ETR', 'TAW': 'CAD', 'RAW': 'AFD', 'P': 'Chuva', 'I': 'Irrig'}
_RESUMO = {'days': 'dias', 'ETa': 'ETR', 'P': 'Chuva', 'I': 'Irrig', 'n_irrigations': 'n_irrigacoes',
           'WRSI': 'ISNA', 'WRSI_ini': 'ISNA_inicial', 'WRSI_mid': 'ISNA_media',
           'relative_yield': 'produtividade_relativa'}

_traduzir = tradutor(__name__)

__all__ = ["simular_safra", "simular_safras", "resumo_safra", "produtividade_safra", "agua_na_semeadura"]


def _fases_pt(dias, kwargs_en=None):
    return None if dias is None else dias.assign(fase=dias['fase'].map(FASES))


def _safras_pt(safras, kwargs_en):
    return {ano: _fases_pt(dias.rename(columns=_SAIDA)) for ano, dias in safras.items()}


def _fases_en(kwargs_en):
    dias, volta = kwargs_en['days'], {pt: en for en, pt in FASES.items()}
    kwargs_en['days'] = dias.assign(stage=dias['stage'].replace(volta))
    return kwargs_en


simular_safra = _traduzir(
    _en.simulate_season, "simular_safra", _PARAMETROS,
    colunas_entrada=_ENTRADA, colunas_saida=_SAIDA, pos=_fases_pt,
    doc="""
    Balanço hídrico diário de uma cultura, da semeadura à maturação (FAO-56).

    Os valores padrão descrevem milho para grãos em solo de média a alta
    capacidade de água.

    Parâmetros
    ----------
    df : pandas.DataFrame
        Clima diário com DatetimeIndex e as colunas Tmax, Tmin (°C) e
        Chuva (mm).
    eto : pandas.Series
        Evapotranspiração de referência diária (mm), com o mesmo índice.
    semeadura : str ou date
        Data de semeadura.
    CT, Tb : float, opcional
        Constante térmica da semeadura à maturação (°C·dia) e
        temperatura-base (°C).
    Tu : float, opcional
        Limite superior de temperatura dos graus-dia (°C). Padrão None.
    Kc : tupla, opcional
        Coeficientes de cultura inicial, médio e final.
    fim_fases : tupla, opcional
        Fração de CT acumulada ao fim de cada uma das quatro fases.
    CAD_por_m : float, opcional
        Capacidade de água disponível por metro de solo (mm/m).
    prof_raiz : tupla, opcional
        Profundidade das raízes na semeadura e a partir da fase média (m).
    p : float, opcional
        Fração da água disponível que pode ser consumida sem estresse com
        ETc = 5 mm/dia.
    agua : float, opcional
        Fração da água disponível no solo na semeadura (0 a 1).
    irrigar : bool, opcional
        Se True, repõe a zona radicular quando a depleção passa da AFD.
    dias_max : int, opcional
        Duração máxima considerada (dias).
    parcial : bool, opcional
        Se True, a safra que ainda não amadureceu é devolvida até o último
        dia disponível; se False (padrão), o resultado é None.

    Retorna
    -------
    dias : pandas.DataFrame ou None
        Uma linha por dia: fase, GD (acumulado, °C·dia), Kc, ETc, ETR, Ks,
        CAD (da zona radicular), AFD (água facilmente disponível), Dr
        (depleção da zona radicular), Chuva, Irrig e DP (percolação abaixo
        da profundidade máxima das raízes), em mm. None se a cultura não
        chega à maturação.

    Notas
    -----
    Não há escoamento superficial: toda a chuva entra no solo. O solo
    abaixo das raízes é um segundo reservatório, abastecido pela água que
    drena da zona radicular e explorado à medida que as raízes crescem.

    Exemplos
    --------
    >>> import pandas as pd
    >>> idx = pd.date_range("2021-01-01", periods=120)
    >>> df = pd.DataFrame({"Tmax": 30.0, "Tmin": 20.0, "Chuva": 0.0}, index=idx)
    >>> dias = simular_safra(df, pd.Series(5.0, index=idx), "2021-01-01")
    >>> len(dias), dias["fase"].iloc[0]
    (100, 'inicial')
    """)


simular_safras = _traduzir(
    _en.simulate_seasons, "simular_safras",
    {'semeadura': 'sowing', 'anos': 'years', 'cultura': 'crop', 'agua': 'water',
     'Kc_antes': 'Kc_before', 'irrigar': 'irrigate'},
    colunas_entrada={**_ENTRADA, **_PARAMETROS}, pos=_safras_pt,
    doc="""
    A mesma cultura e o mesmo dia de semeadura em vários anos (ver
    `simular_safra`).

    Parâmetros
    ----------
    df, eto
        Clima e evapotranspiração de referência diários, como em
        `simular_safra`.
    semeadura : tupla
        Mês e dia da semeadura, por exemplo ``(3, 1)`` para 1º de março.
    anos : iterável de int
        Anos de semeadura.
    cultura : dict, opcional
        Parâmetros de `simular_safra` diferentes do padrão, por exemplo
        ``{"CT": 1350, "Kc": (0.40, 1.15, 0.50)}``.
    agua : float, opcional
        Fração da água disponível na semeadura, igual em todos os anos. Se
        None (padrão), é estimada para cada ano com `agua_na_semeadura`.
    Kc_antes : float, opcional
        Kc da cobertura antes da semeadura, usado quando `agua` é None.
    irrigar : bool, opcional
        Como em `simular_safra`.

    Retorna
    -------
    safras : dict
        {ano: DataFrame de `simular_safra`}. Ficam de fora os anos em que a
        cultura não chega à maturação.
    """)


resumo_safra = _traduzir(
    _en.season_summary, "resumo_safra", {'dias': 'days'},
    colunas_entrada={pt: en for en, pt in _SAIDA.items()}, colunas_saida=_RESUMO, pre=_fases_en,
    doc="""
    Totais, índice de satisfação da necessidade de água (ISNA) e
    produtividade relativa de uma safra.

    Parâmetros
    ----------
    dias : pandas.DataFrame
        Resultado de `simular_safra`.
    ky : float, opcional
        Fator de resposta da produtividade para o ciclo todo (FAO-33).
        Padrão 1,25 (milho).

    Retorna
    -------
    dict
        dias, ETc, ETR, Chuva e Irrig (mm), n_irrigacoes, ISNA (ETR/ETc),
        ISNA_inicial e ISNA_media (fases inicial e média; NaN se a safra não
        chegou a elas) e produtividade_relativa, 1 - ky (1 - ETR/ETc), nunca
        menor que 0.
    """)


agua_na_semeadura = _traduzir(
    _en.water_at_sowing, "agua_na_semeadura",
    {'semeadura': 'sowing', 'Kc_antes': 'Kc_before', 'CAD': 'AWC'},
    colunas_entrada=_ENTRADA,
    doc="""
    Fração da água disponível no solo na data de semeadura.

    Faz um balanço diário dos 365 dias anteriores à semeadura, sob uma
    cobertura de Kc constante, a partir do solo cheio.

    Parâmetros
    ----------
    df : pandas.DataFrame
        Clima diário com DatetimeIndex e a coluna Chuva (mm). Uma série que
        começa menos de 365 dias antes da semeadura é usada desde o início.
    eto : pandas.Series
        Evapotranspiração de referência diária (mm), com o mesmo índice.
    semeadura : str ou date
        Data de semeadura.
    Kc_antes : float, opcional
        Kc médio da cobertura antes da semeadura (cerca de 0,9 depois de
        outra cultura; 0,3 em pousio ou solo nu).
    CAD : float, opcional
        Capacidade de água disponível do solo (mm).
    p : float, opcional
        Fração da CAD que pode ser consumida sem estresse.

    Retorna
    -------
    agua : float
        De 0 (seco) a 1 (capacidade de campo).
    """)


produtividade_safra = _traduzir(
    _en.season_yield, "produtividade_safra",
    {'dias': 'days', 'rota': 'pathway', 'IAF': 'LAI', 'Cc': 'HI', 'U': 'moisture'},
    colunas_entrada={**{pt: en for en, pt in _SAIDA.items()}, 'Tmed': 'Tmean', 'Qg': 'Rs'}, pre=_fases_en,
    doc="""
    Produtividade potencial e limitada pela água de uma safra simulada, pelo
    modelo da Zona Agroecológica da FAO.

    A potencial vem da temperatura e da radiação diárias entre a semeadura e
    a maturação (`produtividade_potencial`) e é reduzida pelo déficit hídrico
    de cada fase (`produtividade_atingivel`). Os valores padrão descrevem
    milho para grãos.

    Parâmetros
    ----------
    dias : pandas.DataFrame
        Resultado de `simular_safra`, até a maturação.
    df : pandas.DataFrame
        Clima diário com as colunas Tmed (°C) e Qg (MJ/m² dia).
    lat : float
        Latitude, em graus decimais (sul negativo).
    rota : str, opcional
        Rota fotossintética, 'C3' ou 'C4'.
    IAF, Cc, U : float, opcional
        Índice de área foliar máximo, índice de colheita e umidade do grão (%).
    ky : tupla, opcional
        Fatores de resposta da produtividade das quatro fases (FAO-33).

    Retorna
    -------
    Yp, Yw : float
        Produtividade potencial e limitada pela água, em kg/ha.
    """)
