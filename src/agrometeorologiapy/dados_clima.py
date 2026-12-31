"""Dados climáticos obtidos de serviços da internet, prontos para as demais funções.

API em português. A implementação está no núcleo em inglês,
`agrometeorologiapy.en.weather_data`; aqui ficam só os nomes, a tradução
dos parâmetros e colunas e a documentação em português.
"""

from ._i18n import tradutor
from .en import weather_data as _en

_COLUNAS = {'Tmean': 'Tmed', 'Tdew': 'To', 'RH': 'UR', 'P': 'Chuva', 'Rs': 'Qg', 'Rso': 'Qg_cs',
            'Rl_down': 'OL_desc', 'Ra': 'Qo'}
_ATRIBUTOS = {'elevation': 'altitude', 'source': 'fonte', 'downloaded': 'baixado_em'}
_VARIAVEIS_EN = {pt: en for en, pt in _COLUNAS.items()}

_traduzir = tradutor(__name__)

__all__ = ["obter_nasa_power", "obter_nasa_power_horario", "mapear_quantis"]


def _variaveis(kwargs_en):
    if kwargs_en.get('variables') is not None:
        kwargs_en['variables'] = [_VARIAVEIS_EN.get(v, v) for v in kwargs_en['variables']]
    return kwargs_en


obter_nasa_power = _traduzir(
    _en.get_nasa_power, "obter_nasa_power",
    {'inicio': 'start', 'fim': 'end', 'variaveis': 'variables'},
    colunas_saida={**_COLUNAS, **_ATRIBUTOS}, pre=_variaveis,
    doc="""
    Dados climáticos diários de qualquer ponto do globo, do NASA POWER
    (comunidade AG).

    A primeira chamada precisa de internet; a resposta fica guardada no
    computador e as chamadas seguintes com os mesmos argumentos usam essa
    cópia.

    Parâmetros
    ----------
    lat, lon : float
        Latitude e longitude, em graus decimais (sul e oeste negativos).
    inicio, fim : str ou date
        Primeiro e último dia, por exemplo ``"1991-01-01"``.
    variaveis : lista de str, opcional
        Colunas desejadas, entre: Tmed, Tmax, Tmin, To (ponto de orvalho)
        (°C), UR (%), q (g/kg), Chuva (mm/dia), u2, u10 (m/s), Patm (kPa),
        Qg, Qg_cs (céu claro), OL_desc (onda longa descendente) e Qo
        (MJ/m² dia). Padrão: Tmed, Tmax, Tmin, To, UR, Chuva, u2 e Qg,
        suficientes para a evapotranspiração de referência.
    cache : bool, opcional
        Se False, baixa sempre. Padrão True. As cópias ficam em
        ``~/.cache/agrometeorologiapy`` ou na pasta da variável de ambiente
        ``AGROMETEOROLOGIAPY_CACHE``.

    Retorna
    -------
    df : pandas.DataFrame
        Uma linha por dia (DatetimeIndex ``date``); falhas são NaN.
        ``df.attrs`` traz ``lat``, ``lon``, ``altitude`` (m, média da célula
        da grade, não do ponto), ``fonte`` e ``baixado_em``.

    Notas
    -----
    Temperatura, umidade, vento e chuva vêm da reanálise MERRA-2
    (0,5° x 0,625°) e a radiação, do CERES (1°). Os valores descrevem a
    célula da grade, não um talhão. A NASA revisa os últimos meses da série.

    Exemplos
    --------
    >>> df = obter_nasa_power(-22.27, -54.82, "2021-01-01", "2021-12-31")  # doctest: +SKIP
    >>> round(df.attrs["altitude"])  # doctest: +SKIP
    428
    """)


obter_nasa_power_horario = _traduzir(
    _en.get_nasa_power_hourly, "obter_nasa_power_horario",
    {'inicio': 'start', 'fim': 'end', 'variaveis': 'variables'},
    colunas_saida={**_COLUNAS, **_ATRIBUTOS}, pre=_variaveis,
    doc="""
    Dados climáticos horários de qualquer ponto do globo, do NASA POWER
    (comunidade AG), em hora solar local.

    Funciona como `obter_nasa_power`, com a mesma cópia no computador. Dez
    anos de duas variáveis levam cerca de um minuto na primeira vez.

    Parâmetros
    ----------
    lat, lon : float
        Latitude e longitude, em graus decimais (sul e oeste negativos).
    inicio, fim : str ou date
        Primeiro e último dia; o serviço começa em 2001-01-01.
    variaveis : lista de str, opcional
        Colunas desejadas, entre: T, To (°C), UR (%), Chuva (mm/h), u2, u10
        (m/s), Patm (kPa) e Qg (MJ/m² h). Padrão: T e UR.
    cache : bool, opcional
        Se False, baixa sempre. Padrão True.

    Retorna
    -------
    df : pandas.DataFrame
        Uma linha por hora (DatetimeIndex ``time``, início da hora em hora
        solar local); falhas são NaN. ``df.attrs`` como em
        `obter_nasa_power`.
    """)


mapear_quantis = _traduzir(
    _en.quantile_map, "mapear_quantis",
    {'serie': 'series', 'referencia': 'reference', 'meses': 'months'},
    doc="""
    Mapeamento empírico de quantis de uma série diária de grade para uma
    estação.

    Cada valor de `serie` é trocado pelo valor de mesma probabilidade de não
    excedência em `referencia`, com os dias em que as duas existem.

    Parâmetros
    ----------
    serie : pandas.Series
        Série diária a corrigir (ex.: temperatura mínima da grade), com
        DatetimeIndex.
    referencia : pandas.Series
        Observações diárias da estação; pode cobrir um período menor.
    meses : iterável de int, opcional
        Meses ajustados e corrigidos em conjunto, por exemplo
        ``(5, 6, 7, 8, 9)``; os demais não mudam. Padrão None (ano todo).

    Retorna
    -------
    corrigida : pandas.Series
        Com o mesmo índice de `serie`.

    Notas
    -----
    Usa 101 quantis com interpolação linear. Valores fora da faixa do período
    comum recebem os extremos dela: a correção não extrapola.
    """)
