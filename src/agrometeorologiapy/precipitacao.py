"""Precipitação e seca: probabilidades, veranicos, SPI e SPEI.

API em português. A implementação está no núcleo em inglês,
`agrometeorologiapy.en.precipitation`; aqui ficam só os nomes, a tradução
dos parâmetros e a documentação em português.
"""

from ._i18n import rotulos, tradutor
from .en import precipitation as _en

CATEGORIAS_SECA = {
    "Extremely wet": "Extremamente úmido",
    "Very wet": "Muito úmido",
    "Moderately wet": "Moderadamente úmido",
    "Near normal": "Próximo ao normal",
    "Moderately dry": "Moderadamente seco",
    "Severely dry": "Severamente seco",
    "Extremely dry": "Extremamente seco",
}

_traduzir = tradutor(__name__)

__all__ = [
    "parametros_gama",
    "probabilidade_gama",
    "chuva_provavel",
    "probabilidade_excedencia",
    "veranicos",
    "spi",
    "spei",
    "categoria_seca",
]


parametros_gama = _traduzir(
    _en.gamma_parameters, "parametros_gama", {},
    colunas_saida={'alpha': 'alfa'},
    doc="""
    Parâmetros da distribuição gama mista dos totais de chuva (Thom, 1958):
    uma probabilidade `q` de total nulo mais uma distribuição gama dos
    totais não nulos, ajustada pela aproximação de Thom dos estimadores de
    máxima verossimilhança:

    A = ln(média) - média(ln x),  alfa = [1 + raiz(1 + 4A/3)] / (4A),
    beta = média / alfa

    Parâmetros
    ----------
    P : array_like
        Totais de chuva de um mesmo período (ex.: os totais de janeiro de
        cada ano, ou os de um decêndio), em mm. Aceita zeros; NaN é
        ignorado.

    Retorna
    -------
    dict
        'alfa' (forma, adimensional), 'beta' (escala, mm) e 'q'
        (probabilidade de chuva nula, 0-1). 'alfa' e 'beta' são NaN com
        menos de dois valores não nulos (ou com todos iguais).

    Exemplos
    --------
    >>> p = parametros_gama([0, 52, 80, 95, 110, 140, 160, 210, 250, 330])
    >>> round(p['alfa'], 3), round(p['beta'], 2), round(p['q'], 2)
    (3.561, 44.53, 0.1)
    """)


probabilidade_gama = _traduzir(
    _en.gamma_probability, "probabilidade_gama", {'alfa': 'alpha'},
    doc="""
    Probabilidade de chuva menor ou igual a `x` pela distribuição gama
    mista:

    F(x) = q + (1 - q) G(x; alfa, beta)

    em que G é a função de distribuição acumulada gama. A probabilidade de
    superar `x` é 1 - F(x).

    Parâmetros
    ----------
    x : float ou array_like
        Chuva, em mm.
    alfa, beta : float
        Forma e escala (mm) da distribuição gama (`parametros_gama`).
    q : float, opcional
        Probabilidade de chuva nula, 0-1. Padrão 0.

    Retorna
    -------
    F : float ou numpy.ndarray
        Probabilidade de não exceder `x`, 0-1.

    Exemplos
    --------
    >>> round(probabilidade_gama(100, alfa=2.0, beta=50.0), 4)
    0.594
    """)


chuva_provavel = _traduzir(
    _en.dependable_precipitation, "chuva_provavel",
    {'alfa': 'alpha', 'probabilidade': 'probability'},
    doc="""
    Chuva provável: o total igualado ou superado com uma dada
    probabilidade, pela distribuição gama mista. É o inverso de
    `probabilidade_gama` em F = 1 - probabilidade. Com probabilidade 0,75
    é a chuva esperada em 3 de cada 4 anos, valor usual no planejamento da
    irrigação e da semeadura.

    Parâmetros
    ----------
    alfa, beta : float
        Forma e escala (mm) da distribuição gama (`parametros_gama`).
    q : float, opcional
        Probabilidade de chuva nula, 0-1. Padrão 0.
    probabilidade : float ou array_like, opcional
        Probabilidade de ser igualada ou superada, 0-1. Padrão 0,75.

    Retorna
    -------
    P : float ou numpy.ndarray
        Chuva provável, em mm (0 quando a probabilidade não é maior que
        1 - q).

    Exemplos
    --------
    >>> round(chuva_provavel(alfa=2.0, beta=50.0, probabilidade=0.75), 1)
    48.1
    """)


probabilidade_excedencia = _traduzir(
    _en.exceedance_probability, "probabilidade_excedencia", {},
    doc="""
    Probabilidade empírica de cada valor ser igualado ou superado, pela
    posição de plotagem de Kimball (Weibull):

    P(X >= x_m) = m / (n + 1)

    em que m é a ordem do valor em ordem decrescente (1 = maior) e n o
    número de valores. Empates recebem a menor ordem do grupo.

    Parâmetros
    ----------
    P : array_like ou pandas.Series
        Totais de chuva, em mm (NaN é ignorado e continua NaN).

    Retorna
    -------
    probabilidade : numpy.ndarray ou pandas.Series
        Probabilidade de excedência de cada valor (0-1), na ordem original
        (uma Series mantém o índice).

    Exemplos
    --------
    >>> probabilidade_excedencia([100, 300, 200]).round(2).tolist()
    [0.75, 0.25, 0.5]
    """)


veranicos = _traduzir(
    _en.dry_spells, "veranicos",
    {'limiar': 'threshold', 'duracao_minima': 'min_length'},
    colunas_saida={'start': 'inicio', 'end': 'fim', 'length': 'duracao'},
    doc="""
    Veranicos: sequências de dias consecutivos com chuva abaixo de
    `limiar`.

    Parâmetros
    ----------
    P : array_like ou pandas.Series
        Chuva diária, em mm, em ordem cronológica. Dias sem dado (NaN)
        encerram o veranico e não contam como secos.
    limiar : float, opcional
        O dia é seco quando P < limiar, em mm. Padrão 1,0.
    duracao_minima : int, opcional
        Menor veranico retornado, em dias. Padrão 5 (sequências mais curtas
        raramente têm efeito agronômico; é comum agrupar os veranicos em
        classes como 5-7, 8-10, 11-15 e > 15 dias).

    Retorna
    -------
    veranicos : pandas.DataFrame
        Uma linha por veranico: 'inicio', 'fim' (primeiro e último dia
        seco: rótulos do índice de uma Series, ou posições de um array) e
        'duracao' (dias).

    Exemplos
    --------
    >>> P = [10, 0, 0, 0.5, 0, 0, 0, 12, 0, 0, 3]
    >>> veranicos(P, duracao_minima=3)
       inicio  fim  duracao
    0       1    6        6
    """)


spi = _traduzir(
    _en.spi, "spi", {'escala': 'scale', 'mes_inicial': 'start_month'},
    doc="""
    Índice de Precipitação Padronizada, SPI (McKee et al., 1993).

    A chuva é somada em `escala` meses; para cada mês do calendário,
    ajusta-se a distribuição gama mista (`parametros_gama`) aos totais de
    todos os anos, e a probabilidade acumulada de cada total é transformada
    na variável normal padrão. SPI < 0 é mais seco e SPI > 0 mais úmido que
    a mediana; ver `categoria_seca`.

    A gama é ajustada pela aproximação de Thom dos estimadores de máxima
    verossimilhança, como em McKee et al. (1993). O pacote R SPEI usa por
    padrão momentos ponderados por probabilidade, o que dá valores um pouco
    diferentes (em geral, alguns centésimos).

    Parâmetros
    ----------
    P : array_like ou pandas.Series
        Chuva mensal, em mm, em ordem cronológica. Uma Series com
        DatetimeIndex fornece os meses; caso contrário, eles vêm de
        `mes_inicial`. Idealmente, 30 anos ou mais.
    escala : int, opcional
        Período de acumulação, em meses (ex.: 1, 3, 6, 12). Padrão 3.
    mes_inicial : int, opcional
        Mês do calendário do primeiro valor (1-12), quando `P` não tem
        DatetimeIndex. Padrão 1.

    Retorna
    -------
    SPI : numpy.ndarray ou pandas.Series
        SPI de cada mês (adimensional); NaN nos primeiros escala - 1 meses e
        onde a distribuição não pode ser ajustada.

    Exemplos
    --------
    >>> import numpy as np
    >>> P = np.random.default_rng(1).gamma(2.0, 50.0, size=12 * 40)
    >>> indice = spi(P, escala=3)
    >>> int(np.isnan(indice).sum()), round(float(np.nanmean(indice)), 1)
    (2, 0.0)
    """)


spei = _traduzir(
    _en.spei, "spei", {'ETP': 'PET', 'escala': 'scale', 'mes_inicial': 'start_month'},
    doc="""
    Índice de Precipitação-Evapotranspiração Padronizado, SPEI
    (Vicente-Serrano et al., 2010).

    Como o SPI, mas sobre o balanço hídrico climático D = P - ETP, somado
    em `escala` meses. Para cada mês do calendário, ajusta-se uma
    distribuição log-logística de três parâmetros, e sua probabilidade
    acumulada é transformada na variável normal padrão. A distribuição é
    usada na forma logística generalizada de Hosking (1986), ajustada por
    momentos ponderados por probabilidade não viesados (Beguería et al.,
    2014), como no pacote R SPEI; essa forma ajusta também amostras com
    assimetria negativa:

    F(x) = 1 / (1 + exp(-y)),  y = -ln[1 - k (x - xi) / alfa] / k

    com posição xi, escala alfa e forma k obtidas dos momentos-L
    (k = -tau3).

    Parâmetros
    ----------
    P, ETP : array_like ou pandas.Series
        Chuva e evapotranspiração potencial (ou de referência) mensais, em
        mm, em ordem cronológica e de mesmo tamanho. Uma Series `P` com
        DatetimeIndex fornece os meses; caso contrário, eles vêm de
        `mes_inicial`.
    escala : int, opcional
        Período de acumulação, em meses. Padrão 3.
    mes_inicial : int, opcional
        Mês do calendário do primeiro valor (1-12), quando `P` não tem
        DatetimeIndex. Padrão 1.

    Retorna
    -------
    SPEI : numpy.ndarray ou pandas.Series
        SPEI de cada mês (adimensional); NaN nos primeiros escala - 1 meses
        e onde a distribuição não pode ser ajustada.

    Exemplos
    --------
    >>> import numpy as np
    >>> rng = np.random.default_rng(1)
    >>> P, ETP = rng.gamma(2.0, 50.0, size=480), rng.normal(90.0, 15.0, size=480)
    >>> indice = spei(P, ETP, escala=6)
    >>> int(np.isnan(indice).sum()), round(float(np.nanmean(indice)), 1)
    (5, 0.0)
    """)


categoria_seca = _traduzir(
    _en.drought_category, "categoria_seca", {'indice': 'index'},
    pos=rotulos(CATEGORIAS_SECA),
    doc="""
    Classe de um valor de SPI ou SPEI (McKee et al., 1993): 'Extremamente
    úmido' (>= 2), 'Muito úmido' (1,5 a 1,99), 'Moderadamente úmido' (1,0 a
    1,49), 'Próximo ao normal' (-0,99 a 0,99), 'Moderadamente seco' (-1,0 a
    -1,49), 'Severamente seco' (-1,5 a -1,99) e 'Extremamente seco'
    (<= -2). Como na tabela, o valor é antes arredondado a duas casas.

    Parâmetros
    ----------
    indice : float ou array_like
        Valor(es) de SPI ou SPEI.

    Retorna
    -------
    categoria : str ou numpy.ndarray de str
        Nome da classe ('' para NaN).

    Exemplos
    --------
    >>> categoria_seca(-1.7)
    'Severamente seco'
    >>> categoria_seca([2.1, 0.3, -1.0]).tolist()
    ['Extremamente úmido', 'Próximo ao normal', 'Moderadamente seco']
    """)
