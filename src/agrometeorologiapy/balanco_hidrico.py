"""Capítulo 11 — Balanço hídrico.

API em português. A implementação está no núcleo em inglês,
`agrometeorologiapy.en.water_balance`; aqui ficam só os nomes, a tradução
dos parâmetros e a documentação em português.
"""

from ._i18n import tradutor
from .en import water_balance as _en

_CHAVES_GRADE = {'P-PET': 'P-ETP', 'STO': 'ARM', 'APWL': 'NEG.ACUM', 'dSTO': 'ALT', 'ETa': 'ETR',
                 'SUR': 'EXC', 'STO_rel': 'ARM_rel'}
_ENTRADA_BHC = {'Meses': 'month', 'P (mm/mês)': 'P (mm/month)', 'ETP (mm/mês)': 'PET (mm/month)'}
_SAIDA_BHC = {'month': 'Meses', 'P (mm/month)': 'P (mm/mês)', 'PET (mm/month)': 'ETP (mm/mês)',
              'AWC': 'CAD',
              'P-PET': 'P-ETP', 'STO (mm/month)': 'ARM (mm/mês)', 'APWL (mm)': 'NEG.ACUM (mm)',
              'dSTO (mm/month)': 'ALT (mm/mês)', 'ETa (mm/month)': 'ETR (mm/mês)',
              'DEF (mm/month)': 'DEF (mm/mês)', 'SUR (mm/month)': 'EXC (mm/mês)'}
_ENTRADA_CULTURA = {'Chuva': 'P', 'CAD': 'AWC'}
_SAIDA_CULTURA = {'P': 'Chuva', 'AWC': 'CAD', 'STO': 'ARM', 'dSTO': 'ALT', 'ETa': 'ETR', 'SUR': 'EXC',
                  'WRSI': 'ISNA'}

_traduzir = tradutor(__name__)

__all__ = [
    "balanco_hidrico_climatologico_grade",
    "balanco_hidrico_climatologico",
    "balanco_hidrico_cultura",
    "balanco_hidrico_sequencial_grade",
]


balanco_hidrico_climatologico_grade = _traduzir(
    _en.climatic_water_balance_grid, "balanco_hidrico_climatologico_grade",
    {'ETP': 'PET', 'CAD': 'AWC', 'ciclico': 'cyclic'},
    colunas_saida=_CHAVES_GRADE,
    doc="""
    Balanço Hídrico Climatológico (BHC) de Thornthwaite & Mather (1955),
    vetorizado para muitos locais de uma vez (ex.: todos os pixels de um
    raster com a normal climatológica mensal).

    Parâmetros
    ----------
    P, ETP : array_like, formato (12, ...)
        Precipitação e evapotranspiração potencial mensais (mm/mês),
        janeiro a dezembro no primeiro eixo. As demais dimensões são livres
        (ex.: (12, linhas, colunas)).
    CAD : float ou array_like, opcional
        Capacidade de água disponível no solo (mm), >= 0. Escalar ou array
        com o formato das dimensões espaciais (broadcast). CAD = 0
        (afloramento rochoso) dá ARM = 0, ETR = min(P, ETP),
        EXC = max(P - ETP, 0) e DEF = max(ETP - P, 0). NaN = local sem
        dado. Padrão 100.0.
    ciclico : bool, opcional
        Se True (padrão), o armazenamento inicial é o de equilíbrio do ciclo
        anual: repete os 12 meses, usando o ARM de dezembro como ponto de
        partida de janeiro, até convergir. É o correto para uma normal
        climatológica, qualquer que seja o mês de início da estação seca.
        Se False, parte do solo cheio (ARM = CAD) antes de janeiro.
    tol : float, opcional
        Tolerância de convergência do ARM de dezembro (mm). Padrão 0.01.
    max_iter : int, opcional
        Número máximo de ciclos anuais. Padrão 100. Locais sem nenhum mês
        com P > ETP secam assintoticamente e podem não atingir `tol`; nesse
        caso o ARM já é desprezível (próximo de zero).

    Retorna
    -------
    dict de numpy.ndarray, formato (12, ...)
        'P-ETP', 'ARM', 'NEG.ACUM', 'ALT', 'ETR', 'DEF', 'EXC' (mm/mês;
        ARM e NEG.ACUM em mm). Um NaN em P, ETP ou CAD deixa aquele mês e
        os seguintes em NaN.

    Veja também
    -----------
    balanco_hidrico_sequencial_grade : o mesmo balanço sobre uma série
        mensal de qualquer comprimento (em vez da normal de 12 meses).

    Exemplos
    --------
    >>> import numpy as np
    >>> P = np.array([200, 190, 190, 120, 15, 5, 2, 5, 20, 100, 220, 230.0])
    >>> ETP = np.full(12, 110.0)
    >>> bh = balanco_hidrico_climatologico_grade(P, ETP, CAD=100.0)
    >>> bool(np.isclose(P.sum(), bh['ETR'].sum() + bh['EXC'].sum()))
    True
    """)


balanco_hidrico_climatologico = _traduzir(
    _en.climatic_water_balance, "balanco_hidrico_climatologico",
    {'CAD': 'AWC', 'ciclico': 'cyclic'},
    colunas_entrada=_ENTRADA_BHC,
    colunas_saida=_SAIDA_BHC,
    doc="""
    Calcula o Balanço Hídrico Climatológico (BHC), pelo método de
    Thornthwaite & Mather (1955), a partir de uma série de precipitação
    (P) e evapotranspiração potencial (ETP).

    Parâmetros
    ----------
    df : pandas.DataFrame
        12 linhas (janeiro a dezembro). Colunas obrigatórias: 'Meses',
        'P (mm/mês)', 'ETP (mm/mês)'.
    CAD : float, opcional
        Capacidade de água disponível no solo, em mm. Padrão 100.0.
    ciclico : bool, opcional
        Se True (padrão), usa o armazenamento de equilíbrio do ciclo anual
        (o ARM de dezembro alimenta janeiro). Se False, parte do solo cheio
        antes de janeiro. Veja `balanco_hidrico_climatologico_grade`.

    Retorna
    -------
    df_bh : pandas.DataFrame
        Cópia do df de entrada, acrescido das colunas:
        'CAD', 'P-ETP', 'ARM (mm/mês)', 'NEG.ACUM (mm)', 'ALT (mm/mês)',
        'ETR (mm/mês)', 'DEF (mm/mês)', 'EXC (mm/mês)'.
    """)


balanco_hidrico_cultura = _traduzir(
    _en.crop_water_balance, "balanco_hidrico_cultura", {},
    colunas_entrada=_ENTRADA_CULTURA,
    colunas_saida=_SAIDA_CULTURA,
    doc="""
    Calcula o Balanço Hídrico de Cultura (BHc), pelo método de
    Thornthwaite & Mather, a partir de um df já estruturado com Chuva,
    ETc e CAD por período.

    Independente da escala temporal (diária, decendial, mensal etc.) —
    o usuário é responsável por pré-calcular 'ETc' (= Kc x ETo, já
    considerando a fase fenológica da cultura) e 'CAD' (= z x DTA, já
    considerando o avanço da profundidade radicular) na escala desejada;
    esta função só executa a contabilidade hídrica período a período.

    O solo parte cheio (ARM = CAD do primeiro período), e o ALT do
    primeiro período é medido a partir desse armazenamento. Quando a CAD
    diminui de um período para o outro, o ARM acima da nova CAD sai da
    zona radicular como excedente (EXC); quando aumenta, o ARM é mantido
    (a camada nova entra seca). CAD = 0 (afloramento rochoso) dá ARM = 0,
    ETR = min(Chuva, ETc) e EXC = max(Chuva - ETc, 0). Em todo período,
    Chuva = ETR + EXC + ALT.

    Parâmetros
    ----------
    df : pandas.DataFrame
        Colunas obrigatórias: 'Chuva' (mm/período), 'ETc' (mm/período) e
        'CAD' (mm, >= 0, capacidade de água disponível no período), em
        ordem cronológica.

    Retorna
    -------
    df_bhc : pandas.DataFrame
        Cópia do df de entrada, acrescido de: 'P-ETc', 'ARM', 'ALT',
        'ETR', 'DEF', 'EXC', 'ISNA'.
    """)


balanco_hidrico_sequencial_grade = _traduzir(
    _en.sequential_water_balance_grid, "balanco_hidrico_sequencial_grade",
    {'ETP': 'PET', 'CAD': 'AWC', 'arm_inicial': 'sto_initial', 'anos_spinup': 'spinup_years'},
    colunas_saida=_CHAVES_GRADE,
    doc="""
    Balanço Hídrico Sequencial de Thornthwaite & Mather (1955) sobre uma
    série mensal de qualquer comprimento (ex.: 760 meses de uma série
    histórica), vetorizado para muitos locais de uma vez (laço só no
    tempo).

    Mesmas equações de `balanco_hidrico_climatologico_grade` (secagem
    exponencial), mas o armazenamento segue de um mês para o outro ao longo
    de toda a série, em vez de fechar um ciclo de 12 meses.

    Parâmetros
    ----------
    P, ETP : array_like, formato (T, ...)
        Precipitação e evapotranspiração potencial mensais (mm/mês), com o
        tempo no primeiro eixo; as demais dimensões são livres (ex.:
        (T, linhas, colunas) ou (T, pixels)).
    CAD : float ou array_like, opcional
        Capacidade de água disponível no solo (mm), >= 0. Fixa por local
        (escalar ou formato (...), com broadcast nas dimensões espaciais)
        ou variável no tempo (formato (T, ...), mesmo número de dimensões
        de P, com broadcast; ex.: calendário de culturas). Quando a CAD cai
        abaixo do ARM, o excesso sai da zona radicular como excedente
        (EXC); quando sobe, o ARM é mantido (a camada nova entra seca).
        CAD = 0 (afloramento rochoso): ARM = 0, ETR = min(P, ETP),
        EXC = max(P - ETP, 0), DEF = max(ETP - P, 0). Padrão 100.0.
    arm_inicial : float ou array_like, opcional
        Armazenamento antes do primeiro mês (mm), escalar ou formato (...).
        O que passar da CAD do primeiro mês sai como excedente nesse mês.
        Se None (padrão), faz um spin-up: partindo de ARM = CAD, repete os
        primeiros `anos_spinup` anos, cada rodada partindo do ARM final da
        anterior, até ele variar menos que `tol` em todos os locais.
    anos_spinup : int, opcional
        Anos (de 12 meses) repetidos no spin-up. Padrão 3. Se a série for
        mais curta, usa a série inteira; 0 parte de ARM = CAD.
    tol : float, opcional
        Tolerância de convergência do spin-up (mm). Padrão 0.1.
    max_iter : int, opcional
        Número máximo de repetições do spin-up. Padrão 100.

    Retorna
    -------
    dict de numpy.ndarray, formato (T, ...)
        'ARM' (mm, fim do mês), 'ETR', 'DEF', 'EXC', 'ALT' (mm/mês) e
        'ARM_rel' (ARM / CAD, de 0 a 1; 0 onde CAD = 0). Em cada mês,
        P = ETR + EXC + ALT e ETP = ETR + DEF.

    Notas
    -----
    Falhas: onde P, ETP ou CAD de um mês é NaN, todas as saídas daquele
    mês são NaN e o ARM do mês anterior é mantido para o seguinte, de modo
    que a série continua. Um local cujo ARM ainda não está definido (ex.:
    sem nenhum mês válido até então) parte do solo cheio no primeiro mês
    válido.

    Memória: as seis saídas ocupam 6 x 8 bytes por pixel e mês (cerca de
    3,6 GB para 1e5 pixels x 760 meses); processe rasters grandes em
    blocos de pixels.

    Exemplos
    --------
    >>> import numpy as np
    >>> P = np.zeros(3)
    >>> ETP = np.full(3, 50.0)
    >>> bh = balanco_hidrico_sequencial_grade(P, ETP, CAD=100.0, arm_inicial=100.0)
    >>> np.round(bh['ARM'], 2)
    array([60.65, 36.79, 22.31])
    """)
