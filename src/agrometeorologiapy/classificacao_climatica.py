"""Classificação climática: Köppen-Geiger, Thornthwaite (1948), Camargo (1991)
mod. Maluf (2000) e zonas de vida de Holdridge.

API em português. A implementação está no núcleo em inglês,
`agrometeorologiapy.en.climate_classification`; aqui ficam só os nomes, a tradução
dos parâmetros e a documentação em português.
"""

from ._i18n import tradutor
from .en import climate_classification as _en

import numpy as np

from .en.climate_classification import _labels

# Códigos das classes (iguais nas duas APIs).
KOPPEN_CLASSES = _en.KOPPEN_CLASSES
TH_UMIDADE = _en.TH_MOISTURE
TH_SUBTIPO = _en.TH_SUBTYPE
TH_TERMICA = _en.TH_THERMAL
TH_CONCENTRACAO = _en.TH_CONCENTRATION
CAMARGO_TERMICA = _en.CAMARGO_THERMAL
CAMARGO_HIDRICA = _en.CAMARGO_MOISTURE
CAMARGO_ESTACAO_SECA = _en.CAMARGO_DRY_SEASON  # verão, outono, inverno, primavera
HOLDRIDGE_ZONAS_EN = _en.HOLDRIDGE_ZONES  # nomes originais (Holdridge, 1967)
FATOR_ETP_HOLDRIDGE = _en.HOLDRIDGE_PET_FACTOR  # mm/ano por °C de biotemperatura (Holdridge, 1967)
LINHA_POLAR_HOLDRIDGE = _en.HOLDRIDGE_POLAR_LINE  # °C de biotemperatura
LINHA_CRITICA_HOLDRIDGE = _en.HOLDRIDGE_CRITICAL_LINE  # linha de geada, 12 x raiz(2) = 16,97 °C

# Nomes em português.
TH_UMIDADE_NOMES = {1: "Superúmido", 2: "Úmido", 3: "Úmido", 4: "Úmido", 5: "Úmido",
                    6: "Subúmido", 7: "Subúmido seco", 8: "Semiárido", 9: "Árido"}
TH_TERMICA_NOMES = {1: "Megatérmico", 2: "Mesotérmico", 3: "Mesotérmico", 4: "Mesotérmico",
                    5: "Mesotérmico", 6: "Microtérmico", 7: "Microtérmico", 8: "Tundra",
                    9: "Gelo perpétuo"}
CAMARGO_TERMICA_NOMES = {1: 'Glacial', 2: 'Frio', 3: 'Frio moderado', 4: 'Temperado',
                         5: 'Subtemperado', 6: 'Subtropical', 7: 'Tropical', 8: 'Equatorial'}
CAMARGO_HIDRICA_NOMES = {1: 'Desértico', 2: 'Árido', 3: 'Seco', 4: 'Monçônico', 5: 'Subúmido',
                         6: 'Úmido', 7: 'Superúmido', 8: 'Extremamente úmido'}
HOLDRIDGE_ZONAS = {
    1: "Deserto polar",
    2: "Tundra seca subpolar", 3: "Tundra úmida subpolar", 4: "Tundra muito úmida subpolar",
    5: "Tundra pluvial subpolar",
    6: "Deserto boreal", 7: "Arbustal seco boreal", 8: "Floresta úmida boreal",
    9: "Floresta muito úmida boreal", 10: "Floresta pluvial boreal",
    11: "Deserto temperado frio", 12: "Arbustal desértico temperado frio",
    13: "Estepe temperada fria", 14: "Floresta úmida temperada fria",
    15: "Floresta muito úmida temperada fria", 16: "Floresta pluvial temperada fria",
    17: "Deserto temperado quente", 18: "Arbustal desértico temperado quente",
    19: "Estepe espinhosa temperada quente", 20: "Floresta seca temperada quente",
    21: "Floresta úmida temperada quente", 22: "Floresta muito úmida temperada quente",
    23: "Floresta pluvial temperada quente",
    24: "Deserto subtropical", 25: "Arbustal desértico subtropical",
    26: "Bosque espinhoso subtropical", 27: "Floresta seca subtropical",
    28: "Floresta úmida subtropical", 29: "Floresta muito úmida subtropical",
    30: "Floresta pluvial subtropical",
    31: "Deserto tropical", 32: "Arbustal desértico tropical", 33: "Bosque espinhoso tropical",
    34: "Floresta muito seca tropical", 35: "Floresta seca tropical", 36: "Floresta úmida tropical",
    37: "Floresta muito úmida tropical", 38: "Floresta pluvial tropical",
}

_CHAVES = {'class': 'classe', 'description': 'descricao', 'moisture': 'umidade', 'subtype': 'subtipo',
           'thermal': 'termica', 'concentration': 'concentracao', 'PET_annual': 'ETP_anual',
           'DEF_annual': 'DEF_anual', 'SUR_annual': 'EXC_anual', 'PET_summer_pct': 'ETP_verao_pct'}
_CHAVES_CAMARGO = {'class': 'classe', 'description': 'descricao', 'thermal': 'termica',
                   'moisture': 'hidrica', 'dry_season': 'estacao_seca', 'T_annual': 'T_anual',
                   'T_coldest': 'T_mes_frio', 'DEF_annual': 'DEF_anual', 'SUR_annual': 'EXC_anual'}
_CHAVES_HOLDRIDGE = {'class': 'classe_en', 'biotemperature': 'biotemperatura',
                     'thermal_biotemperature': 'biotemperatura_termica', 'P_annual': 'P_anual',
                     'PET_annual': 'ETP_anual', 'PET_ratio': 'razao_ETP', 'region': 'regiao',
                     'belt': 'faixa', 'sea_level_biotemperature': 'biotemperatura_nivel_mar',
                     'effective_biotemperature': 'biotemperatura_efetiva',
                     'corrected_sea_level_biotemperature': 'biotemperatura_nivel_mar_corrigida'}
_ETP_CAD = {'ETP': 'PET', 'CAD': 'AWC'}
_CAMARGO = {**_ETP_CAD, 'tabela_termica': 'thermal_table'}
_HOLDRIDGE = {'ETP': 'PET', 'limiar_correcao': 'correction_threshold', 'geada': 'frost',
              'altitude': 'elevation', 'regra_difusa': 'fuzzy', 'metodo_hexagono': 'hex_method',
              'regiao_por': 'region_by'}
_METODO_HEXAGONO = {'hex_method': {'faixas': 'bands', 'centroide': 'nearest_centroid'},
                    'region_by': {'corrigida': 'corrected', 'termica': 'thermal'}}
_TABELA_TERMICA = {'thermal_table': {'coerente': 'consistent'}}


def _descricao_thornthwaite(saida, kw):
    if saida['classe']:
        saida['descricao'] = (f"{TH_UMIDADE_NOMES[saida['umidade']]}, "
                              f"{TH_TERMICA_NOMES[saida['termica']].lower()}")
    return saida


def _descricao_camargo(saida, kw):
    if saida['classe']:
        saida['descricao'] = (f"{CAMARGO_TERMICA_NOMES[saida['termica']]} "
                              f"{CAMARGO_HIDRICA_NOMES[saida['hidrica']].lower()}")
    return saida


# Regiões latitudinais e faixas altitudinais: (masculino, feminino), para concordar com
# o tipo de vegetação ("Deserto alpino", "Floresta úmida alpina").
HOLDRIDGE_REGIOES = {1: "Polar", 2: "Subpolar", 3: "Boreal", 4: "Temperado frio",
                     5: "Temperado quente", 6: "Subtropical", 7: "Tropical"}
HOLDRIDGE_FAIXAS = {0: "basal", 1: "nival", 2: "alpino", 3: "subalpino", 4: "montano",
                    5: "montano baixo", 6: "premontano"}
_REGIAO_MF = {1: ("polar", "polar"), 2: ("subpolar", "subpolar"), 3: ("boreal", "boreal"),
              4: ("temperado frio", "temperada fria"), 5: ("temperado quente", "temperada quente"),
              6: ("subtropical", "subtropical"), 7: ("tropical", "tropical")}
_FAIXA_MF = {2: ("alpino", "alpina"), 3: ("subalpino", "subalpina"), 4: ("montano", "montana"),
             5: ("montano baixo", "montana baixa"), 6: ("premontano", "premontana")}
_FEMININOS = ("Floresta", "Estepe", "Tundra")


def _tipo_holdridge(zona):
    """Tipo de vegetação da zona (nome sem a região) e se é feminino."""
    nome = HOLDRIDGE_ZONAS[zona]
    regiao = _en._HOLDRIDGE_REGION_OF_ZONE[zona]
    for sufixo in _REGIAO_MF[regiao]:
        if nome.endswith(" " + sufixo):
            nome = nome[:-len(sufixo) - 1]
            break
    return nome, nome.startswith(_FEMININOS)


def _nome_holdridge(zona, regiao, faixa):
    if zona == 0:
        return ''
    if faixa == 0:
        return HOLDRIDGE_ZONAS[zona]
    if faixa == 1:
        return f"Nival {_REGIAO_MF[regiao][0]}"
    tipo, fem = _tipo_holdridge(zona)
    return f"{tipo} {_FAIXA_MF[faixa][fem]} {_REGIAO_MF[regiao][fem]}"


def _zona_holdridge(saida, kw):
    """Põe 'classe' (nome em português) antes de 'classe_en', como na API original."""
    zona = saida['id']
    regiao = saida.get('regiao')
    faixa = saida.get('faixa')
    if isinstance(zona, np.ndarray):
        if faixa is None:
            classe = _labels(zona, HOLDRIDGE_ZONAS).astype(str)
        else:
            classe = np.array([_nome_holdridge(z, r, f) for z, r, f in
                               zip(zona.ravel().tolist(), regiao.ravel().tolist(),
                                   faixa.ravel().tolist())], dtype=object)
            classe = classe.astype(str).reshape(zona.shape)
    elif faixa is None:
        classe = HOLDRIDGE_ZONAS.get(zona, '')
    else:
        classe = _nome_holdridge(zona, regiao, faixa)
    ordem = {'id': zona, 'classe': classe}
    ordem.update((k, v) for k, v in saida.items() if k != 'id')
    return ordem

_traduzir = tradutor(__name__)

__all__ = [
    "classificacao_koppen_grade",
    "classificacao_koppen",
    "classificacao_thornthwaite_grade",
    "classificacao_thornthwaite",
    "classificacao_camargo_grade",
    "classificacao_camargo",
    "classificacao_holdridge_grade",
    "classificacao_holdridge",
]


classificacao_koppen_grade = _traduzir(
    _en.koppen_classification_grid, "classificacao_koppen_grade", {},
    colunas_saida=_CHAVES,
    doc="""
    Classificação climática de Köppen-Geiger para muitos locais, pela
    metodologia de Alvares et al. (2013), com a sazonalidade f/s/w dos
    grupos C e D de Kottek et al. (2006).

    O verão é o semestre out-mar no hemisfério sul e abr-set no norte.

    No grupo A (mês mais frio >= 18 °C), os testes seguem esta ordem, com
    P_seco a chuva do mês mais seco e P_ano o total anual:

    - Af: P_seco >= 60 mm;
    - Am: P_seco < 60 mm e P_seco >= 100 - P_ano/25 (monção);
    - As ou Aw: P_seco < 60 mm e P_seco < 100 - P_ano/25. É As se o mês
      mais seco cai no verão (sol alto) e Aw se cai no inverno.

    Am e As/Aw são mutuamente exclusivos: o semestre da estação seca só é
    testado abaixo do limiar de monção, e um clima de monção nunca vira As.
    É a definição de Peel et al. (2007, Tabela 1), em que Am e Aw são os
    dois lados do limiar 100 - P_ano/25, com o As de Alvares et al. (2013)
    separado dentro do ramo Aw.

    Parâmetros
    ----------
    T : array_like, formato (12, ...)
        Temperatura média mensal do ar, em °C (janeiro a dezembro).
    P : array_like, formato (12, ...)
        Precipitação mensal, em mm/mês.
    lat : float ou array_like
        Latitude, em graus (negativa no hemisfério sul); escalar ou com o
        formato das dimensões espaciais.

    Retorna
    -------
    dict de numpy.ndarray
        'id' (1-31, ver KOPPEN_CLASSES; 0 = sem dado) e 'classe' (ex.: 'Cfa').

    Referências
    -----------
    Alvares, C. A.; Stape, J. L.; Sentelhas, P. C.; Gonçalves, J. L. M.;
    Sparovek, G. (2013). Köppen's climate classification map for Brazil.
    Meteorologische Zeitschrift, 22(6), 711-728.
    https://doi.org/10.1127/0941-2948/2013/0507

    Kottek, M.; Grieser, J.; Beck, C.; Rudolf, B.; Rubel, F. (2006). World
    map of the Köppen-Geiger climate classification updated.
    Meteorologische Zeitschrift, 15(3), 259-263.
    https://doi.org/10.1127/0941-2948/2006/0130

    Peel, M. C.; Finlayson, B. L.; McMahon, T. A. (2007). Updated world map
    of the Köppen-Geiger climate classification. Hydrology and Earth System
    Sciences, 11(5), 1633-1644. https://doi.org/10.5194/hess-11-1633-2007
    """)


classificacao_koppen = _traduzir(
    _en.koppen_classification, "classificacao_koppen", {},
    colunas_saida=_CHAVES,
    doc="""
    Classificação climática de Köppen-Geiger de um local (Alvares et al.,
    2013; Kottek et al., 2006; Peel et al., 2007). Ver
    `classificacao_koppen_grade`, que descreve a ordem dos testes do grupo
    A e traz as referências.

    Parâmetros
    ----------
    T : lista ou array de 12 valores
        Temperatura média mensal do ar (jan-dez), em °C.
    P : lista ou array de 12 valores
        Precipitação mensal (jan-dez), em mm/mês.
    lat : float
        Latitude, em graus (negativa no hemisfério sul).

    Retorna
    -------
    dict
        'id' (int) e 'classe' (str, ex.: 'Cfa').
    """)


classificacao_thornthwaite_grade = _traduzir(
    _en.thornthwaite_classification_grid, "classificacao_thornthwaite_grade", _ETP_CAD,
    colunas_saida=_CHAVES,
    doc="""
    Classificação climática de Thornthwaite (1948) para muitos locais, a
    partir do balanço hídrico climatológico de Thornthwaite & Mather (1955).

    Tabelas de Aparecido et al. (2016), com três correções pelo original de
    Thornthwaite (1948): limite B'3/B'2 em 855 mm (o artigo traz 885); nos
    climas secos, s2/w2 a partir de Ih >= 20 (o artigo traz 33,3) e excedente
    maior no verão = w, no inverno = s (o artigo traz invertido).

    Índices (%): Ih = 100 EXC/ETP, Ia = 100 DEF/ETP, Im = Ih - 0,6 Ia.
    Concentração estival: ETP do verão (1/3 dez + jan + fev + 2/3 mar, no
    hemisfério sul) em % da ETP anual.

    Parâmetros
    ----------
    P, ETP : array_like, formato (12, ...)
        Precipitação e evapotranspiração potencial mensais, em mm/mês.
    lat : float ou array_like
        Latitude, em graus (define o hemisfério para verão e inverno).
    CAD : float ou array_like, opcional
        Capacidade de água disponível no solo, em mm. Padrão 100.

    Retorna
    -------
    dict de numpy.ndarray
        'classe' (ex.: "B1rA'a'"), 'umidade', 'subtipo', 'termica',
        'concentracao' (códigos inteiros, 0 = sem dado), 'Ih', 'Ia', 'Im',
        'ETP_anual', 'DEF_anual', 'EXC_anual' (mm) e 'ETP_verao_pct'.
    """)


classificacao_thornthwaite = _traduzir(
    _en.thornthwaite_classification, "classificacao_thornthwaite", _ETP_CAD,
    colunas_saida=_CHAVES,
    pos=_descricao_thornthwaite,
    doc="""
    Classificação climática de Thornthwaite (1948) de um local. Ver
    `classificacao_thornthwaite_grade`.

    Parâmetros
    ----------
    P, ETP : lista ou array de 12 valores
        Precipitação e evapotranspiração potencial mensais (jan-dez), em mm/mês.
    lat : float
        Latitude, em graus (negativa no hemisfério sul).
    CAD : float, opcional
        Capacidade de água disponível no solo, em mm. Padrão 100.

    Retorna
    -------
    dict
        'classe' (ex.: "B1rA'a'"), 'descricao', códigos e índices (Ih, Ia, Im...).
    """)


classificacao_camargo_grade = _traduzir(
    _en.camargo_classification_grid, "classificacao_camargo_grade", _CAMARGO,
    valores=_TABELA_TERMICA,
    colunas_saida=_CHAVES_CAMARGO,
    doc="""
    Classificação climática de Camargo (1991) modificada por Maluf (2000)
    para muitos locais (Tabelas 6-8 de Aparecido et al., 2016).

    Classe térmica pela temperatura média anual (Ty) e do mês mais frio
    (Tcold); classe hídrica pela deficiência (DEF) e pelo excedente (EXC)
    anuais do balanço hídrico climatológico; letra da estação com maior
    deficiência (v, o, i, p) nas classes SE, MO, SB e UM.

    A Tabela 6 do artigo é ambígua para Tcold > 20 °C. Com
    `tabela_termica='coerente'` (padrão), Tcold só subdivide a faixa
    18 < Ty <= 22 (STE <= 13 < ST <= 20 < TR) e Ty > 25 é sempre EQ. Com
    'literal', Tcold > 20 °C leva a TR em qualquer caso (como no script do
    GEE do repositório climas_brasil), e a classe EQ praticamente não ocorre.

    A Tabela 7 não cobre 0 < DEF <= 150 mm com EXC = 0 nem DEF = 0 com
    EXC <= 200 mm; esses casos entram em SB (0 <= DEF <= 150 e 0 <= EXC <= 200).

    Parâmetros
    ----------
    T : array_like, formato (12, ...)
        Temperatura média mensal do ar, em °C.
    P, ETP : array_like, formato (12, ...)
        Precipitação e evapotranspiração potencial mensais, em mm/mês.
    lat : float ou array_like
        Latitude, em graus (define o hemisfério das estações).
    CAD : float ou array_like, opcional
        Capacidade de água disponível no solo, em mm. Padrão 100.
    tabela_termica : {'coerente', 'literal'}, opcional
        Leitura da Tabela 6 (ver acima). Padrão 'coerente'.

    Retorna
    -------
    dict de numpy.ndarray
        'classe' (ex.: 'ST-UMi'), 'termica', 'hidrica', 'estacao_seca'
        (códigos inteiros, 0 = sem dado/sem letra), 'T_anual', 'T_mes_frio',
        'DEF_anual' e 'EXC_anual'.
    """)


classificacao_camargo = _traduzir(
    _en.camargo_classification, "classificacao_camargo", _CAMARGO,
    valores=_TABELA_TERMICA,
    colunas_saida=_CHAVES_CAMARGO,
    pos=_descricao_camargo,
    doc="""
    Classificação climática de Camargo (1991) mod. Maluf (2000) de um local.
    Ver `classificacao_camargo_grade`.

    Parâmetros
    ----------
    T : lista ou array de 12 valores
        Temperatura média mensal do ar (jan-dez), em °C.
    P, ETP : lista ou array de 12 valores
        Precipitação e evapotranspiração potencial mensais, em mm/mês.
    lat : float
        Latitude, em graus (negativa no hemisfério sul).
    CAD : float, opcional
        Capacidade de água disponível no solo, em mm. Padrão 100.
    tabela_termica : {'coerente', 'literal'}, opcional
        Leitura da Tabela 6 de Aparecido et al. (2016). Padrão 'coerente'.

    Retorna
    -------
    dict
        'classe' (ex.: 'ST-UMi'), 'descricao', códigos e variáveis anuais.
    """)


classificacao_holdridge_grade = _traduzir(
    _en.holdridge_classification_grid, "classificacao_holdridge_grade", _HOLDRIDGE,
    colunas_saida=_CHAVES_HOLDRIDGE,
    pos=_zona_holdridge,
    valores=_METODO_HEXAGONO,
    doc="""
    Zonas de vida de Holdridge (38 zonas) para muitos locais: a fileira de
    hexágonos do diagrama de zonas de vida dada pela temperatura e, nela, o
    hexágono cujo centro fica mais perto do local no espaço logarítmico de
    precipitação anual e razão de evapotranspiração potencial (Holdridge,
    1967; Lugo et al., 1999). Com `altitude`, também a região latitudinal e
    a faixa altitudinal.

    Biotemperatura (BT): temperaturas mensais corrigidas pela latitude,
    t - 3|lat|/100 (t - 24)^2 nos meses com t > `limiar_correcao`
    (Holdridge, 1967); meses fora de 0-30 °C contam como 0 e a soma é
    dividida por 12. ETP = 58,93 x BT (mm/ano) e razão = ETP/P.

    Biotemperatura térmica (BTt), com `metodo_hexagono='faixas'` (padrão):
    média das temperaturas mensais limitadas a 0-30 °C (abaixo de 0 vale 0,
    acima de 30 vale 30), sem a correção por latitude. A BT0t é a mesma
    conta com as temperaturas mensais somadas de 6 °C por km de `altitude`
    (T0).

    Biotemperatura ao nível do mar corrigida (BT0c): a correção de Holdridge
    não é monotônica (depois do pico da parábola, uma baixada mais quente
    fica com BT menor); por isso a BT0c usa uma versão monotônica dela: com
    T0 > 24 °C, x = min(T0 - 24, 1/(0,06|lat|)) e f = 24 + x - 0,03|lat| x^2,
    que fica plana depois do pico; f é limitada a 0-30 °C e a BT0c é a média
    dos 12 valores. Com lat 0, BT0c = BT0t. A biotemperatura efetiva,
    BTef = BT0c - (BT0t - BTt), é só uma saída de diagnóstico (sem
    `altitude`, T0 = T).

    Com 'faixas', a BT0c decide a região, a BTt a faixa e a fileira de
    hexágonos, e a BT corrigida só entra na ETP e na razão ETP/P.

    Região (com ou sem `altitude`): fileira da BT0c (polar < 1,5, subpolar
    1,5-3, boreal 3-6, temperado frio 6-12, temperado quente ou subtropical
    12-24, tropical >= 24 °C). Com `regra_difusa` (padrão), a BT0c só leva a
    região a uma fileira mais quente (até a de 12-24 °C) quando chega a
    1,68, 3,36, 6,72 ou 13,44 °C (vértice inferior de cada fileira de
    hexágonos), para que uma altitude pequena não mude o nome; a regra
    difusa nunca deixa a região abaixo da fileira da BTt quando a BT0c
    chega a essa fileira. Temperado quente e subtropical dividem a fileira
    de 12-24 °C: subtropical se não há geada (`geada`) ou, sem esse dado, na
    linha crítica de temperatura, 12 x raiz(2) = 16,97 °C, ou acima dela
    (da BT0c para a região, da BTt para a faixa).

    Fileira de hexágonos e faixa altitudinal (Lugo et al., 1999), com
    'faixas': se a fileira da BTt é a da região ou uma mais quente, a faixa
    é basal e a fileira de hexágonos é a da região (ex.: Chaco, BTt 24,4 °C,
    mas região subtropical: basal subtropical). Fora disso, a fileira de
    hexágonos é a da BTt e a faixa é nival (< 1,5), alpina (< 3), subalpina
    (< 6), montana (< 12), montana baixa (< 16,97 ou com geada; a geada só
    acrescenta, nunca tira) ou premontana (< 24 °C, só na região tropical).
    Com `geada` informada, nas regiões temperada quente e subtropical a
    geada decide sozinha, e a BTt de 12-24 °C ali é basal. Na altitude 0 a faixa é
    sempre basal, e subir a altitude nunca dá uma faixa mais quente. A
    fileira 1 (polar) é deserto polar. Fora disso, a zona é o hexágono da
    fileira com a menor distância euclidiana entre (log2 P, log2 ETP/P) e o
    seu centro, que fica meia unidade de log2 acima dos limites inferiores
    do hexágono (ex.: floresta úmida tropical: P 2000-4000 mm, ETP/P
    0,5-1). Com `regiao_por='termica'`, a BT0t toma o lugar da BT0c (versão
    1.4.0).

    Com `metodo_hexagono='centroide'`, tudo fica como na versão 1.3.0: a BT
    corrigida decide a fileira, a zona é o hexágono mais próximo no espaço
    3D (log2 BT, log2 P, log2 ETP/P), que perto da borda entre fileiras pode
    ser de outra fileira que não a da BT, a BT0 é a BT corrigida ao nível do
    mar e o limite difuso do tropical é 26,89 °C.

    Parâmetros
    ----------
    T : array_like, formato (12, ...)
        Temperatura média mensal do ar, em °C.
    P : array_like, formato (12, ...)
        Precipitação mensal, em mm/mês.
    lat : float ou array_like
        Latitude, em graus (0 desliga a correção por latitude).
    ETP : array_like, formato (12, ...), opcional
        ETP mensal, em mm/mês (ex.: Penman-Monteith). Se None (padrão), usa
        a ETP de Holdridge: 58,93 x biotemperatura (mm/ano).
    limiar_correcao : float ou None, opcional
        Temperatura mensal (°C) acima da qual se aplica a correção por
        latitude. Padrão 24 (Holdridge, 1967). None aplica a todos os meses.
    geada : bool ou array_like de bool, opcional
        True onde ocorre geada (ex.: média de um ou mais dias de geada por
        ano, como em Lugo et al., 1999). Separa temperado quente (com geada)
        de subtropical (sem geada). Se None (padrão), usa a linha crítica de
        temperatura, 16,97 °C de biotemperatura (de BT0, para a região).
    altitude : float ou array_like, opcional
        Altitude, em m. Se informada, acrescenta a região latitudinal, a
        faixa altitudinal e a biotemperatura ao nível do mar, e 'classe'
        recebe o nome completo (ex.: 'Floresta úmida premontana tropical').
    regra_difusa : bool, opcional
        Regra "fuzzy" de Lugo et al. (1999) para a região. Padrão True.
    metodo_hexagono : {'faixas', 'centroide'}, opcional
        'faixas' (padrão): fileira de hexágonos, região e faixa pela
        biotemperatura térmica e hexágono na fileira por P e ETP/P, de modo
        que zona, região e faixa nunca se contradizem. 'centroide': como na
        versão 1.3.0 (para análise de sensibilidade e comparação com os
        mapas de Leemans e Elsen).
    regiao_por : {'corrigida', 'termica'}, opcional
        Com 'faixas': 'corrigida' (padrão) tira a região da BT0c;
        'termica' a tira da BT0t, sem a correção por latitude (versão
        1.4.0, para análise de sensibilidade).

    Retorna
    -------
    dict de numpy.ndarray
        'id' (1-38, ver HOLDRIDGE_ZONAS; 0 = sem dado), 'classe' (nome da
        zona em português), 'classe_en' (nome original em inglês),
        'biotemperatura' (°C), 'P_anual' e 'ETP_anual' (mm) e
        'razao_ETP' (ETP/P); com 'faixas', também 'biotemperatura_termica'
        (BTt, °C) e 'biotemperatura_efetiva' (BTef, °C, só diagnóstico). Com `altitude`,
        também 'regiao' (1-7, ver HOLDRIDGE_REGIOES), 'faixa' (0-6, ver
        HOLDRIDGE_FAIXAS; 0 = basal) e 'biotemperatura_nivel_mar' (BT0t com
        'faixas', BT0 corrigida com 'centroide'; °C) e, com 'faixas',
        'biotemperatura_nivel_mar_corrigida' (BT0c, °C).
    """)


classificacao_holdridge = _traduzir(
    _en.holdridge_classification, "classificacao_holdridge", _HOLDRIDGE,
    colunas_saida=_CHAVES_HOLDRIDGE,
    pos=_zona_holdridge,
    valores=_METODO_HEXAGONO,
    doc="""
    Zona de vida de Holdridge de um local. Ver `classificacao_holdridge_grade`.

    Parâmetros
    ----------
    T : lista ou array de 12 valores
        Temperatura média mensal do ar (jan-dez), em °C.
    P : lista ou array de 12 valores
        Precipitação mensal, em mm/mês.
    lat : float
        Latitude, em graus.
    ETP : lista ou array de 12 valores, opcional
        ETP mensal, em mm/mês. Se None, usa 58,93 x biotemperatura.
    limiar_correcao : float ou None, opcional
        Limiar (°C) da correção por latitude. Padrão 24.
    geada : bool, opcional
        True se o local tem geada (temperado quente), False se não tem
        (subtropical). Se None, usa a linha crítica de temperatura (16,97 °C).
    altitude : float, opcional
        Altitude, em m. Se informada, acrescenta 'regiao', 'faixa' e
        'biotemperatura_nivel_mar', e 'classe' recebe o nome completo.
    regra_difusa : bool, opcional
        Regra "fuzzy" de Lugo et al. (1999) para a região. Padrão True.
    metodo_hexagono : {'faixas', 'centroide'}, opcional
        'faixas' (padrão) ou 'centroide' (versão 1.3.0).
    regiao_por : {'corrigida', 'termica'}, opcional
        'corrigida' (padrão) ou 'termica' (versão 1.4.0), com 'faixas'.

    Retorna
    -------
    dict
        'id', 'classe' (nome da zona), 'classe_en', 'biotemperatura',
        'biotemperatura_termica' e 'biotemperatura_efetiva' (com 'faixas'),
        'P_anual', 'ETP_anual' e 'razao_ETP' (e, com `altitude`, 'regiao',
        'faixa', 'biotemperatura_nivel_mar' e, com 'faixas',
        'biotemperatura_nivel_mar_corrigida').

    Exemplos
    --------
    Exemplo de Lugo et al. (1999): BT = 5,95 °C a 17 m, onde BT0 = 6,05 °C.
    A regra difusa mantém o local na região boreal (faixa basal):

    >>> r = classificacao_holdridge([5.95] * 12, [500 / 12] * 12, 0, altitude=17)
    >>> r['classe'], r['faixa']
    ('Floresta úmida boreal', 0)
    >>> classificacao_holdridge([5.95] * 12, [500 / 12] * 12, 0, altitude=17,
    ...                         regra_difusa=False)['classe']
    'Floresta úmida subalpina temperada fria'
    """)
