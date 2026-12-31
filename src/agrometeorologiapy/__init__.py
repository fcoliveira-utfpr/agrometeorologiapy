"""Fórmulas de Agrometeorologia em Python.

Funções para radiação solar, temperatura, umidade do ar, balanço de
energia, evapotranspiração (Thornthwaite, Camargo-Maluf, Hargreaves-Samani,
Priestley-Taylor, Penman-Monteith FAO-56), grau-dias, balanço hídrico
(climatológico, sequencial e de cultura), classificação climática (Köppen-Geiger,
Thornthwaite, Camargo e Holdridge), produtividade potencial e atingível
(Zona Agroecológica da FAO), precipitação e seca (probabilidades,
veranicos, SPI e SPEI), riscos agroclimáticos (geada, estresse térmico e
molhamento foliar) e avaliação de modelos (RMSE, d de Willmott, NSE, KGE).

As funções estão disponíveis com nomes em português (este nível) e em
inglês (`agrometeorologiapy.en`), sobre uma única implementação.
"""

from . import en
from ._trig import acosd, cosd, sind, tand
from .avaliacao_modelos import (
    avaliar_modelo,
    categoria_indice_confianca,
    d_willmott,
    indice_confianca,
    kge,
    mae,
    mbe,
    nse,
    r_pearson,
    rmse,
)
from .balanco_hidrico import (
    balanco_hidrico_climatologico,
    balanco_hidrico_climatologico_grade,
    balanco_hidrico_cultura,
    balanco_hidrico_sequencial_grade,
)
from .classificacao_climatica import (
    classificacao_camargo,
    classificacao_camargo_grade,
    classificacao_holdridge,
    classificacao_holdridge_grade,
    classificacao_koppen,
    classificacao_koppen_grade,
    classificacao_thornthwaite,
    classificacao_thornthwaite_grade,
)
from .dados_clima import (
    mapear_quantis,
    obter_nasa_power,
    obter_nasa_power_horario,
)
from .energia import boc_saldo, bol_saldo, saldo_radiacao
from .evapotranspiracao import (
    camargo_maluf_mensal,
    declive_pressao_vapor,
    eto_diaria,
    eto_penman_monteith_fao56,
    etp_hargreaves_samani,
    etp_priestley_taylor,
    thornthwaite_mensal,
    vento_2m,
)
from .grau_dias import data_maturacao_fisiologica, data_semeadura, graus_dia
from .precipitacao import (
    categoria_seca,
    chuva_provavel,
    parametros_gama,
    probabilidade_excedencia,
    probabilidade_gama,
    spei,
    spi,
    veranicos,
)
from .produtividade import (
    CIAF,
    CR,
    PPBp,
    cTc,
    cTn,
    produtividade_atingivel,
    produtividade_potencial,
)
from .radiacao import (
    Qg_angstrom,
    Qg_ceu_claro,
    Qg_hargreaves,
    angulo_horario,
    angulo_horario_nascer,
    angulo_zenital,
    azimute_solar,
    comprimento_sombra,
    declinacao_solar,
    fator_correcao_distancia,
    fotoperiodo,
    insolacao,
    irradiancia_extraterrestre,
    nda,
    relacao_n_N,
)
from .riscos import (
    dias_infeccao,
    categoria_itu,
    dias_estresse_calor,
    duracao_molhamento_foliar,
    graus_dia_estresse_calor,
    indice_temperatura_umidade,
    periodo_retorno,
    probabilidade_geada,
)
from .safra import (
    agua_na_semeadura,
    produtividade_safra,
    resumo_safra,
    simular_safra,
    simular_safras,
)
from .temperatura import temp_media_estacao_automatica, temp_media_extremos
from .umidade import (
    constante_psicrometrica,
    deficit_saturacao,
    ea_umidade,
    ea_umidade_extremos,
    es_tetens,
    patm_altitude,
    ponto_orvalho,
    umidade_absoluta,
    umidade_relativa,
    umidade_saturacao,
)

__version__ = "1.8.0"

__all__ = [
    "sind", "cosd", "tand", "acosd",
    "nda", "declinacao_solar", "angulo_horario", "angulo_zenital",
    "azimute_solar", "comprimento_sombra", "fotoperiodo",
    "angulo_horario_nascer", "fator_correcao_distancia",
    "irradiancia_extraterrestre", "insolacao", "Qg_angstrom", "relacao_n_N",
    "Qg_hargreaves", "Qg_ceu_claro",
    "temp_media_extremos", "temp_media_estacao_automatica",
    "es_tetens", "ea_umidade", "ea_umidade_extremos", "deficit_saturacao", "patm_altitude",
    "umidade_absoluta", "umidade_saturacao", "umidade_relativa",
    "ponto_orvalho", "constante_psicrometrica",
    "saldo_radiacao", "boc_saldo", "bol_saldo",
    "thornthwaite_mensal", "camargo_maluf_mensal", "etp_hargreaves_samani",
    "declive_pressao_vapor", "etp_priestley_taylor", "vento_2m",
    "eto_penman_monteith_fao56", "eto_diaria",
    "graus_dia", "data_maturacao_fisiologica", "data_semeadura",
    "balanco_hidrico_climatologico", "balanco_hidrico_climatologico_grade",
    "balanco_hidrico_cultura", "balanco_hidrico_sequencial_grade",
    "classificacao_koppen", "classificacao_koppen_grade",
    "classificacao_thornthwaite", "classificacao_thornthwaite_grade",
    "classificacao_camargo", "classificacao_camargo_grade",
    "classificacao_holdridge", "classificacao_holdridge_grade",
    "cTn", "cTc", "PPBp", "CIAF", "CR",
    "produtividade_potencial", "produtividade_atingivel",
    "simular_safra", "simular_safras", "resumo_safra", "produtividade_safra",
    "agua_na_semeadura",
    "obter_nasa_power", "obter_nasa_power_horario", "mapear_quantis",
    "parametros_gama", "probabilidade_gama", "chuva_provavel",
    "probabilidade_excedencia", "veranicos", "spi", "spei", "categoria_seca",
    "probabilidade_geada", "periodo_retorno", "dias_infeccao", "indice_temperatura_umidade",
    "categoria_itu", "dias_estresse_calor", "graus_dia_estresse_calor",
    "duracao_molhamento_foliar",
    "mbe", "mae", "rmse", "r_pearson", "d_willmott", "indice_confianca",
    "categoria_indice_confianca", "nse", "kge", "avaliar_modelo",
]
