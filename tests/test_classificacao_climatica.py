import numpy as np
import pytest

import agrometeorologiapy as amp
from agrometeorologiapy import classificacao_climatica as cc

# Normais ilustrativas (T em °C, P em mm/mês, jan-dez).
PONTA_GROSSA = ([21.6, 21.7, 20.8, 18.6, 15.7, 14.2, 13.9, 15.2, 16.3, 18.2, 19.6, 21.0],
                [180, 160, 130, 100, 110, 110, 95, 80, 140, 150, 130, 160], -25.1)
LONDRINA = ([24.7, 24.7, 23.4, 22.5, 18.9, 17.6, 17.6, 19.6, 21.4, 23.1, 23.9, 24.8],
            [210, 180, 140, 110, 110, 90, 60, 50, 120, 150, 160, 200], -23.3)
MANAUS = ([26.1, 26.0, 26.1, 26.2, 26.3, 26.4, 26.5, 27.1, 27.5, 27.4, 27.1, 26.6],
          [264, 295, 315, 300, 255, 114, 87, 58, 83, 126, 183, 217], -3.1)
PETROLINA = ([27.5, 27.2, 27.0, 26.5, 25.6, 24.6, 24.2, 24.9, 26.4, 27.8, 28.3, 28.0],
             [95, 90, 130, 80, 25, 12, 8, 3, 5, 12, 50, 80], -9.4)
LISBOA = ([11.6, 12.8, 14.8, 15.9, 18.3, 21.4, 23.2, 23.6, 22.2, 19.1, 15.1, 12.4],
          [99, 87, 57, 68, 55, 15, 5, 6, 33, 95, 114, 120], 38.7)

# Dados do BHC da Aplicação 10 (test_balanco_hidrico.py).
P_UMIDO = [203.4, 189.53, 196.27, 116.93, 14.03, 3.33, 1.3, 4.37, 18.03, 99.47, 223.73, 234.97]
ETP_UMIDO = [128.73, 106.29, 117.3, 109.26, 106.8, 102.03, 114.99, 134.52, 141.43, 149.15, 118.62, 119.96]


@pytest.mark.parametrize("local, esperado", [
    (PONTA_GROSSA, 'Cfb'), (LONDRINA, 'Cfa'), (MANAUS, 'Am'), (PETROLINA, 'BSh'), (LISBOA, 'Csa'),
])
def test_koppen(local, esperado):
    T, P, lat = local
    assert amp.classificacao_koppen(T, P, lat)['classe'] == esperado


def test_koppen_troca_estacoes_no_hemisferio_sul():
    # Mesmo regime de Lisboa, mas com a seca em out-mar (inverno no sul): Cwa.
    T, P, _ = LISBOA
    assert amp.classificacao_koppen(T, P, -38.7)['classe'] == 'Cwa'


def test_koppen_grupo_A_monção_antes_de_As_Aw():
    # Peel et al. (2007, Tab. 1) e Alvares et al. (2013): o semestre da seca só
    # é testado abaixo do limiar de monção (100 - P_ano/25).
    T = [27.0] * 12
    seca_inverno = [250, 250, 250, 200, 150, 100, 40, 60, 100, 150, 150, 100]  # P_ano 1800, limiar 28
    seca_verao = seca_inverno[6:] + seca_inverno[:6]                          # seca em jan
    assert amp.classificacao_koppen(T, seca_inverno, -5)['classe'] == 'Am'
    assert amp.classificacao_koppen(T, seca_verao, -5)['classe'] == 'Am'      # nunca As
    abaixo_inverno = [300, 300, 300, 200, 100, 20, 10, 15, 60, 150, 200, 300]
    abaixo_verao = abaixo_inverno[6:] + abaixo_inverno[:6]
    assert amp.classificacao_koppen(T, abaixo_inverno, -5)['classe'] == 'Aw'
    assert amp.classificacao_koppen(T, abaixo_verao, -5)['classe'] == 'As'


def test_koppen_grade_igual_ao_local_e_nan():
    locais = [PONTA_GROSSA, LONDRINA, MANAUS, PETROLINA, LISBOA]
    T = np.array([l[0] for l in locais], dtype=float).T
    P = np.array([l[1] for l in locais], dtype=float).T
    lat = np.array([l[2] for l in locais])
    T[5, 0] = np.nan
    saida = amp.classificacao_koppen_grade(T, P, lat)
    assert saida['classe'].tolist() == ['', 'Cfa', 'Am', 'BSh', 'Csa']
    assert saida['id'][0] == 0


def test_thornthwaite():
    # Ih = 25,2; Ia = 35,1; Im = 4,1 -> C2; Ia >= 33,3 com DEF no inverno -> w2;
    # ETP anual 1449 mm -> A'; ETP do verão = 24,4% -> a'.
    r = amp.classificacao_thornthwaite(P_UMIDO, ETP_UMIDO, lat=-23)
    assert r['classe'] == "C2w2A'a'"
    assert r['Im'] == pytest.approx(4.12, abs=0.01)
    assert r['ETP_verao_pct'] == pytest.approx(24.37, abs=0.01)


def test_thornthwaite_limite_855_mm():
    P = np.full(12, 200.0)
    for etp_anual, termica in [(860, "B'3"), (850, "B'2")]:
        r = amp.classificacao_thornthwaite(P, np.full(12, etp_anual / 12), lat=-23)
        assert r['classe'][2:5] == termica


def test_camargo():
    T, _, _ = LONDRINA
    r = amp.classificacao_camargo(T, P_UMIDO, ETP_UMIDO, lat=-23)
    # Ty = 21,9 e Tcold = 17,6 -> ST; DEF 509 e EXC 365 mm -> MO; seca no inverno -> i
    assert r['classe'] == 'ST-MOi'


def test_camargo_equatorial_coerente_x_literal():
    T, P, lat = MANAUS
    ETP = np.full(12, 130.0)
    assert amp.classificacao_camargo(T, P, ETP, lat)['classe'].startswith('EQ-')
    assert amp.classificacao_camargo(T, P, ETP, lat, tabela_termica='literal')['classe'].startswith('TR-')


def test_camargo_casos_fora_da_tabela_7_viram_subumido():
    T = np.full(12, 20.0)
    # DEF pequena e sem excedente
    P = np.array([100.0] * 6 + [85.0] * 6)
    r = amp.classificacao_camargo(T, P, np.full(12, 100.0), lat=-23)
    assert r['EXC_anual'] == pytest.approx(0.0, abs=1e-6)
    assert 0 < r['DEF_anual'] <= 150
    assert r['hidrica'] == 5
    # sem DEF e excedente pequeno
    r = amp.classificacao_camargo(T, np.full(12, 110.0), np.full(12, 100.0), lat=-23)
    assert r['DEF_anual'] == pytest.approx(0.0, abs=1e-6)
    assert r['classe'] == 'ST-SB'


def test_holdridge():
    r = amp.classificacao_holdridge(np.full(12, 26.0), np.full(12, 2000 / 12), lat=0)
    assert r['biotemperatura'] == pytest.approx(26.0)
    assert r['ETP_anual'] == pytest.approx(58.93 * 26)
    assert r['classe'] == 'Floresta úmida tropical'
    assert r['classe_en'] == 'Tropical moist forest'
    r = amp.classificacao_holdridge(np.full(12, 26.0), np.full(12, 1000 / 12), lat=0)
    assert r['classe'] == 'Floresta seca tropical'


def test_holdridge_correcao_por_latitude():
    # Com limiar 24 °C, só os meses acima de 24 são corrigidos: 28 - 0,6 * 16 = 18,4.
    T = np.array([28.0] * 6 + [20.0] * 6)
    r = amp.classificacao_holdridge(T, np.full(12, 100.0), lat=-20)
    assert r['biotemperatura'] == pytest.approx((18.4 * 6 + 20 * 6) / 12)
    r = amp.classificacao_holdridge(T, np.full(12, 100.0), lat=-20, limiar_correcao=None)
    assert r['biotemperatura'] == pytest.approx((18.4 * 6 + 10.4 * 6) / 12)



def test_holdridge_biotemperatura_meses_acima_de_30_contam_zero():
    # Holdridge (1967): meses fora de 0-30 °C contam como 0 (não são limitados a 30).
    T = np.array([32.0] * 3 + [26.0] * 9)
    r = amp.classificacao_holdridge(T, np.full(12, 100.0), lat=0)
    assert r['biotemperatura'] == pytest.approx(26.0 * 9 / 12)


def test_holdridge_centros_dos_hexagonos():
    # O centro de cada hexágono (meia unidade de log2 acima dos limites inferiores)
    # cai na própria zona.
    from agrometeorologiapy.en.climate_classification import _HOLDRIDGE_HEXAGONS
    for zona, (_, bt, p, _r) in _HOLDRIDGE_HEXAGONS.items():
        bt_c = min(bt * 2 ** 0.5, 27.0)  # BT acima de 30 vira 0; 27 °C segue na faixa tropical
        geada = (zona <= 23) if 17 <= zona <= 30 else None
        r = amp.classificacao_holdridge(np.full(12, bt_c), np.full(12, p * 2 ** 0.5 / 12),
                                        lat=0, geada=geada)
        assert r['id'] == zona, (zona, r['classe'])


def test_holdridge_precipitacao_e_linha_critica():
    # A chuva entra na distância: com a mesma ETP/P, mais BT e mais chuva mudam a zona.
    r = amp.classificacao_holdridge(np.full(12, 27.0), np.full(12, 9000 / 12), lat=0)
    assert r['classe_en'] == 'Tropical rain forest'
    # Linha crítica de temperatura: 12 x raiz(2) = 16,97 °C.
    r = amp.classificacao_holdridge(np.full(12, 16.5), np.full(12, 1400 / 12), lat=0)
    assert r['classe_en'] == 'Warm temperate moist forest'
    r = amp.classificacao_holdridge(np.full(12, 17.5), np.full(12, 1400 / 12), lat=0)
    assert r['classe_en'] == 'Subtropical moist forest'
    # Com dado de geada, a geada decide.
    r = amp.classificacao_holdridge(np.full(12, 17.5), np.full(12, 1400 / 12), lat=0, geada=True)
    assert r['classe_en'] == 'Warm temperate moist forest'
    assert amp.classificacao_holdridge(np.full(12, 1.0), np.full(12, 20.0), lat=80)['id'] == 1


def test_versao_local_rejeita_varios_locais():
    with pytest.raises(ValueError):
        amp.classificacao_koppen(np.zeros((12, 2)), np.zeros((12, 2)), -20)


def test_holdridge_faixas_altitudinais():
    # Perfil tropical (Lugo et al., 1999): BT0 = BT + 6 °C/km; região pela BT0 e faixa pela BT.
    perfil = [(0, 27.0, 'Floresta seca tropical', 7, 0),
              (1500, 18.0, 'Floresta úmida premontana tropical', 7, 6),
              (2800, 10.2, 'Floresta muito úmida montana tropical', 7, 4),
              (3800, 4.2, 'Floresta pluvial subalpina tropical', 7, 3),
              (4700, 1.0, 'Nival tropical', 7, 1)]
    for alt, bt, classe, regiao, faixa in perfil:
        r = amp.classificacao_holdridge(np.full(12, bt), np.full(12, 1500 / 12), lat=0,
                                        altitude=alt)
        assert (r['classe'], r['regiao'], r['faixa']) == (classe, regiao, faixa)
        assert r['biotemperatura_nivel_mar'] == pytest.approx(bt + 6.0 * alt / 1000)
    # BT0 = 24 °C: região tropical (BT0 >= 24, sem margem difusa).
    r = amp.classificacao_holdridge(np.full(12, 15.0), np.full(12, 100.0), lat=0, altitude=1500)
    assert r['classe'] == 'Floresta úmida montana baixa tropical'
    assert r['classe_en'] == 'Tropical lower montane moist forest'
    r = amp.classificacao_holdridge(np.full(12, 8.0), np.full(12, 150 / 12), lat=0, altitude=3000)
    assert r['classe'] == 'Arbustal desértico montano tropical'
    # Na 1.3.0 (centroide), o limite difuso do tropical era 26,89 °C.
    r = amp.classificacao_holdridge(np.full(12, 15.0), np.full(12, 100.0), lat=0, altitude=1500,
                                    metodo_hexagono='centroide')
    assert r['classe'] == 'Floresta úmida montana baixa subtropical'
    assert r['classe_en'] == 'Subtropical lower montane moist forest'
    r = amp.classificacao_holdridge(np.full(12, 8.0), np.full(12, 150 / 12), lat=0, altitude=3000,
                                    metodo_hexagono='centroide')
    assert r['classe'] == 'Arbustal desértico montano subtropical'


def test_holdridge_regra_difusa():
    # Exemplo de Lugo et al. (1999): BT = 5,95 °C a 17 m (BT0 = 6,05 °C).
    T, P = np.full(12, 5.95), np.full(12, 500 / 12)
    r = amp.classificacao_holdridge(T, P, lat=0, altitude=17)
    assert (r['classe'], r['regiao'], r['faixa']) == ('Floresta úmida boreal', 3, 0)
    r = amp.classificacao_holdridge(T, P, lat=0, altitude=17, regra_difusa=False)
    assert r['classe_en'] == 'Cool temperate subalpine moist forest'


def test_holdridge_grade_com_altitude():
    T = np.full((12, 3), 15.0)
    P = np.full((12, 3), 100.0)
    g = amp.classificacao_holdridge_grade(T, P, 0, altitude=np.array([0.0, 1500.0, np.nan]))
    assert g['classe'].tolist() == ['Floresta úmida temperada quente',
                                    'Floresta úmida montana baixa tropical', '']
    assert g['faixa'].tolist() == [0, 5, 0] and g['id'].tolist() == [21, 21, 0]
    g = amp.classificacao_holdridge_grade(T, P, 0, altitude=np.array([0.0, 1500.0, np.nan]),
                                          metodo_hexagono='centroide')
    assert g['classe'].tolist() == ['Floresta úmida temperada quente',
                                    'Floresta úmida montana baixa subtropical', '']
    # sem altitude, as chaves não mudam
    assert 'faixa' not in amp.classificacao_holdridge_grade(T, P, 0)


# Correções da especificação pós 1.3.0 (prova de conceito da Costa Rica).

def _holdridge_varredura(**kw):
    """Grade de climas constantes: T de -2 a 29 °C, P de 60 a 12000 mm, altitude 0-5000 m,
    latitudes 0, 10 e 25 graus."""
    t = np.linspace(-2, 29, 32)
    p = np.geomspace(60, 12000, 25)
    alt = np.array([0.0, 50.0, 400.0, 1000.0, 2000.0, 3500.0, 5000.0])
    lat = np.array([0.0, 10.0, 25.0])
    tt, pp, aa, ll = (x.ravel() for x in np.meshgrid(t, p, alt, lat, indexing='ij'))
    T = np.broadcast_to(tt, (12, tt.size))
    P = np.broadcast_to(pp / 12, (12, pp.size))
    return amp.classificacao_holdridge_grade(T, P, ll, altitude=aa, **kw)


def test_holdridge_metodo_padrao_e_valores():
    import inspect
    assert inspect.signature(amp.classificacao_holdridge).parameters['metodo_hexagono'].default \
        == 'faixas'
    with pytest.raises(ValueError):
        amp.classificacao_holdridge(np.full(12, 20.0), np.full(12, 100.0), 0,
                                    metodo_hexagono='hexagono')


def test_holdridge_lugo_inalterado():
    # Exemplo de Lugo et al. (1999): P = 500, BT = 5,95 a 17 m, nos dois métodos.
    T, P = np.full(12, 5.95), np.full(12, 500 / 12)
    for metodo in ('faixas', 'centroide'):
        r = amp.classificacao_holdridge(T, P, 0, altitude=17, metodo_hexagono=metodo)
        assert r['classe'] == 'Floresta úmida boreal'
        r = amp.classificacao_holdridge(T, P, 0, altitude=17, regra_difusa=False,
                                        metodo_hexagono=metodo)
        assert r['classe'] == 'Floresta úmida subalpina temperada fria'


def test_holdridge_tropical_de_baixada_e_premontano():
    P = np.full(12, 3500 / 12)
    # T = 27 °C, lat 10, 50 m: BT = 24,3 (com correção), BT0 = 27,3 (sem correção).
    r = amp.classificacao_holdridge(np.full(12, 27.0), P, 10, altitude=50)
    assert (r['regiao'], r['faixa'], r['id']) == (7, 0, 37)
    assert r['classe'] == 'Floresta muito úmida tropical'
    assert r['biotemperatura_nivel_mar'] == pytest.approx(27.3)
    # O mesmo clima a 1.000 m (T = 21 °C): região tropical, faixa premontana.
    r = amp.classificacao_holdridge(np.full(12, 21.0), P, 10, altitude=1000)
    assert (r['regiao'], r['faixa']) == (7, 6)
    assert r['classe'] == 'Floresta muito úmida premontana tropical'
    # Na 1.3.0 (centroide), BT0 com correção ficava em ~24 °C: nunca tropical pela BT0.
    r = amp.classificacao_holdridge(np.full(12, 21.0), P, 10, altitude=1000,
                                    metodo_hexagono='centroide')
    assert (r['regiao'], r['faixa']) == (6, 0)


def test_holdridge_hexagono_da_fileira_da_bt():
    # Terras baixas do Caribe (CR): BT ~24,4 °C e P 3.400 mm. O centroide 3D escolhe a
    # floresta muito úmida subtropical (29) em região tropical, basal; as faixas não.
    T, P = np.full(12, 24.5), np.full(12, 3400 / 12)
    r = amp.classificacao_holdridge(T, P, 10, altitude=49, metodo_hexagono='centroide')
    assert (r['id'], r['regiao'], r['faixa']) == (29, 7, 0)
    r = amp.classificacao_holdridge(T, P, 10, altitude=49)
    assert (r['id'], r['regiao'], r['faixa']) == (37, 7, 0)
    # Para qualquer entrada, a fileira do hexágono é a da biotemperatura térmica, sem
    # passar da fileira da região (trava do adendo 3).
    from agrometeorologiapy.en.climate_classification import (
        _HOLDRIDGE_REGION_OF_ZONE, _HOLDRIDGE_REGION_LIMITS, _holdridge_row)
    g = _holdridge_varredura()
    ok = g['id'] > 0
    btt = g['biotemperatura_termica'][ok]
    regiao = g['regiao'][ok]
    fileira_bt = _holdridge_row(btt, _HOLDRIDGE_REGION_LIMITS, btt < cc.LINHA_CRITICA_HOLDRIDGE)
    fileira_hex = np.array([_HOLDRIDGE_REGION_OF_ZONE[z] for z in g['id'][ok]])
    assert np.array_equal(fileira_hex, np.minimum(fileira_bt, regiao))
    # A faixa é basal exatamente quando a BTt chega à fileira da região; senão é a da BTt.
    assert np.array_equal(g['faixa'][ok] == 0, fileira_bt >= regiao)
    assert np.array_equal(g['faixa'][ok][fileira_bt < regiao], fileira_bt[fileira_bt < regiao])


def test_holdridge_nomes_unicos():
    # O mapeamento (id, região, faixa) -> nome é injetivo com as faixas.
    def nomes(g):
        pares = {}
        for z, r, f, c, c_en in zip(g['id'].tolist(), g['regiao'].tolist(),
                                    g['faixa'].tolist(), g['classe'].tolist(),
                                    g['classe_en'].tolist()):
            if z:
                pares[(z, r, f)] = (c, c_en)
        return pares
    pares = nomes(_holdridge_varredura())
    assert len(pares) > 100
    for i in (0, 1):
        assert len({v[i] for v in pares.values()}) == len(pares)
    # Com o centroide, códigos diferentes chegam a ter o mesmo nome.
    pares = nomes(_holdridge_varredura(metodo_hexagono='centroide'))
    assert len({v[0] for v in pares.values()}) < len(pares)


def test_holdridge_id_sem_altitude_preservado_no_centroide():
    # O id da 1.2.0 (sem altitude) continua igual com metodo_hexagono='centroide'.
    from agrometeorologiapy.en.climate_classification import (
        _HOLDRIDGE_CENTRES, _HOLDRIDGE_IDS, _holdridge_biotemperature)
    t = np.linspace(-2, 29, 32)
    p = np.geomspace(60, 12000, 25)
    tt, pp = (x.ravel() for x in np.meshgrid(t, p, indexing='ij'))
    T, P = np.broadcast_to(tt, (12, tt.size)), np.broadcast_to(pp / 12, (12, pp.size))
    g = amp.classificacao_holdridge_grade(T, P, 10, metodo_hexagono='centroide')
    # referência independente: centro mais próximo em 3D (como na 1.2.0)
    bt = _holdridge_biotemperature(T, 10, 24.0)
    ponto = np.stack([np.log2(np.maximum(bt, 1e-6)), np.log2(pp),
                      np.log2(np.maximum(58.93 * bt / pp, 1e-6))], -1)
    ref = _HOLDRIDGE_IDS[np.argmin(((ponto[:, None] - _HOLDRIDGE_CENTRES) ** 2).sum(-1), -1)]
    ref = np.where((ref >= 17) & (ref <= 23) & (bt >= cc.LINHA_CRITICA_HOLDRIDGE), ref + 7, ref)
    ref = np.where(bt < 1.5, 1, ref)
    assert np.array_equal(g['id'], ref)
    assert not np.array_equal(amp.classificacao_holdridge_grade(T, P, 10)['id'], ref)


# Adendo 1: uma só biotemperatura térmica (BTt) para região, faixa e fileira do hexágono.

def test_holdridge_biotemperatura_termica():
    # Média das temperaturas limitadas a 0-30 °C, sem correção por latitude; a BT corrigida
    # continua sendo 'biotemperatura' e entra na ETP.
    T = np.array([-4.0, 10.0, 20.0, 26.0, 32.0, 35.0] * 2)
    r = amp.classificacao_holdridge(T, np.full(12, 100.0), 20, altitude=0)
    assert r['biotemperatura_termica'] == pytest.approx((0 + 10 + 20 + 26 + 30 + 30) / 6)
    assert r['biotemperatura'] < r['biotemperatura_termica']
    assert r['ETP_anual'] == pytest.approx(58.93 * r['biotemperatura'])
    assert r['biotemperatura_nivel_mar'] == pytest.approx(r['biotemperatura_termica'])
    assert 'biotemperatura_termica' not in amp.classificacao_holdridge(
        T, np.full(12, 100.0), 20, metodo_hexagono='centroide')


def test_holdridge_altitude_zero_sempre_basal():
    P = np.full(12, 2500 / 12)
    verao_32 = np.array([32.0, 32, 30, 26, 22, 18, 16, 18, 22, 26, 30, 32])  # lat 30°
    for lat, T in [(20, np.full(12, 26.0)), (10, np.full(12, 28.0)), (30, verao_32)]:
        r = amp.classificacao_holdridge(T, P, lat, altitude=0)
        assert r['faixa'] == 0, (lat, r['classe'])
    # E para qualquer T e latitude, com e sem regra difusa e com ou sem geada.
    t = np.linspace(-5, 35, 81)
    T = np.broadcast_to(t, (12, t.size))
    for lat in (0, 10, 20, 30, 45):
        for kw in ({}, {'regra_difusa': False}, {'geada': True}, {'geada': False}):
            g = amp.classificacao_holdridge_grade(T, np.full((12, t.size), 100.0), lat,
                                                  altitude=0, **kw)
            assert np.all(g['faixa'] == 0), (lat, kw)


def test_holdridge_monotonia_com_altitude():
    # Mesmo clima ao nível do mar; subir a altitude nunca leva a uma faixa mais quente,
    # e a região não muda.
    alt = np.linspace(0, 6000, 61)
    for t0 in (8.0, 15.0, 20.5, 25.0, 27.5, 31.0):
        for lat in (0, 10, 20, 30):
            sazonal = t0 + 3 * np.cos(np.linspace(0, 2 * np.pi, 12, endpoint=False))
            T = sazonal[:, None] - 6.0 * alt / 1000
            g = amp.classificacao_holdridge_grade(T, np.full((12, alt.size), 150.0), lat,
                                                  altitude=alt)
            fileira = np.where(g['faixa'] == 0, g['regiao'], g['faixa'])
            assert np.all(np.diff(fileira.astype(int)) <= 0), (t0, lat, fileira)
            assert np.all(g['regiao'] == g['regiao'][0]), (t0, lat)


def test_holdridge_26_graus_a_1000_m():
    # T0 = 32 °C acima de 30 vale 30 (e não 0): região tropical; BTt = 26: faixa basal.
    r = amp.classificacao_holdridge(np.full(12, 26.0), np.full(12, 1500 / 12), 0, altitude=1000)
    assert r['biotemperatura_nivel_mar'] == pytest.approx(30.0)
    assert r['biotemperatura_termica'] == pytest.approx(26.0)
    assert (r['regiao'], r['faixa']) == (7, 0)


def test_holdridge_yucatan():
    # Yucatán típico: lat 20°, T 24-29 °C, 0 m, P 1.100 mm.
    T = np.array([24.0, 25, 26, 27, 28, 29, 29, 28, 28, 27, 26, 24])
    r = amp.classificacao_holdridge(T, np.full(12, 1100 / 12), 20, altitude=0)
    assert (r['regiao'], r['faixa']) == (7, 0)
    assert 31 <= r['id'] <= 38, r['classe']
    assert r['classe'].endswith('tropical')


# Adendo 2: região pela BT0 com correção de latitude monotônica (BT0c) e faixa pela BTef.

# Adendo 3: faixa pela BTt (não pela BTef), com a trava na fileira da região.
@pytest.mark.parametrize('caso, T, lat, alt, bt0c, btt, regiao, faixa', [
    ('A', 27.0, 0, 0, 27.00, 27.00, 7, 0),
    ('B', 28.0, 10, 0, 24.83, 28.00, 7, 0),
    ('C', [29, 28, 27, 24, 21, 19, 19, 21, 23, 26, 27, 29], -23, 0, 22.76, 24.42, 6, 0),
    ('D', 15.0, 5, 2000, 25.65, 15.00, 7, 5),
    ('E', 27.0, 9.5, 0, 24.88, 27.00, 7, 0),
    ('F', 25.2, 9.5, 300, 24.88, 25.20, 7, 0),
    ('G', 22.0, 9.5, 800, 24.88, 22.00, 7, 6),
])
def test_holdridge_adendo3_aceitacao(caso, T, lat, alt, bt0c, btt, regiao, faixa):
    T = np.broadcast_to(np.asarray(T, dtype=float), (12,))
    r = amp.classificacao_holdridge(T, np.full(12, 2000 / 12), lat, altitude=alt)
    assert r['biotemperatura_nivel_mar_corrigida'] == pytest.approx(bt0c, abs=0.005), caso
    assert r['biotemperatura_termica'] == pytest.approx(btt, abs=0.005), caso
    assert (r['regiao'], r['faixa']) == (regiao, faixa), caso
    # A fileira do hexágono é a da região quando a faixa é basal.
    if faixa == 0:
        assert cc._en._HOLDRIDGE_REGION_OF_ZONE[r['id']] == regiao, caso


def test_holdridge_adendo3_chaco_basal_subtropical():
    # BTt 24,4 (fileira tropical), região subtropical pela BT0c: basal, hexágono subtropical.
    C = np.array([29.0, 28, 27, 24, 21, 19, 19, 21, 23, 26, 27, 29])
    r = amp.classificacao_holdridge(C, np.full(12, 1200 / 12), -23, altitude=0)
    assert (r['regiao'], r['faixa']) == (6, 0)
    assert 24 <= r['id'] <= 30 and r['classe'].endswith('subtropical')
    r = amp.classificacao_holdridge(C, np.full(12, 1200 / 12), -23, altitude=0, geada=True)
    assert (r['regiao'], r['faixa']) == (5, 0) and 17 <= r['id'] <= 23
    # Sem altitude, a mesma trava vale para a zona.
    assert amp.classificacao_holdridge(C, np.full(12, 1200 / 12), -23)['id'] == \
        amp.classificacao_holdridge(C, np.full(12, 1200 / 12), -23, altitude=0)['id']


def test_holdridge_adendo3_paridade_tropical_com_1_4_0():
    # Onde a região é tropical na 1.5.1 e na 1.4.0 (regiao_por='termica'), faixa e zona
    # são idênticas.
    g = _holdridge_varredura()
    g14 = _holdridge_varredura(regiao_por='termica')
    trop = (g['regiao'] == 7) & (g14['regiao'] == 7)
    assert trop.sum() > 1000
    for k in ('faixa', 'id', 'classe'):
        assert np.array_equal(g[k][trop], g14[k][trop]), k


def test_holdridge_adendo2_geada_e_crua():
    T = np.array([29.0, 28, 27, 24, 21, 19, 19, 21, 23, 26, 27, 29])
    r = amp.classificacao_holdridge(T, np.full(12, 100.0), -23, altitude=0, geada=True)
    assert (r['regiao'], r['faixa']) == (5, 0)
    # A correção crua daria 23,20 no caso B; a BT corrigida (ETP) continua sendo a crua.
    r = amp.classificacao_holdridge(np.full(12, 28.0), np.full(12, 100.0), 10, altitude=0)
    assert r['biotemperatura'] == pytest.approx(23.2)
    assert r['ETP_anual'] == pytest.approx(58.93 * 23.2)


def test_holdridge_adendo2_monotonica():
    from agrometeorologiapy.en.climate_classification import (
        _holdridge_monotonic_biotemperature)
    t0 = np.linspace(0, 40, 801)
    for lat in (0, 5, 10, 20, 30):
        f = _holdridge_monotonic_biotemperature(np.broadcast_to(t0, (12, t0.size)), lat)
        assert np.all(np.diff(f) >= 0), lat


def test_holdridge_adendo2_continuidade_lat_zero():
    g = _holdridge_varredura()
    lat0 = np.tile([0.0, 10.0, 25.0], 32 * 25 * 7) == 0
    ok = lat0 & (g['id'] > 0)
    assert np.allclose(g['biotemperatura_nivel_mar_corrigida'][ok],
                       g['biotemperatura_nivel_mar'][ok])
    assert np.allclose(g['biotemperatura_efetiva'][ok], g['biotemperatura_termica'][ok])


def test_holdridge_adendo2_regiao_por_termica():
    # 'termica' reproduz a 1.4.0: caso B volta a ter BT0c = BT0t = 28.
    T, P = np.full(12, 28.0), np.full(12, 100.0)
    r = amp.classificacao_holdridge(T, P, 10, altitude=0, regiao_por='termica')
    assert r['biotemperatura_nivel_mar_corrigida'] == pytest.approx(28.0)
    assert r['biotemperatura_efetiva'] == pytest.approx(28.0)
    # Chaco (lat -23, caso C): tropical na 1.4.0, subtropical na 1.5.0.
    C = np.array([29.0, 28, 27, 24, 21, 19, 19, 21, 23, 26, 27, 29])
    assert amp.classificacao_holdridge(C, P, -23, altitude=0, regiao_por='termica')['regiao'] == 7
    assert amp.classificacao_holdridge(C, P, -23, altitude=0)['regiao'] == 6
    with pytest.raises(ValueError):
        amp.classificacao_holdridge(T, P, 10, regiao_por='crua')


# 1.5.2: na faixa, montana baixa se BTt < 16,97 OU com geada (a geada só acrescenta).

@pytest.mark.parametrize('T, alt, geada, faixa', [
    (15.0, 1800, None, 5), (15.0, 1800, False, 5), (15.0, 1800, True, 5),
    (18.0, 1000, True, 5), (18.0, 1000, False, 6), (18.0, 1000, None, 6),
])
def test_holdridge_faixa_montana_baixa_geada_so_acrescenta(T, alt, geada, faixa):
    r = amp.classificacao_holdridge(np.full(12, T), np.full(12, 300 / 12), 9.5, altitude=alt,
                                    geada=geada)
    assert (r['regiao'], r['faixa']) == (7, faixa)


def test_holdridge_geada_decide_regiao_subtropical():
    # Na região (12-24 °C), a geada informada decide sozinha: BTt 13 sem geada ao nível do
    # mar é subtropical basal, e não montana baixa.
    r = amp.classificacao_holdridge(np.full(12, 13.0), np.full(12, 100.0), 30, altitude=0,
                                    geada=False)
    assert (r['regiao'], r['faixa']) == (6, 0)
    # E subir a altitude nunca esquenta a faixa, com geada informada.
    alt = np.linspace(0, 5000, 51)
    for geada in (False, True):
        for t0 in (20.0, 26.0, 29.0):
            T = np.full((12, alt.size), t0) - 6.0 * alt / 1000
            g = amp.classificacao_holdridge_grade(T, np.full((12, alt.size), 150.0), 9.5,
                                                  altitude=alt, geada=geada)
            fileira = np.where(g['faixa'] == 0, g['regiao'], g['faixa'])
            assert g['faixa'][0] == 0
            assert np.all(np.diff(fileira.astype(int)) <= 0), (geada, t0, fileira)
