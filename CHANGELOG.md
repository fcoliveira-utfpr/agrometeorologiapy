# Changelog

## [1.8.0] - 2026-12-31

### Adicionado
- **`obter_nasa_power`** (`get_nasa_power`): clima diário de qualquer ponto do
  globo pelo NASA POWER, com cópia local e sem dependências novas.
- **`eto_diaria`** (`daily_eto`): ETo de Penman-Monteith FAO-56 direto de uma
  tabela de clima diário, pelo ponto de orvalho ou pela umidade relativa média.
- **`simular_safra`** (`simulate_season`) e **`simular_safras`**
  (`simulate_seasons`): balanço hídrico diário da semeadura à maturação
  (FAO-56), com fases pelo tempo térmico, crescimento das raízes e irrigação.
- **`agua_na_semeadura`** (`water_at_sowing`): fração da água disponível no
  solo na semeadura, pelo balanço do ano anterior.
- **`resumo_safra`** (`season_summary`): totais, ISNA e produtividade relativa
  (FAO-33) da safra.
- **`produtividade_safra`** (`season_yield`): produtividade potencial e limitada
  pela água de uma safra simulada (Zona Agroecológica da FAO).
- **`obter_nasa_power_horario`** (`get_nasa_power_hourly`): dados horários, em
  hora solar local.
- **`mapear_quantis`** (`quantile_map`): correção de uma série de grade pelos
  quantis de uma estação.
- **`dias_infeccao`** (`infection_days`): dias favoráveis à infecção das folhas,
  pelo molhamento e pela temperatura (padrão: ferrugem-asiática da soja).

## [1.7.0] - 2026-12-29

### Adicionado
- **`graus_dia`** (`growing_degree_days`): graus-dia diários vetorizados
  pelo método do triângulo, para escalares, arrays e Series. Com a
  temperatura-base superior `Tu`, Tmax e Tmin são limitadas a Tu antes do
  cálculo. `data_maturacao_fisiologica` e `data_semeadura` usam a mesma
  regra, mas com a coluna Tmed recebida em vez de (Tmax + Tmin)/2.
- **`Qg_ceu_claro`** (`clear_sky_radiation`): radiação solar de céu claro,
  FAO-56 eq. 37, Rso = (0,75 + 2·10⁻⁵·z)·Ra.
- **`ea_umidade_extremos`** (`actual_vapour_pressure_rh`): pressão atual de
  vapor pelos extremos diários de temperatura e umidade relativa, FAO-56
  eq. 17.
- **`Qg_angstrom`** (`solar_radiation_angstrom`): parâmetro opcional `a`.
  Com `None` (padrão), continua a = 0,29·cos(lat); com `a=0.25, b=0.50`,
  usa o padrão da FAO-56.

### Corrigido
- **`data_maturacao_fisiologica` e `data_semeadura` (`maturity_date`,
  `sowing_date`): dias com Tmax <= Tb.** A fórmula do triângulo era aplicada
  mesmo com a máxima abaixo da temperatura-base e somava graus-dia em dias
  frios (Tmax 5, Tmin 0, Tb 10 → 2,5 °C·dia; agora 0). Só muda o resultado
  de ciclos que atravessam períodos frios.
- **`ponto_orvalho`** (`dewpoint_temperature`): falhava com arrays e Series;
  agora aceita escalar, array e Series e devolve o mesmo tipo da entrada.
- **`camargo_maluf_mensal`** (`pet_camargo`): a ETP saía negativa em meses
  com temperatura média abaixo de 0 °C; agora é zero.
- **`thornthwaite_mensal`** (`pet_thornthwaite`): não emite mais
  `RuntimeWarning` em meses com temperatura média abaixo de 0 °C. Os
  resultados não mudam.

## [1.6.0] - 2026-12-10

### Adicionado
- **`balanco_hidrico_sequencial_grade`** (`sequential_water_balance_grid`):
  balanço hídrico sequencial de Thornthwaite & Mather sobre séries mensais
  de qualquer comprimento (ex.: 760 meses), com P e ETP de formato
  `(T, ...)`, vetorizado sobre os pixels (laço só no tempo). A CAD pode ser
  fixa por pixel ou variável no tempo, `(T, ...)` (calendário de culturas).
  Sem `arm_inicial`, faz spin-up: parte de ARM = CAD e repete os primeiros
  `anos_spinup` anos (padrão 3) até o ARM variar menos que `tol` (padrão
  0,1 mm). Um mês com NaN em P, ETP ou CAD sai NaN e o ARM anterior segue
  para o mês seguinte. Retorna ARM, ETR, DEF, EXC, ALT e `ARM_rel`
  (ARM/CAD). A normal repetida 60 anos reproduz, no último ano,
  `balanco_hidrico_climatologico_grade(..., ciclico=True)` (< 0,1 mm).
- **CAD = 0 (afloramento rochoso)** aceita em
  `balanco_hidrico_climatologico_grade` (e, por ela, em
  `balanco_hidrico_climatologico`), `balanco_hidrico_cultura` e na nova
  sequencial: ARM = 0, ETR = min(P, ETP), EXC = max(P − ETP, 0),
  DEF = max(ETP − P, 0). CAD negativa continua sendo erro; NaN continua
  significando "sem dado".

### Corrigido
- **`balanco_hidrico_cultura`: primeiro período seco.** O ALT do 1º período
  era forçado a 0, embora o solo parta cheio (ARM = CAD do 1º período);
  com o 1º período seco, a ETR saía igual à chuva. Ex.: Chuva 0, ETc 50,
  CAD 100 → ETR era 0, agora 100 − 100·e^−0,5 = 39,35 mm (DEF 10,65 mm).
  Se o 1º período é úmido, nada muda.
- **`balanco_hidrico_cultura`: CAD que diminui.** No período seco, o ARM
  anterior não era recortado à nova CAD: o ARM passava da CAD, a ETR
  passava da ETc, surgia EXC em período seco e a massa não fechava. Ex.:
  CAD 100 → 20 com Chuva 0 e ETc 5: ARM era 77,88 mm e ETR 22,12 mm; agora
  o excesso (80 mm) sai como EXC, ARM = 20·e^−0,25 = 15,58 mm e
  ETR = 4,42 mm. Quando a CAD aumenta, o ARM é mantido, como antes. Em todo
  período vale Chuva = ETR + EXC + ALT.
- `balanco_hidrico_climatologico_grade`: num local sem dado (NaN em P, ETP
  ou CAD), a ETR dos meses úmidos saía igual à ETP em vez de NaN; agora
  todas as saídas desse mês e dos seguintes são NaN. Resultados com dados
  completos não mudam.

## [1.5.2] - 2026-12-07

### Corrigido
- **Holdridge: montana baixa × premontana com `geada` informada** (com
  `metodo_hexagono='faixas'`). Na 1.5.1, com `geada=False`, a faixa
  ignorava a linha de 16,97 °C e uma encosta tropical com BTt 15 °C saía
  premontana. Agora, na faixa, a montana baixa vale com BTt < 16,97 °C
  **ou** com geada (a geada só acrescenta, nunca tira). Na região, nada
  muda: com `geada` informada, a geada decide sozinha entre temperado
  quente e subtropical (Lugo et al., 1999), e nessas regiões a BTt de
  12–24 °C continua basal. Só muda a faixa de locais em região tropical,
  com `geada=False` e BTt de 12 a 16,97 °C.

## [1.5.1] - 2026-12-07

### Corrigido
- **Holdridge: faixa altitudinal pela biotemperatura térmica** (com
  `metodo_hexagono='faixas'`). Na 1.5.0, a faixa e a fileira do hexágono
  saíam da BTef = BT0c − (BT0t − BTt); como a correção monotônica achata a
  BT0c logo acima de 24 °C nas baixadas a 8–12° de latitude, qualquer
  altitude de ~150 m já virava premontana (Costa Rica, 200–400 m: 79% basal
  na 1.4.0, 0% na 1.5.0; o mapa oficial põe a transição a ~500–700 m).
  Agora a faixa volta a sair da BTt, como na 1.4.0, e a região continua
  pela BT0c, como na 1.5.0. Trava: se a BTt cai na fileira da região ou
  numa mais quente, a faixa é basal e a fileira do hexágono é a da região
  (ex.: Chaco, BTt 24,4 °C com região subtropical → basal subtropical);
  fora disso, a fileira é a da BTt. Onde a região é tropical na 1.4.0 e na
  1.5.1, faixa e zona são idênticas às da 1.4.0. A região, a ETP, a razão
  ETP/P, `regiao_por` e o modo `'centroide'` não mudam.
- `biotemperatura_efetiva` (`effective_biotemperature`) continua nas
  saídas, só como diagnóstico.

## [1.5.0] - 2026-12-07

### Alterado
- **Holdridge: região pela biotemperatura ao nível do mar com correção de
  latitude monotônica** (`classificacao_holdridge` ·
  `en.holdridge_classification`, e as versões em grade, com
  `metodo_hexagono='faixas'`). Na 1.4.0, a região saía da BT0 sem nenhuma
  correção por latitude e, fora do equador, áreas subtropicais caíam no
  tropical (92% do México e 71% do Paraguai, com o Chaco inteiro, nas
  normais de 1991–2020). A correção crua de Holdridge não serve, porque não
  é monotônica (a 10°, 27 °C dão 24,43 °C e 28 °C dão 23,20 °C). Agora,
  com T0 = T + 6 °C/km × altitude, os meses com T0 > 24 °C valem
  24 + x − 0,03·|lat|·x², com x = min(T0 − 24, 1/(0,06·|lat|)): a curva
  fica plana depois do pico da parábola. Recortados em 0–30 °C, dão a
  **BT0c**, que decide a região (mesmos limites e regra difusa; a geada
  continua separando temperado quente e subtropical).
- A fileira do hexágono e a faixa altitudinal saem da **biotemperatura
  efetiva**, BTef = BT0c − (BT0t − BTt), a BT0c resfriada pela altitude
  (sem `altitude`, BTef = BT0c). Na altitude 0 a faixa continua sempre
  basal, e subir a altitude nunca dá uma faixa mais quente. Com lat 0, tudo
  fica igual à 1.4.0. A ETP, a razão ETP/P e o modo `'centroide'` não
  mudam.

### Adicionado
- Saídas `biotemperatura_efetiva` (`effective_biotemperature`, BTef) e, com
  `altitude`, `biotemperatura_nivel_mar_corrigida`
  (`corrected_sea_level_biotemperature`, BT0c);
  `biotemperatura_nivel_mar` continua sendo a BT0t.
- Parâmetro `regiao_por` (`region_by`): `'corrigida'` (`'corrected'`,
  padrão) ou `'termica'` (`'thermal'`), que reproduz a 1.4.0 para análise
  de sensibilidade.

## [1.4.0] - 2026-12-06

### Alterado
- **Holdridge: hexágono, região e faixa coerentes** (`classificacao_holdridge`
  · `en.holdridge_classification`, e as versões em grade). Novo parâmetro
  `metodo_hexagono` (`hex_method`), com padrão `'faixas'` (`'bands'`): a
  fileira de hexágonos sai da biotemperatura térmica (1,5 · 3 · 6 · 12 ·
  24 °C, com temperado quente/subtropical pela geada ou pela linha de
  16,97 °C) e o hexágono é o mais próximo, dentro dessa fileira, em
  log₂ P × log₂ ETP/P.
  Antes, o hexágono mais próximo em 3D podia ser de outra fileira que a da
  região e da faixa (ex.: "Floresta muito úmida subtropical" com BT de
  24–25 °C, em região tropical basal), e códigos diferentes saíam com o
  mesmo nome.
- **Uma só biotemperatura térmica para fileira, região e faixa**: com
  `'faixas'`, a fileira do hexágono, a região e a faixa saem da nova
  biotemperatura térmica (saída `biotemperatura_termica` ·
  `thermal_biotemperature`): média das temperaturas mensais limitadas a
  0–30 °C, sem a correção por latitude, que limitava a BT em ~25 °C, não é
  monotônica e tornava a região tropical inalcançável.
  `biotemperatura_nivel_mar` passa a ser essa mesma fórmula com
  T + 6 °C/km × altitude, e a fronteira subtropical/tropical passa a
  BT0 ≥ 24 °C, sem margem; a regra difusa fica só nas fileiras frias
  (1,68 · 3,36 · 6,72 · 13,44 °C). Na altitude 0 a faixa é sempre basal, e
  subir a altitude nunca dá uma faixa mais quente. A BT corrigida de
  Holdridge continua na saída `biotemperatura` e entra só na ETP e na razão
  ETP/P (escolha do hexágono dentro da fileira).
- O comportamento da 1.3.0 continua disponível com
  `metodo_hexagono='centroide'` (`hex_method='nearest_centroid'`), para
  análise de sensibilidade e comparação com mapas feitos pelo hexágono mais
  próximo.

## [1.3.0] - 2026-12-06

### Adicionado
- **Faixas altitudinais de Holdridge** (Lugo et al., 1999): com o novo
  parâmetro `altitude` (`elevation`), `classificacao_holdridge` calcula a
  biotemperatura ao nível do mar (6 °C/km), a região latitudinal e a faixa
  altitudinal (nival, alpina, subalpina, montana, montana baixa,
  premontana ou basal), com o nome completo da zona (ex.: "Floresta úmida
  premontana tropical"). Novas saídas `regiao`, `faixa` e
  `biotemperatura_nivel_mar` (`region`, `belt`,
  `sea_level_biotemperature`), regra "fuzzy" de Lugo et al. (1999) em
  `regra_difusa` (`fuzzy`) e constantes `HOLDRIDGE_REGIOES`/`HOLDRIDGE_FAIXAS`
  (`HOLDRIDGE_REGIONS`/`HOLDRIDGE_BELTS`). Sem `altitude`, nada muda.

### Corrigido
- `parametros_gama` (`gamma_parameters`) devolve `float` do Python, e não
  `numpy.float64` (doctests iguais no NumPy 1 e 2).

### Alterado
- Requer Python 3.10 ou mais novo (o 3.9 saiu de suporte em outubro de
  2025 e não está mais disponível nos executores do GitHub Actions); CI
  testa 3.10 a 3.12.

## [1.2.0] - 2026-12-06

### Alterado
- **Holdridge pelo método original** (`classificacao_holdridge` ·
  `en.holdridge_classification`, e as versões em grade): a zona passa a ser
  o hexágono do diagrama de Holdridge (1967) com o centro mais próximo no
  espaço log₂ de biotemperatura, precipitação anual e razão ETP/P, como em
  Lugo et al. (1999), no lugar das faixas retangulares de biotemperatura ×
  ETP/P, que ignoravam a precipitação.
  - Biotemperatura: meses fora de 0–30 °C contam como 0 (antes eram
    limitados a 30 °C).
  - Temperado quente × subtropical: linha crítica de temperatura de
    12·√2 = 16,97 °C (antes 18 °C), ou o novo parâmetro `geada` (`frost`).
  - As 38 zonas são as do diagrama original: deserto polar e 37 hexágonos.
    Sai "gelo polar" (de Leemans, 1990) e entra a floresta pluvial tropical.
    A numeração (`id`) segue o diagrama, do polar ao tropical; **os `id`
    mudam** em relação à 1.1.0, e alguns nomes também ("dry scrub",
    "desert scrub", "thorn woodland").

## [1.1.0] - 2026-12-03

### Adicionado
- **Precipitação e seca** (`precipitacao` · `en.precipitation`):
  `parametros_gama` (gama mista, Thom, 1958), `probabilidade_gama`,
  `chuva_provavel`, `probabilidade_excedencia` (Kimball), `veranicos`,
  `spi` (McKee et al., 1993), `spei` (Vicente-Serrano et al., 2010;
  log-logística por PWM não viesados, Beguería et al., 2014; conferido
  contra o pacote R SPEI 1.8.1) e `categoria_seca`.
- **Riscos agroclimáticos** (`riscos` · `en.climate_risk`):
  `probabilidade_geada` (normal ou empírica), `periodo_retorno`,
  `indice_temperatura_umidade` (NRC, 1971) e `categoria_itu` (LCI, 1970),
  `dias_estresse_calor`, `graus_dia_estresse_calor` e
  `duracao_molhamento_foliar` (NHUR, Sentelhas et al., 2008).
- **Avaliação de modelos** (`avaliacao_modelos` · `en.model_evaluation`):
  `mbe`, `mae`, `rmse`, `r_pearson`, `d_willmott` (Willmott, 1981),
  `indice_confianca` e `categoria_indice_confianca` (Camargo & Sentelhas,
  1997), `nse` (Nash & Sutcliffe, 1970), `kge` (Gupta et al., 2009; Kling et
  al., 2012) e `avaliar_modelo`.
- Seções 11 a 13 em `docs/FORMULAS.md` e `docs/FORMULAS.en.md`, tabelas em
  `docs/API_PT_EN.md` e páginas no site da API.

### Corrigido
- Funções da API em português: deixam de expor `__wrapped__` (a função em
  inglês), que fazia ferramentas de documentação mostrarem a assinatura e a
  docstring em inglês. `help()` e `inspect.signature` já mostravam o
  português e não mudam.

### Projeto
- `CONTRIBUTING.md` e `CODE_OF_CONDUCT.md` (Contributor Covenant 2.1), em
  inglês e português; modelos de issue (erro, novo método) e de pull request.
- README e LEIAME: seção de suporte, contribuição e manutenção.
- Site de documentação da API (MkDocs + mkdocstrings), com as duas APIs,
  publicado no GitHub Pages pelo workflow `docs.yml`; dependências no
  grupo `docs` do `pyproject.toml`.
- `paper/`: rascunho do artigo para o Journal of Open Source Software
  (`paper.md`, `paper.bib`) e workflow `draft-pdf.yml`, que gera o PDF.
- `CITATION.cff` e seção "How to cite" / "Como citar" no README e no LEIAME.

## [1.0.1] - 2026-10-24

### Documentação
- `README.md` passa a ser em inglês (é a página do projeto no PyPI), com os
  exemplos na API em inglês; o README em português vira `LEIAME.md`. Os dois
  têm link um para o outro.
- `pyproject.toml`: descrição curta (resumo do PyPI) em inglês.

## [1.0.0] - 2026-10-24

### Adicionado
- **API em inglês**, `agrometeorologiapy.en` (`from agrometeorologiapy import en`),
  com nomes, parâmetros e colunas em inglês e a terminologia da FAO-56
  (Allen et al., 1998): `extraterrestrial_radiation(lat, declination, ws, dr)`,
  `relative_sunshine_duration(Rs, Ra, lat)`, `eto_penman_monteith`,
  `climatic_water_balance` (STO, APWL, ETa, DEF, SUR), `crop_water_balance`
  (WRSI), `potential_yield` (Yp) e `attainable_yield` (Yw, CE) etc. A
  correspondência completa está em `docs/API_PT_EN.md`.
- `docs/FORMULAS.en.md` passa a documentar a API em inglês, com o nome em
  português ao lado de cada função.
- `examples/tutorial_colab_en.ipynb`: o tutorial do Colab em inglês, com a API
  em inglês, o mesmo cenário e os mesmos resultados do tutorial em português.

### Alterado
- O núcleo do pacote passa a ser a implementação em inglês. Os módulos em
  português (`radiacao`, `umidade`...) agora só traduzem nomes, parâmetros,
  colunas e textos e chamam o núcleo, mantendo as docstrings em português.
  **A API em português não muda e é permanente:** as mesmas funções, com os
  mesmos parâmetros, colunas, valores e mensagens impressas (conferido
  chamada a chamada contra a versão 0.3.0).
- `produtividade_potencial`: usa `Timestamp.day_of_year` no lugar de
  `dayofyear`, obsoleto no pandas 3.

## [0.3.0] - 2026-10-04

### Adicionado
- `relacao_n_N` (módulo `radiacao`): razão de insolação n/N pela mesma
  equação de `Qg_angstrom`, resolvida para n/N a partir de Qg (para quando
  não há heliógrafo). Limitada entre 0 e 1 (`limitar=True`).
- Módulo `produtividade`: Modelo da Zona Agroecológica da FAO (Doorenbos &
  Kassam, 1979). `cTn` e `cTc` (correções de temperatura C3/C4 de Barbieri & Tuon, 1992),
  `PPBp`, `CIAF`, `CR`, `produtividade_potencial` (PPf acumulada período a
  período, em escala diária, decendial ou mensal, com decêndios parciais na
  semeadura e na colheita) e `produtividade_atingivel` (PA e EC pelo
  produtório por fase ou em etapa única). Constantes e valores tabelados são
  parâmetros com os valores usuais como padrão.

### Documentação
- `docs/FORMULAS.md` e `.en.md`: seção 10 (produtividade) e `relacao_n_N`
  na seção 2. As fórmulas em bloco passam para ```` ```math ````, porque o
  GitHub não renderizava `$$ ... $$` colado a texto e engolia os escapes
  (`\,`, `\;`, `\_`, `*`) dentro das fórmulas.
- Tutorial do Colab: seções 2.14 (`relacao_n_N`) e 10 (produtividade).
  Notebook de fórmulas: Capítulo 12 e Aplicações 12 a 14.
- README: exemplos de uso de radiação, n/N, evapotranspiração, balanço
  hídrico e produtividade.

## [0.2.1] - 2026-09-29

### Corrigido
- `data_semeadura` (intervalo mensal): o dia da semeadura deixa de entrar na
  soma de graus-dia, como já ocorre em `data_maturacao_fisiologica`. A data
  calculada passa a ser um dia antes (Aplicação 9: 01/04 em vez de 02/04), e
  as duas funções ficam inversas uma da outra.

## [0.2.0] - 2026-09-29

### Adicionado
- `balanco_hidrico_climatologico_grade`: BHC de Thornthwaite & Mather
  vetorizado com numpy, para muitos locais de uma vez (ex.: todos os pixels
  de um raster com a normal mensal), com CAD escalar ou por local.
- Módulo `classificacao_climatica`: Köppen-Geiger (Alvares et al., 2013;
  Kottek et al., 2006), Thornthwaite (1948), Camargo (1991) mod. Maluf (2000)
  (Aparecido et al., 2016) e zonas de vida de Holdridge (38 zonas), cada um
  para um local (`classificacao_koppen`, `classificacao_thornthwaite`,
  `classificacao_camargo`, `classificacao_holdridge`) e em grade para
  rasters (sufixo `_grade`).
- `vento_2m`: converte o vento medido a qualquer altura para 2 m (FAO-56,
  eq. 47), para uso em `eto_penman_monteith_fao56`.

### Corrigido
- `balanco_hidrico_climatologico`: o armazenamento inicial passa a ser o de
  equilíbrio do ciclo anual (`ciclico=True`, padrão), e não mais o solo
  cheio em janeiro. Faz diferença onde janeiro é seco (ex.: semiárido,
  hemisfério norte). `ciclico=False` mantém o início com solo cheio.
- `balanco_hidrico_climatologico`: o ALT de janeiro era zerado
  (`diff().fillna(0)`), ignorando a variação a partir do armazenamento
  inicial; isso distorcia ETR e DEF de janeiro quando ele é seco.
- `thornthwaite_mensal`: para T >= 26,5 °C usa a equação da tabela do método
  original (-415,85 + 32,24 T - 0,43 T²) no lugar da exponencial.
- `data_maturacao_fisiologica` e `data_semeadura`: a última linha do
  DataFrame passa a ser a data calculada (maturação ou semeadura) com o GDA
  acumulado até ela, e não o início do último período com o GD do período
  inteiro. O ano agora vira quando o ciclo cruza dezembro/janeiro.
- `data_maturacao_fisiologica` e `data_semeadura`: o DataFrame passa a ter
  as colunas `Meses`, `data`, `Tmed`, `GDi`, `GDA_mes` e `GDA_ciclo`. A antiga
  `GD_ciclo` foi renomeada para `GDA_ciclo` (**quebra compatibilidade**).
- `data_semeadura`: no último período, os dias passam a ser contados para
  trás a partir do fim do período (antes contava a partir do início).

## [0.1.1] - 2026-08-01

Sem mudanças de código. Só documentação e metadados:

- README: links relativos (`LICENSE`, `docs/FORMULAS.md`, notebooks em
  `examples/`) trocados por URLs absolutas do GitHub — no PyPI, a página do
  projeto é renderizada isolada do repositório, então links relativos
  quebravam.
- Adiciona `docs/FORMULAS.md`: documentação matemática de cada função (a
  fórmula original, variáveis e unidades).
- Adiciona `examples/tutorial_colab.ipynb`: tutorial interativo pronto para
  o Google Colab, com um exemplo por função.
- `pyproject.toml`: adiciona os links "Documentation", "Tutorial" e
  "Changelog" em `[project.urls]`, exibidos na barra lateral do PyPI.

## [0.1.0] - 2026-08-01

Primeira versão publicável do pacote, extraída do notebook
`formulas_agrometeorologia.ipynb`.

- Radiação solar, temperatura, umidade do ar, balanço de energia.
- Evapotranspiração: Thornthwaite, Camargo-Maluf, Hargreaves-Samani,
  Priestley-Taylor, Penman-Monteith FAO-56.
- Grau-dias (data de maturação fisiológica / data de semeadura).
- Balanço hídrico climatológico e de cultura.

### Corrigido em relação ao notebook original
- `bol_saldo`: o notebook original aplicava o termo de Stefan-Boltzmann
  diretamente sobre Tmax/Tmin em °C (sem converter para Kelvin), o que
  subestimava drasticamente o balanço de ondas longas (BOL ≈ -6e-5 em vez
  de ≈ -4.3 MJ/m² dia num exemplo típico). A função agora converte
  Tmax/Tmin de °C para Kelvin internamente, mantendo a assinatura em °C
  (consistente com o resto do pacote) mas com o cálculo fisicamente
  correto — isso também corrige `saldo_radiacao`, `etp_priestley_taylor`
  e `eto_penman_monteith_fao56` quando alimentados a partir de `bol_saldo`.
