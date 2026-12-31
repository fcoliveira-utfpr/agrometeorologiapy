# Fórmulas de Agrometeorologia — Referência das Funções

*[🇺🇸 English version](FORMULAS.en.md)*

Documentação matemática de cada função pública do `agrometeorologiapy`: a
fórmula original, o significado de cada variável e a unidade esperada.
Para instalação e exemplos de uso, veja o [LEIAME](../LEIAME.md); para um
tutorial executável, veja
[`examples/tutorial_colab.ipynb`](../examples/tutorial_colab.ipynb).

**Fonte principal:** Pereira, Angelocci & Sentelhas (2002) — *Agrometeorologia:
fundamentos e aplicações práticas*, ESALQ/USP, complementado por Allen et al.
(1998, FAO-56) nos métodos de evapotranspiração.

> ℹ️ **Nomes em português e em inglês:** este documento usa a API em
> português (`import agrometeorologiapy as amp`). As mesmas funções existem
> com nomes em inglês, em `agrometeorologiapy.en`, que é a implementação
> única das duas APIs; a correspondência completa está em
> [API_PT_EN.md](API_PT_EN.md), e a documentação em inglês, em
> [FORMULAS.en.md](FORMULAS.en.md).

> ⚠️ **Convenção de ângulos:** todas as funções trigonométricas do pacote
> (`sind`, `cosd`, `tand`, `acosd`, e por extensão toda função que calcula
> ângulos) trabalham em **graus**, não em radianos.

## Sumário

- [1. Funções auxiliares de trigonometria](#1-funções-auxiliares-de-trigonometria)
- [2. Radiação Solar](#2-radiação-solar)
- [3. Temperatura](#3-temperatura)
- [4. Umidade do Ar](#4-umidade-do-ar)
- [5. Balanço de Energia](#5-balanço-de-energia)
- [6. Evapotranspiração](#6-evapotranspiração)
- [7. Grau-Dias](#7-grau-dias)
- [8. Balanço Hídrico](#8-balanço-hídrico)
- [9. Classificação Climática](#9-classificação-climática)
- [10. Produtividade Potencial e Atingível](#10-produtividade-potencial-e-atingível)
- [11. Precipitação e Seca](#11-precipitação-e-seca)
- [12. Riscos Agroclimáticos](#12-riscos-agroclimáticos)
- [13. Avaliação de Modelos](#13-avaliação-de-modelos)
- [14. Safra](#14-safra)
- [15. Dados Climáticos](#15-dados-climáticos)

---

## 1. Funções auxiliares de trigonometria

Módulo `agrometeorologiapy._trig`. Atalhos usados internamente por quase
todas as demais funções, para evitar conversões manuais grau↔radiano.

### `sind(x)`

```math
\text{sind}(x) = \sin\left(x \cdot \frac{\pi}{180}\right)
```

**Onde:** `x` — ângulo, em graus.

### `cosd(x)`

```math
\text{cosd}(x) = \cos\left(x \cdot \frac{\pi}{180}\right)
```

**Onde:** `x` — ângulo, em graus.

### `tand(x)`

```math
\text{tand}(x) = \tan\left(x \cdot \frac{\pi}{180}\right)
```

**Onde:** `x` — ângulo, em graus.

### `acosd(x)`

```math
\text{acosd}(x) = \arccos(x) \cdot \frac{180}{\pi}
```

**Onde:** `x` — cosseno de um ângulo, adimensional (entre -1 e 1). Retorna o
ângulo correspondente em graus.

---

## 2. Radiação Solar

Módulo `agrometeorologiapy.radiacao`.

### `nda(dia, mes, ano=2023)`
Número do Dia do Ano (NDA): posição ordinal do dia dentro do ano
(1 de janeiro = 1, 31 de dezembro = 365 ou 366). Calculado via
`datetime.timetuple().tm_yday`, sem fórmula fechada.

**Onde:**
- `dia` — dia do mês, inteiro (1–31)
- `mes` — mês, inteiro (1–12)
- `ano` — ano, inteiro (padrão 2023, não bissexto)
- `NDA` (retorno) — número do dia do ano, inteiro (1–366)

### `declinacao_solar(NDA)`
Aproximação senoidal da declinação solar δ, decorrente da inclinação do
eixo terrestre (23,45°):

```math
\delta = 23{,}45 \cdot \sin\left(\frac{360 (NDA - 80)}{365}\right) \quad [\text{graus}]
```

**Onde:**
- $\delta$ (retorno) — declinação solar do dia, em graus
- $NDA$ — número do dia do ano (1–366)

### `angulo_horario(hora, minuto=0)`

```math
h = (\text{hora} + \tfrac{\text{minuto}}{60} - 12) \times 15 \quad [\text{graus}]
```

(15°/hora, nulo ao meio-dia solar, negativo pela manhã, positivo à tarde)

**Onde:**
- $h$ (retorno) — ângulo horário, em graus
- `hora` — hora do dia, inteiro (0–23)
- `minuto` — minuto da hora, inteiro (0–59)

### `angulo_zenital(lat, declinacao)`
Ângulo zenital do Sol ao meio-dia local (h = 0°):

```math
\cos Z = \sin(\varphi)\sin(\delta) + \cos(\varphi)\cos(\delta)
```

```math
Z = \arccos(\cos Z)
```

(o valor de $\cos Z$ é limitado ao intervalo $[-1, 1]$ antes do arco-cosseno,
para evitar erro de domínio por arredondamento)

**Onde:**
- $Z$ (retorno) — ângulo zenital, em graus
- $\varphi$ (`lat`) — latitude do local, em graus (negativa no hemisfério sul)
- $\delta$ (`declinacao`) — declinação solar do dia, em graus

### `azimute_solar(lat, declinacao, Z)`
Direção horizontal do Sol em relação à linha Norte-Sul:

```math
\cos \alpha = \frac{\sin(\varphi)\cos(Z) - \sin(\delta)}{\cos(\varphi)\sin(Z)}
```

```math
\alpha = \arccos(\cos \alpha)
```

**Onde:**
- $\alpha$ (retorno) — azimute solar, em graus
- $\varphi$ (`lat`) — latitude do local, em graus
- $\delta$ (`declinacao`) — declinação solar do dia, em graus
- $Z$ — ângulo zenital, em graus (eq. anterior)

### `comprimento_sombra(d, Z)`
Comprimento da sombra projetada por um objeto de altura `d`:

```math
S = d \cdot \tan(Z)
```

**Onde:**
- $S$ (retorno) — comprimento da sombra, na mesma unidade de `d`
- `d` — altura do objeto, em metros
- $Z$ — ângulo zenital no instante considerado, em graus

### `fotoperiodo(Hn)`
Duração do dia (dobro do ângulo horário do nascer, convertido para horas):

```math
N = \frac{2 \, H_n}{15} \quad [\text{horas}]
```

**Onde:**
- $N$ (retorno) — fotoperíodo (duração do dia), em horas
- $H_n$ (`Hn`) — ângulo horário no nascer do Sol, em graus

### `angulo_horario_nascer(lat, declinacao)`
Obtida impondo-se $Z = 90°$ (cos Z = 0) na equação do ângulo zenital:

```math
H_n = \arccos(-\tan(\varphi)\tan(\delta))
```

**Onde:**
- $H_n$ (retorno) — ângulo horário no nascer do Sol, em graus
- $\varphi$ (`lat`) — latitude do local, em graus
- $\delta$ (`declinacao`) — declinação solar do dia, em graus

### `fator_correcao_distancia(NDA)`
Correção $(d/D)^2$ da excentricidade da órbita terrestre:

```math
\left(\frac{d}{D}\right)^2 = 1 + 0{,}033 \cdot \cos\left(\frac{360 \cdot NDA}{365}\right)
```

**Onde:**
- $(d/D)^2$ (retorno) — fator de correção da distância Terra-Sol, adimensional
- $NDA$ — número do dia do ano (1–366)

### `irradiancia_extraterrestre(lat, declinacao, Hn, dD2)`
Irradiância solar global no topo da atmosfera (Qo):

```math
Q_o = 37{,}6 \cdot \left(\frac{d}{D}\right)^2 \cdot \left[ H_{n,\text{rad}} \sin(\varphi)\sin(\delta) + \cos(\varphi)\cos(\delta)\sin(H_n) \right] \quad [\text{MJ/m}^2\text{dia}]
```

**Onde:**
- $Q_o$ (retorno) — irradiância solar extraterrestre diária, em MJ/m² dia
- $\varphi$ (`lat`) — latitude do local, em graus
- $\delta$ (`declinacao`) — declinação solar do dia, em graus
- $H_n$ (`Hn`) — ângulo horário no nascer do Sol, em graus; $H_{n,\text{rad}}$
  é o mesmo valor convertido para radianos, usado apenas nesse termo
- $(d/D)^2$ (`dD2`) — fator de correção da distância Terra-Sol, adimensional

### `insolacao(N, Tmax, Tmin, lat, k=0.19)`
Estimativa do número de horas de brilho solar (n) a partir da amplitude
térmica diária:

```math
n = \frac{N}{0{,}52} \cdot \left[ k \sqrt{T_{max} - T_{min}} - 0{,}29 \cos(\varphi) \right] \quad [\text{horas}]
```

**Onde:**
- $n$ (retorno) — número de horas de insolação (brilho solar) estimado, em horas
- $N$ — fotoperíodo do dia, em horas
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — temperaturas máxima e mínima diárias, em °C
- $\varphi$ (`lat`) — latitude do local, em graus
- $k$ — coeficiente empírico, adimensional (0,16 para regiões interioranas,
  0,19 — padrão da função — para regiões costeiras)

### `Qg_angstrom(insolacao, N, Qo, lat, b=0.52, a=None)`
Equação de Angström-Prescott (por padrão, na variante Glover-McCulloch):

```math
a = 0{,}29 \cos(\varphi)
```

```math
Q_g = Q_o \cdot \left( a + b \cdot \frac{n}{N} \right) \quad [\text{MJ/m}^2]
```

**Onde:**
- $Q_g$ (retorno) — irradiância solar global, em MJ/m²
- $n$ (`insolacao`) — horas de brilho solar medidas no dia, em horas
- $N$ — fotoperíodo do dia, em horas
- $Q_o$ (`Qo`) — irradiância solar extraterrestre, em MJ/m²
- $\varphi$ (`lat`) — latitude do local, em graus
- $a$ — coeficiente linear, adimensional (padrão `None`: $0{,}29 \cos\varphi$);
  o padrão da FAO-56 é `a=0.25` com `b=0.50`
- $b$ — coeficiente empírico de regressão, adimensional (padrão 0,52)

### `relacao_n_N(Qg, Qo, lat, b=0.52, a=None, limitar=True)`
A mesma equação de Angström-Prescott de `Qg_angstrom`, resolvida para a razão
de insolação — para quando há $Q_g$ (piranômetro ou bases em grade, como o
BR-DWGD), mas não há heliógrafo:

```math
\frac{n}{N} = \frac{Q_g / Q_o - a}{b}, \qquad a = 0{,}29 \cos(\varphi)
```

**Onde:**
- $n/N$ (retorno) — razão de insolação, adimensional; com `limitar=True`
  (padrão), limitada entre 0 e 1
- $Q_g$ (`Qg`) — irradiância solar global, em MJ/m² dia
- $Q_o$ (`Qo`) — irradiância solar extraterrestre, em MJ/m² dia
- $\varphi$ (`lat`) — latitude do local, em graus
- $b$ — coeficiente empírico de regressão, adimensional (padrão 0,52)
- $a$ — coeficiente linear, adimensional (padrão `None`: $0{,}29 \cos\varphi$)

### `Qg_hargreaves(Tmax, Tmin, Qo, k=0.16)`
Equação de Hargreaves-Samani, sem depender de dados de insolação:

```math
Q_g = k \sqrt{T_{max} - T_{min}} \cdot Q_o \quad [\text{MJ/m}^2]
```

**Onde:**
- $Q_g$ (retorno) — irradiância solar global, em MJ/m²
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — temperaturas máxima e mínima diárias, em °C
- $Q_o$ (`Qo`) — irradiância solar extraterrestre, em MJ/m²
- $k$ — coeficiente empírico, adimensional (0,16 — padrão da função — para
  regiões interioranas, 0,19 para regiões costeiras)

### `Qg_ceu_claro(Qo, A)`
Radiação solar global de céu claro (FAO-56, eq. 37), usada em `bol_saldo`:

```math
Q_{g,cs} = (0{,}75 + 2 \times 10^{-5} A) \cdot Q_o \quad [\text{MJ/m}^2]
```

**Onde:**
- $Q_{g,cs}$ (retorno) — radiação solar de céu claro, em MJ/m²
- $Q_o$ (`Qo`) — irradiância solar extraterrestre, em MJ/m²
- $A$ — altitude do local, em m

---

## 3. Temperatura

Módulo `agrometeorologiapy.temperatura`.

### `temp_media_extremos(Tmax, Tmin)`

```math
T_{med} = \frac{T_{max} + T_{min}}{2}
```

**Onde:**
- $T_{med}$ (retorno) — temperatura média diária estimada, em °C
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — temperaturas máxima e mínima do dia, em °C

### `temp_media_estacao_automatica(temperaturas)`
Média aritmética simples de $n$ observações no período:

```math
T_{med} = \frac{1}{n}\sum_{i=1}^{n} T_i
```

**Onde:**
- $T_{med}$ (retorno) — temperatura média do período, em °C
- $T_i$ (`temperaturas`) — cada observação de temperatura, em °C
- $n$ — número de observações na lista

---

## 4. Umidade do Ar

Módulo `agrometeorologiapy.umidade`.

### `es_tetens(T_ar)`
Equação de Tetens — pressão de saturação de vapor d'água:

```math
e_s = 0{,}6108 \cdot 10^{\frac{7{,}5 \, T}{237{,}3 + T}} \quad [\text{kPa}]
```

**Onde:**
- $e_s$ (retorno) — pressão de saturação de vapor, em kPa
- $T$ (`T_ar`) — temperatura do ar, em °C

### `ea_umidade(es, UR)`
Pressão parcial (atual) de vapor:

```math
e_a = e_s \cdot \frac{UR}{100}
```

**Onde:**
- $e_a$ (retorno) — pressão parcial (atual) de vapor d'água, em kPa
- $e_s$ (`es`) — pressão de saturação de vapor, em kPa
- $UR$ — umidade relativa do ar, em % (ex.: 65)

### `ea_umidade_extremos(Tmax, Tmin, URmax, URmin)`
A partir dos extremos diários de temperatura e umidade relativa (FAO-56,
eq. 17):

```math
e_a = \frac{e_s(T_{min}) \dfrac{UR_{max}}{100} + e_s(T_{max}) \dfrac{UR_{min}}{100}}{2}
```

**Onde:**
- $e_a$ (retorno) — pressão parcial (atual) de vapor d'água, em kPa
- $e_s(T)$ — pressão de saturação de vapor em $T$ (`es_tetens`), em kPa
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — temperaturas máxima e mínima diárias, em °C
- $UR_{max}$, $UR_{min}$ (`URmax`, `URmin`) — umidades relativas máxima e
  mínima diárias, em %

### `deficit_saturacao(es, ea)`

```math
\Delta e = e_s - e_a
```

**Onde:**
- $\Delta e$ (retorno) — déficit de saturação de vapor, em kPa
- $e_s$ (`es`) — pressão de saturação de vapor, em kPa
- $e_a$ (`ea`) — pressão parcial (atual) de vapor d'água, em kPa

### `patm_altitude(A)`
Pressão atmosférica local em função da altitude:

```math
P_{atm} = 101{,}3 \cdot \left( \frac{293 - 0{,}0065 A}{293} \right)^{5{,}26} \quad [\text{kPa}]
```

**Onde:**
- $P_{atm}$ (retorno) — pressão atmosférica local, em kPa
- $A$ — altitude do local, em metros

### `umidade_absoluta(ea, T_ar_C)`

```math
UA = \frac{2168 \cdot e_a}{T + 273{,}15} \quad [\text{g de H}_2\text{O / m}^3]
```

**Onde:**
- $UA$ (retorno) — umidade absoluta do ar, em g de H₂O por m³ de ar
- $e_a$ (`ea`) — pressão parcial de vapor d'água, em kPa
- $T$ (`T_ar_C`) — temperatura do ar, em °C (convertida para Kelvin
  internamente, $T + 273{,}15$)

### `umidade_saturacao(es, T_ar_C)`

```math
US = \frac{2168 \cdot e_s}{T + 273{,}15} \quad [\text{g de H}_2\text{O / m}^3]
```

**Onde:**
- $US$ (retorno) — umidade de saturação do ar, em g de H₂O por m³ de ar
- $e_s$ (`es`) — pressão de saturação de vapor, em kPa
- $T$ (`T_ar_C`) — temperatura do ar, em °C

### `umidade_relativa(ea, es)`

```math
UR = 100 \cdot \frac{e_a}{e_s} \quad [\%]
```

**Onde:**
- $UR$ (retorno) — umidade relativa do ar, em %
- $e_a$ (`ea`) — pressão parcial (atual) de vapor d'água, em kPa
- $e_s$ (`es`) — pressão de saturação de vapor, em kPa

### `ponto_orvalho(ea)`
Inversão algébrica da equação de Tetens:

```math
x = \log_{10}\left(\frac{e_a}{0{,}6108}\right)
```

```math
T_o = \frac{237{,}3 \, x}{7{,}5 - x} \quad [°C]
```

**Onde:**
- $T_o$ (retorno) — temperatura do ponto de orvalho, em °C
- $e_a$ (`ea`) — pressão parcial (atual) de vapor d'água, em kPa
- $x$ — variável auxiliar (logaritmo da razão $e_a/0{,}6108$), adimensional

### `constante_psicrometrica(Patm)`

```math
\gamma = 0{,}665 \times 10^{-3} \cdot P_{atm} \quad [\text{kPa}/°C]
```

**Onde:**
- $\gamma$ (retorno) — constante psicrométrica, em kPa/°C
- $P_{atm}$ (`Patm`) — pressão atmosférica local, em kPa

---

## 5. Balanço de Energia

Módulo `agrometeorologiapy.energia`.

### `boc_saldo(Qg, r=0.25)`
Balanço de ondas curtas — radiação global incidente menos a fração refletida
(albedo `r`; 0,25 é a média para gramado):

```math
BOC = Q_g (1 - r)
```

**Onde:**
- $BOC$ (retorno) — balanço de ondas curtas, na mesma unidade de $Q_g$
- $Q_g$ (`Qg`) — irradiância solar global incidente na superfície, em
  MJ/m² dia (ou W/m²)
- $r$ — coeficiente de reflexão da superfície (albedo), adimensional (0–1;
  padrão 0,25, típico de gramado)

### `bol_saldo(Tmax, Tmin, ea, Qg, Qg_cs)`
Balanço de ondas longas, equação de Stefan-Boltzmann corrigida pela FAO-56.
`Tmax`/`Tmin` são recebidos em °C (consistente com o resto do pacote) e
convertidos internamente para Kelvin, porque o termo de Stefan-Boltzmann
exige temperatura absoluta:

```math
T_{max,K} = T_{max} + 273{,}15, \qquad T_{min,K} = T_{min} + 273{,}15
```

```math
BOL = -\left[ 4{,}903 \times 10^{-9} \cdot \frac{T_{max,K}^4 + T_{min,K}^4}{2} \right] \cdot \left[ 0{,}34 - 0{,}14\sqrt{e_a} \right] \cdot \left[ 1{,}35 \frac{Q_g}{Q_{g,cs}} - 0{,}35 \right]
```

**Onde:**
- $BOL$ (retorno) — balanço de radiação de onda longa, em MJ/m² (negativo:
  perda líquida de energia por emissão terrestre)
- $T_{max}$, $T_{min}$ (`Tmax`, `Tmin`) — temperaturas máxima e mínima
  diárias, em °C; $T_{max,K}$, $T_{min,K}$ são as mesmas em Kelvin
- $e_a$ (`ea`) — pressão parcial (atual) de vapor d'água, em kPa
- $Q_g$ (`Qg`) — radiação solar global medida/estimada no dia, em MJ/m²
- $Q_{g,cs}$ (`Qg_cs`) — radiação solar de céu claro (*clear-sky*), em MJ/m²
- $4{,}903 \times 10^{-9}$ — constante de Stefan-Boltzmann, em MJ K⁻⁴ m⁻² dia⁻¹

> 🐛 **Nota:** o notebook original de origem aplicava esse termo diretamente
> sobre Tmax/Tmin em °C (sem converter para Kelvin), o que subestimava o BOL
> em várias ordens de grandeza. Foi corrigido nesta biblioteca — veja o
> [CHANGELOG](../CHANGELOG.md).

### `saldo_radiacao(BOC, BOL)`

```math
R_n = BOC + BOL \quad [\text{MJ/m}^2\text{dia}]
```

**Onde:**
- $R_n$ (retorno) — saldo de radiação, em MJ/m² dia (ou W/m²)
- $BOC$ — balanço de ondas curtas, mesma unidade de $R_n$
- $BOL$ — balanço de ondas longas, mesma unidade de $R_n$

---

## 6. Evapotranspiração

Módulo `agrometeorologiapy.evapotranspiracao`.

### `thornthwaite_mensal(df, col_T='T_media_C', lat=None)`
Método de Thornthwaite (1948), mensal. Para cada um dos 12 meses:

```math
i = \left(\frac{T}{5}\right)^{1{,}514} \quad \text{se } T > 0, \text{ senão } 0
```

```math
I = \sum_{m=1}^{12} i_m \qquad \text{(índice de calor anual)}
```

```math
a = 6{,}75 \times 10^{-7} I^3 - 7{,}71 \times 10^{-5} I^2 + 1{,}792 \times 10^{-2} I + 0{,}49239
```

```math
ETP_{nc} = 16 \left( \frac{10 T}{I} \right)^{a} \quad \text{(não corrigida, mm/mês de 30 dias e 12h de sol)}
```

Para $T \ge 26{,}5$ °C o método original usa uma tabela no lugar da equação acima:

```math
ETP_{nc} = -415{,}85 + 32{,}24\,T - 0{,}43\,T^2
```

Correção pelo fotoperíodo real do mês (via declinação solar do dia juliano
médio de cada mês) e pelo número real de dias do mês:

```math
K = \frac{N}{12} \cdot \frac{\text{dias}_{\text{mês}}}{30}
```

```math
ETP = ETP_{nc} \cdot K \quad [\text{mm/mês}]
```

**Onde:**
- $ETP$ (retorno, coluna `ETP_mm_mes`) — evapotranspiração potencial
  corrigida, em mm/mês
- $T$ (coluna `col_T` de `df`) — temperatura média de cada mês, em °C
- $i$ — índice de calor mensal, adimensional; $I$ — soma dos 12 índices
  mensais (índice de calor anual), adimensional
- $a$ — expoente empírico, função de $I$, adimensional
- $ETP_{nc}$ — evapotranspiração potencial não corrigida, em mm/mês
- $N$ — fotoperíodo do mês (calculado internamente a partir de `lat` e da
  declinação solar do dia juliano médio do mês), em horas
- `dias_mes` — número real de dias do mês (28–31)

### `camargo_maluf_mensal(df, col_T='T_media_C', lat=None)`
Método de Camargo (1971), coeficiente F modificado por Maluf (Camargo et
al., 1999). Função autocontida: recalcula internamente a radiação
extraterrestre mensal ($Q_o$, a partir da declinação solar do dia juliano
médio de cada mês) e converte para equivalente de evaporação:

```math
Q_{o,mm} = 0{,}408 \cdot Q_{o}
```

O coeficiente F depende da temperatura média **anual** ($\bar{T}_{anual}$):

- $F = 0{,}0100$ se $\bar{T}_{anual} < 23°C$
- $F = 0{,}0105$ se $23°C \le \bar{T}_{anual} < 24°C$
- $F = 0{,}0110$ se $\bar{T}_{anual} \ge 24°C$

```math
ETP = F \cdot Q_{o,mm} \cdot \max(T, 0) \cdot \text{dias}_{\text{mês}} \quad [\text{mm/mês}]
```

**Onde:**
- $ETP$ (retorno, coluna `ETP_mm_mes`) — evapotranspiração potencial mensal,
  em mm/mês
- $Q_o$ (coluna `Qo_MJ_m2dia`) — radiação extraterrestre mensal, em
  MJ/m² dia; $Q_{o,mm}$ (coluna `Qo_mm_dia`) — a mesma, em equivalente de
  evaporação, mm/dia
- $F$ — coeficiente empírico, adimensional, escolhido pela temperatura
  média anual
- $\bar{T}_{anual}$ — temperatura média anual (média das 12 temperaturas
  mensais de entrada), em °C
- $T$ (coluna `col_T` de `df`) — temperatura média de cada mês, em °C
  (abaixo de 0 °C, $ETP = 0$)
- `dias_mes` — número real de dias do mês (28–31)

### `etp_hargreaves_samani(Qo, Tmax, Tmin, Tmed)`

```math
Q_{o,mm} = 0{,}408 \cdot Q_o
```

```math
ETP = 0{,}0023 \cdot Q_{o,mm} \cdot \sqrt{T_{max} - T_{min}} \cdot (T_{med} + 17{,}8) \quad [\text{mm/dia}]
```

**Onde:**
- $ETP$ (retorno) — evapotranspiração potencial, em mm/dia
- $Q_o$ (`Qo`) — irradiância solar extraterrestre, em MJ/m² dia;
  $Q_{o,mm}$ — a mesma, em equivalente de evaporação, mm/dia
- $T_{max}$, $T_{min}$, $T_{med}$ (`Tmax`, `Tmin`, `Tmed`) — temperaturas
  máxima, mínima e média do ar, em °C

### `declive_pressao_vapor(T_ar)`
Derivada da equação de Tetens em relação à temperatura:

```math
\Delta = \frac{4098 \cdot e_s(T)}{(T + 237{,}3)^2} \quad [\text{kPa}/°C]
```

**Onde:**
- $\Delta$ (retorno) — declive da curva de pressão de saturação de vapor,
  em kPa/°C
- $T$ (`T_ar`) — temperatura do ar, em °C (em geral, a temperatura média diária)
- $e_s(T)$ — pressão de saturação de vapor na temperatura $T$ (`es_tetens`), em kPa

### `etp_priestley_taylor(Rn, G, Delta, gamma, alfa=1.26)`

```math
ETP = \alpha \cdot \frac{\Delta}{\Delta + \gamma} \cdot \frac{R_n - G}{\lambda} \quad [\text{mm/dia}]
```

**Onde:**
- $ETP$ (retorno) — evapotranspiração potencial, em mm/dia
- $R_n$ (`Rn`) — saldo de radiação, em MJ/m² dia
- $G$ — fluxo de calor no solo, em MJ/m² dia (geralmente $G = 0$ em escala diária)
- $\Delta$ (`Delta`) — declive da curva de pressão de saturação de vapor, em kPa/°C
- $\gamma$ (`gamma`) — constante psicrométrica, em kPa/°C
- $\lambda = 2{,}45$ — calor latente de vaporização, em MJ/kg (constante fixa no código)
- $\alpha$ (`alfa`) — coeficiente de Priestley-Taylor, adimensional (padrão 1,26)

### `vento_2m(uz, z)`
Converte o vento medido a uma altura qualquer para 2 m, pelo perfil
logarítmico do vento (FAO-56, eq. 47):

```math
u_2 = u_z \cdot \frac{4{,}87}{\ln(67{,}8 \, z - 5{,}42)} \quad [\text{m/s}]
```

**Onde:**
- $u_2$ (retorno) — velocidade do vento a 2 m de altura, em m/s
- $u_z$ (`uz`) — velocidade do vento medida à altura $z$, em m/s
- $z$ (`z`) — altura de medição acima do solo, em m

### `eto_penman_monteith_fao56(Rn, G, Tmed, u2, es, ea, Delta, gamma)`
Equação de Penman-Monteith padronizada pelo boletim FAO-56 (Allen et al.,
1998), referenciada a uma cultura hipotética (grama, 0,12 m, albedo 0,23):

```math
ETo = \frac{0{,}408 \, \Delta (R_n - G) + \gamma \cdot \frac{900}{T_{med}+273} \cdot u_2 \cdot (e_s - e_a)}{\Delta + \gamma (1 + 0{,}34 \, u_2)} \quad [\text{mm/dia}]
```

**Onde:**
- $ETo$ (retorno) — evapotranspiração de referência, em mm/dia
- $R_n$ (`Rn`) — saldo de radiação, em MJ/m² dia
- $G$ — fluxo de calor no solo, em MJ/m² dia ($G = 0$ para escala diária)
- $T_{med}$ (`Tmed`) — temperatura média diária do ar, em °C
- $u_2$ (`u2`) — velocidade do vento a 2 m de altura, em m/s
- $e_s$ (`es`) — pressão de saturação de vapor, em kPa
- $e_a$ (`ea`) — pressão parcial (atual) de vapor d'água, em kPa
- $\Delta$ (`Delta`) — declive da curva de pressão de saturação de vapor, em kPa/°C
- $\gamma$ (`gamma`) — constante psicrométrica, em kPa/°C

### `eto_diaria(df, lat, A)`
A equação acima, para uma tabela de clima diário (Tmax, Tmin, To, u2, Qg), com
$T_{med} = (T_{max} + T_{min})/2$, $e_s$ como média de $e_s(T_{max})$ e
$e_s(T_{min})$, $e_a = e_s(T_o)$, albedo 0,23, radiação de céu claro pela
altitude (eq. 37) e $G = 0$. Sem To, $e_a = e_s \, UR/100$ (eq. 19).

---

## 7. Grau-Dias

Módulo `agrometeorologiapy.grau_dias`.

### `graus_dia(Tmax, Tmin, Tb, Tu=None)`
Graus-dia diários (GDi) pelo método do triângulo, vetorizados. A mesma regra
é usada por `data_maturacao_fisiologica` e `data_semeadura`:

- $GD_i = 0$, se $T_{max} \le T_b$
- $GD_i = T_{med} - T_b$, se $T_b < T_{min}$
- $GD_i = \dfrac{(T_{max} - T_b)^2}{2(T_{max} - T_{min})}$, se $T_b \ge T_{min}$

**Onde:**
- $GD_i$ — grau-dia do período (dia, decêndio ou mês), em °C·dia
- $T_{med}$, $T_{max}$, $T_{min}$ — temperaturas média, máxima e mínima do
  período, em °C
- $T_b$ — temperatura base da cultura (abaixo da qual não há
  desenvolvimento), em °C
- $T_u$ (`Tu`, opcional) — temperatura-base superior, em °C; quando
  informada, $T_{max}$ e $T_{min}$ são limitadas a $T_u$ antes do cálculo

Em `graus_dia`, $T_{med} = (T_{max} + T_{min})/2$. Em
`data_maturacao_fisiologica` e `data_semeadura`, $T_{med}$ é a coluna `Tmed`
de `df`, como recebida, e não há $T_u$.

### `data_maturacao_fisiologica(df, Tb, CT, dia_semeadura, mes_semeadura, intervalo='d', ano=2023)`
A partir da data de semeadura, acumula $GD_i \times n_{período}$
período a período (diário, decendial ou mensal) até que o acumulado
atinja a constante térmica do ciclo:

```math
\sum GD_i \cdot n_{período} \ge CT
```

Retorna a data em que isso ocorre — a maturação fisiológica. No último
período, conta-se apenas os dias necessários para completar `CT`
($\lceil (CT - GDA_{anterior}) / GD_i \rceil$), de modo que a última linha
do DataFrame é a própria data de maturação. O ano avança ao cruzar
dezembro → janeiro.
O resultado tem uma linha por período, com as colunas `Meses` (mês
abreviado), `data`, `Tmed`, `GDi` (grau-dia diário), `GDA_mes` ($GD_i \times$
dias contados no período) e `GDA_ciclo` (acumulado no ciclo).

**Onde:**
- `df` — série climática (colunas `dia`, `mes`, `Tmed`, `Tmax`, `Tmin`), em ordem cronológica
- `Tb` — temperatura base da cultura, em °C
- `CT` — constante térmica total do ciclo, em °C·dia
- `dia_semeadura`, `mes_semeadura` — data de semeadura, inteiros
- `intervalo` — `'d'` (diário), `'dec'` (decendial, 10 dias) ou `'M'` (mensal)
- $n_{período}$ — número de dias do período (1 no diário, 10 no decendial,
  dias do mês no mensal)
- `ano` — ano de referência, inteiro (padrão 2023, não bissexto)

### `data_semeadura(df, Tb, CT, dia_maturacao, mes_maturacao, intervalo='d', ano=2023)`
O mesmo acúmulo de graus-dia, mas percorrendo o calendário **de trás para
frente** a partir de uma data de maturação conhecida (ex.: colheita-alvo),
até acumular `CT` — retornando a data de semeadura necessária.

**Onde:** mesmos parâmetros de `data_maturacao_fisiologica`, trocando
`dia_semeadura`/`mes_semeadura` (data de partida, conhecida) por
`dia_maturacao`/`mes_maturacao` (data de referência a partir da qual se
retrocede).

---

## 8. Balanço Hídrico

Módulo `agrometeorologiapy.balanco_hidrico`. Todas as funções implementam o
método de contabilidade sequencial de Thornthwaite & Mather (1955).

**Regras comuns a todas as funções:**
- **CAD que diminui** (só na de cultura e na sequencial com CAD variável):
  antes do balanço do período, o ARM acima da nova CAD sai da zona
  radicular como excedente — $`transf = \max(ARM_{i-1} - CAD_i, 0)`$, e o
  balanço do período parte de $ARM_{i-1} - transf$, com
  $EXC_i = transf + \ldots$. Quando a CAD aumenta, o ARM é mantido (a
  camada nova entra seca). Assim, em todo período,
  $P_i = ETR_i + EXC_i + ALT_i$, com $ALT_i = ARM_i - ARM_{i-1}$ medido
  antes do recorte.
- **CAD = 0** (afloramento rochoso): $ARM = 0$, $ETR = \min(P, ETP)$,
  $EXC = \max(P - ETP, 0)$ e $DEF = \max(ETP - P, 0)$. CAD negativa é
  erro; NaN significa local sem dado.

### `balanco_hidrico_climatologico(df, CAD=100.0, ciclico=True)`
Para cada período (mês) $i$:

```math
P - ETP
```

- Se $P - ETP < 0$ (déficit): acumula o negativo e recalcula o
  armazenamento por via exponencial —

  $`\displaystyle \text{NEG.ACUM}_i = \text{NEG.ACUM}_{i-1} + (P - ETP)`$

  $`\displaystyle ARM_i = CAD \cdot e^{\,\text{NEG.ACUM}_i / CAD}`$

- Se $P - ETP \ge 0$ (reposição): o solo recebe água até no máximo `CAD` —

  $`\displaystyle ARM_i = \min(ARM_{i-1} + (P - ETP),\; CAD)`$

  e, se $ARM_i < CAD$, o NEG.ACUM é recalculado por inversão:

  $`\displaystyle \text{NEG.ACUM}_i = CAD \cdot \ln(ARM_i / CAD)`$

A partir do armazenamento, derivam-se:

```math
ALT_i = ARM_i - ARM_{i-1}
```

- $ETR_i = P_i + |ALT_i|$, se $P_i - ETP_i < 0$
- $ETR_i = ETP_i$, caso contrário

```math
DEF_i = ETP_i - ETR_i
```

- $EXC_i = (P_i - ETP_i) - ALT_i$, se $P_i - ETP_i > 0$ e $ARM_i = CAD$
- $EXC_i = 0$, caso contrário

**Onde:**
- `df` — colunas `Meses`, `P (mm/mês)` (precipitação) e `ETP (mm/mês)`
  (evapotranspiração potencial)
- `CAD` — capacidade de água disponível no solo, em mm (padrão 100,0)
- $P_i$, $ETP_i$ — precipitação e evapotranspiração potencial do período
  $i$, em mm/mês
- $ARM_i$ (coluna `ARM (mm/mês)`) — armazenamento de água no solo ao fim do
  período $i$, em mm; $i-1$ é o período anterior. Com `ciclico=True`
  (padrão), o ARM anterior a janeiro é o de dezembro no equilíbrio do ciclo
  anual (os 12 meses são repetidos até o ARM de dezembro convergir); com
  `ciclico=False`, parte de $ARM = CAD$ (solo cheio)
- $\text{NEG.ACUM}_i$ (coluna `NEG.ACUM (mm)`) — negativo acumulado de
  $P-ETP$, variável auxiliar em mm, usada no modelo exponencial de secagem
- $ALT_i$ (coluna `ALT (mm/mês)`) — variação do armazenamento entre
  períodos, em mm
- $ETR_i$ (coluna `ETR (mm/mês)`) — evapotranspiração real, em mm/mês
- $DEF_i$ (coluna `DEF (mm/mês)`) — deficiência hídrica, em mm/mês
- $EXC_i$ (coluna `EXC (mm/mês)`) — excedente hídrico, em mm/mês

### `balanco_hidrico_climatologico_grade(P, ETP, CAD=100.0, ciclico=True, tol=0.01, max_iter=100)`
Mesmas equações de `balanco_hidrico_climatologico`, vetorizadas com numpy
para muitos locais de uma vez (ex.: todos os pixels de um raster com a
normal mensal).

**Onde:**
- `P`, `ETP` — arrays de formato `(12, ...)`, em mm/mês, com janeiro a
  dezembro no primeiro eixo
- `CAD` — escalar ou array com o formato das dimensões espaciais, em mm
  (≥ 0; 0 = afloramento rochoso; use NaN para locais sem dado)
- `ciclico` — armazenamento inicial de equilíbrio do ciclo anual (padrão)
  ou solo cheio antes de janeiro
- `tol`, `max_iter` — tolerância (mm) e número máximo de ciclos anuais na
  busca do equilíbrio
- retorno — `dict` com arrays `(12, ...)`: `P-ETP`, `ARM`, `NEG.ACUM`,
  `ALT`, `ETR`, `DEF`, `EXC`

### `balanco_hidrico_cultura(df)`
Mesmo método, aplicado a uma cultura específica com `Chuva`, `ETc` e `CAD`
pré-calculados pelo usuário para cada período (mesmas fórmulas de `ARM`,
`ALT`, `ETR`, `DEF` e `EXC` da função anterior, trocando $P \to$ `Chuva` e
$ETP \to$ `ETc`), mais o Índice de Satisfação das Necessidades de Água:

```math
ISNA = \frac{ETR}{ETc}
```

**Onde:**
- `df` — colunas `Chuva` (precipitação, mm/período), `ETc` (evapotranspiração
  da cultura, mm/período) e `CAD` (capacidade de água disponível no
  período, mm), em ordem cronológica
- `ETc` — evapotranspiração da cultura, mm/período; pré-calculada pelo
  usuário como $K_c \times ETo$ (coeficiente de cultura × evapotranspiração
  de referência), já considerando a fase fenológica
- `CAD` — capacidade de água disponível no período, mm; pré-calculada pelo
  usuário como $z \times DTA$ (profundidade radicular × disponibilidade
  total de água), já considerando o avanço da profundidade das raízes
- $ISNA$ (retorno, coluna `ISNA`) — Índice de Satisfação das Necessidades
  de Água, adimensional (0–1: quanto mais próximo de 1, menor o estresse
  hídrico da cultura)
- o solo parte cheio, $ARM_0 = CAD_1$ (CAD do primeiro período); o $ALT$ do
  primeiro período é medido a partir dele

### `balanco_hidrico_sequencial_grade(P, ETP, CAD=100.0, arm_inicial=None, anos_spinup=3, tol=0.1, max_iter=100)`
Balanço hídrico sequencial sobre uma série mensal de qualquer comprimento
(ex.: 760 meses), vetorizado com numpy para muitos locais (laço só no
tempo). Mesmas equações de `balanco_hidrico_climatologico` (secagem
exponencial $ARM_i = ARM_{i-1} \cdot e^{(P_i - ETP_i)/CAD_i}$), com o
armazenamento seguindo de um mês para o outro ao longo de toda a série, e
as regras comuns acima (CAD que diminui e CAD = 0).

**Onde:**
- `P`, `ETP` — arrays de formato `(T, ...)`, em mm/mês, com o tempo no
  primeiro eixo
- `CAD` — fixa por local (escalar ou formato `(...)`) ou variável no tempo
  (formato `(T, ...)`, ex.: calendário de culturas), em mm (≥ 0)
- `arm_inicial` — ARM antes do primeiro mês, em mm; se `None`, spin-up:
  parte de $ARM = CAD$ e repete os primeiros `anos_spinup` anos, cada
  rodada partindo do ARM final da anterior, até ele variar menos que `tol`
  (mm), com no máximo `max_iter` rodadas
- falhas — onde P, ETP ou CAD de um mês é NaN, as saídas daquele mês são
  NaN e o ARM anterior é mantido para o mês seguinte
- retorno — `dict` com arrays `(T, ...)`: `ARM`, `ETR`, `DEF`, `EXC`, `ALT`
  e `ARM_rel` $= ARM / CAD$ (0 onde CAD = 0)

---

## 9. Classificação Climática

Módulo `agrometeorologiapy.classificacao_climatica`. Cada método tem duas
versões: uma para **um local** (listas de 12 meses, jan–dez) e outra
`_grade` para **muitos locais** (ex.: todos os pixels de um raster), com os
12 meses no primeiro eixo, formato `(12, ...)`. Locais com NaN em qualquer
mês recebem código 0 e classe `''`.

**Estações do ano** (Thornthwaite e Camargo), astronômicas e ponderadas pela
fração do mês em cada uma (hemisfério sul; no norte, verão ↔ inverno e
outono ↔ primavera):

| Estação | Meses |
|---|---|
| Verão | ⅓ dez + jan + fev + ⅔ mar |
| Outono | ⅓ mar + abr + mai + ⅔ jun |
| Inverno | ⅓ jun + jul + ago + ⅔ set |
| Primavera | ⅓ set + out + nov + ⅔ dez |

> A Tabela 1 de Aparecido et al. (2016) traz ⅓ jun no outono e ⅔ jun no
> inverno; aqui junho segue o calendário astronômico (o inverno começa em 21/06).

### `classificacao_koppen(T, P, lat)` · `classificacao_koppen_grade(T, P, lat)`
Köppen-Geiger pela metodologia de Alvares et al. (2013), com a sazonalidade
f/s/w dos grupos C e D de Kottek et al. (2006). Variáveis: $T_{ano}$ (média
anual), $T_{frio}$ e $T_{quente}$ (mês mais frio e mais quente), $P_{ano}$ e
$P_{seco}$ (total anual e mês mais seco); verão = out–mar no hemisfério sul.

- **A** (tropical): $T_{frio} \ge 18$ °C — Af se $P_{seco} \ge 60$ mm; Am se
  $P_{seco} \ge 100 - P_{ano}/25$; senão As (seca no verão) ou Aw (no inverno)
  (ver a ordem dos testes logo abaixo)
- **B** (seco, prevalece sobre os demais): $P_{ano} < 10 P_{lim}$, com
  $P_{lim} = 2T_{ano} + 14$ (ou $2T_{ano}$ se ≥ 70% da chuva cai no inverno;
  $2T_{ano} + 28$ se ≥ 70% cai no verão) — BW se $P_{ano} < 5 P_{lim}$, senão
  BS; h se $T_{ano} \ge 18$ °C, senão k
- **C**: $-3 < T_{frio} < 18$ °C e $T_{quente} > 10$ °C; **D**: $T_{frio} \le -3$ °C;
  **E**: $T_{quente} \le 10$ °C (ET se $T_{quente} > 0$, senão EF)
- C/D — s: seca no verão ($P_{s,seco} < P_{w,seco}$, $P_{w,úmido} > 3P_{s,seco}$ e
  $P_{s,seco} < 40$ mm); w: seca no inverno ($P_{w,seco} < P_{s,seco}$ e
  $P_{s,úmido} > 10P_{w,seco}$); f: nem s nem w. a: $T_{quente} \ge 22$ °C;
  b: ≥ 4 meses acima de 10 °C; c: 1–3 meses; d: $T_{frio} < -38$ °C

**Onde:**
- `T` — temperatura média mensal, em °C
- `P` — precipitação mensal, em mm/mês
- `lat` — latitude, em graus (negativa no hemisfério sul)
- retorno — `id` (1–31) e `classe` (ex.: `'Cfa'`)

**Ordem dos testes no grupo A.** Am e As/Aw são mutuamente exclusivos:

| Classe | Condição (com $T_{frio} \ge 18$ °C) |
|---|---|
| Af | $P_{seco} \ge 60$ mm |
| Am | $P_{seco} < 60$ mm e $P_{seco} \ge 100 - P_{ano}/25$ |
| As | $P_{seco} < 60$ mm, $P_{seco} < 100 - P_{ano}/25$ e mês mais seco no verão (sol alto) |
| Aw | $P_{seco} < 60$ mm, $P_{seco} < 100 - P_{ano}/25$ e mês mais seco no inverno |

O semestre da estação seca só é testado abaixo do limiar de monção, e por isso
um clima de monção nunca vira As. É a definição de Peel et al. (2007,
Tabela 1), em que Am e Aw são os dois lados do limiar $100 - P_{ano}/25$, com
o As de Alvares et al. (2013) separado dentro do ramo Aw. Um mapa que teste o
verão seco dentro do ramo da monção classifica parte dos pixels de monção como
As (no Brasil, sobretudo no Norte e no Nordeste) e não reproduz esta
definição.

### `classificacao_thornthwaite(P, ETP, lat, CAD=100)` · `classificacao_thornthwaite_grade(...)`
Thornthwaite (1948), a partir do balanço hídrico climatológico
(`balanco_hidrico_climatologico_grade`):

```math
I_h = 100\,\frac{EXC}{ETP} \qquad I_a = 100\,\frac{DEF}{ETP} \qquad I_m = I_h - 0{,}6\,I_a
```

```math
ETP_{verão}\,(\%) = 100\,\frac{ETP_{verão}}{ETP_{anual}}
```

Classe = umidade ($I_m$) + subtipo + eficiência térmica ($ETP_{anual}$) +
concentração estival ($ETP_{verão}$, %), ex.: `B1rA'a'`.

| $I_m$ | Umidade | | $ETP_{anual}$ (mm) | Térmica |
|---|---|---|---|---|
| ≥ 100 | A (superúmido) | | ≥ 1140 | A' (megatérmico) |
| 80–100 / 60–80 / 40–60 / 20–40 | B4 / B3 / B2 / B1 (úmido) | | 997–1140 / 855–997 / 712–855 / 570–712 | B'4 / B'3 / B'2 / B'1 (mesotérmico) |
| 0–20 | C2 (subúmido) | | 427–570 / 285–427 | C'2 / C'1 (microtérmico) |
| −20–0 | C1 (subúmido seco) | | 142–285 | D' (tundra) |
| −40– −20 | D (semiárido) | | < 142 | E' (gelo perpétuo) |
| < −40 | E (árido) | | | |

- **Subtipo, climas úmidos** ($I_m \ge 0$), pela deficiência: r ($I_a < 16{,}7$);
  s/w ($16{,}7 \le I_a < 33{,}3$); s2/w2 ($I_a \ge 33{,}3$) — s se a DEF do verão
  for maior que a do inverno, senão w
- **Subtipo, climas secos** ($I_m < 0$), pelo excedente: d ($I_h < 10$); s/w
  ($10 \le I_h < 20$); s2/w2 ($I_h \ge 20$) — w se o EXC do verão for maior que
  o do inverno, senão s
- **Concentração estival** ($ETP_{verão}$, %): a' < 48; b'4 < 51,9; b'3 < 56,3;
  b'2 < 61,6; b'1 < 68; c'2 < 76,3; c'1 < 88; d' ≥ 88

> Tabelas de Aparecido et al. (2016), corrigidas pelo original de Thornthwaite
> (1948) em três pontos em que o artigo traz erro de digitação: limite
> B'3/B'2 = 855 mm (o artigo traz 885); secos s2/w2 com $I_h \ge 20$ (o artigo
> traz 33,3); secos com excedente maior no verão = w (o artigo traz s).

**Onde:**
- `P`, `ETP` — precipitação e evapotranspiração potencial mensais, em mm/mês
- `lat` — latitude, em graus (define verão e inverno)
- `CAD` — capacidade de água disponível no solo, em mm (padrão 100)
- retorno — `classe`, códigos (`umidade`, `subtipo`, `termica`,
  `concentracao`), `Ih`, `Ia`, `Im`, `ETP_anual`, `DEF_anual`, `EXC_anual`,
  `ETP_verao_pct` (e `descricao`, na versão de um local)

### `classificacao_camargo(T, P, ETP, lat, CAD=100, tabela_termica='coerente')` · `classificacao_camargo_grade(...)`
Camargo (1991) modificada por Maluf (2000), Tabelas 6–8 de Aparecido et al.
(2016). Classe = térmica + `-` + hídrica + letra da estação seca, ex.: `ST-UMi`.

| $T_{ano}$ (°C) | $T_{frio}$ (°C) | Térmica |
|---|---|---|
| ≤ 3 | | GL (glacial) |
| 3–7 | | FR (frio) |
| 7–12 | | CO (frio moderado) |
| 12–18 | | TE (temperado) |
| 18–22 | ≤ 13 | STE (subtemperado) |
| 18–22 | 13–20 | ST (subtropical) |
| 18–22 | > 20 | TR (tropical) |
| 22–25 | | TR (tropical) |
| > 25 | | EQ (equatorial) |

| DEF anual (mm) | EXC anual (mm) | Hídrica |
|---|---|---|
| > 800 | 0 | DE (desértico) |
| 150–800 | 0 | AR (árido) |
| > 150 | 0–200 | SE (seco) |
| > 150 | > 200 | MO (monçônico) |
| 0–150 | 0–200 | SB (subúmido) |
| 0–150 (> 0) | > 200 | UM (úmido) |
| 0 | 200–1000 | PU (superúmido) |
| 0 | > 1000 | SU (extremamente úmido) |

Nas classes SE, MO, SB e UM, acrescenta-se a letra da estação com maior
deficiência: v (verão), o (outono), i (inverno) ou p (primavera).

> **Leitura da Tabela 6.** O artigo traz "22 < $T_{ano}$ ≤ 25 **ou**
> $T_{frio}$ > 20 → TR", o que, lido ao pé da letra, impede a classe EQ onde o
> mês mais frio passa de 20 °C (praticamente toda a região equatorial). O
> padrão `tabela_termica='coerente'` usa $T_{frio}$ só para subdividir a faixa
> 18–22 °C (tabela acima); `'literal'` aplica a regra $T_{frio} > 20 \rightarrow TR$ a todos os
> casos, como no script do repositório `climas_brasil`.
>
> **Casos fora da Tabela 7.** O artigo não cobre 0 < DEF ≤ 150 mm com EXC = 0,
> nem DEF = 0 com EXC ≤ 200 mm; aqui eles entram em SB. DEF e EXC abaixo de
> 0,05 mm contam como zero.

**Onde:**
- `T` — temperatura média mensal, em °C
- `P`, `ETP` — precipitação e evapotranspiração potencial mensais, em mm/mês
- `lat` — latitude, em graus
- `CAD` — capacidade de água disponível no solo, em mm (padrão 100)
- `tabela_termica` — `'coerente'` (padrão) ou `'literal'`
- retorno — `classe`, códigos (`termica`, `hidrica`, `estacao_seca`),
  `T_anual`, `T_mes_frio`, `DEF_anual`, `EXC_anual` (e `descricao`, na versão
  de um local)

### `classificacao_holdridge(T, P, lat, ETP=None, limiar_correcao=24, geada=None, altitude=None, regra_difusa=True, metodo_hexagono='faixas', regiao_por='corrigida')` · `classificacao_holdridge_grade(...)`
Zonas de vida de Holdridge (1967): 38 zonas do diagrama original, a polar e
37 hexágonos: a fileira de hexágonos sai da temperatura e, nela, a zona é
o hexágono mais próximo (Lugo et al., 1999). Biotemperatura de Holdridge,
corrigida pela latitude:

```math
t^*_m = t_m - \frac{3\,|\phi|}{100}\,(t_m - 24)^2 \;\;(\text{se } t_m > 24\ °C), \qquad BT = \frac{1}{12}\sum_{m=1}^{12} \begin{cases} t^*_m & 0 \le t^*_m \le 30 \\ 0 & \text{caso contrário} \end{cases}
```

```math
ETP_{anual} = 58{,}93 \cdot BT \qquad R = \frac{ETP_{anual}}{P_{anual}}
```

Com `metodo_hexagono='faixas'` (padrão), o que é térmico (fileira do
hexágono, região e faixa) sai de biotemperaturas monotônicas na
temperatura. A **biotemperatura térmica** $BT_t$ não tem a correção por
latitude e limita os meses a 0–30 °C; $BT_{0t}$ é a mesma conta com as
temperaturas levadas ao nível do mar (6 °C por km de altitude $z$;
Holdridge, 1967):

```math
BT_t = \frac{1}{12}\sum_{m=1}^{12} \min\left(\max(t_m,\,0),\,30\right), \qquad t_{0,m} = t_m + 6{,}0 \cdot \frac{z}{1000}, \qquad BT_{0t} = \frac{1}{12}\sum_{m=1}^{12} \min\left(\max(t_{0,m},\,0),\,30\right)
```

A correção de Holdridge dos meses quentes limita $BT$ em ~25 °C e não é
monotônica: depois do pico da parábola, uma baixada mais quente fica com
$BT$ menor (a 10° de latitude, 27 °C dão 24,43 °C e 28 °C dão 23,20 °C).
Sem nenhuma correção, porém, áreas subtropicais fora do equador (Chaco,
norte do México) caem na região tropical. Por isso a região usa a
**biotemperatura ao nível do mar corrigida** $BT_{0c}$, com a correção
monotônica, que fica plana depois do pico:

```math
x_m = \min\left(t_{0,m} - 24,\; \frac{1}{0{,}06\,|\phi|}\right), \qquad f_m = \begin{cases} 24 + x_m - 0{,}03\,|\phi|\,x_m^2 & t_{0,m} > 24 \\ \max(t_{0,m},\,0) & t_{0,m} \le 24 \end{cases}, \qquad BT_{0c} = \frac{1}{12}\sum_{m=1}^{12} \min(f_m,\,30)
```

Sem `altitude`, $t_{0,m} = t_m$; com $\phi = 0$, $BT_{0c} = BT_{0t}$.
Ex.: a 10° de latitude e 28 °C ao nível do mar, $BT_{0c}$ = 24,83 °C
(tropical). A **região** sai da fileira de $BT_{0c}$; a **fileira do
hexágono** e a **faixa altitudinal** saem de $BT_t$, com uma trava: se a
fileira de $BT_t$ é a da região ou uma mais quente, a faixa é basal e a
fileira do hexágono é a da região. Ex.: no Chaco, $BT_t$ = 24,4 °C mas a
região é subtropical, e o local fica basal subtropical. A correção
monotônica achata $BT_{0c}$ logo acima de 24 °C nas baixadas tropicais;
por isso a faixa não sai dela, e sim de $BT_t$, o que mantém a transição
basal–premontana a ~500–700 m na Costa Rica. A saída
`biotemperatura_efetiva`, $BT_{0c} - (BT_{0t} - BT_t)$, fica só como
diagnóstico. Com `regiao_por='termica'`, $BT_{0t}$ toma o lugar de
$BT_{0c}$ (como na versão 1.4.0). $BT$ continua sendo a saída
`biotemperatura` e só entra na ETP e em $R$, isto é, na escolha do hexágono
dentro da fileira (umidade).

Na fileira 1 (< 1,5 °C) a zona é deserto polar. Fora disso, cada hexágono $k$
do diagrama é definido pelos limites inferiores das suas faixas de
biotemperatura ($BT_k$: 1,5; 3; 6; 12; 24 °C), precipitação ($P_k$: 62,5;
125; …; 8000 mm) e razão ($R_k$: 0,125; 0,25; …; 16). Com
`metodo_hexagono='faixas'`, a fileira (1,5–3; 3–6; 6–12; 12–24;
≥ 24 °C) vem de $BT_t$ com a trava acima e a zona é, entre os hexágonos dessa fileira, a do centro
mais próximo no espaço log₂ de precipitação e razão:

```math
d_k^2 = \left(\log_2 P_{anual} - \log_2 P_k - \tfrac12\right)^2 + \left(\log_2 R - \log_2 R_k - \tfrac12\right)^2
```

Assim o hexágono, a região e a faixa altitudinal nunca se contradizem. Com
`metodo_hexagono='centroide'` (comportamento até a versão 1.3.0), tudo sai de
$BT$ (deserto polar com $BT < 1{,}5$ °C), a distância inclui a
biotemperatura, $\left(\log_2 BT - \log_2 BT_k - \tfrac12\right)^2$, e
todos os hexágonos concorrem; perto da borda entre fileiras, o hexágono
escolhido pode ser de outra fileira que não a de $BT$ (ex.: floresta muito
úmida subtropical com $BT$ = 24,4 °C).

Ex.: a floresta úmida tropical tem $BT_k = 24$, $P_k = 2000$ e
$R_k = 0{,}5$ (faixas 24–48 °C, 2000–4000 mm e 0,5–1). Os triângulos de
transição do diagrama ficam com o hexágono mais próximo. Temperado quente
e subtropical dividem os mesmos hexágonos (12–24 °C): o local é
subtropical se não tem geada (`geada=False`) ou, sem esse dado, se
$BT_t \ge 12\sqrt{2} = 16{,}97$ °C (linha crítica de temperatura; $BT_{0c}$ para a região, $BT$ com
`'centroide'`).

Zonas (`HOLDRIDGE_ZONAS`, `HOLDRIDGE_ZONAS_EN`), com as faixas de cada hexágono
(o centro fica no meio de cada faixa, em log₂; temperado quente e
subtropical se separam pela geada ou pela linha de 16,97 °C):

| id | Zona | Nome original | BT (°C) | P (mm) | ETP/P |
|---|---|---|---|---|---|
| 1 | Deserto polar | Polar desert | < 1,5 | — | — |
| 2 | Tundra seca subpolar | Subpolar dry tundra | 1,5–3 | 62,5–125 | 1–2 |
| 3 | Tundra úmida subpolar | Subpolar moist tundra | 1,5–3 | 125–250 | 0,5–1 |
| 4 | Tundra muito úmida subpolar | Subpolar wet tundra | 1,5–3 | 250–500 | 0,25–0,5 |
| 5 | Tundra pluvial subpolar | Subpolar rain tundra | 1,5–3 | 500–1000 | 0,125–0,25 |
| 6 | Deserto boreal | Boreal desert | 3–6 | 62,5–125 | 2–4 |
| 7 | Arbustal seco boreal | Boreal dry scrub | 3–6 | 125–250 | 1–2 |
| 8 | Floresta úmida boreal | Boreal moist forest | 3–6 | 250–500 | 0,5–1 |
| 9 | Floresta muito úmida boreal | Boreal wet forest | 3–6 | 500–1000 | 0,25–0,5 |
| 10 | Floresta pluvial boreal | Boreal rain forest | 3–6 | 1000–2000 | 0,125–0,25 |
| 11 | Deserto temperado frio | Cool temperate desert | 6–12 | 62,5–125 | 4–8 |
| 12 | Arbustal desértico temperado frio | Cool temperate desert scrub | 6–12 | 125–250 | 2–4 |
| 13 | Estepe temperada fria | Cool temperate steppe | 6–12 | 250–500 | 1–2 |
| 14 | Floresta úmida temperada fria | Cool temperate moist forest | 6–12 | 500–1000 | 0,5–1 |
| 15 | Floresta muito úmida temperada fria | Cool temperate wet forest | 6–12 | 1000–2000 | 0,25–0,5 |
| 16 | Floresta pluvial temperada fria | Cool temperate rain forest | 6–12 | 2000–4000 | 0,125–0,25 |
| 17 | Deserto temperado quente | Warm temperate desert | 12–24 | 62,5–125 | 8–16 |
| 18 | Arbustal desértico temperado quente | Warm temperate desert scrub | 12–24 | 125–250 | 4–8 |
| 19 | Estepe espinhosa temperada quente | Warm temperate thorn steppe | 12–24 | 250–500 | 2–4 |
| 20 | Floresta seca temperada quente | Warm temperate dry forest | 12–24 | 500–1000 | 1–2 |
| 21 | Floresta úmida temperada quente | Warm temperate moist forest | 12–24 | 1000–2000 | 0,5–1 |
| 22 | Floresta muito úmida temperada quente | Warm temperate wet forest | 12–24 | 2000–4000 | 0,25–0,5 |
| 23 | Floresta pluvial temperada quente | Warm temperate rain forest | 12–24 | 4000–8000 | 0,125–0,25 |
| 24 | Deserto subtropical | Subtropical desert | 12–24 | 62,5–125 | 8–16 |
| 25 | Arbustal desértico subtropical | Subtropical desert scrub | 12–24 | 125–250 | 4–8 |
| 26 | Bosque espinhoso subtropical | Subtropical thorn woodland | 12–24 | 250–500 | 2–4 |
| 27 | Floresta seca subtropical | Subtropical dry forest | 12–24 | 500–1000 | 1–2 |
| 28 | Floresta úmida subtropical | Subtropical moist forest | 12–24 | 1000–2000 | 0,5–1 |
| 29 | Floresta muito úmida subtropical | Subtropical wet forest | 12–24 | 2000–4000 | 0,25–0,5 |
| 30 | Floresta pluvial subtropical | Subtropical rain forest | 12–24 | 4000–8000 | 0,125–0,25 |
| 31 | Deserto tropical | Tropical desert | 24–48 | 62,5–125 | 16–32 |
| 32 | Arbustal desértico tropical | Tropical desert scrub | 24–48 | 125–250 | 8–16 |
| 33 | Bosque espinhoso tropical | Tropical thorn woodland | 24–48 | 250–500 | 4–8 |
| 34 | Floresta muito seca tropical | Tropical very dry forest | 24–48 | 500–1000 | 2–4 |
| 35 | Floresta seca tropical | Tropical dry forest | 24–48 | 1000–2000 | 1–2 |
| 36 | Floresta úmida tropical | Tropical moist forest | 24–48 | 2000–4000 | 0,5–1 |
| 37 | Floresta muito úmida tropical | Tropical wet forest | 24–48 | 4000–8000 | 0,25–0,5 |
| 38 | Floresta pluvial tropical | Tropical rain forest | 24–48 | 8000–16000 | 0,125–0,25 |

**Faixas altitudinais** (com `altitude`; Lugo et al., 1999). A região
latitudinal sai de $BT_{0c}$ e a faixa altitudinal sai de $BT_t$, na
mesma escala de fileiras, com a trava (fileira de $BT_t$ igual à da região
ou mais quente → basal). Como $BT_{0c}$ não fica abaixo da fileira de
$BT_t$ por causa da altitude, a faixa é sempre basal ao nível do mar, e
subir a altitude nunca dá uma faixa mais quente. A premontana só existe na
região tropical. Na faixa, a montana baixa vale com $BT_t < 16{,}97$ °C
**ou** com geada: a geada só acrescenta, nunca tira (ex.: $BT_t$ = 15 °C
sem geada é montana baixa, não premontana). Na região, com `geada`
informada, a geada decide sozinha entre temperada quente e subtropical
(Lugo et al., 1999), e nessas regiões a $BT_t$ de 12–24 °C é basal. A regra difusa nunca deixa a região abaixo da fileira de
$BT_t$ quando $BT_{0c}$ chega a ela.
Com `metodo_hexagono='centroide'`, a região sai de $BT_0$ (a $BT$ corrigida
das temperaturas $t_{0,m}$) e a faixa sai de $BT$, como na versão 1.3.0.

| Fileira | $BT$ (°C) | Região latitudinal ($BT_0$) | Faixa altitudinal ($BT$) |
|---|---|---|---|
| 1 | < 1,5 | polar | nival |
| 2 | 1,5–3 | subpolar | alpina |
| 3 | 3–6 | boreal | subalpina |
| 4 | 6–12 | temperada fria | montana |
| 5 | 12–24, com geada ou < 16,97 | temperada quente | montana baixa |
| 6 | 12–24, sem geada ou ≥ 16,97 | subtropical | premontana |
| 7 | ≥ 24 | tropical | — |

Se a fileira de $BT_0$ é mais quente que a de $BT$, o nome junta tipo de
vegetação (do hexágono), faixa e região, como "Floresta úmida premontana
tropical" ou "Floresta úmida montana baixa subtropical"; na fileira 1, o
nome é "Nival" + região. Se as duas fileiras coincidem, a faixa é basal e
o nome é o da zona. Com `regra_difusa=True` (padrão), $BT_{0c}$ só passa para
a fileira seguinte quando chega a 1,68; 3,36; 6,72 ou 13,44 °C (vértice
inferior de cada fileira fria de hexágonos; Lugo et al., 1999, Tab. 1); a
fronteira subtropical/tropical fica em $BT_{0c} \ge 24$ °C, sem margem (com
`metodo_hexagono='centroide'`, 26,89 °C, como na 1.3.0). Assim,
um local com $BT$ = 5,95 °C a 17 m ($BT_0$ = 6,05 °C) fica "Floresta úmida
boreal", e não "Floresta úmida subalpina temperada fria". O `id` é sempre o
do hexágono.

**Onde:**
- `T` — temperatura média mensal, em °C
- `P` — precipitação mensal, em mm/mês
- `lat` — latitude ($\phi$), em graus
- `ETP` — ETP mensal, em mm/mês (opcional; se `None`, usa $58{,}93 \cdot BT$)
- `limiar_correcao` — temperatura mensal acima da qual se corrige pela
  latitude, em °C (padrão 24; `None` corrige todos os meses)
- `geada` — `True` onde há geada (temperado quente), `False` onde não há
  (subtropical); `None` usa a linha crítica de 16,97 °C
- `altitude` — altitude ($z$), em m (opcional; ativa as faixas altitudinais)
- `regra_difusa` — regra "fuzzy" de Lugo et al. (1999) para a região
  (padrão `True`)
- `metodo_hexagono` — `'faixas'` (padrão: região por $BT_{0c}$, fileira e
  faixa por $BT_t$ com a trava, hexágono na fileira por $P$ e $R$) ou `'centroide'`
  (como na versão 1.3.0: hexágono mais próximo em 3D, região e faixa pela
  $BT$ corrigida)
- `regiao_por` — com `'faixas'`: `'corrigida'` (padrão; $BT_{0c}$ e
  $BT_t$) ou `'termica'` ($BT_{0t}$ e $BT_t$, como na versão 1.4.0, para
  análise de sensibilidade)
- retorno — `id` (1–38), `classe` (nome da zona em português), `classe_en`
  (nome original em inglês, como na fonte),
  `biotemperatura` ($BT$, °C), `biotemperatura_termica` ($BT_t$, °C) e
  `biotemperatura_efetiva` ($BT_{0c} - (BT_{0t} - BT_t)$, °C, só diagnóstico), essas duas só com `'faixas'`,
  `P_anual`, `ETP_anual` (mm) e `razao_ETP`; com `altitude`, também
  `regiao` (1–7), `faixa` (0 = basal, 1–6 como na tabela),
  `biotemperatura_nivel_mar` ($BT_{0t}$, ou $BT_0$ com `'centroide'`; °C) e,
  com `'faixas'`, `biotemperatura_nivel_mar_corrigida` ($BT_{0c}$, °C)

**Referências:** Alvares, C. A.; Stape, J. L.; Sentelhas, P. C.; Gonçalves,
J. L. M.; Sparovek, G. (2013) Köppen's climate classification map for Brazil,
*Meteorol. Z.* 22(6):711–728, doi:[10.1127/0941-2948/2013/0507](https://doi.org/10.1127/0941-2948/2013/0507) ·
Kottek, M. et al. (2006) *Meteorol. Z.* 15(3):259–263,
doi:[10.1127/0941-2948/2006/0130](https://doi.org/10.1127/0941-2948/2006/0130) ·
Peel, M. C.; Finlayson, B. L.; McMahon, T. A. (2007) Updated world map of the
Köppen-Geiger climate classification, *Hydrol. Earth Syst. Sci.* 11(5):1633–1644,
doi:[10.5194/hess-11-1633-2007](https://doi.org/10.5194/hess-11-1633-2007) · Thornthwaite, C. W. (1948)
*Geogr. Rev.* 38:55–94 · Camargo, A. P. (1991) · Maluf, J. R. T. (2000)
*Rev. Bras. Agrometeorol.* 8:141–150 · Aparecido, L. E. O. et al. (2016)
*Ciênc. Agrotec.* 40:405–417 · Holdridge, L. R. (1967) *Life zone ecology* ·
Lugo, A. E.; Brown, S. L.; Dodson, R.; Smith, T. S.; Shugart, H. H. (1999)
The Holdridge life zones of the conterminous United States in relation to
ecosystem mapping, *J. Biogeogr.* 26(5):1025–1038,
doi:[10.1046/j.1365-2699.1999.00329.x](https://doi.org/10.1046/j.1365-2699.1999.00329.x)

---

## 10. Produtividade Potencial e Atingível

Módulo `agrometeorologiapy.produtividade`. Modelo da Zona Agroecológica da
FAO (Doorenbos & Kassam, 1979), com as correções de temperatura de Barbieri &
Tuon (1992), em Pereira et al. (2002). As constantes e os valores tabelados
têm os valores usuais como padrão, mas todos são parâmetros da função.

### n/N
Quando não há heliógrafo, a razão de insolação vem de `relacao_n_N` (seção 2),
a equação de Angström-Prescott invertida. `produtividade_potencial` a usa
quando o df traz `Qg` em vez de `nN`.

### `cTn(T, rota, T_limiar=16.5)` · `cTc(T, rota, T_limiar=16.5)`
Correções de temperatura da fotossíntese para céu nublado ($cT_n$) e claro
($cT_c$), limitadas a zero.

**C3** (soja, trigo, feijão, girassol):

```math
cT_n = -0{,}0425 + 0{,}035\,T + 0{,}00325\,T^2 - 0{,}0000925\,T^3
```

```math
cT_c = 0{,}583 + 0{,}014\,T + 0{,}0013\,T^2 - 0{,}000037\,T^3
```

**C4** (milho, sorgo, cana):

| Condição | $cT_n$ | $cT_c$ |
|---|---|---|
| $T \ge 16{,}5$ °C | $-1{,}064 + 0{,}173 T - 0{,}0029 T^2$ | $-4{,}16 + 0{,}4325 T - 0{,}00725 T^2$ |
| $T < 16{,}5$ °C | $-4{,}16 + 0{,}4325 T - 0{,}00725 T^2$ | $-9{,}32 + 0{,}865 T - 0{,}0145 T^2$ |

**Onde:**
- `T` — temperatura média do ar no período, em °C
- `rota` — `'C3'` ou `'C4'` (obrigatório)
- `T_limiar` — troca de polinômio das C4, em °C (padrão 16,5)

### `PPBp(Qo, nN, cTc, cTn, a_c=107.2, b_c=8.604, a_n=31.7, b_n=5.234)`
Produtividade potencial bruta padrão da cultura padrão (IAF = 5):

```math
PPB_c = (107{,}2 + 8{,}604\,Q_o)\, cT_c\, \frac{n}{N} \qquad PPB_n = (31{,}7 + 5{,}234\,Q_o)\, cT_n \left(1 - \frac{n}{N}\right)
```

```math
PPBp = PPB_c + PPB_n
```

**Onde:**
- `Qo` — irradiância extraterrestre, em MJ m⁻² d⁻¹
- `nN` — razão de insolação
- $PPBp$ (retorno) — em kg MS ha⁻¹ d⁻¹
- os coeficientes são os de Doorenbos & Kassam (0,36 e 0,219, com $Q_o$ em
  cal cm⁻² d⁻¹) convertidos para MJ m⁻² d⁻¹

### `CIAF(IAF, IAF_padrao=5.0)` · `CR(T, T_limiar=20.0, CR_frio=0.6, CR_quente=0.5)`

```math
CIAF = 0{,}0093 + 0{,}185\,IAF - 0{,}0175\,IAF^2 \;\;(IAF < 5), \qquad CIAF = 0{,}5 \;\;(IAF \ge 5)
```

```math
CR = 0{,}6 \;\;(T < 20\ °C), \qquad CR = 0{,}5 \;\;(T \ge 20\ °C)
```

### `produtividade_potencial(df, lat, rota, IAF=5.0, Cc=0.35, U=13.0, intervalo='dec', semeadura=None, ciclo=None, ...)`
Acumula a produtividade potencial período a período ao longo do ciclo:

```math
PPf = \frac{\sum_{p} PPBp_p \cdot ND_p \cdot CIAF \cdot CR_p \cdot C_c}{1 - 0{,}01\,U}
```

**Onde:**
- `df` — uma linha por período: `Tmed` (°C); radiação como `nN`, como `n` e
  `N`, ou como `Qg` (MJ m⁻² d⁻¹); `Qo` (opcional, calculada a partir de `lat`
  e das datas); datas em `data`, DatetimeIndex ou `dia` e `mes` (+ `ano`);
  `ND` (opcional)
- `intervalo` — escala de tempo: `'d'` (diário), `'dec'` (decendial do
  calendário: 1–10, 11–20 e 21–fim do mês, com 8 a 11 dias) ou `'M'` (mensal)
- $ND_p$ — dias do período com a cultura no campo. Com `semeadura` e `ciclo`
  (dias, contando o da semeadura), os períodos das pontas ficam parciais e os
  de fora do ciclo são descartados
- `IAF`, `Cc`, `U` — IAF máximo, índice de colheita e umidade do produto, em %
- retorno — DataFrame com `ND`, `Qo`, `nN`, `cTn`, `cTc`, `PPBc`, `PPBn`,
  `PPBp`, `CR`, `PPf_periodo` e `PPf_acum` (kg ha⁻¹); `attrs['PPf']`

### `produtividade_atingivel(PPf, ETR, ETc, ky, fase=None, metodo='produtorio')`
Penalização pelo déficit hídrico:

```math
1 - \frac{PA}{PPf} = k_y \left(1 - \frac{ETR}{ETc}\right)
```

- **Produtório** (Battisti et al., 2013), fase a fase em sequência:

  $`\displaystyle PA = PPf \cdot \prod_i \left[1 - k_{y,i}\left(1 - \frac{ETR_i}{ETc_i}\right)\right]`$

- **Etapa única**, com o $k_y$ do ciclo:

  $`\displaystyle PA = PPf \cdot \left[1 - k_{y,ciclo}\left(1 - \frac{\sum ETR}{\sum ETc}\right)\right]`$

```math
EC = \frac{PA}{PPf}
```

**Onde:**
- `ETR`, `ETc` — em mm, por fase ou por período (ex.: saída de
  `balanco_hidrico_cultura`); com `fase`, são somados por fase
- `ky` — um por fase (sequência ou dict `{fase: ky}`) ou o do ciclo
- cada fator é limitado a zero; fases com $ETc = 0$ não penalizam
- retorno — uma linha por fase com `ETc`, `ETR`, `ETR/ETc`, `ky`, `fator`,
  `PA_inicial`, `PA_final`, `perda` e `EC`; `attrs['PA']` e `attrs['EC']`

**Referências:** Doorenbos, J.; Kassam, A. H. (1979) *Yield response to water*,
FAO Irrigation and Drainage Paper 33 · Barbieri, V.; Tuon, R. L. (1992) ESALQ/USP ·
Pereira, A. R.; Angelocci, L. R.; Sentelhas, P. C. (2002) *Agrometeorologia* ·
Battisti, R. et al. (2013) *Ciência Rural* 43:390–396

---

## 11. Precipitação e Seca

Módulo `agrometeorologiapy.precipitacao`. Probabilidades de chuva pela
distribuição gama mista (Thom, 1958), veranicos e os índices de seca SPI
(McKee et al., 1993) e SPEI (Vicente-Serrano et al., 2010).

### `parametros_gama(P)`
Distribuição gama mista: probabilidade $q$ de total nulo mais uma gama dos
totais não nulos, ajustada pela aproximação de Thom da máxima verossimilhança:

```math
A = \ln \bar{x} - \overline{\ln x}, \qquad \alpha = \frac{1 + \sqrt{1 + 4A/3}}{4A}, \qquad \beta = \frac{\bar{x}}{\alpha}, \qquad q = \frac{n_0}{n}
```

**Onde:**
- `P` — totais de um mesmo período (ex.: os janeiros de cada ano), em mm
- $\bar{x}$, $\overline{\ln x}$ — médias dos totais não nulos e de seus logaritmos
- $n_0$ — número de totais nulos; $n$ — número de totais
- retorno — `{'alfa', 'beta' (mm), 'q'}`

### `probabilidade_gama(x, alfa, beta, q=0.0)` · `chuva_provavel(alfa, beta, q=0.0, probabilidade=0.75)`

```math
F(x) = q + (1 - q)\, \frac{\gamma(\alpha,\, x/\beta)}{\Gamma(\alpha)}
```

$F(x)$ é a probabilidade de não exceder `x`; a chuva provável é o $x$ com
$1 - F(x) =$ `probabilidade` (0 quando `probabilidade` $\le 1 - q$). Com 0,75,
é a chuva igualada ou superada em 3 de cada 4 anos.

### `probabilidade_excedencia(P)`
Posição de plotagem de Kimball (Weibull), com $m$ a ordem decrescente:

```math
P(X \ge x_m) = \frac{m}{n + 1}
```

### `veranicos(P, limiar=1.0, duracao_minima=5)`
Sequências de dias consecutivos com $P <$ `limiar` (mm) e pelo menos
`duracao_minima` dias. Dias sem dado encerram o veranico. Retorno: um
DataFrame com `inicio`, `fim` e `duracao` (dias).

### `spi(P, escala=3, mes_inicial=1)`
A chuva mensal é somada em `escala` meses; para cada mês do calendário,
ajusta-se a gama mista (`parametros_gama`) e transforma-se a probabilidade na
normal padrão:

```math
SPI = \Phi^{-1}\left[F\left(\textstyle\sum_{escala} P\right)\right]
```

### `spei(P, ETP, escala=3, mes_inicial=1)`
Como o SPI, sobre $D = P - ETP$ acumulado, com a distribuição log-logística
de três parâmetros na forma logística generalizada (Hosking, 1986), ajustada
por momentos ponderados por probabilidade não viesados (Beguería et al.,
2014), como no pacote R SPEI:

```math
F(x) = \frac{1}{1 + e^{-y}}, \qquad y = -\frac{1}{k} \ln\left[1 - \frac{k\,(x - \xi)}{\alpha}\right], \qquad SPEI = \Phi^{-1}[F(D)]
```

**Onde:** $\xi$, $\alpha$ e $k$ — posição, escala e forma, obtidas dos
momentos-L ($k = -\tau_3$, $\alpha = \lambda_2 \sin(k\pi) / (k\pi)$,
$\xi = \lambda_1 - \alpha\,[1/k - \pi / \sin(k\pi)]$).

### `categoria_seca(indice)`

| SPI / SPEI | Classe |
|---|---|
| $\ge 2{,}0$ | Extremamente úmido |
| 1,5 a 1,99 | Muito úmido |
| 1,0 a 1,49 | Moderadamente úmido |
| −0,99 a 0,99 | Próximo ao normal |
| −1,0 a −1,49 | Moderadamente seco |
| −1,5 a −1,99 | Severamente seco |
| $\le -2{,}0$ | Extremamente seco |

**Referências:** Thom, H. C. S. (1958) *Mon. Wea. Rev.* 86:117–122 · McKee,
T. B.; Doesken, N. J.; Kleist, J. (1993) *8th Conf. Applied Climatology*, AMS,
179–184 · Hosking, J. R. M. (1986) IBM Research Report RC12210 ·
Vicente-Serrano, S. M.; Beguería, S.; López-Moreno, J. I. (2010) *J. Climate*
23:1696–1718 · Beguería, S. et al. (2014) *Int. J. Climatol.* 34:3001–3023

---

## 12. Riscos Agroclimáticos

Módulo `agrometeorologiapy.riscos`.

### `probabilidade_geada(Tmin, limiar=3.0, metodo='normal')` · `periodo_retorno(probabilidade)`
A partir das temperaturas mínimas absolutas anuais:

```math
P(T_{min} \le T_c) = \Phi\left(\frac{T_c - \bar{T}_{min}}{s}\right) \;\; \text{('normal')}, \qquad P = \frac{n(T_{min} \le T_c)}{n} \;\; \text{('empirico')}
```

```math
TR = \frac{1}{P}
```

**Onde:**
- $T_c$ — `limiar`, em °C (padrão 3,0: mínima no abrigo associada à geada na relva)
- $s$ — desvio padrão amostral; $TR$ — período de retorno, em anos

### `indice_temperatura_umidade(T, UR)` · `categoria_itu(ITU)`

```math
ITU = (1{,}8\,T + 32) - (0{,}55 - 0{,}0055\,UR)(1{,}8\,T - 26)
```

| ITU | Classe (LCI, 1970) |
|---|---|
| < 75 | Normal |
| 75 a 78 | Alerta |
| 79 a 83 | Perigo |
| $\ge 84$ | Emergência |

### `dias_estresse_calor(Tmax, Tcrit)` · `graus_dia_estresse_calor(Tmax, Tcrit)`

```math
N = \sum_i [T_{max,i} > T_{crit}], \qquad GDE = \sum_i \max(T_{max,i} - T_{crit},\, 0)
```

### `duracao_molhamento_foliar(UR, limiar=90.0, intervalo=1.0)`
Número de horas com umidade relativa igual ou acima do limiar (NHUR):

```math
DPM = \Delta t \sum_i [UR_i \ge UR_{limiar}]
```

**Onde:** $\Delta t$ — `intervalo` entre observações, em horas.

### `dias_infeccao(T, UR, limiar=90.0, horas_min=6, faixa_T=(15, 28), hora_inicio=12)`
Um dia é favorável à infecção se DPM $\ge$ `horas_min` e a temperatura média das
horas molhadas está em `faixa_T`. O dia começa em `hora_inicio` da véspera.

**Referências:** NRC (1971) *A guide to environmental research on animals* ·
LCI (1970) *Patterns of transit losses*, Livestock Conservation Institute ·
Sentelhas, P. C. et al. (2008) *Agric. For. Meteorol.* 148:392–400

---

## 13. Avaliação de Modelos

Módulo `agrometeorologiapy.avaliacao_modelos`. Em todas as funções, $O$ são
os valores observados (`obs`) e $E$ os estimados (`est`); pares com NaN são
descartados.

### `mbe`, `mae`, `rmse`, `r_pearson`

```math
MBE = \frac{1}{n}\sum (E_i - O_i), \qquad MAE = \frac{1}{n}\sum |E_i - O_i|, \qquad RMSE = \sqrt{\frac{1}{n}\sum (E_i - O_i)^2}
```

### `d_willmott(obs, est)` · `indice_confianca(obs, est)` · `categoria_indice_confianca(c)`

```math
d = 1 - \frac{\sum (E_i - O_i)^2}{\sum \left(|E_i - \bar{O}| + |O_i - \bar{O}|\right)^2}, \qquad c = r \cdot d
```

| c | Desempenho (Camargo & Sentelhas, 1997) |
|---|---|
| > 0,85 | Ótimo |
| 0,76 a 0,85 | Muito bom |
| 0,66 a 0,75 | Bom |
| 0,61 a 0,65 | Mediano |
| 0,51 a 0,60 | Sofrível |
| 0,41 a 0,50 | Mau |
| $\le 0{,}40$ | Péssimo |

### `nse(obs, est)` · `kge(obs, est, versao=2009)`

```math
NSE = 1 - \frac{\sum (O_i - E_i)^2}{\sum (O_i - \bar{O})^2}
```

```math
KGE = 1 - \sqrt{(r - 1)^2 + (a - 1)^2 + (b - 1)^2}, \qquad b = \frac{\bar{E}}{\bar{O}}
```

**Onde:** $a = \sigma_E / \sigma_O$ (`versao=2009`, Gupta et al.) ou
$a = CV_E / CV_O$ (`versao=2012`, Kling et al.).

### `avaliar_modelo(obs, est)`
Dicionário com `n`, `MBE`, `MAE`, `RMSE`, `r`, `d`, `c`, `NSE` e `KGE`.

**Referências:** Nash, J. E.; Sutcliffe, J. V. (1970) *J. Hydrol.* 10:282–290 ·
Willmott, C. J. (1981) *Phys. Geogr.* 2:184–194 · Camargo, A. P.; Sentelhas,
P. C. (1997) *Rev. Bras. Agrometeorol.* 5:89–97 · Gupta, H. V. et al. (2009)
*J. Hydrol.* 377:80–91 · Kling, H.; Fuchs, M.; Paulin, M. (2012) *J. Hydrol.*
424–425:264–277 · Knoben, W. J. M.; Freer, J. E.; Woods, R. A. (2019)
*Hydrol. Earth Syst. Sci.* 23:4323–4331

---

## 14. Safra

### `simular_safra(df, eto, semeadura, CT=1500, Tb=10, ...)` · `simular_safras(df, eto, semeadura, anos, ...)`
Balanço diário da depleção na zona radicular, da semeadura à maturação (FAO-56,
cap. 8). A maturação é o dia em que os graus-dia (`graus_dia`) atingem `CT`; as
fases terminam nas frações `fim_fases` de `CT`. O $K_c$ é constante nas fases
inicial e média e linear entre elas; as raízes se aprofundam linearmente no
tempo térmico até o início da fase média.

```math
CAD = CAD_m \, Z_r, \qquad AFD = p \, CAD, \qquad p = p_{tab} + 0{,}04 \, (5 - ET_c)
```

```math
K_s = \begin{cases} 1 & D_r \le AFD \\ \dfrac{CAD - D_r}{CAD - AFD} & D_r > AFD \end{cases}, \qquad ETR = K_s \, K_c \, ET_o
```

```math
D_{r,i} = D_{r,i-1} - Chuva_i - Irrig_i + ETR_i, \qquad 0 \le D_{r,i} \le CAD
```

**Onde:** $CAD_m$ (`CAD_por_m`) — água disponível por metro de solo, em mm/m;
$Z_r$ — profundidade das raízes, em m; $p$ limitado a 0,1–0,8 e $ET_c$ em
mm/dia; $D_r$ — depleção na zona radicular, em mm. A água acima da capacidade de
campo abastece primeiro o solo abaixo das raízes, até a profundidade máxima; o
resto é a percolação DP. Com `irrigar=True`, a irrigação é igual a $D_r$ sempre
que $D_r > AFD$. Não há escoamento superficial.

### `agua_na_semeadura(df, eto, semeadura, Kc_antes=0.9, CAD=130, p=0.55)`
O mesmo balanço nos 365 dias anteriores à semeadura, com $K_c$ e $CAD$
constantes, a partir do solo cheio. Retorna $1 - D_r / CAD$.

### `produtividade_safra(dias, df, lat, rota="C4", ...)`
$Y_p$ é a `produtividade_potencial` acumulada da semeadura à maturação e
$Y_w$, a `produtividade_atingivel` com ETR e $ET_c$ de cada fase:

```math
Y_w = Y_p \prod_{fases} \left[ 1 - k_y \left( 1 - \frac{ETR}{ET_c} \right) \right]
```

### `resumo_safra(dias, ky=1.25)`

```math
ISNA = \frac{\sum ETR}{\sum ET_c}, \qquad \frac{Y_a}{Y_m} = 1 - k_y \, (1 - ISNA)
```

**Referências:** Allen, R. G. et al. (1998) FAO-56 · Doorenbos, J.; Kassam, A. H.
(1979) FAO-33 · Frère, M.; Popov, G. F. (1979) FAO Plant Production and
Protection Paper 17

---

## 15. Dados Climáticos

### `obter_nasa_power(lat, lon, inicio, fim, variaveis=None, cache=True)`
Clima diário de qualquer ponto do globo pelo serviço NASA POWER
(https://power.larc.nasa.gov, comunidade AG), com os símbolos e unidades desta
biblioteca: temperatura, umidade, vento e chuva do MERRA-2 e radiação do CERES.
`df.attrs["altitude"]` é a altitude média da célula da grade, em m. Uma cópia de
cada resposta fica guardada no computador.

### `obter_nasa_power_horario(lat, lon, inicio, fim, variaveis=("T", "UR"), cache=True)`
Dados horários do mesmo serviço, em hora solar local, a partir de 2001.

### `mapear_quantis(serie, referencia, meses=None)`

```math
x_c = F_{obs}^{-1} \left[ F_{grade}(x) \right]
```

**Onde:** $F_{grade}$ e $F_{obs}$ — distribuições empíricas (101 quantis) da
grade e da estação nos dias em que as duas existem.

