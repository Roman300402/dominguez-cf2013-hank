<h1 align="center">De RANK a HANK en una Economía Pequeña y Abierta: Chang y Fernández (2013) para México en Helix</h1>

<p align="center">
  <b>Autor:</b> Román Domínguez Solís — Maestría en Economía, CIDE (Otoño 2026)<br />
  <b>Curso:</b> Métodos Computacionales para Macroeconomía (Prof. Vasudeva Ramaswamy)
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Solver-Helix%20(helix--preview)-1a365d?style=flat-square" alt="Helix" />
  <img src="https://img.shields.io/badge/Validation-Dynare%20(order%3D1)-2b6cb0?style=flat-square" alt="Dynare" />
  <img src="https://img.shields.io/badge/Analysis-Python%203-3776AB?style=flat-square&logo=python&logoColor=white" alt="Python" />
  <img src="https://img.shields.io/badge/Model-SOE%20RANK%20%7C%20HANK%20%7C%20TANK-c53030?style=flat-square" alt="SOE HANK" />
  <img src="https://img.shields.io/badge/Calibration-Mexico%20(1993:Q2--2019:Q4)-2f855a?style=flat-square" alt="Mexico" />
</p>

---

## 1. Resumen

Este proyecto extiende el modelo envolvente de economía pequeña y abierta de Chang y Fernández (2013, *IER*), calibrado a las medias posteriores de la Etapa B para México (1993:Q2–2019:Q4), desde su formulación de agente representativo (**RANK**) hacia un modelo de agentes heterogéneos de un activo (**HANK**) y una extensión de dos agentes (**TANK**) en **Helix**, para responder qué cambia la heterogeneidad de los hogares y por qué. Tras validar `cf2013_rank.yaml` frente a Dynare (`order=1`, error $`\le`$ 0.00321% en agregados reales), construimos `cf2013_hank.yaml` manteniendo idénticos `Firm` y `Rest of the World`, calibrando $`\beta = 0.986302`$ y $`\tau = 10.717830`$ vía `STEADY()` para cuadrar al 0.00000% todos los agregados del RANK, con **21.98%** de hogares en la restricción ($`b=0`$), Gini de riqueza de **0.695** y una propensión marginal a consumir (PMC) promedio de **6.63% trimestral** (**24.01%** anual implícita). Bajo la misma trayectoria exógena de la tasa país ($`R_t`$), la comparación RANK–TANK–HANK muestra que: (i) pasar de GHH a CRRA separable —requerido por una limitación del solver EGM de Helix— explica el giro de signo en impacto de horas y producto; (ii) los hogares restringidos (capturados ya por un TANK con $`\chi =`$ 25.86% *hand-to-mouth* e igual PMC) amplifican en **87%** la caída de impacto del consumo ante un alza de la tasa mundial (−0.44% HANK, −0.41% TANK vs. −0.23% RANK) y multiplican por 2.5–3× el acumulado a 20 trimestres de deuda externa; y (iii) la distribución continua de riqueza y el ahorro precautorio del HANK ($`\beta R^{\text{eff}}\mu^{1-\gamma} = 0.9881 < 1`$) aceleran entre **11% y 24%** la reversión a la media del consumo y la deuda externa frente al TANK.

### Tabla de contenidos

- [1. Resumen](#1-resumen)
- [2. El modelo RANK y su validación en Dynare](#2-el-modelo-rank-y-su-validación-en-dynare)
- [3. Qué cambia en HANK: modelo, calibración y estado estacionario](#3-qué-cambia-en-hank-modelo-calibración-y-estado-estacionario)
- [4. Resultados: funciones de impulso-respuesta RANK vs. HANK (y extensión TANK)](#4-resultados-funciones-de-impulso-respuesta-rank-vs-hank-y-extensión-tank)
- [5. Qué haría a continuación](#5-qué-haría-a-continuación)
- [6. Cómo reproducir](#6-cómo-reproducir)
- [7. Notas sobre Helix (Parte 5)](#7-notas-sobre-helix-parte-5)
- [8. Créditos, declaraciones y permiso de publicación](#8-créditos-declaraciones-y-permiso-de-publicación)

---

## 2. El modelo RANK y su validación en Dynare

El modelo RANK traduce a Helix (`cf2013_rank.yaml`) las ecuaciones A-1 a A-16 de Chang y Fernández (2013), destendenciadas por $`\Gamma_{t-1}`$ con $`g_t = \Gamma_t/\Gamma_{t-1}`$ ($`\mu = 1.0063`$). Incluye tres bloques (`Household` representativo con preferencias GHH, `Firm` con producción Cobb–Douglas y capital de trabajo sobre una fracción $`\theta`$ de la nómina a tasa $`R_{t-1}`$, y `Rest of the World` con spread soberano endógeno y cierre de deuda elástica) y dos mercados ($`w`$ y $`u`$):

$$
Y_t = a_t K_{t-1}^{1-\alpha} (g_t H_t)^{\alpha} \qquad (1)
$$

La calibración usa las medias posteriores de la Etapa B para México: $`\sigma = 2.0`$, $`\omega = 1.625`$ ($`\nu = 0.625`$), $`\alpha = 0.6868`$, $`\delta = 0.050`$, $`R^{\ast}_{ss} = 1.0025`$, $`S_{ss} = 1.0120`$, $`\tau_{\text{RANK}} = 1.7168`$, $`\beta_{\text{RANK}} = 0.998137`$, $`\phi = 14.7406`$, $`\theta = 0.8400`$, $`\eta = 0.7866`$, $`\psi = 0.001`$, $`\bar{d} = 0.10\,Y_{ss} = 0.068884`$, y tres choques AR(1) con $`(\rho, \sigma_e)`$ iguales a $`(0.8850, 0.0047)`$ en `log_a` ($`\log a`$), $`(0.7146, 0.0015)`$ en `log_g_dev` ($`\log(g/\mu)`$) y $`(0.7885, 0.0025)`$ en `log_Rstar_dev` ($`\log(R^{\ast}/R^{\ast}_{ss})`$).

Corrimos cada choque por separado en Dynare (`dynare/cf2013_rank_val.mod`, `stoch_simul(order=1)`) y en Helix (`perturbation`, $`T = 200`$). La Tabla 1 reporta la desviación máxima absoluta en $`t = 1, \dots, 40`$:

**Tabla 1.** Validación numérica de primer orden: desviación máxima absoluta entre Helix ($`T = 200`$) y Dynare (`order=1`) en $`t = 1, \dots, 40`$.

| Choque | $`\max\lvert\Delta Y\rvert`$ (% EE) | $`\max\lvert\Delta C\rvert`$ (% EE) | $`\max\lvert\Delta I\rvert`$ (% EE) | $`\max\lvert\Delta H\rvert`$ (% EE) | $`\max\lvert\Delta(TB/Y)\rvert`$ (pp) | $`\max\lvert\Delta R\rvert`$ (pp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $`\log a`$ (`log_a`) | $`0.00043`$ | $`0.00104`$ | $`0.00122`$ | $`0.00026`$ | $`0.00073`$ | $`6.3\times 10^{-8}`$ |
| $`\log(g/\mu)`$ (`log_g_dev`) | $`0.00111`$ | $`0.00273`$ | $`0.00321`$ | $`0.00069`$ | $`0.00192`$ | $`6.3\times 10^{-8}`$ |
| $`\log(R^{\ast}/R^{\ast}_{ss})`$ (`log_Rstar_dev`) | $`0.00023`$ | $`0.00057`$ | $`0.00067`$ | $`0.00014`$ | $`0.00040`$ | $`6.3\times 10^{-8}`$ |

<br />

<p align="center">
  <img src="figures/fig1_rank_validation_helix_vs_dynare.png" alt="Validación de IRFs RANK: Helix frente a Dynare" width="90%" />
  <br />
  <sub><b>Figura 1:</b> Validación de funciones de impulso-respuesta del modelo RANK en Helix (<i>T</i> = 200) frente a Dynare (<code>stoch_simul(order=1)</code>) para los tres choques estructurales. <i>Fuente: Elaboración propia con base en salidas de Helix (<code>cf2013_rank.yaml</code>) y Dynare (<code>cf2013_rank_val.mod</code>).</i></sub>
</p>

> [!NOTE]
> Las IRFs son visualmente indistinguibles. El minúsculo residuo en la deuda externa (0.18%–0.86% del nivel de $`D`$, que implica $`\le`$ 0.00321% en agregados reales) proviene del truncamiento en espacio de secuencias ($`T = 200`$): bajo $`\psi = 0.001`$, la raíz estable de $`D_t`$ es casi unitaria y su convergencia a $`\bar{d}`$ excede $`T = 200`$, a diferencia de Blanchard–Kahn en horizonte infinito en Dynare.

---

## 3. Qué cambia en HANK: modelo, calibración y estado estacionario

Reemplazamos al hogar representativo por un continuo de hogares heterogéneos y añadimos un `Intermediary` competitivo que mantiene capital $`K`$ y deuda externa $`D`$ y emite un bono doméstico libre de riesgo ex ante $`b`$. Cada hogar posee $`b_{t-1} \ge 0`$ (en unidades de $`\Gamma_{t-1}`$) y productividad $`e_t`$ (cadena Rouwenhorst de 7 estados, $`\rho_e = 0.966`$, $`\sigma_e = 0.50`$, $`\mathbb{E}[e] = 1`$). Su problema de Bellman destendenciado es:

$$
V_t(b_{t-1}, e_t) = \max_{c_t, h_t, b_t \ge 0} \left\lbrace \frac{c_t^{1-\gamma}}{1-\gamma} - \tau \frac{h_t^{1+\nu}}{1+\nu} + \beta g_t^{1-\gamma} \mathbb{E}_t\left[ V_{t+1}(b_t, e_{t+1}) \mid e_t \right] \right\rbrace \qquad (2)
$$

sujeto a la restricción presupuestaria (multiplicador $`\lambda_t`$) y la restricción de no endeudamiento (multiplicador $`\mu_{b,t}`$):

$$
c_t + b_t = R^{\text{eff}}_t b_{t-1} + w_t e_t h_t + \Pi^{\text{tot}}_t e_t \qquad (3a)
$$

$$
b_t \ge 0 \qquad (3b)
$$

con $`R^{\text{eff}}_t = R^{\text{bond}}_{t-1}/g_{t-1}`$, $`R^{\text{bond}}_t = 1/q_t`$ y $`\Pi^{\text{tot}}_t = \Pi_t + \Pi^{\text{int}}_t`$ ($`\Pi^{\text{int}}_{ss} = 0`$). Las condiciones de optimalidad y envolvente del hogar son:

$$
\lambda_t = c_t^{-\gamma} \qquad (4a)
$$

$$
\lambda_t w_t e_t = \tau h_t^{\nu} \qquad (4b)
$$

$$
\lambda_t = \beta g_t^{1-\gamma} \mathbb{E}_t[V_{b,t+1} \mid e_t] + \mu_{b,t} \qquad (4c)
$$

$$
V_{b,t} = \lambda_t R^{\text{eff}}_t \qquad (4d)
$$

Los agregados $`C = \Sigma(c)`$, $`L_s = \Sigma(e h)`$ y $`B = \Sigma(b)`$ vacían los tres mercados agregados:

$$
L_d = L_s \qquad (5a)
$$

$$
\tilde{K} = K_{t-1} \qquad (5b)
$$

$$
B_t + q_t D_t g_t = K_t g_t \qquad (5c)
$$

### Tabla de diferencias (`diff`): `cf2013_rank.yaml` vs. `cf2013_hank.yaml`

**Tabla 2.** Cambios estructurales (`diff`) entre el modelo RANK y el modelo HANK.

| Bloque | `cf2013_rank.yaml` | `cf2013_hank.yaml` | Motivo |
| :--- | :--- | :--- | :--- |
| `Household` | Representativo ($`K, D`$); ecs. A-5 a A-7 y A-9 | Heterogéneo: $`b \in [0, 100]`$ ($`n=200`$, doble exp.) y $`e`$ ($`n=7, \rho=0.966, \sigma=0.5`$) | Desaparecen A-5 a A-7 y A-9; entran riesgo idiosincrático y $`b \ge 0`$ |
| Preferencias | GHH ($`\sigma=2, \omega=1.625`$) | CRRA separable ($`\gamma=2, \nu=0.625`$, Frisch $`= 1.6`$) | Evita raíces espurias del solver EGM con GHH (Sección 7) |
| `Intermediary` | Inexistente | Euler de $`K`$ (A-8), inversión $`I`$ (A-2), $`R_{\text{bond}}=1/q`$, $`R_{\text{eff}}`$ y $`\Pi_{\text{int}}`$ | Separa activos agregados del bono líquido doméstico $`b`$ |
| `Firm` y `Rest of the World` | Ecuaciones A-1 a A-4, A-10 a A-16 | **100% idénticos** | Garantiza trayectoria idéntica de $`R_t`$ y misma tecnología |
| Mercados, $`\Sigma`$ y `STEADY()` | $`w`$ (`Ld=H`), $`u`$; $`\beta, \tau`$ fijos | $`C=\Sigma(c)`$ entra a $`TB`$; $`L_s=\Sigma(eh) \to w`$; $`B=\Sigma(b) \to D`$ (`B + q*D*g = K*g`); `β, τ: STEADY()` | Agregados $`\Sigma`$ alimentan cada mercado e igualan el EE del RANK |

### Calibración y estado estacionario: RANK frente a HANK

Helix calibra $`\beta_{\text{HANK}} = 0.986302 < \beta_{\text{RANK}}`$ (necesario para equilibrar el ahorro precautorio con $`\beta_{\text{HANK}} R^{\text{eff}}_{ss} \mu^{1-\gamma} = 0.9881 < 1`$) y $`\tau_{\text{HANK}} = 10.717830`$. La distribución conjunta $`\mu(b,e)`$ reconstruida por Young (2010) reproduce `ss_distribution.csv` con error máximo de $`4.32\times 10^{-12}`$ y masa nula en $`b=100`$.

**Tabla 3.** Comparación de estado estacionario y estadísticos distributivos: RANK frente a HANK.

| Variable / Estadístico | RANK | HANK | Nota / Diferencia |
| :--- | :---: | :---: | :--- |
| $`Y`$ / $`C`$ / $`I`$ | $`0.6888`$ / $`0.5000`$ / $`0.1882`$ | $`0.6888`$ / $`0.5000`$ / $`0.1882`$ | 0.00000% ($`C/Y =`$ 72.6%, $`I/Y =`$ 27.3%) |
| $`K`$ / $`H`$ ($`L_s`$) / $`w`$ | $`3.3433`$ / $`0.3331`$ / $`1.4033`$ | $`3.3433`$ / $`0.3331`$ / $`1.4033`$ | 0.00000% ($`K/Y=4.85`$) |
| $`r_{\text{dom}}`$ / $`R`$ / $`D`$ / $`TB`$ | 1.453% / $`1.0145`$ / $`0.0689`$ / $`0.0006`$ | 1.453% / $`1.0145`$ / $`0.0689`$ / $`0.0006`$ | 0.00000% ($`D/Y =`$ 10.0%) |
| Bonos domésticos ($`B`$) | — | $`3.2960`$ | $`4.78\,Y_{ss}`$ (mediana $`= 1.06`$) |
| $`\beta`$ / $`\tau`$ | $`0.998137`$ / $`1.716800`$ | **$`0.986302`$ / $`10.717830`$** | Recalibración vía `STEADY()` |
| Restringidos ($`b=0`$ / $`b'=0`$) | 0% | **21.98% / 21.69%** | Masa puntual en $`b=0`$ |
| **PMC trimestral promedio** | $`\approx 0.008`$ (GHH) | **$`0.0663`$ (6.63%)** | **Anual implícita: 24.01%** |
| Gini $`b`$ / Top 10% / Bottom 50% | $`0`$ / 10% / 50% | **$`0.695`$ / 47.0% / 2.7%** | Gini $`c = 0.159`$; Gini $`h = 0.148`$ |

<br />

<p align="center">
  <img src="figures/fig2_hank_wealth_distribution.png" alt="Distribución estacionaria de riqueza y curvas de Lorenz" width="88%" />
  <br />
  <sub><b>Figura 2:</b> Distribución estacionaria de riqueza en bonos domésticos (<i>b</i>) y curvas de Lorenz de riqueza, consumo y horas en el modelo HANK. <i>Fuente: Elaboración propia con base en salidas de estado estacionario de Helix (<code>cf2013_hank.yaml</code>).</i></sub>
</p>

<br />

<p align="center">
  <img src="figures/fig3_hank_consumption_mpc_policy.png" alt="Función política de consumo y PMC trimestral" width="88%" />
  <br />
  <sub><b>Figura 3:</b> Función política de consumo <i>c</i>(<i>b</i>, <i>e</i>) y propensión marginal a consumir trimestral PMC(<i>b</i>, <i>e</i>) por nivel de productividad y riqueza. <i>Fuente: Elaboración propia con base en <code>ss_policies.csv</code> y distribución conjunta reconstruida vía Young (2010).</i></sub>
</p>

En la Figura 3 destaca que la PMC trimestral de los hogares restringidos ($`b'=0`$) es **$`0.241`$** (vs. **$`0.018`$** en no restringidos) y no $`1.0`$: bajo CRRA separable con oferta laboral endógena ($`1/\nu = 1.6`$), la derivada de la restricción presupuestaria respecto a la liquidez $`a = R^{\text{eff}} b`$ arroja:

$$
\frac{\mathrm{d}c}{\mathrm{d}a} = \left( 1 + \frac{\gamma}{\nu} \frac{w e h}{c} \right)^{-1} \approx 0.242 \qquad (6)
$$

> [!IMPORTANT]
> Aproximadamente el **76%** de una transferencia pura recibida por un hogar restringido se absorbe en mayor ocio (reducción de horas trabajadas $`h`$), atenuando la PMC de consumo exactamente como predice la literatura HANK con trabajo endógeno.

---

## 4. Resultados: funciones de impulso-respuesta RANK vs. HANK (y extensión TANK)

Comparamos los tres choques aislados (`perturbation`, $`T=200`$). La Tabla 4 resume impacto en $`t=1`$ y acumulado a 20 trimestres:

**Tabla 4.** Respuestas de impulso comparadas en impacto ($`t=1`$) y acumulado a 20 trimestres (RANK / TANK / HANK).

| Choque | Variable | RANK ($`t=1`$) | HANK ($`t=1`$) | Brecha ($`t=1`$) | Acum. 20T (R / T / H) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **$`\log a`$** (+0.47%) | $`Y`$ (%) / $`C`$ (%) | $`+0.81`$ / $`+1.07`$ | $`-0.72`$ / $`+1.04`$ | $`-1.54`$ / $`-0.03`$ | $`+14.8 / +1.3 / +2.3`$ ; $`+14.5 / +8.2 / +6.9`$ |
| | $`H`$ (%) / $`D/Y_{ss}`$ (%) | $`+0.50`$ / $`+0.70`$ | $`-1.74`$ / $`+2.05`$ | $`-2.24`$ / $`+1.35`$ | $`+10.4 / -7.9 / -6.6`$ ; $`+55.9 / +194.0 / +169.3`$ |
| **$`\log(g/\mu)`$** (+0.15%) | $`Y`$ (%) / $`C`$ (%) | $`+0.18`$ / $`+0.32`$ | $`-0.46`$ / $`+0.43`$ | $`-0.63`$ / $`+0.11`$ | $`-2.1 / -2.4 / -1.7`$ ; $`-1.1 / +0.4 / -0.2`$ |
| | $`H`$ (%) / $`D/Y_{ss}`$ (%) | $`+0.11`$ / $`+0.19`$ | $`-0.81`$ / $`+0.91`$ | $`-0.92`$ / $`+0.73`$ | $`-1.2 / -1.9 / -1.0`$ ; $`+18.9 / +62.1 / +49.9`$ |
| **$`\log(R^{\ast}/R^{\ast}_{ss})`$** ($`+25`$ pbs) | $`Y`$ (%) / $`C`$ (%) | $`0.00`$ / $`-0.23`$ | $`+0.65`$ / $`-0.44`$ | $`+0.65`$ / $`-0.20`$ | $`-2.6 / +0.3 / +0.1`$ ; $`-2.9 / -1.9 / -1.4`$ |
| | $`H`$ (%) / $`D/Y_{ss}`$ (%) | $`0.00`$ / $`-0.47`$ | $`+0.95`$ / $`-1.24`$ | $`+0.95`$ / $`-0.76`$ | $`-2.2 / +1.9 / +1.6`$ ; $`-28.3 / -78.2 / -70.0`$ |

<br />

<p align="center">
  <img src="figures/fig4_irf_log_a_rank_vs_hank.png" alt="IRFs comparativas RANK vs HANK: TFP transitoria" width="90%" />
  <br />
  <sub><b>Figura 4:</b> Funciones de impulso-respuesta RANK frente a HANK ante un choque positivo de TFP transitoria (<code>log_a</code>, +0.47%, <i>ρ</i><sub><i>a</i></sub> = 0.885). <i>Fuente: Elaboración propia con base en simulaciones de Helix (<code>cf2013_rank.yaml</code> y <code>cf2013_hank.yaml</code>).</i></sub>
</p>

<br />

<p align="center">
  <img src="figures/fig5_irf_log_g_rank_vs_hank.png" alt="IRFs comparativas RANK vs HANK: crecimiento tendencial" width="90%" />
  <br />
  <sub><b>Figura 5:</b> Funciones de impulso-respuesta RANK frente a HANK ante un choque positivo de crecimiento tendencial (<code>log_g_dev</code>, +0.15%, <i>ρ</i><sub><i>g</i></sub> = 0.715). <i>Fuente: Elaboración propia con base en simulaciones de Helix (<code>cf2013_rank.yaml</code> y <code>cf2013_hank.yaml</code>).</i></sub>
</p>

<br />

<p align="center">
  <img src="figures/fig6_irf_log_Rstar_rank_vs_hank.png" alt="IRFs comparativas RANK vs HANK: tasa mundial" width="90%" />
  <br />
  <sub><b>Figura 6:</b> Funciones de impulso-respuesta RANK frente a HANK ante un choque contractivo de tasa de interés mundial (<code>log_Rstar_dev</code>, +25 pbs, <i>ρ</i><sub><i>R</i></sub> = 0.789). <i>Fuente: Elaboración propia con base en simulaciones de Helix (<code>cf2013_rank.yaml</code> y <code>cf2013_hank.yaml</code>).</i></sub>
</p>

Como `Rest of the World` es idéntico, $`R_t`$ coincide al $`0.0000`$ pbs en los tres choques ($`-33.19`$, $`-5.87`$ y $`+25.36`$ pbs en $`t=1`$). Ante el alza de $`R^{\ast}`$ (`log_Rstar_dev`), el consumo cae **87% más fuerte en impacto** en HANK (−0.44% vs. −0.23%) al dispararse el ahorro precautorio (pico de $`B_t`$: +0.65% en $`t=9`$), pero se recupera más rápido **ya desde $`t \ge 2`$** (−0.38% HANK vs. −0.41% RANK; acumulado −1.43% vs. −2.94%) gracias a los mayores intereses sobre $`B_t`$ y a las utilidades ex post del intermediario en impacto ($`\Pi_{\text{int}}/Y_{ss} = +0.20`$ pp en $`t=1`$). Ante caídas de tasa (`log_a`, `log_g_dev`), los hogares HANK adelantan consumo (+0.43% vs. +0.32% en tendencia) desacumulando bonos (pico de $`B_t`$: −1.47% en `log_a`, vs. −0.86% en tendencia), lo que multiplica por 2.5–3× el acumulado a 20 trimestres de deuda externa y acelera la reversión del consumo. En paralelo, bajo CRRA separable el efecto riqueza laboral ($`\tau h^\nu = c^{-\gamma} w e`$) invierte el signo de impacto de $`H_1`$ y $`Y_1`$ frente al RANK con GHH. A través de los precios e ingresos que el hogar toma como dados, el ajuste del salario real ($`w_t`$) y del ingreso laboral agregado ($`w_t H_t`$) interactúa con ese efecto riqueza CRRA para amortiguar o invertir $`H_1`$ y $`Y_1`$ frente al RANK con GHH ($`w_1`$ sube +1.01% vs. +0.31% en `log_a`, y cae −0.30% vs. 0.00% en `log_Rstar_dev`). Por su parte, las utilidades totales ($`\Pi_{\text{tot}} = \Pi + \Pi_{\text{int}}`$, que combinan el reembolso del capital de trabajo de la firma y el resultado ex post del intermediario) se distribuyen proporcionalmente a la productividad idiosincrática ($`\Pi_{\text{tot}} e_t`$), concentrando los dividendos en hogares de mayor ingreso y menor PMC, mientras que las transferencias fiscales son nulas en HANK (a diferencia de la transferencia fija $`T_{ss}`$ empleada en TANK). En contraste, **la inversión ($`I_t`$) apenas cambia** entre RANK y HANK (−1.19% RANK vs. −1.04% HANK en impacto ante $`R^{\ast}`$, y +0.56% vs. +0.58% ante tendencia): al fijar la economía pequeña y abierta la tasa doméstica vía no arbitraje internacional ($`q_t \approx 1/R_t`$), la ecuación de Euler del capital en el `Intermediary` aísla la acumulación de capital de la heterogeneidad de los hogares.

### Extensión opcional: el peldaño intermedio TANK (`cf2013_tank.yaml`)

Para separar el efecto de preferencias y de hogares restringidos frente al de la distribución continua de riqueza, construimos un modelo **TANK** (`Ricardian` + `HandToMouth`) con las mismas preferencias CRRA separables ($`\gamma = 2, \nu = 0.625`$), igual estado estacionario agregado (transferencia fija $`T_{ss} = 0.026957`$ tipo Bilbiie 2008) y fracción *hand-to-mouth* calibrada analíticamente en **$`\chi =`$ 25.86%** para igualar la PMC promedio del HANK ($`\text{PMC}_H = 0.2506`$, $`\text{PMC}_R = 0.0020 \Rightarrow \overline{\text{PMC}} = 0.0663`$).

<br />

<p align="center">
  <img src="figures/fig7_tank_vs_hank_vs_rank.png" alt="Extensión TANK vs HANK vs RANK" width="90%" />
  <br />
  <sub><b>Figura 7:</b> Comparación a tres bandas (RANK vs. TANK calibrado a la misma PMC vs. HANK) para los tres choques estructurales: descomposición de impacto y persistencia. <i>Fuente: Elaboración propia con base en simulaciones de Helix (<code>cf2013_rank.yaml</code>, <code>cf2013_tank.yaml</code> y <code>cf2013_hank.yaml</code>).</i></sub>
</p>

> [!TIP]
> La Figura 7 muestra dos hallazgos nítidos: (i) **en impacto ($`t=1`$)**, TANK replica casi exactamente a HANK en los tres choques ($`C_1`$: +1.037% vs. +1.035% en $`\log a`$; +0.438% vs. +0.431% en $`\log(g/\mu)`$; −0.410% vs. −0.437% en $`\log(R^{\ast}/R^{\ast}_{ss})`$) y reproduce el mismo giro en $`H_1`$ y $`Y_1`$, confirmando que ese giro proviene de CRRA vs. GHH; y (ii) **en el mediano plazo ($`t = 4`$–$`40`$)**, TANK sobreestima la persistencia porque el ahorrador ricardiano cumple $`\beta_R R^{\text{eff}}\mu^{1-\gamma} = 1`$, mientras que en HANK el motivo precautorio ($`\beta_{\text{HANK}} R^{\text{eff}}\mu^{1-\gamma} = 0.9881 < 1`$) revierte el consumo y amortigua la deuda externa entre **11% y 24%** más rápido ($`D/Y_{ss}`$ acumulado en $`\log a`$: $`+169.3`$ HANK vs. $`+194.0`$ TANK).

---

## 5. Qué haría a continuación

Tres extensiones fortalecerían la relevancia empírica para México: (1) pasar a un **HANK de dos activos** (bono líquido + capital ilíquido con costos de ajuste) para generar hogares ricos con poca liquidez (*wealthy hand-to-mouth*) y elevar la PMC promedio hacia ~15%–20% trimestral; (2) disciplinar el proceso de ingreso y la desigualdad con microdatos de la **ENIGH (INEGI)**; y (3) evaluar **choques grandes no lineales** de tasa mundial (magnitud 1994 o 2020) con `perfect_foresight` para medir asimetrías en la fracción restringida.

---

## 6. Cómo reproducir

- **Software:** **Dynare 7.2** (MATLAB/Octave) para la Parte 1(b) y **Helix (`helix-preview`, aplicación web vigente a diciembre de 2026; sin hash de *commit* expuesto en la interfaz)** para los tres archivos YAML.
- **Estructura limpia del repositorio** (sin carpetas de salida de Helix ni Dynare):

```text
dominguez-cf2013-hank/
├── README.md
├── cf2013_rank.yaml
├── cf2013_hank.yaml
├── cf2013_tank.yaml
├── dynare/
│   ├── cf2013_model.inc
│   └── cf2013_rank_val.mod
└── figures/
    ├── fig1_rank_validation_helix_vs_dynare.png
    ├── fig2_hank_wealth_distribution.png
    ├── fig3_hank_consumption_mpc_policy.png
    ├── fig4_irf_log_a_rank_vs_hank.png
    ├── fig5_irf_log_g_rank_vs_hank.png
    ├── fig6_irf_log_Rstar_rank_vs_hank.png
    └── fig7_tank_vs_hank_vs_rank.png
```

- **Orden y tiempos observados:** (1) ejecutar `dynare cf2013_rank_val.mod` en `dynare/` (~3 s); (2) correr `cf2013_rank.yaml` en Helix (~10 s por corrida) tres veces con un solo choque activo (`σ_e = 0` en los otros dos) y exportar `Paths`; (3) correr `cf2013_hank.yaml` (~35–55 s primera corrida con `STEADY()`, ~20 s subsecuentes), exportar las 4 tablas de *Steady State* y luego `Paths` para cada choque aislado (`0.0047`, `0.0015`, `0.0025`); (4) correr `cf2013_tank.yaml` (~15 s primera compilación, <5 s subsecuentes) y exportar `Paths` por choque.

---

## 7. Notas sobre Helix (Parte 5)

- **Qué falló (mensajes de error y YAML que los produjo):**
  1. *Solver EGM con utilidad GHH no separable:* con $`\gamma = 2`$, la ecuación admite dos raíces $`c = \tau h^\omega \pm \lambda^{-1/2}`$; sin `STEADY()` ($`\beta = 0.92`$, 31 s), `ss_policies.csv` cayó en la rama negativa espuria ($`c = 0.0253 < \tau h^\omega = 1.0928`$, $`B = 20.75`$), y al imponer la raíz positiva explícita Helix abortó en `iter 0` con `HX-SS-NOCONV` ($`\lVert F \rVert = 2.6\times 10^6`$, jacobiano singular). Cambiar a CRRA separable resolvió el bloqueo.
  2. *Error `HX-TR-EXPAND-EXPR` (`unsupported function :slog`) en TANK:* al despejar `D` sin rezago `D(-1)`, el reductor simbólico generó `slog(...)`, no soportada en la expansión de transición. Sustituir por su equivalente exacto de primer orden `ψ * (D - d_bar)` eliminó el error.

```yaml
# 1) Bloqueo EGM con GHH (rama espuria / HX-SS-NOCONV ‖F‖=2.6e6):
- policy: "c"
  expression: "λ = (c - τ * (h^ω))^(-γ)"   # o explícita: c = τ*(h^ω) + λ^(-1/γ)

# 2) Error HX-TR-EXPAND-EXPR (:slog) en TANK sin rezago D(-1):
- policy: "q"
  expression: "1 / q = R + ψ * (exp(D - d_bar) - 1)"  # fix: ψ * (D - d_bar)
```

- **Qué resultó confuso en la documentación o interfaz:** (1) el botón global de exportación descarga siempre `Paths`, mientras que las 4 tablas del estado estacionario heterogéneo requieren usar el botón individual en cada pestaña; y (2) las restricciones implícitas del bloque `Household` (coeficiente unitario en `b` y prohibición de rezagos sobre precios agregados) solo se descubren al fallar la compilación.
- **Qué funcionalidad eché más de menos:** (1) un interruptor en la interfaz para **aislar choques individuales** sin editar manualmente `σ_e = 0`; (2) reporte automático de la **PMC trimestral promedio** en la pestaña *Steady State*; y (3) advertencia explícita del solver EGM ante utilidades no separables con exponente par.

---

## 8. Créditos, declaraciones y permiso de publicación

- **Autoría y discusiones:** Trabajo individual de **Román Domínguez Solís** (Maestría en Economía, CIDE, Otoño 2026). No se discutió código ni resultados con otros compañeros de clase fuera de las sesiones generales del curso con el Prof. Vasudeva Ramaswamy.
- **Código público y referencias:** Chang, R. y Fernández, A. (2013), *"On the Sources of Aggregate Fluctuations in Emerging Economies"*, *IER* 54(4), 1265–1293; Bilbiie (2008, 2020); código propio de Etapas A y B en Dynare; notas del curso; y tutoriales públicos de Helix (`Krusell-Smith`, `OneAssetHANK` y `TANK`).
- **Declaración de uso de IA:** En este proyecto utilicé Gemini como asistente técnico para estructurar y depurar la sintaxis YAML de Helix (incluyendo el diagnóstico del bloqueo EGM con preferencias GHH, el error `:slog` en el modelo TANK y el diseño del bloque `Intermediary`), redactar scripts de Python para la validación numérica frente a Dynare, el cálculo de la distribución conjunta y la PMC y la generación de las siete figuras, así como para la revisión editorial de este `README.md`. Todas las ejecuciones locales en Dynare y Helix, la exportación y verificación de resultados, las decisiones de calibración e interpretación económica y la revisión final de cada cifra y ecuación fueron realizadas y comprendidas por mí.
- **Permiso de publicación:** Sí otorgo permiso al Prof. Vasudeva Ramaswamy para publicar o compartir este proyecto (repositorio, archivos YAML, figuras y `README.md`) en su sitio web personal o en la sección *submitted repositories* de Helix, bajo mi nombre y con el crédito correspondiente como autor.
