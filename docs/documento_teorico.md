# Documento teórico y metodológico

## Predicción de lluvia en Morelia con Cadenas de Markov y Simulación Monte Carlo

**Autor:** Mikel Augusto Marín Rodríguez

---

## Resumen

Se modela la precipitación diaria en Morelia como una cadena de Markov homogénea de cuatro estados (sin lluvia, ligera, moderada y fuerte), estimada con 1,096 días de entrenamiento (2023-2025). A partir de la cadena se simulan 10,000 trayectorias de 90 días con Monte Carlo, usando un generador congruencial lineal propio, para estimar el número de días lluviosos y las probabilidades de sequía extrema y de lluvia intensa. El modelo se valida con 159 días de 2026 que no intervinieron en la estimación. Se obtiene una media de 22.74 días lluviosos en 90 días, un intervalo de simulación al 95 % de [11, 36] y una probabilidad de sequía extrema de 1.36 %. El análisis también documenta la principal limitación del enfoque: la homogeneidad de la cadena ignora la fuerte estacionalidad de la lluvia.

---

## 1. ¿Por qué? Problemática y contexto

La lluvia es una variable aleatoria con **dependencia temporal**: un día lluvioso suele ir seguido de otro, y los periodos secos también se agrupan. Cuando de la lluvia dependen decisiones con costo, no basta con conocer el promedio; se necesita la **distribución** de lo que puede ocurrir en un horizonte dado:

- **Agricultura y gestión del agua:** cuántos días de lluvia esperar y con qué probabilidad habrá una sequía en el trimestre.
- **Riesgo e inundaciones:** qué tan probable es acumular muchos días de lluvia intensa.
- **Seguros y finanzas (enfoque actuarial):** la frecuencia de eventos extremos de precipitación es el insumo de productos paramétricos y de reservas de riesgo.

Los datos del proyecto muestran los dos rasgos que hacen interesante el problema:

1. **Persistencia:** la probabilidad de que mañana llueva depende del estado de hoy (por ejemplo, tras un día sin lluvia llueve con probabilidad 14.5 %, y tras un día de lluvia fuerte con 68.8 %).
2. **Estacionalidad:** la frecuencia de días con lluvia pasa de entre 2 % y 6 % en enero-abril a más de 50 % en julio-septiembre (ver sección 5.3).

Las cadenas de Markov son el modelo clásico para la ocurrencia de lluvia diaria (Gabriel y Neumann, 1962) porque capturan la persistencia con pocos parámetros y permiten simular escenarios futuros.

## 2. ¿Para qué? Objetivos e impacto

**Objetivo general.** Construir y validar un modelo probabilístico de la lluvia diaria en Morelia y usarlo, mediante simulación Monte Carlo, para cuantificar el riesgo de sequía extrema y de lluvia intensa en un horizonte de 90 días.

**Objetivos específicos.**

1. Definir estados de precipitación a partir de los datos (percentiles de la lluvia observada).
2. Estimar la matriz de transición y la distribución estacionaria.
3. Implementar y verificar un generador de números pseudoaleatorios propio.
4. Simular trayectorias y estimar indicadores con su incertidumbre (error estándar Monte Carlo).
5. Validar el modelo con datos no usados en la estimación e identificar sus límites.

**Impacto esperado.** Un indicador cuantitativo y reproducible que traduce el historial de lluvia en probabilidades de eventos de riesgo, y una evaluación honesta de qué tan confiable es esa traducción.

## 3. ¿Cómo? Fundamento teórico

### 3.1 Cadenas de Markov en tiempo discreto

Sea $\{X_t\}_{t\ge 0}$ una sucesión de variables aleatorias con valores en un espacio de estados finito $S=\{0,1,2,3\}$. Es una **cadena de Markov** si cumple la propiedad de Markov:

$$\Pr(X_{t+1}=j \mid X_t=i, X_{t-1}=i_{t-1},\dots,X_0=i_0)=\Pr(X_{t+1}=j \mid X_t=i).$$

Es **homogénea** si esa probabilidad no depende de $t$ y se escribe $p_{ij}$. La matriz $P=(p_{ij})$ es **estocástica**: $p_{ij}\ge 0$ y $\sum_j p_{ij}=1$. Por las ecuaciones de Chapman–Kolmogorov, la probabilidad de transición en $n$ pasos es la entrada $(i,j)$ de $P^n$ (Norris, 1997).

### 3.2 Definición de los estados

La precipitación diaria $r_t$ (mm) se discretiza con los percentiles 33 y 66 ($P_{33}$, $P_{66}$) de los **días con lluvia del conjunto de entrenamiento**:

| Estado | Nombre | Condición |
|---|---|---|
| 0 | Sin lluvia | $r_t = 0$ |
| 1 | Ligera | $0 < r_t \le P_{33}$ |
| 2 | Moderada | $P_{33} < r_t \le P_{66}$ |
| 3 | Fuerte | $r_t > P_{66}$ |

Calcular los cortes únicamente con el entrenamiento evita que la información de validación influya en la definición del modelo (fuga de información). Con los datos: $P_{33}=1.30$ mm y $P_{66}=6.10$ mm.

### 3.3 Estimación de la matriz de transición

Dada una trayectoria observada $x_0,x_1,\dots,x_T$, la verosimilitud condicional a $x_0$ es

$$L(P)=\prod_{i,j} p_{ij}^{\,n_{ij}},$$

donde $n_{ij}$ es el número de transiciones $i\to j$. El estimador de máxima verosimilitud, sujeto a $\sum_j p_{ij}=1$, es la frecuencia relativa (Anderson y Goodman, 1957):

$$\hat p_{ij}=\frac{n_{ij}}{\sum_{k} n_{ik}}.$$

Con los datos de entrenamiento se obtiene:

| Hoy \ Mañana | S0 Sin lluvia | S1 Ligera | S2 Moderada | S3 Fuerte |
|---|---|---|---|---|
| **S0 Sin lluvia** | 0.855 | 0.059 | 0.042 | 0.044 |
| **S1 Ligera** | 0.564 | 0.202 | 0.181 | 0.053 |
| **S2 Moderada** | 0.391 | 0.130 | 0.250 | 0.228 |
| **S3 Fuerte** | 0.312 | 0.161 | 0.194 | 0.333 |

### 3.4 Distribución estacionaria y ergodicidad

Un vector de probabilidad $\pi$ es **estacionario** si $\pi P=\pi$. Si la cadena es finita, irreducible y aperiódica, $\pi$ existe, es única y $P^n\to\mathbf{1}\pi$ cuando $n\to\infty$ (teorema ergódico para cadenas finitas; Norris, 1997). Aquí **todas las entradas de $\hat P$ son positivas**, de modo que cualquier estado es alcanzable desde cualquiera en un paso y la cadena es irreducible y aperiódica; por tanto $\pi$ es única.

Numéricamente, $\pi$ es el vector propio de $P^{\top}$ asociado al valor propio 1, normalizado para sumar 1. Resultado:

| Estado | Sin lluvia | Ligera | Moderada | Fuerte |
|---|---|---|---|---|
| $\pi$ | 74.52 % | 8.58 % | 8.40 % | 8.49 % |

La probabilidad estacionaria de un día lluvioso es $1-\pi_0=25.48 %$.

### 3.5 Generador de números pseudoaleatorios (Park–Miller)

Un generador congruencial lineal produce la sucesión

$$x_{n+1}=(a\,x_n+c) \bmod m,\qquad u_n=\frac{x_n}{m}.$$

En la variante de Park y Miller (1988) se toma $c=0$, $m=2^{31}-1$ (primo de Mersenne) y $a=48271$. Como $m$ es primo y $a$ es raíz primitiva módulo $m$, para cualquier semilla $x_0\in\{1,\dots,m-1\}$ el periodo es el máximo posible, $m-1$. Los valores $u_n$ se comportan como realizaciones de una $U(0,1)$.

**Verificación de la implementación.** Con $x_0=1$, el término 10 000 debe ser 399 268 537, el valor de referencia del estándar de C++ para `std::minstd_rand`. La implementación lo cumple (`assert` en el notebook).

**Prueba de uniformidad.** Se aplica una prueba $\chi^2$ de bondad de ajuste con $k=20$ intervalos iguales a 10 000 valores. Bajo $H_0$ (los datos son $U(0,1)$):

$$\chi^2=\sum_{l=1}^{k}\frac{(O_l-E_l)^2}{E_l}\sim\chi^2_{k-1},\qquad E_l=\frac{10\,000}{k}.$$

Resultado: $\chi^2=15.92$ con 19 grados de libertad, p-valor $=0.662$; no se rechaza $H_0$ con $\alpha=0.05$. La autocorrelación de rezago 1 es 0.0200, cercana a cero.

![Uniformidad del generador](../results/figures/05_uniformidad_rng.png)

### 3.6 Simulación de la cadena: transformada inversa discreta

Para pasar del estado $i$ al siguiente, se genera $u\sim U(0,1)$ y se elige

$$j^*=\min\Big\{\,j:\ u\le \sum_{l=0}^{j} p_{il}\Big\}.$$

Entonces $\Pr(j^*=j)=p_{ij}$. Repitiendo el procedimiento 90 veces desde el estado inicial se obtiene una **trayectoria** de 90 días.

### 3.7 Estimación por Monte Carlo

Sea $g(\text{trayectoria})$ una estadística de interés (días lluviosos, días de lluvia fuerte, indicador de sequía…). Con $N$ trayectorias independientes $\omega^{(1)},\dots,\omega^{(N)}$,

$$\hat\theta_N=\frac1N\sum_{k=1}^{N} g\big(\omega^{(k)}\big)\xrightarrow{\text{c.s.}}\mathbb{E}[g]$$

por la ley fuerte de los grandes números, y por el teorema central del límite el **error estándar** es $s/\sqrt N$, de modo que un intervalo de confianza aproximado al 95 % para la media es $\hat\theta_N\pm1.96\,s/\sqrt N$ (Robert y Casella, 2004). Para una probabilidad $p=\Pr(A)$ estimada como proporción, $\widehat{SE}=\sqrt{\hat p(1-\hat p)/N}$.

Conviene distinguir dos intervalos:

- **IC de la media:** mide la *precisión del estimador* y se reduce con $N$.
- **Intervalo de simulación al 95 %** (percentiles 2.5 y 97.5 de la distribución simulada): describe la *variabilidad del fenómeno* (qué tan distintos pueden ser dos trimestres) y **no** se reduce al aumentar $N$.

### 3.8 Evaluación de pronósticos probabilísticos: puntaje de Brier

Si $f_t$ es la probabilidad pronosticada de lluvia para el día $t$ y $o_t\in\{0,1\}$ lo observado,

$$BS=\frac1n\sum_{t=1}^{n}(f_t-o_t)^2$$

(Brier, 1950); menor es mejor. Se compara con una referencia mediante la habilidad $BSS=1-BS/BS_{\text{ref}}$ (positiva si mejora a la referencia). En la cadena, la probabilidad de lluvia de mañana dado el estado de hoy $i$ es $1-p_{i0}$.

## 4. Metodología paso a paso

1. **Datos.** Se leen 1,255 registros diarios (2023-01-01 a 2026-06-08); solo se usan `date` y `prcp`. Se verifica que los días sean consecutivos (sin huecos ni duplicados) y se imputan 7 valores faltantes de `prcp` como 0 mm.
2. **Partición temporal.** Entrenamiento: antes del 2026-01-01 (1,096 días). Validación: desde el 2026-01-01 (159 días).
3. **Estados.** Cortes $P_{33}$ y $P_{66}$ calculados solo con el entrenamiento; codificación de ambos conjuntos con los mismos cortes.
4. **Estimación.** Conteo de transiciones, matriz $\hat P$ (con verificación de que las filas suman 1) y distribución estacionaria $\pi$ (verificando $\pi P=\pi$).
5. **Generador.** Implementación de Park–Miller, verificación contra el valor de referencia y prueba $\chi^2$.
6. **Simulación.** $N=10,000$ trayectorias de 90 días con semilla fija 42, partiendo del estado del último día de entrenamiento (31/12/2025, estado 0).
7. **Indicadores.** Media y error estándar, intervalo de simulación al 95 %, $\Pr(\text{días lluviosos}<10)$ y $\Pr(\text{días de lluvia fuerte}>5)$.
8. **Validación.** Frecuencias de estados, puntaje de Brier a un día y contraste de los primeros 90 días de 2026.
9. **Diagnóstico.** Comparación de la frecuencia mensual de lluvia con la frecuencia estacionaria del modelo.

## 5. Resultados

### 5.1 Simulación Monte Carlo a 90 días

| Indicador | Valor |
|---|---|
| Días lluviosos esperados | 22.74 (desv. est. 6.59) |
| Error estándar Monte Carlo | 0.066 → IC 95 % de la media: [22.61, 22.87] |
| Intervalo de simulación al 95 % | [11, 36] días |
| Probabilidad de sequía extrema (< 10 días lluviosos) | 1.36 % (± 0.12 pp de error estándar) |
| Probabilidad de más de 5 días de lluvia fuerte | 68.76 % (± 0.46 pp de error estándar) |
| Días de lluvia fuerte esperados | 7.53 |

![Histograma de días lluviosos simulados](../results/figures/02_histograma_dias_lluviosos.png)

La media estimada se estabiliza al crecer $N$, con un error estándar de 0.066 días.

![Convergencia Monte Carlo](../results/figures/04_convergencia_monte_carlo.png)

### 5.2 Validación con datos de 2026

**(a) Frecuencias de estados.**

| Estado | Modelo ($\pi$) | Observado 2026 |
|---|---|---|
| Sin lluvia | 74.52 % | 62.89 % |
| Ligera | 8.58 % | 14.47 % |
| Moderada | 8.40 % | 13.84 % |
| Fuerte | 8.49 % | 8.81 % |

**(b) Pronóstico a un día (puntaje de Brier, 158 transiciones de validación).**

| Pronóstico | Brier |
|---|---|
| Cadena de Markov | 0.1781 |
| Climatología anual (tasa de lluvia del entrenamiento) | 0.2481 |
| Persistencia (mañana llueve si hoy llovió) | 0.2342 |

La habilidad frente a la climatología anual es de 28.2 %: condicionar en el estado de hoy mejora el pronóstico a un día.

**(c) Contraste a 90 días.** Los primeros 90 días de validación (01/01 a 31/03/2026) tuvieron **19 días lluviosos**, dentro del intervalo de simulación [11, 36]; la simulación asigna una probabilidad de 32.9 % a observar 19 días o menos. Hubo 4 días de lluvia fuerte.

### 5.3 Estacionalidad: la limitación principal

![Estacionalidad](../results/figures/06_estacionalidad.png)

La frecuencia de lluvia varía de manera marcada en el año (por ejemplo, 53.8 % en julio, 52.7 % en agosto y 52.2 % en septiembre), pero el modelo homogéneo usa 25.48 % todo el año. En ene-mar de 2023, 2024 y 2025 hubo 3, 1 y 5 días lluviosos (3.3 % de los días), frente a 19 en 2026. Por tanto, el hecho de que el valor real de 2026 caiga dentro del intervalo no valida por sí solo la estructura del modelo: la simulación sobrestima el trimestre típico de ene-mar y concuerda con 2026 en buena medida porque ese trimestre fue más lluvioso que los tres anteriores.

## 6. Limitaciones y trabajo futuro

1. **Homogeneidad.** Una sola matriz para todo el año ignora la estacionalidad. *Mejora:* cadenas no homogéneas, con una matriz por temporada (lluvias/secas) o por mes.
2. **Orden 1.** Solo cuenta el estado de ayer. *Mejora:* cadenas de orden 2 o más, o modelos con variables adicionales (humedad, presión, temperatura).
3. **Muestra corta.** 3 años de entrenamiento (1,096 días) limitan la precisión de las probabilidades de transición de los estados poco frecuentes (por ejemplo, las filas de los estados 1, 2 y 3 se estiman con menos de 100 transiciones cada una).
4. **Discretización.** Los cortes por percentiles agrupan intensidades distintas en un mismo estado.
5. **Una estación y datos faltantes.** La serie viene de un solo punto, y los faltantes se imputaron como "sin lluvia".
6. **Validación corta y atípica.** Solo 158 transiciones de validación, concentradas en la parte seca del año y con un trimestre inusualmente lluvioso.
7. **Periodo del generador.** Todas las trayectorias salen de un solo generador de periodo $2^{31}-2$; para 10 000 trayectorias de 90 pasos se usan unos 900 000 valores, una fracción despreciable del periodo.

## 7. Conclusiones

- Una cadena de Markov de 4 estados captura la **persistencia** de la lluvia diaria y mejora el pronóstico a un día respecto de la climatología anual (habilidad de 28.2 % en el puntaje de Brier).
- La simulación Monte Carlo permite pasar de la matriz de transición a **indicadores de riesgo** con incertidumbre explícita: 1.36 % de probabilidad de sequía extrema y 68.76 % de más de 5 días de lluvia fuerte en 90 días, bajo el supuesto de homogeneidad.
- El generador propio de Park–Miller se verificó contra un valor de referencia y superó la prueba de uniformidad.
- La **estacionalidad** es la principal debilidad: los pronósticos a 90 días del modelo homogéneo reflejan un promedio anual. El siguiente paso natural es una cadena no homogénea por temporada.

## Referencias

- Anderson, T. W. y Goodman, L. A. (1957). Statistical inference about Markov chains. *The Annals of Mathematical Statistics, 28*(1), 89-110.
- Brier, G. W. (1950). Verification of forecasts expressed in terms of probability. *Monthly Weather Review, 78*(1), 1-3.
- Gabriel, K. R. y Neumann, J. (1962). A Markov chain model for daily rainfall occurrence at Tel Aviv. *Quarterly Journal of the Royal Meteorological Society, 88*(375), 90-95.
- Norris, J. R. (1997). *Markov Chains*. Cambridge University Press.
- Park, S. K. y Miller, K. W. (1988). Random number generators: good ones are hard to find. *Communications of the ACM, 31*(10), 1192-1201.
- Robert, C. P. y Casella, G. (2004). *Monte Carlo Statistical Methods* (2.ª ed.). Springer.
