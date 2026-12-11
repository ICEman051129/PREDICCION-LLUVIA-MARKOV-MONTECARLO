# Predicción de lluvia en Morelia con Cadenas de Markov y Monte Carlo

Proyecto final de **Cadenas de Markov y Monte Carlo** · Autor: **Mikel Augusto Marín Rodríguez**

Modelo probabilístico de la lluvia diaria en Morelia: una **cadena de Markov de 4 estados** (sin lluvia, ligera, moderada, fuerte) estimada con datos diarios y una **simulación Monte Carlo** a 90 días que usa un **generador de números pseudoaleatorios propio** (Park–Miller). El resultado son indicadores de riesgo de **sequía extrema** y de **lluvia intensa**, útiles para planeación agrícola, gestión del agua y análisis de riesgo (por ejemplo, seguros paramétricos).

## Resultados principales

| Indicador (horizonte de 90 días) | Resultado |
|---|---|
| Días lluviosos esperados | **22.74** (error estándar Monte Carlo = 0.066) |
| Intervalo de simulación al 95 % | **[11, 36] días** |
| Probabilidad de sequía extrema (< 10 días lluviosos) | **1.36 %** |
| Probabilidad de más de 5 días de lluvia fuerte | **68.76 %** |
| Mejora del pronóstico a 1 día frente a la climatología (puntaje de Brier) | **28.2 %** |

![Distribución de días lluviosos simulados](results/figures/02_histograma_dias_lluviosos.png)

> **Lectura honesta de los resultados.** La cadena es homogénea (usa la misma matriz todo el año) y los datos de Morelia son marcadamente estacionales: en ene-mar de 2023-2025 llovió el 3.3 % de los días, mientras que el modelo asume 25.48 % todo el año. El contraste con ene-mar de 2026 (19 días lluviosos reales, dentro del intervalo) debe leerse con cuidado: fue un trimestre inusualmente lluvioso frente a los tres años de entrenamiento (3, 1 y 5 días lluviosos). Ver la sección *Limitaciones*.

## Estructura del repositorio

```
prediccion-lluvia-markov-montecarlo/
├── README.md                      <- este archivo
├── requirements.txt               <- dependencias
├── data/
│   └── datos_lluvia.csv           <- datos diarios (2023-01-01 a 2026-06-08)
├── notebooks/
│   └── prediccion_lluvia_markov_montecarlo.ipynb   <- producto principal (código)
├── docs/
│   └── documento_teorico.md       <- porqué, para qué y cómo (fundamento teórico)
└── results/
    ├── resumen_resultados.json    <- métricas del experimento
    ├── matriz_transicion.csv      <- matriz de transición estimada
    └── figures/                   <- gráficas generadas por el notebook
```

## Requisitos del entorno

- **Python ≥ 3.9**
- Librerías (ver `requirements.txt`):

| Librería | Versión mínima | Versión con la que se probó |
|---|---|---|
| numpy | 1.24 | 2.5.4 |
| pandas | 2.0 | 3.0.6 |
| matplotlib | 3.7 | 3.11.2 |
| scipy | 1.10 | 1.18.1 |
| notebook (Jupyter) | 7.0 | — |

El notebook se ejecutó de principio a fin sin errores con Python 3.12.3 y las versiones de la columna derecha.

## Cómo ejecutarlo paso a paso

### Opción A: en tu computadora

```bash
# 1. Clonar el repositorio
git clone https://github.com/<tu-usuario>/prediccion-lluvia-markov-montecarlo.git
cd prediccion-lluvia-markov-montecarlo

# 2. (Opcional) crear un entorno virtual
python -m venv .venv
source .venv/bin/activate        # en Windows: .venv\Scripts\activate

# 3. Instalar dependencias
pip install -r requirements.txt

# 4. Abrir el notebook desde la carpeta notebooks/
cd notebooks
jupyter notebook prediccion_lluvia_markov_montecarlo.ipynb
```

5. En Jupyter, reinicia el kernel y ejecuta todas las celdas (*Restart Kernel and Run All Cells*). La ejecución tarda unos segundos.

### Opción B: en Google Colab

1. Abre [colab.research.google.com](https://colab.research.google.com) y crea un cuaderno nuevo.
2. En la primera celda, clona el repositorio e instala las dependencias:

   ```python
   !git clone https://github.com/<ICEman051129>/prediccion-lluvia-markov-montecarlo.git
   %cd prediccion-lluvia-markov-montecarlo/notebooks
   !pip install -r ../requirements.txt
   ```

3. Abre el archivo `notebooks/prediccion_lluvia_markov_montecarlo.ipynb` desde el panel de archivos de Colab y ejecútalo con **Entorno de ejecución → Ejecutar todo**.

> Todas las rutas son **relativas** a la raíz del repositorio (`data/`, `results/`), por lo que no hay que editar ninguna ruta.

**Salidas esperadas:** el notebook imprime los resultados y escribe `results/resumen_resultados.json`, `results/matriz_transicion.csv` y las 6 gráficas de `results/figures/`. Con la semilla fija (`SEMILLA = 42`) los resultados son idénticos en cada ejecución.

## Datos

- **Archivo:** `data/datos_lluvia.csv` (1,255 registros diarios, del 2023-01-01 al 2026-06-08).
- **Contenido:** serie diaria meteorológica de Morelia con las columnas `date`, `tavg`, `tmin`, `tmax`, `prcp`, `snow`, `wdir`, `wspd`, `wpgt`, `pres`, `tsun` (formato de columnas de Meteostat).
- **Columnas usadas:** solo `date` (fecha) y `prcp` (precipitación diaria, mm).
- **Datos faltantes:** 7 valores de `prcp` sin dato; se imputan como 0 mm (supuesto documentado en el notebook).
- **Partición:** entrenamiento = 1,096 días (2023-2025); validación = 159 días (2026-01-01 a 2026-06-08).
- El archivo pesa menos de 100 MB, por lo que se incluye completo en el repositorio.

## Metodología (resumen)

1. Verificar el generador propio **Park–Miller** contra el valor de referencia de `std::minstd_rand`.
2. Cargar datos, verificar días consecutivos e imputar faltantes.
3. Separar entrenamiento/validación **antes** de calcular los cortes de intensidad (sin fuga de información).
4. Definir 4 estados con los percentiles 33 y 66 de los días con lluvia del entrenamiento (1.30 mm y 6.10 mm).
5. Estimar la matriz de transición por máxima verosimilitud y su distribución estacionaria.
6. Validar con 2026: frecuencias, puntaje de Brier y contraste a 90 días.
7. Simular 10,000 trayectorias de 90 días con la transformada inversa discreta.
8. Calcular indicadores de riesgo, convergencia y prueba de uniformidad del generador.

El desarrollo formal está en [`docs/documento_teorico.md`](docs/documento_teorico.md).

## Validación del generador propio

Prueba $\chi^2$ de uniformidad con 10 000 valores: $\chi^2 = 15.92$ (19 g.l.), p-valor = 0.662 → no se rechaza la uniformidad. Autocorrelación de rezago 1 = 0.0200.

## Limitaciones

- **Sin estacionalidad:** la matriz es la misma todo el año; los pronósticos reflejan un promedio anual y no la época. Mejora natural: una matriz por temporada o por mes.
- Solo 3 años de entrenamiento y una sola estación meteorológica.
- Memoria de un solo día (cadena de orden 1).
- La discretización en 4 estados pierde información dentro de cada estado.
- El periodo de validación es corto y atípico (ene-mar de 2026).

## Autor

**Mikel Augusto Marín Rodríguez** — Licenciatura en Actuaría y Ciencia de Datos.
