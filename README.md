# Pronóstico de heladas en el altiplano de Puno

¿Se puede pronosticar una helada en una estación usando lo aprendido en otras? Evaluamos la temperatura mínima y la probabilidad de helada en **once estaciones de SENAMHI**, con observaciones desde enero de 2017 hasta el **29 de noviembre de 2026**.

[Resultados por estación](results/station.csv) · [Guía de reproducción en inglés](docs/reproducibility.md) · [Versión 9.2 en Zenodo](https://doi.org/10.5281/zenodo.24671211)

![Mapa de las once estaciones de Puno y gráfico de cobertura del intervalo del 90 % de Ridge para la primera fecha futura. La cobertura va del 68,7 % en Mazocruz al 97,7 % en Puno.](docs/cobertura-estaciones.png)

En la primera fecha de pronóstico, el intervalo de Ridge contenía el **88,1 %** de las mínimas observadas en toda la red. Ese promedio oculta dos situaciones distintas. En **Mazocruz**, casi una de cada tres mínimas quedó fuera del intervalo. En **Puno**, solo alrededor de una de cada cuarenta quedó fuera. [Datos de la figura](results/station.csv) · [Coordenadas de las estaciones](results/locations.csv)

## ¿Cuánto mejora el pronóstico?

Comparamos Ridge con la **persistencia**, que usa la última mínima observada como pronóstico. Ambos modelos se evaluaron en los mismos casos. Un RMSE menor indica un error de temperatura menor.

| Fecha futura desde el origen | Casos verificados | RMSE de persistencia | RMSE de Ridge |
|:--|--:|--:|--:|
| Primera | 29 954 | 2,234 °C | **2,049 °C** |
| Tercera | 29 870 | 3,009 °C | **2,559 °C** |
| Quinta | 29 791 | 3,257 °C | **2,695 °C** |

Cada pronóstico utiliza las últimas catorce mínimas locales consecutivas. Para evaluar una estación, sus datos se excluyeron del entrenamiento (2000–2010) y de la calibración (2011–2012). Los horizontes cuentan fechas del calendario de observación. Los umbrales de helada son **Tmin ≤ 0 °C** y **Tmin ≤ −2 °C**. [Resultados de los cuatro modelos](results/pooled.csv) · [Diseño del experimento](experimental_design.json)

## Explorar los resultados

| Pregunta | Archivos |
|:--|:--|
| ¿Qué cambia entre estaciones? | [Métricas por estación](results/station.csv) · [Media y mediana con igual peso por estación](results/equal_station.csv) |
| ¿Qué ocurre en invierno o en un año concreto? | [Resultados anuales](results/year_all.csv) · [Junio–agosto](results/year_JJA.csv) |
| ¿Las probabilidades de helada coinciden con lo observado? | [Confiabilidad por estación y temporada](results/conditional_reliability.csv) · [Frecuencias por intervalo de probabilidad](results/conditional_reliability_bins.csv) |
| ¿Qué incertidumbre tienen las diferencias entre modelos? | [Comparaciones bootstrap con intervalos del 95 %](results/paired_intervals.csv) |

## Reproducir las figuras

Con Python 3.12, ejecuta estos comandos desde la raíz del repositorio. Usan los resultados agregados incluidos y generan las tablas y figuras del estudio en la carpeta `displays/`.

```bash
python -m pip install -r requirements.txt
python exhibits.py displays
```

Para repetir la evaluación desde los registros originales, la guía detalla las descargas de SENAMHI, los requisitos de R y las comprobaciones de los 21 CSV. También incluye el comando para regenerar la figura de esta portada. [Guía técnica y diccionario de resultados](docs/reproducibility.md)

Las tablas suplementarias S1–S122 incluyen los cuatro modelos por estación y año. Las figuras S1–S8 presentan la confiabilidad por temporada y umbral. El archivo de Zenodo incluye todas las figuras y tablas generadas, además de sus sumas de verificación. [Resultados por estación y año](results/site_year_all.csv) · [Resultados de invierno](results/site_year_JJA.csv)

## Citar esta versión

Renato Quispe Vargas, Cinthya Yaneth Fonseca Lizarraga y Renzo Robiño Tito Chura (2026). *Forecasting frost and minimum temperature across stations in the Peruvian Altiplano: reproducibility archive*, v9.2. Universidad Nacional del Altiplano, Puno, Perú. [DOI del software en Zenodo](https://doi.org/10.5281/zenodo.24671211) · [Cita en formato CFF](CITATION.cff)

El código y los resultados propios de los autores se publicaron bajo CC BY 4.0. Los registros meteorológicos originales se obtienen de SENAMHI bajo sus condiciones de uso. [Licencia CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Términos de SENAMHI](https://www.senamhi.gob.pe/?p=terminos-condiciones)
