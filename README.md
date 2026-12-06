# LRPD03
Para el LRPD 3 trabajaré con la relación entre glucosa y circunferencia de cintura

## Contenido
- `informe_reproducible.Rmd`: informe reproducible editable, basado en el modelo de referencia adjunto.
- `analisis.R`: script independiente que ejecuta el mismo análisis y genera archivos en `resultados/`.
- `datos/s14_glucosa_circun.csv`: base de datos original proporcionada.
- `resultados/`: salidas regenerables (no se versionan).

## Modelo estadístico
Se comparan tres modelos con los mismos casos completos:
- M1: `glucosa ~ circun_cintura`
- M2 (modelo final definido): `glucosa ~ circun_cintura + edad + sexo`
- M3: `glucosa ~ circun_cintura + edad + sexo + hdl + trigliceridos + acido_urico`

El M2 se mantiene como modelo principal porque el documento de referencia define el ajuste por edad y sexo como criterio previo. La comparación con M1 y M3 se presenta de forma transparente. No se afirma que M2 tenga el mejor AIC.

## Requisitos
- R 4.x recomendado.
- RStudio recomendado.
- Paquetes para generar el HTML: `rmarkdown` y `knitr`.
- El análisis del script `analisis.R` utiliza funciones base de R.

Instalar paquetes para el informe:
```r
install.packages(c("rmarkdown", "knitr"))
```

## Reproducir el informe
1. Abrir `LRPD3_RMarkdown_Glucosa_Cintura.Rproj` en RStudio.
2. Abrir `informe_reproducible.Rmd`.
3. Pulsar **Knit** o ejecutar:
```r
rmarkdown::render("informe_reproducible.Rmd")
```
4. Se generará `informe_reproducible.html` en la raíz del proyecto. Las figuras y tablas exportadas se guardarán en `resultados/`.

## Ejecutar el script
En la consola de RStudio:
```r
source("analisis.R")
```

El script genera `resultados/resumen.csv`, `resultados/dispersion.png`,
`resultados/correlacion.txt`, `resultados/sesion.txt`, además de tablas y gráficos
complementarios.

## Datos faltantes
Se reciben 194 registros. Para el modelo se usan 172 casos completos y se excluyen
22 registros por ausencia de glucosa. El script y el R Markdown identifican los IDs excluidos.
La ausencia no se interpreta como completamente aleatoria; el mecanismo no puede probarse
con el CSV disponible.

## Git
`resultados/` se ignora porque se regenera al ejecutar el análisis. También se ignoran
archivos locales de RStudio y temporales.


## Si no aparecen las imágenes
Hay dos formas distintas de ejecutar el proyecto:

### A. Ver gráficos en la pestaña Plots
En la consola de RStudio, desde la raíz del proyecto:
```r
source("analisis.R")
```
La versión actual del script guarda las figuras en `resultados/` y dibuja cuatro
gráficos en la pestaña **Plots**.

### B. Ver figuras dentro del informe HTML
No use `source()` para ejecutar el `.Rmd`. Abra `informe_reproducible.Rmd` y pulse
**Knit**, o ejecute:
```r
rmarkdown::render("informe_reproducible.Rmd")
```
Luego abra `informe_reproducible.html`. Las figuras quedan insertadas en el informe.
Si Knit se detiene con un error, revise la primera línea roja de la consola y compártala.
