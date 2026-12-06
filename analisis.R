# ============================================================
# LRPD 3 - Análisis reproducible en R
# Modelo final: glucosa ~ circun_cintura + edad + sexo
# Ejecutar desde la raíz del proyecto: source("analisis.R")
# ============================================================

options(stringsAsFactors = FALSE)

archivo <- file.path("datos", "s14_glucosa_circun.csv")
salida <- "resultados"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(salida, "figuras"), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(archivo)) {
  stop("No se encontró datos/s14_glucosa_circun.csv.")
}

datos <- read.csv(
  archivo, fileEncoding = "UTF-8-BOM",
  na.strings = c("", "NA"), stringsAsFactors = FALSE
)

requeridas <- c(
  "id", "edad", "sexo", "circun_cintura", "imc", "acido_urico",
  "glucosa", "hdl", "trigliceridos", "sindrom_metabolico"
)

if (!all(requeridas %in% names(datos))) {
  stop("El CSV no contiene todas las columnas requeridas.")
}
if (anyNA(datos$id) || anyDuplicated(datos$id) > 0) {
  stop("El identificador id tiene faltantes o duplicados.")
}
if (any(datos$edad < 0, na.rm = TRUE) ||
    any(datos$circun_cintura <= 0, na.rm = TRUE) ||
    any(datos$glucosa <= 0, na.rm = TRUE)) {
  stop("Se detectaron valores fuera de los rangos esperados.")
}
if (!all(datos$sexo %in% c("Femenino", "Masculino"))) {
  stop("La variable sexo contiene categorías no previstas.")
}

datos$sexo <- factor(datos$sexo, levels = c("Femenino", "Masculino"))
datos$sindrom_metabolico <- factor(datos$sindrom_metabolico)

# Tabla de faltantes
falt <- data.frame(
  variable = names(datos),
  n_NA = colSums(is.na(datos)),
  pct_NA = round(100 * colMeans(is.na(datos)), 1)
)
write.csv(falt, file.path(salida, "faltantes.csv"), row.names = FALSE)

# Comparación de registros con y sin glucosa
sin_glucosa <- is.na(datos$glucosa)
p_cintura_faltante <- t.test(circun_cintura ~ sin_glucosa, data = datos)$p.value
p_edad_faltante <- t.test(edad ~ sin_glucosa, data = datos)$p.value
p_sexo_faltante <- chisq.test(table(datos$sexo, sin_glucosa))$p.value

# Casos completos comunes a M1, M2 y M3
vars_modelo <- c(
  "glucosa", "circun_cintura", "edad", "sexo",
  "hdl", "trigliceridos", "acido_urico"
)
completos <- complete.cases(datos[, vars_modelo])
datos_m <- datos[completos, ]
ids_excluidos <- datos$id[!completos]

if (nrow(datos_m) < 10) stop("Hay muy pocos casos completos para ajustar los modelos.")

# Modelos
m1 <- lm(glucosa ~ circun_cintura, data = datos_m)
m2 <- lm(glucosa ~ circun_cintura + edad + sexo, data = datos_m)
m3 <- lm(
  glucosa ~ circun_cintura + edad + sexo +
    hdl + trigliceridos + acido_urico,
  data = datos_m
)

comp <- data.frame(
  modelo = c("M1: cintura", "M2: cintura + edad + sexo (final)",
             "M3: M2 + HDL + triglicéridos + ácido úrico"),
  n = c(nobs(m1), nobs(m2), nobs(m3)),
  R2 = sapply(list(m1, m2, m3), function(m) summary(m)$r.squared),
  R2_ajustado = sapply(list(m1, m2, m3), function(m) summary(m)$adj.r.squared),
  AIC = sapply(list(m1, m2, m3), AIC)
)
write.csv(comp, file.path(salida, "comparacion_modelos.csv"), row.names = FALSE)

# Correlaciones bivariadas
cp <- cor.test(datos_m$circun_cintura, datos_m$glucosa, method = "pearson")
cs <- cor.test(datos_m$circun_cintura, datos_m$glucosa, method = "spearman", exact = FALSE)

# Descriptivos
vars_desc <- c("edad", "circun_cintura", "imc", "acido_urico",
               "glucosa", "hdl", "trigliceridos")
desc <- t(sapply(datos[vars_desc], function(x) c(
  n = sum(!is.na(x)), media = mean(x, na.rm = TRUE),
  de = sd(x, na.rm = TRUE), mediana = median(x, na.rm = TRUE),
  minimo = min(x, na.rm = TRUE), maximo = max(x, na.rm = TRUE)
)))
write.csv(desc, file.path(salida, "descriptivos.csv"))

# Tabla del modelo final M2
sm <- summary(m2)
ci <- confint(m2)
tabla_final <- data.frame(
  termino = names(coef(m2)),
  estimacion = unname(coef(m2)),
  error_estandar = sm$coefficients[, 2],
  IC_inferior = ci[, 1],
  IC_superior = ci[, 2],
  p_valor = sm$coefficients[, 4]
)
write.csv(tabla_final, file.path(salida, "modelo_final.csv"), row.names = FALSE)

# Diagnósticos
n <- nrow(datos_m)
k <- length(coef(m2))
p_shapiro <- shapiro.test(resid(m2))$p.value
aux <- lm(I(resid(m2)^2) ~ circun_cintura + edad + sexo, data = datos_m)
LM <- n * summary(aux)$r.squared
p_bp <- pchisq(LM, df = k - 1, lower.tail = FALSE)

X <- model.matrix(m2)[, -1, drop = FALSE]
vif <- sapply(seq_len(ncol(X)), function(j) {
  otros <- X[, -j, drop = FALSE]
  r2_aux <- summary(lm(X[, j] ~ otros))$r.squared
  1 / (1 - r2_aux)
})
names(vif) <- colnames(X)

cook <- cooks.distance(m2)
lev <- hatvalues(m2)

# Sensibilidad
ajuste_sin <- function(mascara, etiqueta) {
  mm <- lm(glucosa ~ circun_cintura + edad + sexo, data = datos_m[mascara, ])
  ci_m <- confint(mm)["circun_cintura", ] * 10
  data.frame(
    escenario = etiqueta, n = nobs(mm),
    beta_10cm = 10 * coef(mm)["circun_cintura"],
    IC_inf = ci_m[1], IC_sup = ci_m[2],
    p = summary(mm)$coefficients["circun_cintura", 4]
  )
}
sens <- rbind(
  ajuste_sin(rep(TRUE, n), "Modelo final"),
  ajuste_sin(cook <= 4 / n, "Sin Cook > 4/n"),
  ajuste_sin(lev <= 3 * k / n, "Sin apalancamiento alto"),
  ajuste_sin(datos_m$circun_cintura <= 140, "Sin cintura > 140 cm")
)
write.csv(sens, file.path(salida, "sensibilidad.csv"), row.names = FALSE)

# Figura principal
png(file.path(salida, "dispersion.png"), width = 1400, height = 950, res = 150)
col_sexo <- ifelse(datos_m$sexo == "Masculino", "#1f78b4", "#c2185b")
plot(
  datos_m$circun_cintura, datos_m$glucosa, pch = 19, col = col_sexo,
  xlab = "Circunferencia de cintura (cm)", ylab = "Glucosa (mg/dL)",
  main = paste0("Glucosa y cintura (n = ", nrow(datos_m), ")")
)
abline(lm(glucosa ~ circun_cintura, data = datos_m), lty = 2, lwd = 2)
lines(lowess(datos_m$circun_cintura, datos_m$glucosa), col = "grey40", lwd = 2)
legend("topright", c("Femenino", "Masculino", "Recta", "Lowess"),
       pch = c(19, 19, NA, NA), lty = c(NA, NA, 2, 1),
       col = c("#c2185b", "#1f78b4", "black", "grey40"), bty = "n")
dev.off()

# Gráficos diagnósticos
png(file.path(salida, "diagnosticos.png"), width = 1400, height = 1200, res = 150)
par(mfrow = c(2, 2))
plot(m2)
par(mfrow = c(1, 1))
dev.off()

# Predicción ajustada
nd <- expand.grid(
  circun_cintura = seq(min(datos_m$circun_cintura), max(datos_m$circun_cintura), length.out = 60),
  edad = mean(datos_m$edad),
  sexo = levels(datos_m$sexo)
)
pr <- cbind(nd, predict(m2, newdata = nd, interval = "confidence"))
png(file.path(salida, "prediccion_ajustada.png"), width = 1400, height = 950, res = 150)
plot(NA, xlim = range(nd$circun_cintura), ylim = range(pr$lwr, pr$upr),
     xlab = "Circunferencia de cintura (cm)", ylab = "Glucosa predicha (mg/dL)",
     main = "Glucosa predicha por el modelo final (IC 95 %)")
cols <- c(Femenino = "#c2185b", Masculino = "#1f78b4")
for (s in levels(nd$sexo)) {
  z <- pr[pr$sexo == s, ]
  polygon(c(z$circun_cintura, rev(z$circun_cintura)),
          c(z$lwr, rev(z$upr)), col = adjustcolor(cols[s], 0.2), border = NA)
  lines(z$circun_cintura, z$fit, col = cols[s], lwd = 2)
}
legend("topright", names(cols), col = cols, lwd = 2, bty = "n")
dev.off()

# Resumen de cuatro archivos base solicitados por la práctica
f <- sm$fstatistic
p_modelo <- pf(f[1], f[2], f[3], lower.tail = FALSE)
b10 <- 10 * coef(m2)["circun_cintura"]
ci10 <- 10 * ci["circun_cintura", ]

resumen <- data.frame(
  indicador = c(
    "registros_recibidos", "registros_analizados", "registros_excluidos",
    "ids_excluidos", "n_modelo", "pearson_r", "pearson_p",
    "pearson_ic95_inf", "pearson_ic95_sup",
    "pendiente_cintura_por_10cm", "pendiente_ic95_inf_por_10cm",
    "pendiente_ic95_sup_por_10cm", "p_pendiente_cintura",
    "R2_M2", "R2_ajustado_M2", "p_global_M2",
    "p_shapiro_residuos", "p_breusch_pagan"
  ),
  valor = c(
    nrow(datos), nrow(datos_m), sum(!completos),
    paste(ids_excluidos, collapse = ", "), nrow(datos_m),
    unname(cp$estimate), cp$p.value, cp$conf.int[1], cp$conf.int[2],
    b10, ci10[1], ci10[2],
    sm$coefficients["circun_cintura", 4],
    sm$r.squared, sm$adj.r.squared, p_modelo,
    p_shapiro, p_bp
  )
)
write.csv(resumen, file.path(salida, "resumen.csv"), row.names = FALSE)

reporte <- c(
  "LRPD 3 - Regresión lineal múltiple",
  paste("Registros recibidos:", nrow(datos)),
  paste("Registros analizados:", nrow(datos_m)),
  paste("Registros excluidos:", sum(!completos)),
  paste("IDs excluidos:", paste(ids_excluidos, collapse = ", ")),
  paste("Pearson cintura-glucosa: r =", round(unname(cp$estimate), 6),
        "; p =", signif(cp$p.value, 6),
        "; IC95% =", paste(round(cp$conf.int, 6), collapse = " a ")),
  paste("Modelo final M2: glucosa ~ circun_cintura + edad + sexo"),
  paste("Pendiente por 10 cm:", round(b10, 4),
        "; IC95% =", paste(round(ci10, 4), collapse = " a "),
        "; p =", signif(sm$coefficients["circun_cintura", 4], 6)),
  paste("R2:", round(sm$r.squared, 6),
        "; R2 ajustado:", round(sm$adj.r.squared, 6),
        "; p global:", signif(p_modelo, 6)),
  paste("Shapiro-Wilk p:", signif(p_shapiro, 5),
        "; Breusch-Pagan p:", signif(p_bp, 5)),
  "Interpretación: la asociación ajustada se interpreta con la pendiente, su IC y su valor p.",
  "No se infiere causalidad."
)
writeLines(reporte, file.path(salida, "correlacion.txt"))
capture.output(sessionInfo(), file = file.path(salida, "sesion.txt"))

cat("\nANÁLISIS COMPLETADO\n")
print(comp)
print(tabla_final)
cat("\nArchivos guardados en:", normalizePath(salida), "\n")


# ============================================================
# MOSTRAR GRAFICOS EN LA PESTANA PLOTS DE RSTUDIO
# IMPORTANTE:
# - Los bloques png()/dev.off() anteriores guardan los PNG.
# - Este bloque vuelve a dibujar gráficos en RStudio cuando
#   se ejecuta source("analisis.R") desde una sesión interactiva.
# - Para ver el informe R Markdown completo, usar Knit/render,
#   no source() sobre el archivo .Rmd.
# ============================================================

if (interactive()) {
  par_anterior <- par(no.readonly = TRUE)
  par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1))

  # 1. Dispersión por sexo y tendencia bivariada
  col_sexo <- ifelse(datos_m$sexo == "Masculino", "#1f78b4", "#c2185b")
  plot(
    datos_m$circun_cintura, datos_m$glucosa,
    pch = 19, col = col_sexo,
    xlab = "Circunferencia de cintura (cm)",
    ylab = "Glucosa (mg/dL)",
    main = "Glucosa y cintura"
  )
  abline(m1, lty = 2, lwd = 2)
  lines(lowess(datos_m$circun_cintura, datos_m$glucosa),
        col = "grey40", lwd = 2)
  legend(
    "topright", c("Femenino", "Masculino", "Recta M1"),
    pch = c(19, 19, NA), lty = c(NA, NA, 2),
    col = c("#c2185b", "#1f78b4", "black"),
    cex = 0.7, bty = "n"
  )

  # 2. Residuos frente a valores ajustados del modelo final
  plot(
    fitted(m2), resid(m2), pch = 19,
    xlab = "Valores ajustados",
    ylab = "Residuos",
    main = "Residuos vs. ajustados"
  )
  abline(h = 0, lty = 2)

  # 3. Gráfico Q-Q de los residuos
  qqnorm(resid(m2), pch = 19, main = "Gráfico Q-Q")
  qqline(resid(m2))

  # 4. Distancia de Cook
  plot(
    cook, type = "h",
    xlab = "Observación",
    ylab = "Distancia de Cook",
    main = "Observaciones influyentes"
  )
  abline(h = 4 / n, lty = 2)

  par(par_anterior)
  cat("\\nLos cuatro gráficos también se muestran en la pestaña Plots de RStudio.\\n")
}
