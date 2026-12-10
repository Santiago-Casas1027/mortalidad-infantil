# =============================================================================
# 02_models.R — Modelo de regresión, random forest y verificaciones
#
# Entrada : data/base_limpia.csv  (la produce R/01_data.R)
# Salidas : output/tables/*.csv           (tablas, en inglés)
#           output/figures/*.pdf y *.png  (figuras, en inglés)
#           output/resultados.txt         (todas las cifras que cita el artículo)
#
# Se corre desde la carpeta raíz del repositorio:  source("R/02_models.R")
# Paquetes: car, sandwich, lmtest, ranger, sf, spdep, rnaturalearthdata, ggplot2
# =============================================================================

suppressPackageStartupMessages({
  library(car); library(sandwich); library(lmtest); library(ranger)
  library(sf); library(spdep); library(ggplot2)
})
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
sink("output/resultados.txt", split = TRUE)   # todo lo que se imprime queda guardado

datos <- read.csv("data/base_limpia.csv")
cand  <- c("TFR", "CBR", "MAC", "SRB", "MedianAgePop", "PopSexRatio", "CNMR",
           "LE15", "LE65", "LE80", "Q1550", "Q1560", "logPop", "logDens", "pctBirths1519")
obs <- subset(datos, period == "Estimate")     # 1950–2023
fut <- subset(datos, period == "Projection")   # 2024–2100
anio <- function(a) subset(obs, Time == a)
d19  <- anio(2019)

# -----------------------------------------------------------------------------
# 1. Selección de variables (igual que en el .Rmd de Edwin)
# -----------------------------------------------------------------------------
# Paso 1: quitar una a una la variable con mayor VIF hasta que todas tengan VIF <= 10
quitar_vif <- function(vars, d) {
  repeat {
    v <- vif(lm(reformulate(vars, "logIMR"), d))
    if (max(v) <= 10) return(vars)
    vars <- setdiff(vars, names(which.max(v)))
  }
}
# Paso 2: eliminación hacia atrás con p-valores robustos (HC3) hasta que todas tengan p <= 0,05
eliminar <- function(vars, d) {
  repeat {
    m <- lm(reformulate(vars, "logIMR"), d)
    p <- coeftest(m, vcovHC(m, "HC3"))[-1, 4]
    if (max(p) <= 0.05) return(m)
    vars <- setdiff(vars, names(which.max(p)))
  }
}
seleccionar <- function(d) eliminar(quitar_vif(cand, d), d)

cat("\n=== 1. Selección de variables por año ===\n")
for (a in c(2000, 2010, 2019)) {
  d <- anio(a)
  cat(a, "| VIF elimina:", setdiff(cand, quitar_vif(cand, d)),
      "| modelo final:", all.vars(formula(seleccionar(d)))[-1], "\n")
}

# -----------------------------------------------------------------------------
# 2. Modelo principal: 2019
# -----------------------------------------------------------------------------
modelo <- seleccionar(d19)
f      <- formula(modelo)
vv     <- all.vars(f)[-1]
sf_    <- summary(modelo)
rob    <- coeftest(modelo, vcovHC(modelo, "HC3"))
fs     <- sf_$fstatistic

tab_coef <- data.frame(
  Variable    = rownames(rob),
  Estimate    = round(rob[, 1], 3),
  Robust_SE   = round(rob[, 2], 3),
  t           = round(rob[, 3], 2),
  p_value     = ifelse(rob[, 4] < 0.001, "<0.001", sprintf("%.3f", rob[, 4])),
  Change_IMR_pct = c(NA, round(100 * (exp(rob[-1, 1]) - 1), 1)))
tab_coef$Variable[1] <- "Intercept"
write.csv(tab_coef, "output/tables/tab_coefficients.csv", row.names = FALSE)

cat("\n=== 2. Modelo principal (2019) ===\n")
print(tab_coef, row.names = FALSE)
cat(sprintf("n = %d | R2 = %.3f | R2 ajustado = %.3f | sigma = %.3f | F = %.1f (gl %d y %d), p = %.1e\n",
            nrow(d19), sf_$r.squared, sf_$adj.r.squared, sf_$sigma,
            fs[["value"]], fs[["numdf"]], fs[["dendf"]],
            pf(fs[["value"]], fs[["numdf"]], fs[["dendf"]], lower.tail = FALSE)))
# Una desviación residual sigma en log equivale a los factores exp(-sigma) y exp(+sigma).
# No es un intervalo predictivo.
cat("Factores multiplicativos de una desviación residual: ",
    round(100 * (exp(-sf_$sigma) - 1), 1), "% por debajo y +",
    round(100 * (exp(sf_$sigma) - 1), 1), "% por encima del valor ajustado\n", sep = "")

# Supuestos
cat("\n=== 3. Supuestos ===\n")
z <- scale(resid(modelo))
print(round(c(BreuschPagan_p = bptest(modelo)$p.value,
              ShapiroWilk_p  = shapiro.test(resid(modelo))$p.value,
              RESET_p        = resettest(modelo)$p.value,
              VIF_max        = max(vif(modelo)),
              Cook_max       = max(cooks.distance(modelo)),
              asimetria      = mean(z^3),
              curtosis_exceso = mean(z^4) - 3), 3))

# -----------------------------------------------------------------------------
# 3. Estabilidad: el mismo modelo ajustado en otros años
# -----------------------------------------------------------------------------
anios_sens <- c(1960, 1980, 2000, 2010, 2019, 2023)
sens <- t(sapply(anios_sens, function(a) {
  m <- lm(f, anio(a)); p <- coeftest(m, vcovHC(m, "HC3"))[-1, 4]
  c(Adj_R2 = summary(m)$adj.r.squared, coef(m)[-1], max_p = max(p))
}))
sens <- data.frame(Year = anios_sens, round(sens, 3))
write.csv(sens, "output/tables/tab_stability.csv", row.names = FALSE)
cat("\n=== 4. Estabilidad entre años ===\n"); print(sens, row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Predicción de 2019: referencia, regresión y random forest
# -----------------------------------------------------------------------------
# Se entrena con un año (2000 o 2010) y se predice la IMR de 2019 de cada país.
# Es una evaluación CONDICIONAL: los modelos usan los predictores observados en el
# año evaluado (2019), así que no es un pronóstico hecho solo con información pasada.
# - Referencia: la IMR del año de entrenamiento (supone que no cambia).
# - Regresión: variables elegidas SOLO con el año de entrenamiento. La predicción
#   exp(yhat) estima la mediana condicional de la IMR (no la media), porque se
#   retransforma desde la escala log sin corrección.
# - Random forest: ranger con las 15 candidatas, 500 árboles, valores por defecto.
metricas <- function(pred, real) c(MAE = mean(abs(pred - real)),
                                   RMSE = sqrt(mean((pred - real)^2)),
                                   Bias = mean(pred - real),
                                   MedAE = median(abs(pred - real)))
comparar <- function(t0, T = 2019, excluir = character(0)) {
  tr <- anio(t0); te <- anio(T)
  tr <- tr[!tr$ISO3_code %in% excluir, ]; te <- te[!te$ISO3_code %in% excluir, ]
  te <- te[match(tr$ISO3_code, te$ISO3_code), ]                     # mismo orden de países
  m_lm <- seleccionar(tr)
  set.seed(2026)
  m_rf <- ranger(reformulate(cand, "logIMR"), data = tr, num.trees = 500,
                 importance = "permutation")
  pred <- list(Persistence = tr$IMR,
               Regression  = exp(predict(m_lm, te)),
               RandomForest = exp(predict(m_rf, te)$predictions))
  out <- do.call(rbind, lapply(names(pred), function(n)
    data.frame(Train = t0, Test = T, Model = n, t(metricas(pred[[n]], te$IMR)))))
  attr(out, "rf") <- m_rf; attr(out, "lm") <- m_lm; attr(out, "pred") <- pred
  attr(out, "test") <- te
  out
}
c00 <- comparar(2000); c10 <- comparar(2010)
tab_pred <- rbind(c00, c10)
tab_pred[, 4:7] <- round(tab_pred[, 4:7], 2)
write.csv(tab_pred, "output/tables/tab_prediction.csv", row.names = FALSE)
cat("\n=== 5. Predicción de la IMR de 2019 (muertes por 1.000 nacidos vivos) ===\n")
print(tab_pred, row.names = FALSE)
cat("Variables de la regresión elegidas con 2000:", all.vars(formula(attr(c00, "lm")))[-1], "\n")
cat("Variables de la regresión elegidas con 2010:", all.vars(formula(attr(c10, "lm")))[-1], "\n")
for (cc in list(c00, c10)) {               # el país con el mayor error de la regresión
  e <- attr(cc, "pred")$Regression - attr(cc, "test")$IMR; i <- which.max(abs(e))
  cat("Entrenamiento", cc$Train[1], "- mayor error de la regresión:", attr(cc, "test")$Location[i],
      "| observado", round(attr(cc, "test")$IMR[i], 1), "| regresión", round(attr(cc, "pred")$Regression[i], 1),
      "| RF", round(attr(cc, "pred")$RandomForest[i], 1),
      "| RMSE regresión sin ese país", round(sqrt(mean(e[-i]^2)), 2), "\n")
}
cat("Error OOB del random forest (log IMR, MSE): 2000 =", round(attr(c00, "rf")$prediction.error, 4),
    "| 2010 =", round(attr(c10, "rf")$prediction.error, 4), "\n")
cat("R2 OOB del random forest: 2000 =", round(attr(c00, "rf")$r.squared, 3),
    "| 2010 =", round(attr(c10, "rf")$r.squared, 3), "\n")

# Verificaciones: evaluar en 2023 y excluir países con < 100 000 habitantes (2019)
pop19 <- exp(d19$logPop)                              # miles de personas
pequenos <- d19$ISO3_code[pop19 < 100]
ver <- rbind(comparar(2010, T = 2023), comparar(2010, excluir = pequenos))
ver$Check <- c(rep("Test year 2023", 3), rep(paste0("Excluding ", length(pequenos), " countries < 100,000"), 3))
ver[, 4:7] <- round(ver[, 4:7], 2)
write.csv(ver, "output/tables/tab_prediction_checks.csv", row.names = FALSE)
cat("\n=== 6. Verificaciones (entrenamiento 2010) ===\n"); print(ver, row.names = FALSE)

# Importancia por permutación (random forest entrenado en 2010)
imp <- sort(importance(attr(c10, "rf")), decreasing = TRUE)
tab_imp <- data.frame(Variable = names(imp), Importance = round(imp, 4))
write.csv(tab_imp, "output/tables/tab_rf_importance.csv", row.names = FALSE)
cat("\n=== 7. Importancia por permutación (RF 2010) ===\n"); print(tab_imp, row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Autocorrelación espacial (índice de Moran), 2019
# -----------------------------------------------------------------------------
mapa <- st_as_sf(rnaturalearthdata::countries50)   # mismo mapa que rnaturalearth::ne_countries(scale = "medium")
d19$res <- resid(modelo)
mapa$logIMR <- d19$logIMR[match(mapa$iso_a3_eh, d19$ISO3_code)]
mapa$res    <- d19$res[match(mapa$iso_a3_eh, d19$ISO3_code)]
md <- mapa[!is.na(mapa$logIMR), ]
coords <- suppressWarnings(st_coordinates(st_centroid(st_geometry(md))))
lw_k5  <- nb2listw(knn2nb(knearneigh(coords, k = 5, longlat = TRUE)), style = "W")
nb_1000 <- dnearneigh(coords, 0, 1000, longlat = TRUE)
lw_1000 <- nb2listw(nb_1000, style = "W", zero.policy = TRUE)
moran <- function(x, lw) { m <- moran.test(x, lw, zero.policy = TRUE)
  c(I = unname(m$estimate[1]), p = m$p.value) }
tab_moran <- data.frame(
  Neighbors = c("5 nearest", "5 nearest", "Within 1,000 km", "Within 1,000 km"),
  Variable  = rep(c("log(IMR)", "Model residuals"), 2),
  rbind(moran(md$logIMR, lw_k5), moran(md$res, lw_k5),
        moran(md$logIMR, lw_1000), moran(md$res, lw_1000)))
tab_moran$I <- round(tab_moran$I, 3)
tab_moran$p <- signif(tab_moran$p, 2)
write.csv(tab_moran, "output/tables/tab_moran.csv", row.names = FALSE)
cat("\n=== 8. Índice de Moran (2019) ===\n")
cat("Países en el mapa con dato:", nrow(md), "de", nrow(d19),
    "| sin vecinos a 1.000 km:", sum(card(nb_1000) == 0), "\n")
print(tab_moran, row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Comparación de escenarios con las proyecciones de la ONU (2024–2100)
# -----------------------------------------------------------------------------
fut$pred    <- exp(predict(modelo, fut))
fut$periodo <- cut(fut$Time, c(2023, 2030, 2050, 2075, 2100),
                   labels = c("2024-2030", "2031-2050", "2051-2075", "2076-2100"))
tab_un <- data.frame(Period = levels(fut$periodo),
                     UN = round(tapply(fut$IMR, fut$periodo, mean), 2),
                     Model = round(tapply(fut$pred, fut$periodo, mean), 2))
x <- subset(fut, Time == 2100)
tab_un_reg <- data.frame(Region = sort(unique(x$region)),
                         Countries = as.vector(table(x$region)),
                         UN_2100 = round(tapply(x$IMR, x$region, mean), 2),
                         Model_2100 = round(tapply(x$pred, x$region, mean), 2))
write.csv(tab_un, "output/tables/tab_un_period.csv", row.names = FALSE)
write.csv(tab_un_reg, "output/tables/tab_un_region2100.csv", row.names = FALSE)
cat("\n=== 9. ONU vs modelo (IMR promedio de los países) ===\n")
print(tab_un, row.names = FALSE); print(tab_un_reg, row.names = FALSE)
cat("Filas proyectadas con LE80 fuera del rango de 2019:",
    round(100 * mean(fut$LE80 > max(d19$LE80) | fut$LE80 < min(d19$LE80)), 1), "%",
    "| LE80 máx 2019 =", round(max(d19$LE80), 1), "| máx 2100 =", round(max(x$LE80), 1), "\n")

# -----------------------------------------------------------------------------
# 7. Figuras (en inglés)
# -----------------------------------------------------------------------------
guardar_fig <- function(p, nombre, w = 6.5, h = 4.2) {
  ggsave(file.path("output/figures", paste0(nombre, ".pdf")), p, width = w, height = h)
  ggsave(file.path("output/figures", paste0(nombre, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}
colores <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#7a5cc7")

# Figura 1: IMR observada vs ajustada por el modelo de 2019
d19$fitted <- exp(fitted(modelo))
p1 <- ggplot(d19, aes(fitted, IMR, color = region)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40", linetype = 2) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_x_log10() + scale_y_log10() + scale_color_manual(values = colores) +
  labs(x = "Fitted IMR (deaths per 1,000 live births, log scale)",
       y = "Observed IMR (log scale)", color = "Region") +
  theme_minimal(base_size = 10) + theme(legend.position = "right")
guardar_fig(p1, "fig1_observed_vs_fitted")

# Figura 2: IMR de 2019 predicha vs observada, por modelo (entrenamiento 2010)
pr <- attr(c10, "pred"); te <- attr(c10, "test")
dd <- do.call(rbind, lapply(names(pr), function(n)
  data.frame(Model = n, Predicted = pr[[n]], Observed = te$IMR)))
dd$Model <- factor(dd$Model, levels = c("Persistence", "Regression", "RandomForest"),
                   labels = c("Persistence (IMR 2010)", "Linear regression", "Random forest"))
p2 <- ggplot(dd, aes(Predicted, Observed)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40", linetype = 2) +
  geom_point(size = 1.2, alpha = 0.6, color = "#2a78d6") +
  facet_wrap(~ Model) + scale_x_log10() + scale_y_log10() +
  labs(x = "Predicted IMR, 2019 (log scale)", y = "Observed IMR, 2019 (log scale)") +
  theme_minimal(base_size = 10)
guardar_fig(p2, "fig2_predicted_vs_observed", w = 7, h = 2.9)

# Figura 3: importancia de variables del random forest
p3 <- ggplot(tab_imp, aes(reorder(Variable, Importance), Importance)) +
  geom_col(fill = "#2a78d6") + coord_flip() +
  labs(x = NULL, y = "Permutation importance (increase in OOB MSE, log IMR)") +
  theme_minimal(base_size = 10)
guardar_fig(p3, "fig3_rf_importance", w = 6, h = 4)

# Figura 4: mapa de residuos del modelo de 2019
p4 <- ggplot(subset(mapa, continent != "Antarctica")) +
  geom_sf(aes(fill = res), color = "white", linewidth = 0.1) +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
                       na.value = "grey85", name = "Residual\n(log IMR)") +
  theme_void(base_size = 10)
guardar_fig(p4, "fig4_residual_map", w = 7, h = 3.6)

sink()
cat("Listo: tablas en output/tables, figuras en output/figures, cifras en output/resultados.txt\n")
