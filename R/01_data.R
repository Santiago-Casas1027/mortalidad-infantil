# =============================================================================
# 01_data.R — Lectura, limpieza y descripción de la base (sección 2.1)
#
# Entrada : data/raw/WPP2024_Demographic_Indicators_Medium_csv.gz
#           data/raw/WPP2024_Demographic_Indicators_notes.csv
# Salidas : data/base_limpia.csv            (base limpia, países 1950–2100)
#           output/tables/tab_dictionary.*  (diccionario de variables, en inglés)
#           output/tables/tab_sample_flow.* (de la base original a la muestra)
#           output/tables/tab_missing.*     (faltantes en las variables usadas)
#
# Se corre desde la carpeta raíz del repositorio:  source("R/01_data.R")
# =============================================================================

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

# Función auxiliar: guarda una tabla como .csv y como .tex (booktabs) ----------
guardar_tabla <- function(df, nombre, caption, label, align = NULL) {
  write.csv(df, file.path("output/tables", paste0(nombre, ".csv")), row.names = FALSE)
  esc <- function(x) sub("^  ", "\\\\quad ", gsub("([%&_#$])", "\\\\\\1", as.character(x)))  # escapa % & _ # $; sangría
  if (is.null(align)) align <- paste(rep("l", ncol(df)), collapse = "")
  filas <- apply(df, 1, function(r) paste(esc(r), collapse = " & "))
  tex <- c("\\begin{table}[htbp]", "\\centering", "\\small",
           paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
           paste0("\\begin{tabular}{", align, "}"), "\\toprule",
           paste0(paste(esc(names(df)), collapse = " & "), " \\\\"), "\\midrule",
           paste0(filas, " \\\\"), "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(tex, file.path("output/tables", paste0(nombre, ".tex")), useBytes = TRUE)
  invisible(df)
}

# -----------------------------------------------------------------------------
# 1. Lectura
# -----------------------------------------------------------------------------
# En Linux/Mac con un locale que no es UTF-8, read.csv se detiene a mitad del
# archivo (por las tildes de algunos nombres). Esta línea lo evita; en Windows
# no hace falta, pero tampoco estorba.
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

base  <- read.csv("data/raw/WPP2024_Demographic_Indicators_Medium_csv.gz",
                  fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
notas <- read.csv("data/raw/WPP2024_Demographic_Indicators_notes.csv",
                  fileEncoding = "UTF-8-BOM")

stopifnot(nrow(base) == 84360)   # filas que indica la guía de DataQuest
cat("Base original:", nrow(base), "filas,", ncol(base), "columnas,",
    length(unique(base$LocID)), "ubicaciones, años", min(base$Time), "a", max(base$Time), "\n")

# -----------------------------------------------------------------------------
# 2. Limpieza
# -----------------------------------------------------------------------------
# 2a. Solo países: la base mezcla países con regiones, grupos de ingreso y
#     bloques. Los países son las únicas filas con código ISO3.
paises <- subset(base, !is.na(ISO3_code))

# 2b. Sin el año 2101: solo trae la población al 1 de enero; lo demás está vacío.
paises <- subset(paises, Time <= 2100)

# 2c. Variables derivadas
paises$logIMR        <- log(paises$IMR)                         # respuesta
paises$logPop        <- log(paises$TPopulation1July)            # log(miles de personas)
paises$logDens       <- log(paises$PopDensity)                  # log(personas por km²)
paises$pctBirths1519 <- 100 * paises$Births1519 / paises$Births # % de nacimientos de madres 15–19

# 2d. Región geográfica de cada país, según la jerarquía de la base
#     (país -> subregión -> región). Norteamérica tiene código padre 918,
#     que no tiene fila propia, así que se asigna a mano.
u   <- unique(base[, c("LocID", "Location", "ParentID", "ISO3_code")])
sub <- u[match(paises$ParentID, u$LocID), ]
paises$region <- u$Location[match(sub$ParentID, u$LocID)]
paises$region[paises$ParentID == 918] <- "Northern America"

# 2e. Estimación o proyección
paises$period <- ifelse(paises$Time <= 2023, "Estimate", "Projection")

# 2f. Columnas que se conservan
cand <- c("TFR", "CBR", "MAC", "SRB", "MedianAgePop", "PopSexRatio", "CNMR",
          "LE15", "LE65", "LE80", "Q1550", "Q1560", "logPop", "logDens", "pctBirths1519")
datos <- paises[, c("LocID", "ISO3_code", "Location", "region", "Time", "period",
                    "IMR", "logIMR", cand)]
datos <- datos[order(datos$ISO3_code, datos$Time), ]
rownames(datos) <- NULL

# -----------------------------------------------------------------------------
# 3. Verificaciones
# -----------------------------------------------------------------------------
n_paises <- length(unique(datos$ISO3_code))
stopifnot(n_paises == 237,
          all(table(datos$ISO3_code) == 151),                 # 151 años por país
          !anyNA(datos),                                        # sin faltantes
          all(sapply(datos[sapply(datos, is.numeric)], function(x) all(is.finite(x)))),
          !any(duplicated(datos[, c("ISO3_code", "Time")])))   # un dato por país-año
cat("Base limpia:", nrow(datos), "filas,", n_paises, "países. Sin NA ni infinitos.\n")

# Países con poca población: sus tasas se basan en muy pocos eventos.
d19 <- subset(paises, Time == 2019)
pequenos <- d19$Location[d19$TPopulation1July < 100]          # < 100 000 habitantes
cat(length(pequenos), "países con menos de 100 000 habitantes en 2019\n")

# -----------------------------------------------------------------------------
# 4. Tablas para el artículo (en inglés)
# -----------------------------------------------------------------------------
# 4a. Flujo de la muestra
flujo <- data.frame(
  Step = c("Original file (all locations)",
           "Countries or areas (non-empty ISO3 code)",
           "Excluding 2101 (only 1 January population)",
           "  of which estimates, 1950--2023",
           "  of which projections, 2024--2100",
           "Analysis year (2019)"),
  Locations = c(length(unique(base$LocID)), n_paises, n_paises, n_paises, n_paises,
                sum(datos$Time == 2019)),
  Years = c(paste(min(base$Time), max(base$Time), sep = "--"),
            "1950--2101", "1950--2100", "1950--2023", "2024--2100", "2019"),
  Rows = c(nrow(base), nrow(subset(base, !is.na(ISO3_code))), nrow(datos),
           sum(datos$period == "Estimate"), sum(datos$period == "Projection"),
           sum(datos$Time == 2019)))
flujo$Rows <- format(flujo$Rows, big.mark = ",", trim = TRUE)
guardar_tabla(flujo, "tab_sample_flow",
              "From the original file to the analysis sample.", "tab:flow", "lrcr")

# 4b. Diccionario de variables
dicc <- data.frame(Variable = c("IMR", cand))
dicc$Role <- c("Response (log scale)", rep("Candidate predictor", length(cand)))
original <- c(IMR = "IMR", logPop = "TPopulation1July", logDens = "PopDensity",
              pctBirths1519 = "Births1519")
fuente <- ifelse(dicc$Variable %in% names(original), original[dicc$Variable], dicc$Variable)
dicc$Description <- notas$IndicatorName[match(fuente, notas$Indicator)]
dicc$Unit        <- notas$Unit[match(fuente, notas$Indicator)]
# Las tres derivadas
dicc[dicc$Variable == "logPop", c("Description", "Unit")] <-
  c("Log of total population, as of 1 July", "log(thousands)")
dicc[dicc$Variable == "logDens", c("Description", "Unit")] <-
  c("Log of population density, as of 1 July", "log(persons per square km)")
dicc[dicc$Variable == "pctBirths1519", c("Description", "Unit")] <-
  c("Share of births to women aged 15 to 19 (100 x Births1519 / Births)", "%")
dicc <- dicc[, c("Variable", "Description", "Unit", "Role")]
stopifnot(!anyNA(dicc))
write.csv(dicc, "output/tables/tab_dictionary_full.csv", row.names = FALSE)
guardar_tabla(dicc[, c("Variable", "Description", "Unit")], "tab_dictionary",
              paste("Variables used in the analysis. IMR is the response (modeled on the log scale);",
                    "the other 15 are candidate predictors. Source: UN WPP 2024, medium variant."),
              "tab:dictionary", "lp{6.4cm}p{5.6cm}")

# 4c. Faltantes (en la base original, filas de países hasta 2100)
usadas <- c("IMR", "TFR", "CBR", "MAC", "SRB", "MedianAgePop", "PopSexRatio", "CNMR",
            "LE15", "LE65", "LE80", "Q1550", "Q1560", "TPopulation1July", "PopDensity",
            "Births", "Births1519")
p2100 <- subset(base, !is.na(ISO3_code) & Time <= 2100)
faltan <- data.frame(Variables = c("17 source columns used (IMR, 12 indicators, 4 inputs of derived variables)",
                                   "DoublingTime (not used)"),
                     Missing = c(sum(is.na(p2100[, usadas])), sum(is.na(p2100$DoublingTime))),
                     Of = format(c(nrow(p2100) * length(usadas), nrow(p2100)), big.mark = ",", trim = TRUE))
faltan$Missing <- format(faltan$Missing, big.mark = ",", trim = TRUE)
guardar_tabla(faltan, "tab_missing", "Missing values in country rows, 1950--2100.",
              "tab:missing", "lrr")

# -----------------------------------------------------------------------------
# 5. Exportar la base limpia
# -----------------------------------------------------------------------------
write.csv(datos, "data/base_limpia.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("Guardado data/base_limpia.csv\n")

print(flujo, row.names = FALSE)
print(dicc[, c("Variable", "Unit")], row.names = FALSE)
print(faltan, row.names = FALSE)
print(table(datos$region[datos$Time == 2019]))   # países por región
