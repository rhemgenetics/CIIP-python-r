# %%
# ==============================================================================
# BLOQUE 0: ENTORNO, PAQUETES Y SALIDA VISUAL EN VENTANA (Presiona Ctrl + Enter)
# ==============================================================================
paquetes_requeridos <- c("tidyverse", "gt", "summarytools")

for (pkg in paquetes_requeridos) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(paste("Instalando paquete:", pkg, "..."))
    install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)
  }
}

library(tidyverse)
library(gt)
library(summarytools)

# Función estilo dfSummary para abrir diagnóstico completo en el Viewer de VS Code:
resumen_visual <- function(datos) {
  tryCatch(
    stview(dfSummary(datos, plain.ascii = FALSE, style = "grid", graph.magnif = 0.75), method = "viewer"),
    error = function(e) View(datos)
  )
}

# Redirección automática: toda tabla de dplyr impresa con print() se abre en ventana estética
print.tbl_df <- function(x, ...) {
  if (interactive()) {
    try({
      tabla_html <- gt(x) |>
        tab_options(
          table.font.size = px(13),
          column_labels.background.color = "#0D2546",
          column_labels.font.weight = "bold",
          table.border.top.color = "#36B6C9",
          table.border.top.width = px(3)
        )
      print(tabla_html)
    }, silent = TRUE)
  }
  NextMethod()
}

base_dir <- if (dir.exists("sesion-02-r-tidyverse/output")) {
  "sesion-02-r-tidyverse"
} else if (dir.exists("../output")) {
  ".."
} else {
  "."
}
dir.create(file.path(base_dir, "output"), showWarnings = FALSE, recursive = TRUE)

# Localizamos automáticamente breast_cancer_v003.csv
rutas_posibles <- c(
  file.path(base_dir, "data", "breast_cancer_v003.csv"),
  file.path(base_dir, "practica", "breast_cancer_v003.csv"),
  "breast_cancer_v003.csv"
)
ruta_csv <- rutas_posibles[file.exists(rutas_posibles)][1]
stopifnot("No se encontró 'breast_cancer_v003.csv'. Colócalo en data/ o practica/." = !is.na(ruta_csv))

cat(sprintf("Archivo detectado: %s\n", ruta_csv))

# %%
# ==============================================================================
# BLOQUE 1: IMPORTACIÓN REAL (DELIMITADOR ';') Y EXPLORACIÓN VISUAL
# ==============================================================================
# Nota bioinformática: Excel en español suele exportar CSVs separados por ';'
datos_crudos <- read_delim(ruta_csv, delim = ";", show_col_types = FALSE)

cat(sprintf("Cohorte cargada: %d pacientes y %d variables.\n\n", nrow(datos_crudos), ncol(datos_crudos)))
glimpse(datos_crudos[, 1:15])

# %%
# ==============================================================================
# BLOQUE 2: LIMPIEZA DE NOMBRES Y FILTRADO CLÍNICO CON DPLYR
# ==============================================================================
cohorte_mama <- datos_crudos |>
  select(
    id_paciente   = `Patient ID`,
    edad_dx       = `Age at Diagnosis`,
    subtipo_pam50 = `Pam50 + Claudin-low subtype`,
    grado_hist    = `Neoplasm Histologic Grade`,
    tamano_mm     = `Tumor Size`,
    ganglios_pos  = `Lymph nodes examined positive`,
    npi           = `Nottingham prognostic index`,
    mutaciones    = `Mutation Count`,
    slp_meses     = `Relapse Free Status (Months)`,
    sg_meses      = `Overall Survival (Months)`,
    estado_vital  = `Patient's Vital Status`,
    imc           = BMI,
    glucosa       = Glucose
  ) |>
  # TODO 1: Borra el '#' de la siguiente línea para excluir los 2 casos sin clasificar ("NC"):
  # filter(subtipo_pam50 != "NC") |>
  mutate(
    grado_factor     = factor(grado_hist, levels = c(1, 2, 3), labels = c("Grado 1", "Grado 2", "Grado 3")),
    grupo_pronostico = "Pendiente (activa el TODO 2)"
  ) |>
  # TODO 2: Borra el '#' de la siguiente línea para clasificar el pronóstico clínico según el NPI:
  # mutate(grupo_pronostico = case_when(npi < 3.4 ~ "Buen pronóstico (<3.4)", npi <= 5.4 ~ "Pronóstico moderado (3.4-5.4)", TRUE ~ "Pronóstico adverso (>5.4)")) |>
  identity()

# Abre el resumen visual tipo dfSummary de las 14 variables estandarizadas:
resumen_visual(cohorte_mama)

print("--- PRIMEROS 8 REGISTROS ESTANDARIZADOS ---")
print(head(cohorte_mama, 8))

# %%
# ==============================================================================
# BLOQUE 3: BIOESTADÍSTICA DESCRIPTIVA Y CONTRASTE DE HIPÓTESIS
# ==============================================================================
resumen_pam50 <- cohorte_mama |>
  group_by(subtipo_pam50) |>
  summarise(
    n_pacientes  = n(),
    edad_mediana = round(median(edad_dx), 1),
    tamano_med   = round(median(tamano_mm), 1),
    npi_mediana  = round(median(npi), 2),
    npi_ric      = round(IQR(npi), 2),
    mut_mediana  = round(median(mutaciones), 1),
    sg_mediana   = round(median(sg_meses), 1),
    .groups      = "drop"
  ) |>
  # TODO 3: Borra el '#' de la siguiente línea para ordenar de mayor a menor riesgo pronóstico (npi_mediana):
  # arrange(desc(npi_mediana)) |>
  identity()

print("--- PERFIL CLÍNICO-MOLECULAR POR SUBTIPO PAM50 ---")
print(resumen_pam50)

# Contraste no paramétrico de Kruskal-Wallis (NPI entre subtipos moleculares)
kw_npi <- kruskal.test(npi ~ subtipo_pam50, data = cohorte_mama)
cat(sprintf("\nKruskal-Wallis (NPI ~ Subtipo PAM50): Chi2 = %.2f, p-valor = %.4g\n",
            kw_npi$statistic, kw_npi$p.value))

# Correlación de Spearman entre tamaño tumoral e Índice Pronóstico de Nottingham
cor_npi <- cor.test(cohorte_mama$tamano_mm, cohorte_mama$npi, method = "spearman", exact = FALSE)
cat(sprintf("Correlación Spearman (Tamaño mm vs NPI): rho = %.3f, p-valor = %.4g\n",
            cor_npi$estimate, cor_npi$p.value))

# %%
# ==============================================================================
# BLOQUE 4: VISUALIZACIÓN 1 (GGPLOT2) — ÍNDICE PRONÓSTICO DE NOTTINGHAM POR SUBTIPO
# ==============================================================================
paleta_pam50 <- c(
  "Her2"        = "#0D2546",
  "Basal"       = "#36B6C9",
  "LumB"        = "#E69F00",
  "claudin-low" = "#009E73",
  "Normal"      = "#7F8C8D",
  "LumA"        = "#56B4E9",
  "NC"          = "#BDC3C7"
)

fig1_npi <- ggplot(
  cohorte_mama,
  aes(x = reorder(subtipo_pam50, npi, FUN = median), y = npi, fill = subtipo_pam50)
) +
  # TODO 4: Borra el '#' de la siguiente línea para mostrar las pacientes individuales detrás de cada caja:
  # geom_jitter(width = 0.18, size = 1.1, alpha = 0.28, color = "#2C3E50") +
  geom_boxplot(alpha = 0.85, outlier.shape = NA, width = 0.55) +
  geom_hline(yintercept = c(3.4, 5.4), linetype = "dashed", color = "#C0392B", linewidth = 0.7) +
  annotate("text", x = 1.1, y = 5.58, label = "Pronóstico adverso (>5.4)", color = "#C0392B", size = 3.3, hjust = 0) +
  annotate("text", x = 1.1, y = 3.22, label = "Buen pronóstico (<3.4)", color = "#C0392B", size = 3.3, hjust = 0) +
  scale_fill_manual(values = paleta_pam50) +
  labs(
    title = "Índice Pronóstico de Nottingham (NPI) por Subtipo Molecular",
    subtitle = "Cohorte real de cáncer de mama (n = 1,090) | Líneas rojas: umbrales clínicos NPI",
    x = "Subtipo intrínseco (PAM50 + Claudin-low)",
    y = "Índice Pronóstico de Nottingham (NPI)",
    caption = "Fuente: Cohorte METABRIC (breast_cancer_v003.csv) — CIIP LATAM"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", color = "#0D2546"),
    axis.text.x = element_text(face = "italic", size = 11)
  )

print(fig1_npi)

ruta_fig1 <- file.path(base_dir, "output", "fig01_mama_npi_subtipo.png")
ggsave(ruta_fig1, plot = fig1_npi, width = 8.5, height = 5, dpi = 300)
cat(sprintf("Visualización 1 guardada en: %s\n", ruta_fig1))

# %%
# ==============================================================================
# BLOQUE 5: VISUALIZACIÓN 2 (GGPLOT2) — TAMAÑO TUMORAL VS. NPI POR GRADO HISTOLÓGICO
# ==============================================================================
fig2_grado <- ggplot(
  cohorte_mama |> filter(tamano_mm <= 100),
  aes(x = tamano_mm, y = npi, color = grado_factor)
) +
  geom_point(size = 1.8, alpha = 0.55) +
  # TODO 5: Borra el '#' de la siguiente línea para trazar las rectas de regresión por grado histológico:
  # geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = c("Grado 1" = "#36B6C9", "Grado 2" = "#E69F00", "Grado 3" = "#0D2546")) +
  labs(
    title = "Relación entre Tamaño Tumoral e Índice Pronóstico de Nottingham",
    subtitle = "Estratificado por Grado Histológico (tumores <= 100 mm)",
    x = "Tamaño del tumor primario (mm)",
    y = "Índice Pronóstico de Nottingham (NPI)",
    color = "Diferenciación tumoral",
    caption = "Fuente: Cohorte METABRIC (breast_cancer_v003.csv) — CIIP LATAM"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", color = "#0D2546")
  )

print(fig2_grado)

ruta_fig2 <- file.path(base_dir, "output", "fig02_mama_tamano_npi_grado.png")
ggsave(ruta_fig2, plot = fig2_grado, width = 8.5, height = 5, dpi = 300)
cat(sprintf("Visualización 2 guardada en: %s\n", ruta_fig2))