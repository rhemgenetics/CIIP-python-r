# %%
# ==============================================================================
# SOLUCIÓN INSTRUCTOR — SESIÓN 2: R Y TIDYVERSE PARA BIOESTADÍSTICA
# ==============================================================================
library(tidyverse)

base_dir <- if (dir.exists("sesion-02-r-tidyverse/output")) {
  "sesion-02-r-tidyverse"
} else if (dir.exists("../output")) {
  ".."
} else {
  "."
}

dir.create(file.path(base_dir, "data"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(base_dir, "output"), showWarnings = FALSE, recursive = TRUE)

# %%
# ==============================================================================
# BLOQUE 2: COHORTE CLÍNICO-GENÓMICA AUTOCONTENIDA (N = 48 PACIENTES)
# ==============================================================================
set.seed(2026)

n_pacientes <- 48
genes_cohorte <- sample(
  c("TP53", "KRAS", "EGFR", "BRCA1", "Wild-Type"),
  size = n_pacientes,
  replace = TRUE,
  prob = c(0.28, 0.24, 0.18, 0.14, 0.16)
)

cohorte_onco <- tibble(
  id_paciente = sprintf("PAC-%03d", 1:n_pacientes),
  edad = sample(39:78, n_pacientes, replace = TRUE),
  sexo = sample(c("Femenino", "Masculino"), n_pacientes, replace = TRUE),
  gen_alterado = genes_cohorte,
  tmb_mut_mb = round(case_when(
    gen_alterado == "TP53"  ~ rnorm(n_pacientes, mean = 15.2, sd = 3.8),
    gen_alterado == "KRAS"  ~ rnorm(n_pacientes, mean = 12.6, sd = 3.2),
    gen_alterado == "BRCA1" ~ rnorm(n_pacientes, mean = 11.4, sd = 2.9),
    gen_alterado == "EGFR"  ~ rnorm(n_pacientes, mean = 4.5,  sd = 1.6),
    TRUE                    ~ rnorm(n_pacientes, mean = 5.8,  sd = 2.1)
  ), 1) |> pmax(1.2),
  pdl1_pct = sample(0:95, n_pacientes, replace = TRUE),
  respuesta_inmuno = if_else(
    tmb_mut_mb + rnorm(n_pacientes, 0, 2.5) >= 10,
    "Respondedor",
    "No Respondedor"
  ),
  slp_meses = round(
    4.5 + (0.65 * tmb_mut_mb) + if_else(respuesta_inmuno == "Respondedor", 4.0, 0) + rnorm(n_pacientes, 0, 2.2),
    1
  ) |> pmax(1.5)
)

write_csv(cohorte_onco, file.path(base_dir, "data", "cohorte_oncologica_s02.csv"))

# %%
# ==============================================================================
# BLOQUE 3 Y 4: TRANSFORMACIÓN, FILTRADO Y BIOESTADÍSTICA (TODO 1, 2 Y 3 RESUELTOS)
# ==============================================================================
cohorte_analitica <- cohorte_onco |>
  mutate(
    categoria_tmb = if_else(tmb_mut_mb >= 10, "TMB-Alto (>=10)", "TMB-Bajo (<10)"),
    grupo_edad    = if_else(edad >= 60, "Adulto Mayor (>=60)", "Adulto (<60)")
  )

cohorte_mutada <- cohorte_analitica |>
  filter(gen_alterado != "Wild-Type") |>
  arrange(desc(slp_meses))

tabla_resumen_gen <- cohorte_analitica |>
  group_by(gen_alterado) |>
  summarise(
    n_pacientes = n(),
    mediana_tmb = round(median(tmb_mut_mb), 2),
    ric_tmb     = round(IQR(tmb_mut_mb), 2),
    media_slp   = round(mean(slp_meses), 2),
    de_slp      = round(sd(slp_meses), 2),
    .groups     = "drop"
  ) |>
  arrange(desc(mediana_tmb))

print(tabla_resumen_gen)

test_wilcox <- wilcox.test(tmb_mut_mb ~ respuesta_inmuno, data = cohorte_analitica)
cat(sprintf("\nPrueba de Mann-Whitney (TMB vs Respuesta): W = %.1f, p-valor = %.4g\n",
            test_wilcox$statistic, test_wilcox$p.value))

# %%
# ==============================================================================
# BLOQUES 5 Y 6: VISUALIZACIONES FINALES EXPORTADAS A 300 DPI (TODO 4 Y 5 RESUELTOS)
# ==============================================================================
paleta_ciip <- c(
  "TP53"      = "#0D2546",
  "KRAS"      = "#36B6C9",
  "BRCA1"     = "#E69F00",
  "EGFR"      = "#009E73",
  "Wild-Type" = "#7F8C8D"
)

fig1_tmb <- ggplot(
  cohorte_analitica,
  aes(x = reorder(gen_alterado, tmb_mut_mb, FUN = median), y = tmb_mut_mb, fill = gen_alterado)
) +
  geom_boxplot(alpha = 0.85, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.15, size = 2.3, alpha = 0.75, color = "#1A1A1A") +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#C0392B", linewidth = 0.8) +
  annotate("text", x = 1.15, y = 10.7, label = "Umbral clínico TMB-Alto (10 mut/Mb)",
           color = "#C0392B", size = 3.5, fontface = "bold") +
  scale_fill_manual(values = paleta_ciip) +
  labs(
    title = "Carga Mutacional Tumoral (TMB) según Alteración Genómica",
    subtitle = "Cohorte clínica oncológica (n = 48) | Línea roja: punto de corte clínico",
    x = "Gen alterado",
    y = "TMB (mutaciones / Mb)",
    caption = "Fuente: Cohorte simulada CIIP LATAM — Sesión 2"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", color = "#0D2546"),
    axis.text.x = element_text(face = "italic", size = 11)
  )

ggsave(file.path(base_dir, "output", "fig01_tmb_por_gen.png"), plot = fig1_tmb, width = 8, height = 5, dpi = 300)

fig2_slp <- ggplot(
  cohorte_analitica,
  aes(x = tmb_mut_mb, y = slp_meses, color = respuesta_inmuno, shape = respuesta_inmuno)
) +
  geom_point(size = 3.2, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = c("Respondedor" = "#0D2546", "No Respondedor" = "#36B6C9")) +
  labs(
    title = "Relación entre TMB y Supervivencia Libre de Progresión (SLP)",
    subtitle = "Estratificado por respuesta clínica a inmunoterapia",
    x = "Carga Mutacional Tumoral (mutaciones / Mb)",
    y = "Supervivencia Libre de Progresión (meses)",
    color = "Respuesta clínica",
    shape = "Respuesta clínica",
    caption = "Fuente: Cohorte simulada CIIP LATAM — Sesión 2"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", color = "#0D2546")
  )

ggsave(file.path(base_dir, "output", "fig02_tmb_vs_supervivencia.png"), plot = fig2_slp, width = 8, height = 5, dpi = 300)

