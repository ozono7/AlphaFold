# ==========================================================================
# 02b. Interpretar pLDDT y PAE en R: ¿la predicción es confiable?
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "AlphaFold" — Script 02b (versión en R del script 02)
#
# Descripción: Lee el archivo JSON que genera ColabFold (con el pLDDT por
#   residuo), grafica la confianza a lo largo de la secuencia y resume qué
#   fracción de la proteína está bien predicha. También grafica el mapa de
#   calor de la matriz PAE (predicted aligned error), si el JSON la incluye.
#
# Uso: corre este script en RStudio o Positron con el archivo .json de
#   ColabFold en la misma carpeta. Cambia el nombre del archivo en la
#   variable archivo_json.
#
# Requisitos: tidyverse y jsonlite.
#   Instálalos con: install.packages(c("tidyverse", "jsonlite"))
# ==========================================================================

# --------------------------------------------------------------------------
# 1. Cargar paquetes y estilo de publicación (EVA-01 + EVA-02 Light)
# --------------------------------------------------------------------------
library(tidyverse)
library(jsonlite)

eva_verde   <- "#90EE90"  # pLDDT > 90 (muy alta)
eva_purpura <- "#8E7CC3"  # pLDDT 70-90 (alta)
eva_violeta <- "#5E4396"  # Acento oscuro / líneas
eva_ambar   <- "#FF9F1C"  # pLDDT 50-70 (baja)
eva_rojo    <- "#E63946"  # pLDDT < 50 (muy baja)
eva_tinta   <- "#1A1A1A"
eva_subtxt  <- "#4A4A4A"
eva_pae_seq <- c("#F7F5FC", "#D8CEEE", "#8E7CC3", "#D81B7A", "#880E4F")

tema_publicacion <- theme_minimal(base_size = 12) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(color = eva_tinta, fill = NA, linewidth = 0.8),
    panel.grid.major = element_line(color = "#D8DCE6", linetype = "dotted", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = eva_tinta, face = "bold", size = 13.5, hjust = 0.5),
    plot.subtitle = element_text(color = eva_subtxt, size = 10, hjust = 0.5, margin = margin(b = 8)),
    plot.title.position = "plot",
    axis.title = element_text(color = eva_tinta, face = "bold", size = 11),
    axis.text = element_text(color = eva_tinta, size = 10),
    axis.ticks = element_line(color = eva_tinta, linewidth = 0.5),
    legend.title = element_text(color = eva_tinta, face = "bold", size = 10),
    legend.text = element_text(color = eva_tinta, size = 9.5)
  )

# --------------------------------------------------------------------------
# 2. Leer el archivo JSON de ColabFold
# --------------------------------------------------------------------------
# El archivo se llama algo como:
# ACCD_Chlorella_scores_rank_001_alphafold2_ptm_model_1_seed_000.json
archivo_json <- "ACCD_Chlorella_scores_rank_001_alphafold2_ptm_model_1_seed_000.json"

datos <- fromJSON(archivo_json)

# pLDDT por residuo (un valor por aminoácido)
plddt <- datos$plddt
n_residuos <- length(plddt)

cat("Residuos:", n_residuos, "\n")
cat("pLDDT promedio:", round(mean(plddt), 1), "\n")
cat("pLDDT mínimo:", round(min(plddt), 1), "\n")
cat("pLDDT máximo:", round(max(plddt), 1), "\n")

# --------------------------------------------------------------------------
# 3. Resumen por rangos de confianza
# --------------------------------------------------------------------------
# pLDDT > 90: muy confiable. 70-90: confiable. 50-70: baja. < 50: muy baja.
resumen <- tibble(
  rango = c("Muy alta (>90)", "Alta (70-90)", "Baja (50-70)", "Muy baja (<50)"),
  residuos = c(
    sum(plddt > 90),
    sum(plddt >= 70 & plddt <= 90),
    sum(plddt >= 50 & plddt < 70),
    sum(plddt < 50)
  )
) %>%
  mutate(porcentaje = round(100 * residuos / n_residuos, 1))

print(resumen)

# --------------------------------------------------------------------------
# 4. Gráfica: pLDDT por residuo
# --------------------------------------------------------------------------
tabla_plddt <- tibble(
  residuo = seq_len(n_residuos),
  plddt = plddt
)

grafica_plddt <- ggplot(tabla_plddt, aes(x = residuo, y = plddt)) +
  # Fondo por rangos de confianza (EVA-01 + EVA-02)
  annotate("rect", xmin = 1, xmax = n_residuos, ymin = 90, ymax = 100,
           fill = eva_verde, alpha = 0.24) +
  annotate("rect", xmin = 1, xmax = n_residuos, ymin = 70, ymax = 90,
           fill = eva_purpura, alpha = 0.18) +
  annotate("rect", xmin = 1, xmax = n_residuos, ymin = 50, ymax = 70,
           fill = eva_ambar, alpha = 0.18) +
  annotate("rect", xmin = 1, xmax = n_residuos, ymin = 0, ymax = 50,
           fill = eva_rojo, alpha = 0.15) +
  geom_hline(yintercept = 90, color = "#2E8B57", linetype = "dashed", linewidth = 0.45) +
  geom_hline(yintercept = 70, color = eva_violeta, linetype = "dashed", linewidth = 0.45) +
  geom_hline(yintercept = 50, color = eva_rojo, linetype = "dashed", linewidth = 0.45) +
  geom_line(color = eva_tinta, linewidth = 0.75) +
  labs(
    x = "Residuo (posición en la secuencia)",
    y = "pLDDT (0-100)",
    title = expression(
      bold("Confianza de la predicción (pLDDT) por residuo - ACCD (") *
        bolditalic("Chlorella vulgaris") * bold(")")
    ),
    subtitle = "Bandas de confianza: >90 muy alta (verde) | 70-90 alta (púrpura) | 50-70 baja (ámbar) | <50 muy baja (rojo)"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 70, 90, 100),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    limits = c(1, n_residuos),
    expand = expansion(mult = c(0, 0))
  ) +
  tema_publicacion

print(grafica_plddt)
ggsave("02b_plddt_por_residuo.png", grafica_plddt,
       width = 30, height = 10.5, units = "cm", dpi = 300, bg = "white")

# --------------------------------------------------------------------------
# 5. Mapa de calor de PAE (si el archivo incluye la matriz PAE)
# --------------------------------------------------------------------------
# La matriz PAE indica el error esperado en la posición relativa entre dos
# residuos. Valores bajos = posición relativa confiable. Valores altos =
# posición relativa incierta.
if (!is.null(datos$pae)) {
  pae <- as.matrix(datos$pae)
  colnames(pae) <- paste0("V", seq_len(ncol(pae)))
  tabla_pae <- as_tibble(pae) %>%
    mutate(fila = row_number()) %>%
    pivot_longer(
      cols = -fila,
      names_to = "columna",
      values_to = "pae"
    ) %>%
    mutate(columna = as.integer(gsub("V", "", columna)))

  grafica_pae <- ggplot(tabla_pae, aes(x = columna, y = fila, fill = pae)) +
    geom_raster() +
    scale_fill_gradientn(
      colours = eva_pae_seq,
      limits = c(0, 30),
      oob = scales::squish,
      name = "PAE (\u00c5)"
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_reverse(expand = c(0, 0)) +
    labs(
      x = "Residuo alineado",
      y = "Residuo evaluado",
      title = expression(
        bold("PAE (predicted aligned error, \u00c5) - ACCD (") *
          bolditalic("Chlorella vulgaris") * bold(")")
      ),
      subtitle = "Valores bajos indican posición relativa confiable entre residuos"
    ) +
    tema_publicacion +
    theme(panel.grid.major = element_blank()) +
    coord_fixed()

  print(grafica_pae)
  ggsave("02b_mapa_pae.png", grafica_pae,
         width = 16, height = 14, units = "cm", dpi = 300, bg = "white")
} else {
  cat("\nEl archivo JSON no incluye la matriz PAE.\n")
}

# --------------------------------------------------------------------------
# Interpretación
# --------------------------------------------------------------------------
# Gráfica 1: pLDDT por residuo
# - Eje X: posición del residuo en la secuencia (1 a N, donde N es la
#   longitud de la proteína). Cada punto es un aminoácido.
# - Eje Y: pLDDT, de 0 a 100, adimensional (no tiene unidades: es un
#   puntaje de confianza). > 90 es muy confiable, 70-90 es confiable,
#   50-70 es confianza baja, < 50 es no confiable.
# - Lo que se aprecia: las regiones donde la línea está arriba (pLDDT
#   alto) están bien predichas; donde cae por debajo de 50, la predicción
#   no es confiable (suele ser una región desordenada o flexible).
# - Qué significa: si la mayor parte de la proteína tiene pLDDT > 70,
#   la predicción es confiable en su conjunto.
#
# Gráfica 2: mapa de calor de PAE
# - Eje X y eje Y: posición del residuo (ambos ejes son residuos).
# - Color: PAE (predicted aligned error), en Ångströms (Å). Un Å es
#   10^-10 metros, la escala de los átomos. Valores bajos (azul/verde)
#   significan que la posición relativa entre esos dos residuos es
#   confiable; valores altos (rojo) significan que es incierta.
# - Lo que se aprecia: bloques de valores bajos en la diagonal indican
#   dominios bien definidos; bloques de valores altos entre dominios
#   indican que su orientación relativa es incierta.
# - Qué significa: el PAE dice qué tan segura es la posición relativa
#   entre partes de la proteína, no solo cada residuo por separado.
#
# --------------------------------------------------------------------------
# Qué aprendimos
# --------------------------------------------------------------------------
# - El pLDDT (0-100, adimensional) dice qué tan confiable es la posición
#   de cada aminoácido. Por encima de 70, la predicción es confiable.
# - El PAE (en Ångströms) dice qué tan confiable es la posición relativa
#   entre dos residuos. Valores bajos son buenos.
# - Las regiones con pLDDT < 50 suelen ser desordenadas o flexibles: no
#   interpretes su forma como definitiva.
# - El pLDDT y el PAE se leen juntos: el primero dice si cada residuo
#   está bien colocado y el segundo si las partes de la proteína están
#   bien colocadas entre sí.
