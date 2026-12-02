"""
02. Interpretar pLDDT y PAE: ¿la predicción es confiable?
================================================================
Autor: Dr. José Juan Torres Martínez
Docente de Ciencias Químicas, UASLP
México

Serie AlphaFold — Script 02

Descripción: Lee el archivo JSON que genera ColabFold (con el pLDDT por
residuo), grafica la confianza a lo largo de la secuencia y resume qué
fracción de la proteína está bien predicha. También lee la matriz PAE
(predicted aligned error) y grafica su mapa de calor.

Uso: corre este script en Google Colab (o en tu computadora) con el
archivo .json de ColabFold en la misma carpeta. Cambia el nombre del
archivo en la variable ARCHIVO_JSON.

Requisitos: numpy, matplotlib.
En Colab ya están instalados. En tu computadora:
    pip install numpy matplotlib
================================================================
"""

import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# ---------------------------------------------------------------------------
# Estilo visual — NERV HUD Dark Mode (EVA-01 + EVA-02)
# ---------------------------------------------------------------------------
BG_BASE = "#0B0D14"
BG_PANEL = "#141724"
GRID_DARK = "#272B3F"
BORDER_DARK = "#3B4058"
TEXT_LIGHT = "#F2F4F8"
TEXT_MUTED = "#A6AEC8"

EVA_VERDE = "#90EE90"    # pLDDT > 90 (muy alta)
EVA_PURPURA = "#8E7CC3"  # pLDDT 70-90 (alta)
EVA_AMBAR = "#FF9F1C"    # pLDDT 50-70 (baja)
EVA_ROJO = "#E63946"     # pLDDT < 50 (muy baja)

plt.rcParams.update({
    "figure.facecolor": BG_BASE,
    "axes.facecolor": BG_PANEL,
    "axes.edgecolor": BORDER_DARK,
    "axes.linewidth": 1.0,
    "axes.labelcolor": TEXT_LIGHT,
    "axes.titlecolor": TEXT_LIGHT,
    "text.color": TEXT_LIGHT,
    "xtick.color": TEXT_MUTED,
    "ytick.color": TEXT_MUTED,
    "grid.color": GRID_DARK,
    "grid.linestyle": ":",
    "grid.linewidth": 0.9,
    "grid.alpha": 0.9,
    "legend.facecolor": BG_PANEL,
    "legend.edgecolor": BORDER_DARK,
    "savefig.facecolor": BG_BASE,
    "savefig.edgecolor": BG_BASE,
    "font.family": "sans-serif",
})

CMAP_PAE_NERV = LinearSegmentedColormap.from_list(
    "nerv_pae",
    ["#90EE90", "#8E7CC3", "#5E4396", "#FF9F1C", "#E63946"],
)

# ---------------------------------------------------------------------------
# 1. Leer el archivo JSON de ColabFold
# ---------------------------------------------------------------------------
# El archivo se llama algo como: ACCD_Chlorella_scores_rank_001_alphafold2_ptm_model_1_seed_000.json
ARCHIVO_JSON = "ACCD_Chlorella_scores_rank_001_alphafold2_ptm_model_1_seed_000.json"

with open(ARCHIVO_JSON, "r") as f:
    datos = json.load(f)

# pLDDT por residuo (una lista con un valor por aminoácido)
plddt = np.array(datos["plddt"])
n_residuos = len(plddt)

print(f"Residuos: {n_residuos}")
print(f"pLDDT promedio: {plddt.mean():.1f}")
print(f"pLDDT mínimo: {plddt.min():.1f}")
print(f"pLDDT máximo: {plddt.max():.1f}")

# ---------------------------------------------------------------------------
# 2. Resumen por rangos de confianza
# ---------------------------------------------------------------------------
# pLDDT > 90: muy confiable. 70-90: confiable. 50-70: baja. < 50: muy baja.
rangos = {
    "Muy alta (>90)": np.sum(plddt > 90),
    "Alta (70-90)": np.sum((plddt >= 70) & (plddt <= 90)),
    "Baja (50-70)": np.sum((plddt >= 50) & (plddt < 70)),
    "Muy baja (<50)": np.sum(plddt < 50),
}

print("\nResiduos por rango de confianza:")
for nombre, conteo in rangos.items():
    print(f"  {nombre}: {conteo} ({100 * conteo / n_residuos:.1f}%)")

# ---------------------------------------------------------------------------
# 3. Gráfica: pLDDT por residuo
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(12, 4.5), facecolor=BG_BASE)

# Fondo por rangos de confianza (EVA-01 / EVA-02)
ax.axhspan(90, 100, color=EVA_VERDE, alpha=0.18, label="Muy alta (>90)")
ax.axhspan(70, 90, color=EVA_PURPURA, alpha=0.18, label="Alta (70–90)")
ax.axhspan(50, 70, color=EVA_AMBAR, alpha=0.16, label="Baja (50–70)")
ax.axhspan(0, 50, color=EVA_ROJO, alpha=0.16, label="Muy baja (<50)")

for umbral, col in [(90, EVA_VERDE), (70, EVA_PURPURA), (50, EVA_ROJO)]:
    ax.axhline(umbral, color=col, linestyle="--", linewidth=0.8, alpha=0.65)

ax.plot(np.arange(1, n_residuos + 1), plddt, color=TEXT_LIGHT, linewidth=1.3)
ax.set_xlabel("Residuo (posición en la secuencia)", fontsize=10.5, fontweight="bold")
ax.set_ylabel("pLDDT (0–100)", fontsize=10.5, fontweight="bold")
ax.set_title(
    r"Confianza de la predicción (pLDDT) por residuo — ACCD ($\it{Chlorella\ vulgaris}$)",
    fontsize=12.5,
    fontweight="bold",
    pad=12,
)
ax.set_ylim(0, 100)
ax.set_xlim(1, n_residuos)
ax.set_yticks([0, 25, 50, 70, 90, 100])
ax.grid(True, which="major")
ax.minorticks_off()
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(
    loc="lower right",
    ncol=4,
    fontsize=8.5,
    framealpha=0.92,
    borderpad=0.5,
)

plt.tight_layout()
plt.savefig("02_plddt_por_residuo.png", dpi=300, facecolor=BG_BASE)
plt.show()

# ---------------------------------------------------------------------------
# 4. Mapa de calor de PAE (si el archivo incluye la matriz PAE)
# ---------------------------------------------------------------------------
# La matriz PAE indica el error esperado en la posición relativa entre dos
# residuos. Valores bajos (verde/púrpura) = posición relativa confiable.
# Valores altos (ámbar/rojo) = posición relativa incierta.
if "pae" in datos:
    pae = np.array(datos["pae"])
    fig, ax = plt.subplots(figsize=(6.5, 5.5), facecolor=BG_BASE)
    im = ax.imshow(pae, cmap=CMAP_PAE_NERV, vmin=0, vmax=30, aspect="equal")
    ax.set_xlabel("Residuo alineado", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Residuo evaluado", fontsize=10.5, fontweight="bold")
    ax.set_title(
        r"PAE (predicted aligned error, $\mathrm{\AA}$) — ACCD ($\it{Chlorella\ vulgaris}$)",
        fontsize=11.5,
        fontweight="bold",
        pad=12,
    )
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(r"PAE ($\mathrm{\AA}$)", color=TEXT_LIGHT, fontsize=10, fontweight="bold")
    cbar.ax.yaxis.set_tick_params(color=TEXT_MUTED)
    plt.setp(cbar.ax.get_yticklabels(), color=TEXT_MUTED)
    cbar.outline.set_edgecolor(BORDER_DARK)
    plt.tight_layout()
    plt.savefig("02_mapa_pae.png", dpi=300, facecolor=BG_BASE)
    plt.show()
else:
    print("\nEl archivo JSON no incluye la matriz PAE.")

# ---------------------------------------------------------------------------
# Interpretación
# ---------------------------------------------------------------------------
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
# ---------------------------------------------------------------------------
# Qué aprendimos
# ---------------------------------------------------------------------------
# - El pLDDT (0-100, adimensional) dice qué tan confiable es la posición
#   de cada aminoácido. Por encima de 70, la predicción es confiable.
# - El PAE (en Ångströms) dice qué tan confiable es la posición relativa
#   entre dos residuos. Valores bajos son buenos.
# - Las regiones con pLDDT < 50 suelen ser desordenadas o flexibles: no
#   interpretes su forma como definitiva.
# - El pLDDT y el PAE se leen juntos: el primero dice si cada residuo
#   está bien colocado y el segundo si las partes de la proteína están
#   bien colocadas entre sí.
