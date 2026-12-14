#!/usr/bin/env python3
"""Draw genome organization for the reference genomes in Figure 1."""

from pathlib import Path
import re

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

file_path = ROOT / "data" / "genome_annotations.csv"
output_path = FIGURES / "Figure_1.pdf"

spacing = 1.15
line_thickness = 0.5
gap_line_thickness = 3.0
min_gap_length = 5
fig_width, fig_height = 21.00, 34.00
font_size = 22
legend_font = 18
axis_font = 26


def normalize_gene_name(gene_name):
    return re.sub(r"\.1$", "", gene_name)


df = pd.read_csv(file_path)

# Four metadata columns precede each set of start, end and homology columns.
META = 4
STRIDE = 3

unique_gene_names = []
for col in df.columns[META::STRIDE]:
    gene_name = normalize_gene_name(col.split()[0])
    if gene_name not in unique_gene_names:
        unique_gene_names.append(gene_name)

custom_colors = [
    '#FF0000', '#008000', '#FFA500', '#0000FF', '#FFD700', '#800080', '#00FA9A', '#FF69B4', '#808000',
    '#6495ED', '#D2691E', '#5F9EA0', '#FF00FF', '#A52A2A', '#7FFF00', '#8A2BE2', '#F08080', '#4B0082',
    '#FF7F50', '#008080', '#CD5C5C', '#ADFF2F', '#A6CEE3', '#33A02C', '#DEB887', '#000080', '#800000', '#1F78B4', '#FF0000'
]

custom_colors = custom_colors[:28] + [
    '#C71585', '#696969', '#00BFFF', '#BDB76B', '#2F4F4F',
]

num_genes = len(unique_gene_names)
if num_genes > len(custom_colors):
    repeats = int(np.ceil(num_genes / len(custom_colors)))
    custom_colors = (custom_colors * repeats)[:num_genes]
else:
    custom_colors = custom_colors[:num_genes]

color_map = {unique_gene_names[i]: custom_colors[i] for i in range(num_genes)}

# Place the longest genome at the top.
df = df.sort_values("Tamano", ascending=True)

genomes_data = {}
genome_order = []
for _, row in df.iterrows():
    taxon = row["Apodo"]
    if isinstance(taxon, str) and taxon.startswith("nod_"):
        taxon = taxon.replace("nod_", "node_", 1)

    genes, positions, homology = [], [], []
    for i, col in enumerate(df.columns[META::STRIDE]):
        gene_name = normalize_gene_name(col.split()[0])
        start = row.iloc[META + i * STRIDE]
        end = row.iloc[META + i * STRIDE + 1]
        hom = row.iloc[META + i * STRIDE + 2]
        if pd.notna(start) and pd.notna(end) and start != "ND" and end != "ND":
            genes.append(gene_name)
            positions.append((int(start), int(end)))
            homology.append(str(hom) == "si")

    if genes and positions:
        genomes_data[taxon] = {"genes": genes, "positions": positions,
                                 "homology": homology,
                                 "genero": row["Genero"]}
        genome_order.append(taxon)

fig, ax = plt.subplots(figsize=(fig_width, fig_height))
ax.axis("off")

legend_handles = {gene: mpatches.Patch(color=color, label=gene)
                  for gene, color in color_map.items()}

y_pos = 0
for genome_name in genome_order:
    positions = genomes_data[genome_name]["positions"]
    genome_start = 0
    genome_end = max(end for _, end in positions)
    last_end = genome_start
    for start, end in positions:
        if start > last_end and (start - last_end) >= min_gap_length:
            ax.plot([last_end, start], [y_pos + line_thickness / 2] * 2,
                    color="black", linewidth=gap_line_thickness, zorder=1)
        last_end = end
    if last_end < genome_end and (genome_end - last_end) >= min_gap_length:
        ax.plot([last_end, genome_end], [y_pos + line_thickness / 2] * 2,
                color="black", linewidth=gap_line_thickness, zorder=1)
    y_pos += line_thickness + spacing

y_pos = 0
hatched_count = 0
for genome_name in genome_order:
    genes = genomes_data[genome_name]["genes"]
    positions = genomes_data[genome_name]["positions"]
    homology = genomes_data[genome_name]["homology"]
    gene_y_positions = {}

    for i, (gene, (start, end)) in enumerate(zip(genes, positions)):
        color = color_map[gene]
        overlap_shift = 0
        for j in range(i):
            if max(positions[j][0], start) < min(positions[j][1], end):
                overlap_shift = max(overlap_shift, gene_y_positions[j] + line_thickness / 2)
        gene_y_positions[i] = overlap_shift
        hom = homology[i]
        hatched_count += int(hom)
        ax.add_patch(mpatches.Rectangle(
            (start, y_pos + overlap_shift), end - start, line_thickness,
            facecolor=color, edgecolor="black" if hom else color,
            linewidth=0.8 if hom else 0.0,
            hatch='///' if hom else None, zorder=2))

    ax.text(-1000, y_pos + line_thickness / 2, genome_name, va="center", ha="right",
            fontsize=font_size, color="black")
    y_pos += line_thickness + spacing

fig.subplots_adjust(bottom=0.07)

legend_handles["resolved by homology"] = mpatches.Patch(
    facecolor="white", edgecolor="black", hatch='///', label="resolved by homology")

LEGEND_ROWS = 5
legend = fig.legend(handles=legend_handles.values(), loc='upper center',
                    bbox_to_anchor=(0.5, 0.985),
                    ncol=-(-len(legend_handles) // LEGEND_ROWS),
                    fontsize=legend_font, title="Genes",
                    title_fontsize=axis_font, frameon=True)
legend.get_frame().set_edgecolor("black")
legend.get_frame().set_linewidth(1.5)

# Make room for the legend using its rendered height.
fig.canvas.draw()
legend_box = legend.get_window_extent().transformed(fig.transFigure.inverted())
fig.subplots_adjust(top=legend_box.y0 - 0.012)

genome_end = int(df["Tamano"].max())

tick_step = 5000
scale_y = -2.0
for x in range(0, genome_end + 1, tick_step):
    ax.plot([x, x], [scale_y + 0.35, y_pos], color="0.85", linewidth=0.8,
            zorder=0)
    ax.plot([x, x], [scale_y + 0.15, scale_y + 0.35], color="black",
            linewidth=1.0, zorder=3)
    ax.text(x, scale_y - 0.25, f"{x // 1000}", ha="center", va="top",
            fontsize=axis_font, zorder=3)
ax.plot([0, genome_end], [scale_y + 0.35] * 2, color="black", linewidth=1.0,
        zorder=3)
ax.text(genome_end / 2, scale_y - 2.9, "Genome position (kb)", ha="center",
        va="top", fontsize=axis_font, zorder=3)

ax.set_xlim(-0.02 * genome_end, genome_end * 1.01)
ax.set_ylim(scale_y - 4.8, y_pos)

plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor="white", format="pdf")
plt.savefig(FIGURES / "Figure_1.png",
            dpi=300, bbox_inches='tight', facecolor="white", format="png")
plt.close()
print(f"Figure 1 saved to {FIGURES} ({len(genome_order)} genomes, {hatched_count} hatched features).")
