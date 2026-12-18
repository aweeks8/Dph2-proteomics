#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 21 22:14:58 2026

@author: Amy
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

#Global plotting parameters

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 12,
    "axes.titlesize": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "pdf.fonttype": 42,    #keeps text editable in PDFs
    "svg.fonttype": "none" #keeps text editable and not weird separate objects for each letter
})

# Load file
df = pd.read_csv("E20231205-Dph2_Dph3_KO_with_GO.csv")

# Make sure GO column is a string
df["GO_ID_str"] = df["GO_ID_str"].fillna("")

# Columns for plotting
ratio_col = "Abundance Ratio: (Dph3-KO) / (WT)"              #not log2 transformed
pval_col = "Abundance Ratio P-Value: (Dph3-KO) / (WT)"       #not -log10 transformed

# Convert to numeric
df[ratio_col] = pd.to_numeric(df[ratio_col], errors="coerce")
df[pval_col] = pd.to_numeric(df[pval_col], errors="coerce")

# Remove rows where ratio or p-value is missing/nonpositive
plot_df = df.dropna(subset=[ratio_col, pval_col]).copy()
plot_df = plot_df[(plot_df[ratio_col] > 0) & (plot_df[pval_col] > 0)]

# Calculate transformed ratios and p-values for volcano plot
plot_df["log2FC"] = np.log2(plot_df[ratio_col])
plot_df["neglog10p"] = -np.log10(plot_df[pval_col])

# Set thresholds that will be used to draw horizontal and vertical dotted lines
x_thresh = 0.5 #calculated based on SD of log2 abundance ratios; this is 2x SD
y_thresh = 1.28 # p = 0.05

plot_df["is_significant"] = (
    (plot_df["neglog10p"] >= y_thresh) &
    (abs(plot_df["log2FC"]) >= x_thresh)
)

# GO terms to highlight
go_color_map = {
    "GO:0017183": "#7dcfd5",  # diphthamide biosynthesis
#    "GO:0006797": "#cf167c",  # polyphosphate metabolic process
#    "GO:0006796": "#f29c42",  # phosphate-containing compound metabolic process
#    "GO:0003993": "black",    # acid phosphatase activity
    #"GO:0035376": "red",      # sterol import
    #"GO:0015918": "red",      # sterol transport
    #"GO:0006696": "#cf167c" ,  # ergosterol biosynthetic process
#    "GO:0033254": "#f29c42",    #vacuolar transporter chaperone complex
#   "GO:0006897": "#58595b",     #endocytosis
}

# Highlighting settings
highlight_only_significant = False  #switch to true to only color significant points
label_only_significant = False      #switch to true to only label significant points

# Plotting color categories
plot_df["color"] = "lightgray"
plot_df["highlight_go"] = "other"

# Assign colors/categories
for go_term, color in go_color_map.items():
    mask = plot_df["GO_ID_str"].str.contains(go_term, na=False)
    if highlight_only_significant:
        mask = mask & plot_df["is_significant"]
    plot_df.loc[mask, "color"] = color
    plot_df.loc[mask, "highlight_go"] = go_term

#Highlight specific genes (e.g., EFT1. Will be colored even if not significant)
special_genes = ["EFT1"]
special_color = "#f29c42" #color for special genes

special_mask = plot_df["gene_name"].isin(special_genes)

# Override color - special gene color overides GO term
plot_df.loc[special_mask, "color"] = special_color
plot_df.loc[special_mask, "highlight_go"] = "special"

# Set up the plot
plt.figure(figsize=(8, 6))

# Background - plot non-highlight points
background = plot_df[plot_df["highlight_go"] == "other"]
plt.scatter(
    background["log2FC"],
    background["neglog10p"],
    s=40,
    c="lightgray",
    alpha=0.7,     #transparency
    label="other"
)

# Highlighted GO categories
for go_term, color in go_color_map.items():
    sub = plot_df[plot_df["highlight_go"] == go_term]
    if len(sub) == 0:
        continue
    plt.scatter(
        sub["log2FC"],
        sub["neglog10p"],
        s=40,
        c=color,
        alpha=0.9,
        label=go_term
    )

# Label points
if label_only_significant:
    label_df = plot_df[
        (plot_df["highlight_go"] != "other") &
        (plot_df["is_significant"])
    ]
else:
    label_df = plot_df[plot_df["highlight_go"] != "other"]

for _, row in label_df.iterrows():
    plt.text(
        row["log2FC"],
        row["neglog10p"],
        row["gene_name"],
        fontsize=6,     #label comes out small, I edited in illustrator
        ha="center",
        va="bottom"
    )

# Plot special genes on top
special = plot_df[plot_df["highlight_go"] == "special"]
if len(special) > 0:
    plt.scatter(
        special["log2FC"],
        special["neglog10p"],
        s=60,
        c=special_color,
        edgecolor="black",
        linewidth=0,
        label="EFT1"
    )
#Axis labels and dotted lines
plt.xlabel("log2 dph3∆ / WT")
plt.ylabel("-log10 p-value")
plt.axvline(x=-x_thresh, linestyle="dotted", linewidth=1, color="black")
plt.axvline(x=x_thresh, linestyle="dotted", linewidth=1, color="black")
plt.axhline(y=y_thresh, linestyle="dotted", linewidth=1, color="black")
#plt.xlim(-4.5, 6.5)
#plt.ylim(-0.1,10)
plt.legend(frameon=False)

plt.tight_layout()
plt.savefig("E20231205-Dph2_Dph3_KO_with_GO_dph3_volcano.svg") #set the output filename here
plt.show()