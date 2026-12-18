#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Oct 29 16:05:07 2026

@author: Amy
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

#Global plotting stuff
plt.rcParams["font.family"] = "Arial"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

'''
Inputs about the data
'''

# Specify the protein ID here

PROTEIN_ID = "Q08686"

normalized_file = "Dph2KO_lysate_fractionated_TPP_revisedNorm_20260813.xlsx"
model_metrics_file = "modelMetrics_revisedNorm_20260813.csv"


# Enter TMT channels and temperatures in the same order
TMT_CHANNELS = [
    "TMT126",
    "TMT127N",
    "TMT127C",
    "TMT128N",
    "TMT128C",
    "TMT129N",
    "TMT129C",
    "TMT130N",
    "TMT130C",
    "TMT131N",
    "TMT131C"
]

TEMPERATURES = [
    37,
    40.5,
    43,
    46.2,
    49.8,
    52,
    53.9,
    55.5,
    58.1,
    61.2,
    64.9
]

REPLICATES = ["A", "B", "C", "D"]

output_file = f"{PROTEIN_ID}_NPARC_curve.pdf"

WT_COLOR = "#58595b"   # Dark grey
KO_COLOR = "#cf167c"   # Magenta!


# Making sure the number of TMT channels and number of temps match

if len(TEMPERATURES) != len(TMT_CHANNELS):
    raise ValueError(
        f"You supplied {len(TEMPERATURES)} temperatures but "
        f"there are {len(TMT_CHANNELS)} TMT channels."
    )


# Load data for plot

data = pd.read_excel(normalized_file)
metrics = pd.read_csv(model_metrics_file)

metrics["modelType"] = metrics["modelType"].fillna("null")


# Find the data for the specified protein

protein_rows = data[data["Protein_ID"] == PROTEIN_ID]

if len(protein_rows) == 0:
    raise ValueError(f"{PROTEIN_ID} was not found in the normalized TPP file.")

if len(protein_rows) > 1:
    raise ValueError(
        f"More than one row was found for {PROTEIN_ID}. "
        "Check the normalized TPP file."
    )

protein = protein_rows.iloc[0]


# Get the replicate data

def get_condition_matrix(row, condition):
    
    """
    Returns an array with shape number of replicates x number of temperature. Missing values are NaN.
    """
    values = []

    for rep in REPLICATES:
        rep_values = []

        for channel in TMT_CHANNELS:
            col = f"norm_rel_fc_{channel}_{condition}_{rep}"

            if col not in data.columns:
                raise ValueError(f"Column not found: {col}")

            rep_values.append(
                pd.to_numeric(row[col], errors="coerce")
            )

        values.append(rep_values)

    return np.array(values, dtype=float)


wt_values = get_condition_matrix(protein, "WT")
ko_values = get_condition_matrix(protein, "Dph2KO")


# Calculate mean and sd for each temp

wt_mean = np.nanmean(wt_values, axis=0)
wt_sd   = np.nanstd(wt_values, axis=0, ddof=1)

ko_mean = np.nanmean(ko_values, axis=0)
ko_sd   = np.nanstd(ko_values, axis=0, ddof=1)


# Get NPARC alternative model params

def get_alt_model(protein_id, group):
    result = metrics[
        (metrics["id"] == protein_id) &
        (metrics["modelType"] == "alternative") &
        (metrics["group"] == group)
    ]

    if len(result) == 0:
        raise ValueError(
            f"No alternative NPARC model found for "
            f"{protein_id}, group={group}."
        )

    if len(result) > 1:
        raise ValueError(
            f"Multiple alternative NPARC models found for "
            f"{protein_id}, group={group}."
        )

    return result.iloc[0]


wt_fit = get_alt_model(PROTEIN_ID, "WT")
ko_fit = get_alt_model(PROTEIN_ID, "Dph2KO")



# NPARC / TPP melting curve
#
# Parameters in modelMetrics:
#   a  = curve parameter
#   b  = curve parameter
#   pl = lower plateau
#
# y(T) = (1 - pl) / (1 + exp(-(a/T - b))) + pl


def melting_curve(T, a, b, pl):
    T = np.asarray(T, dtype=float)

    return (
        (1.0 - pl) /
        (1.0 + np.exp(-(a / T - b)))
        + pl
    )


# Smooth x values for plotting fitted curves
    
x_fit = np.linspace(
    min(TEMPERATURES),
    max(TEMPERATURES),
    500
)

wt_curve = melting_curve(
    x_fit,
    wt_fit["a"],
    wt_fit["b"],
    wt_fit["pl"]
)

ko_curve = melting_curve(
    x_fit,
    ko_fit["a"],
    ko_fit["b"],
    ko_fit["pl"]
)


'''
Plotting section - make pretty here
'''

fig, ax = plt.subplots(figsize=(5, 5))

# Debating whether to use SE like some Savitsky papers

# WT mean +/- SD
wt_points = ax.errorbar(
    TEMPERATURES,
    wt_mean,
    yerr=wt_sd,
    fmt="o",
    color=WT_COLOR,
    ecolor=WT_COLOR,
    markersize=5,
    elinewidth=1,
    capsize=3,
    label="WT"
)

# KO mean +/- SD
ko_points = ax.errorbar(
    TEMPERATURES,
    ko_mean,
    yerr=ko_sd,
    fmt="o",
    color=KO_COLOR,
    ecolor=KO_COLOR,
    markersize=5,
    elinewidth=1,
    capsize=3,
    label="dph2Δ"
)

# Fitted WT curve
ax.plot(
    x_fit,
    wt_curve,
    color=WT_COLOR,
    linewidth=2
)

# Fitted KO curve
ax.plot(
    x_fit,
    ko_curve,
    color=KO_COLOR,
    linewidth=2
)
ax.set_xlabel("Temperature (°C)")
ax.set_ylabel("Normalized soluble protein abundance")
ax.set_title(PROTEIN_ID)

ax.set_xlim(34, 66)
ax.set_xticks(np.arange(35, 66, 5))

ax.set_ylim(0, 1)

ax.grid(True, color="lightgray", linestyle="-", linewidth=0.6, alpha=0.5)
ax.set_axisbelow(True)


legend = ax.legend(frameon=False)

legend.get_texts()[0].set_fontproperties(
    FontProperties(family="Arial", style="normal")
)

legend.get_texts()[1].set_fontproperties(
    FontProperties(family="Arial", style="italic")
)

print([(t.get_text(), t.get_fontstyle()) for t in legend.get_texts()])

fig.tight_layout()

fig.savefig(
    output_file,
    format="pdf",
    bbox_inches="tight"
)

plt.close(fig)

print(f"Saved: {output_file}")