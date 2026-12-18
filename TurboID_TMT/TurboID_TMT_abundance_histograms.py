#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 14:14:43 2026

@author: Amy
"""

#%% Import packages and set parameters

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.ticker import LogLocator, LogFormatterMathtext, NullLocator

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file
source = Path('E20250729_fractionated_TMTquan_endBiotinNorm_noDur12noScale_GO.csv')

output_folder = source.parent #same as input file

# Sample groups
sample_groups = ['Dph2-TurboID', 'TurboID']

# Plot settings
figure_width = 5
figure_height = 4.5

x_min = 1
x_max = 1e6

y_min = 0
y_max = 600
y_tick_spacing = 200

# Histogram bin width in log10 units
log_bin_width = 0.25

bar_width = 0.85

axis_label_size = 10
tick_label_size = 9
title_font_size = 11

#%% Load grouped protein abundance data

def clean_column_name(column):
    return ' '.join(str(column).split())


abundance_columns = [
    'Abundances (Grouped): ' + sample_group
    for sample_group in sample_groups
]

protein_data = pd.read_csv(
    source,
    encoding='utf-8-sig',
    usecols=lambda column: clean_column_name(column) in abundance_columns
)

protein_data.columns = [
    clean_column_name(column)
    for column in protein_data.columns
]

for column in abundance_columns:

    protein_data[column] = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    )

print('Total protein entries:', len(protein_data))


#%% Generate protein abundance histograms

# Logarithmically spaced histogram bins
bins = 10 ** np.arange(
    np.log10(x_min),
    np.log10(x_max) + log_bin_width / 2,
    log_bin_width
)

fig, axes = plt.subplots(
    2,
    1,
    figsize=(figure_width, figure_height)
)

for ax, sample_group in zip(axes, sample_groups):

    column = 'Abundances (Grouped): ' + sample_group

    abundances = protein_data[column].values

    # Keep finite, positive abundance values
    abundances = abundances[
        np.isfinite(abundances) &
        (abundances > 0)
    ]

    print(sample_group)
    print('Number of proteins:', len(abundances))
    print('Minimum abundance:', np.min(abundances))
    print('Maximum abundance:', np.max(abundances))
    print('Median abundance:', np.median(abundances))

    # Histogram
    ax.hist(
        abundances,
        bins=bins,
        color='black',
        rwidth=bar_width
    )

    # Axis scaling and limits
    ax.set_xscale('log')

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)

    # X-axis ticks
    ax.xaxis.set_major_locator(
        LogLocator(base=10, numticks=7)
    )

    ax.xaxis.set_major_formatter(
        LogFormatterMathtext()
    )

    ax.xaxis.set_minor_locator(NullLocator())

    # Y-axis ticks
    ax.set_yticks(
        np.arange(y_min, y_max + 1, y_tick_spacing)
    )

    ax.tick_params(
        axis='both',
        labelsize=tick_label_size,
        direction='out'
    )

    # Axis labels and title
    ax.set_xlabel(
        'Grouped protein abundance',
        fontsize=axis_label_size
    )

    ax.set_ylabel(
        'Number of proteins',
        fontsize=axis_label_size
    )

    ax.set_title(
        sample_group,
        fontsize=title_font_size
    )

    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

fig.tight_layout()

# Save figures
fig.savefig(
    output_folder / 'TurboID_grouped_protein_abundance_histograms.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder / 'TurboID_grouped_protein_abundance_histograms.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()