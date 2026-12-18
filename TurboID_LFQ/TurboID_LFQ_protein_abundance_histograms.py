#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 21:59:44 2026

@author: Amy
"""

#%% Import packages and set parameters

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.ticker import LogLocator
from matplotlib.ticker import LogFormatterMathtext
from matplotlib.ticker import NullLocator

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file
source = Path('E20250709-LFQ_endBiotinNorm-(4)_noEV-(1)_GO.csv')

output_folder = source.parent

# Sample groups
sample_groups = ['Dph2-TurboID', 'TurboID']

#figure setup

figure_width = 5
figure_height = 4.5

x_min = 1e5
x_max = 1e11

y_max = 300
y_tick_spacing = 100

log_bin_width = 0.25

bar_color = 'black'
bar_relative_width = 0.85

axis_label_size = 10
tick_label_size = 9
title_size = 11


#%% Load grouped protein abundances

def clean_column_name(column):
    return ' '.join(str(column).split())


abundance_columns = [
    'Abundances (Grouped): {}'.format(sample_group)
    for sample_group in sample_groups
]

protein_data = pd.read_csv(
    source,
    encoding='utf-8-sig',
    usecols=lambda column: clean_column_name(column)
    in abundance_columns
)

protein_data.columns = [
    clean_column_name(column)
    for column in protein_data.columns
]

abundance_data = {}

for sample_group in sample_groups:

    column = 'Abundances (Grouped): {}'.format(
        sample_group
    )

    abundances = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    ).values

    # Exclude missing, nonfinite, and nonpositive values
    valid = np.isfinite(abundances) & (abundances > 0)

    abundances = abundances[valid]

    abundance_data[sample_group] = abundances

    print('\n' + sample_group)
    print('Number of proteins:', len(abundances))
    print('Minimum:', np.min(abundances))
    print('Maximum:', np.max(abundances))
    print('Median:', np.median(abundances))


#%% Generate grouped abundance histograms

# Determine common abundance range
all_abundances = np.concatenate(
    list(abundance_data.values())
)

automatic_min = 10 ** np.floor(
    np.log10(np.min(all_abundances))
)

automatic_max = 10 ** np.ceil(
    np.log10(np.max(all_abundances))
)

plot_min = automatic_min if x_min is None else x_min
plot_max = automatic_max if x_max is None else x_max

# Generate logarithmically spaced histogram bins
bins = 10 ** np.arange(
    np.log10(plot_min),
    np.log10(plot_max) + log_bin_width / 2,
    log_bin_width
)

# Determine common y-axis maximum
maximum_bin_count = 0

for sample_group in sample_groups:

    counts, edges = np.histogram(
        abundance_data[sample_group],
        bins=bins
    )

    maximum_bin_count = max(
        maximum_bin_count,
        np.max(counts)
    )

automatic_y_max = 50 * np.ceil(
    maximum_bin_count * 1.05 / 50
)

plot_y_max = (
    automatic_y_max if y_max is None else y_max
)

print('\nAxis limits:')
print('x:', plot_min, plot_max)
print('y:', 0, plot_y_max)

# Create figure
fig, axes = plt.subplots(
    2, 1,
    figsize=(figure_width, figure_height)
)

for ax, sample_group in zip(axes, sample_groups):

    ax.hist(
        abundance_data[sample_group],
        bins=bins,
        color=bar_color,
        rwidth=bar_relative_width
    )

    ax.set_xscale('log')

    ax.set_xlim(plot_min, plot_max)
    ax.set_ylim(0, plot_y_max)

    ax.xaxis.set_major_locator(
        LogLocator(base=10, numticks=9)
    )

    ax.xaxis.set_major_formatter(
        LogFormatterMathtext()
    )

    ax.xaxis.set_minor_locator(NullLocator())

    if y_tick_spacing is not None:

        ax.set_yticks(
            np.arange(
                0,
                plot_y_max + 1,
                y_tick_spacing
            )
        )

    ax.set_title(
        sample_group,
        fontsize=title_size
    )

    ax.set_xlabel(
        'Grouped protein abundance',
        fontsize=axis_label_size
    )

    ax.set_ylabel(
        'Number of proteins',
        fontsize=axis_label_size
    )

    ax.tick_params(
        axis='both',
        labelsize=tick_label_size,
        direction='out'
    )

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

fig.tight_layout()

# Save figures
fig.savefig(
    output_folder /
    'TurboID_LFQ_grouped_protein_abundance_histograms.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder /
    'TurboID_LFQ_grouped_protein_abundance_histograms.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()