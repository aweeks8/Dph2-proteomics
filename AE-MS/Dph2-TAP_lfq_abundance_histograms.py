#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 10 12:12:01 2026

@author: Amy
"""

#%% Import packages

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import (
    LogLocator, LogFormatterMathtext, NullLocator
)


#%% File locations

source = Path('E20250902-LFQ_noYpt31_Dph2-TAP_vs_other_TAP_low_abundance_imputation_GO_terms.csv')

output_folder = source.parent #same as input file

output_name = 'LFQ_grouped_abundance_histograms'


#%% Define experimental groups

sample_groups = ['DPH2-TAP', 'Other-TAP']

sample_labels = ['DPH2-TAP', 'Other TAP']

abundance_columns = [
    'Abundances (Grouped): ' + group
    for group in sample_groups
]


#%% Plotting parameters

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

figure_width = 5
figure_height = 4.5

axis_label_size = 9
tick_label_size = 8
title_size = 10

bar_color = 'black'
bar_width = 0.85

# Abundance axis limits (powers of 10)

minimum_exponent = 4
maximum_exponent = 12

# Histogram bin width in log10 units
# 0.25 gives four bins per order of magnitude

bin_width = 0.25

# Protein count axis limits and tick spacing

y_limits = (0, 350)
y_tick_spacing = 100

dpi = 600


#%% Read protein abundance data

protein_data = pd.read_csv(
    source,
    usecols=abundance_columns
)

protein_data = protein_data.apply(
    pd.to_numeric,
    errors='coerce'
)

print('Total protein entries:', len(protein_data))


#%% Extract valid protein abundances

abundance_data = {}

for sample_name, column_name in zip(
    sample_groups, abundance_columns
):

    abundances = protein_data[column_name].values

    # Exclude missing, infinite, and zero abundances.

    valid_abundances = abundances[
        np.isfinite(abundances) &
        (abundances > 0)
    ]

    abundance_data[sample_name] = valid_abundances

    print()
    print(sample_name)
    print('Number of proteins:', len(valid_abundances))
    print('Minimum abundance:', valid_abundances.min())
    print('Median abundance:', np.median(valid_abundances))
    print('Maximum abundance:', valid_abundances.max())


#%% Define histogram bins

# Generate logarithmically spaced bin boundaries

bin_edges = 10.0 ** np.arange(
    minimum_exponent,
    maximum_exponent + bin_width / 2,
    bin_width
)

x_limits = (
    10.0 ** minimum_exponent,
    10.0 ** maximum_exponent
)


#%% Generate protein abundance histograms

fig, axes = plt.subplots(
    2, 1,
    figsize=(figure_width, figure_height)
)

for ax, sample_name, sample_label in zip(
    axes, sample_groups, sample_labels
):

    abundances = abundance_data[sample_name]

    # Plot histogram

    ax.hist(
        abundances,
        bins=bin_edges,
        color=bar_color,
        rwidth=bar_width
    )

    # Set logarithmic abundance axis

    ax.set_xscale('log')

    ax.set_xlim(x_limits)
    ax.set_ylim(y_limits)

    # Format axis ticks

    ax.xaxis.set_major_locator(
        LogLocator(base=10, numticks=7)
    )

    ax.xaxis.set_major_formatter(
        LogFormatterMathtext()
    )

    ax.xaxis.set_minor_locator(
        NullLocator()
    )

    ax.set_yticks(
        np.arange(
            y_limits[0],
            y_limits[1] + 1,
            y_tick_spacing
        )
    )

    ax.tick_params(
        axis='both',
        labelsize=tick_label_size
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
        sample_label,
        fontsize=title_size
    )

    # Remove top and right spines

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


#%% Adjust figure layout

fig.subplots_adjust(
    left=0.15,
    right=0.97,
    bottom=0.12,
    top=0.94,
    hspace=0.65
)


#%% Save figure

fig.savefig(
    output_folder / (output_name + '.svg'),
    bbox_inches='tight',
    pad_inches=0.05
)

fig.savefig(
    output_folder / (output_name + '.png'),
    dpi=dpi,
    bbox_inches='tight',
    pad_inches=0.05
)

plt.show()