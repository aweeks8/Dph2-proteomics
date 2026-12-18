#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 21:51:39 2026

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
source = Path('E20250709-LFQ_endBiotinNorm-(4)_noEV-(1).csv')
output_folder = source.parent #same as for input file

# Sample groups and file assignments
sample_groups = {
    'Dph2-TurboID': ['F1', 'F4', 'F7', 'F10'],
    'TurboID': ['F2', 'F5', 'F8', 'F11']
}

# Plot settings
figure_width = 7
figure_height = 7

# Set to None for automatic axis limits
x_min = None
x_max = None

point_size = 0.65
point_alpha = 0.65
point_color = 'black'

axis_label_size = 9
tick_label_size = 8
correlation_label_size = 10


#%% Load normalized protein abundances

def clean_column_name(column):
    return ' '.join(str(column).split())


abundance_columns = []

for sample_group, sample_files in sample_groups.items():

    for sample_file in sample_files:

        column = (
            'Abundances (Normalized): {}: Sample, {}'
            .format(sample_file, sample_group)
        )

        abundance_columns.append(column)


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

# Convert abundance values to numeric
for column in abundance_columns:

    protein_data[column] = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    )

print('Total protein rows:', len(protein_data))


#%% Determine common axis limits

all_abundances = protein_data[
    abundance_columns
].values.flatten()

positive_abundances = all_abundances[
    np.isfinite(all_abundances)
    & (all_abundances > 0)
]

if len(positive_abundances) == 0:
    raise ValueError('No positive abundance values found.')

automatic_min = 10 ** np.floor(
    np.log10(np.min(positive_abundances))
)

automatic_max = 10 ** np.ceil(
    np.log10(np.max(positive_abundances))
)

print('Minimum abundance:', np.min(positive_abundances))
print('Maximum abundance:', np.max(positive_abundances))

print('Suggested axis limits:',
      automatic_min, automatic_max)


#%% Generate replicate comparison plots

plot_min = automatic_min if x_min is None else x_min
plot_max = automatic_max if x_max is None else x_max

summary_statistics = []

for sample_group, sample_files in sample_groups.items():

    number_of_replicates = len(sample_files)

    fig, axes = plt.subplots(
        number_of_replicates - 1,
        number_of_replicates - 1,
        figsize=(figure_width, figure_height)
    )

    # Initially hide all panels
    for ax in axes.flatten():
        ax.set_visible(False)

    # Generate pairwise comparisons
    for i in range(number_of_replicates - 1):

        for j in range(i + 1, number_of_replicates):

            ax = axes[i, j - 1]
            ax.set_visible(True)

            x_file = sample_files[i]
            y_file = sample_files[j]

            x_column = (
                'Abundances (Normalized): {}: Sample, {}'
                .format(x_file, sample_group)
            )

            y_column = (
                'Abundances (Normalized): {}: Sample, {}'
                .format(y_file, sample_group)
            )

            x = protein_data[x_column].values
            y = protein_data[y_column].values

            # Include proteins quantified in both replicates
            valid = (
                np.isfinite(x)
                & np.isfinite(y)
                & (x > 0)
                & (y > 0)
            )

            x = x[valid]
            y = y[valid]

            # Pearson correlation from untransformed values
            if len(x) > 1:
                pearson_r = np.corrcoef(x, y)[0, 1]
            else:
                pearson_r = np.nan

            summary_statistics.append({
                'Sample group': sample_group,
                'Replicate 1': i + 1,
                'Replicate 2': j + 1,
                'File 1': x_file,
                'File 2': y_file,
                'Number of proteins': len(x),
                'Pearson r': pearson_r
            })

            # Scatterplot
            ax.scatter(
                x,
                y,
                s=point_size,
                alpha=point_alpha,
                color=point_color,
                linewidths=0
            )

            # Logarithmic axes
            ax.set_xscale('log')
            ax.set_yscale('log')

            ax.set_xlim(plot_min, plot_max)
            ax.set_ylim(plot_min, plot_max)

            ax.set_aspect('equal', adjustable='box')

            # Major and minor ticks
            ax.xaxis.set_major_locator(
                LogLocator(base=10, numticks=7)
            )

            ax.yaxis.set_major_locator(
                LogLocator(base=10, numticks=7)
            )

            ax.xaxis.set_major_formatter(
                LogFormatterMathtext()
            )

            ax.yaxis.set_major_formatter(
                LogFormatterMathtext()
            )

            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_minor_locator(NullLocator())

            # Replicate labels
            ax.set_xlabel(
                '{} {} ({})'.format(
                    sample_group, i + 1, x_file
                ),
                fontsize=axis_label_size
            )

            ax.set_ylabel(
                '{} {} ({})'.format(
                    sample_group, j + 1, y_file
                ),
                fontsize=axis_label_size
            )

            # Pearson correlation annotation
            ax.text(
                0.95,
                0.05,
                r'$r$ = {:.4f}'.format(pearson_r),
                transform=ax.transAxes,
                ha='right',
                va='bottom',
                fontsize=correlation_label_size
            )

            ax.tick_params(
                axis='both',
                labelsize=tick_label_size,
                direction='out'
            )

            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)

    fig.tight_layout()

    # Save editable SVG and PNG
    fig.savefig(
        output_folder /
        '{}_LFQ_replicate_comparisons.svg'.format(
            sample_group
        ),
        bbox_inches='tight'
    )

    fig.savefig(
        output_folder /
        '{}_LFQ_replicate_comparisons.png'.format(
            sample_group
        ),
        dpi=300,
        bbox_inches='tight'
    )

    plt.show()


#%% Save correlation summary statistics

correlation_summary = pd.DataFrame(summary_statistics)

print(correlation_summary.to_string(index=False))

correlation_summary.to_csv(
    output_folder /
    'TurboID_LFQ_replicate_correlation_summary.csv',
    index=False,
    float_format='%.4f'
)