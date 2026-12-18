#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 14:04:03 2026

@author: Amy
"""

#%% Import packages and set parameters

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.ticker import LogLocator, LogFormatterMathtext, NullLocator

#global plotting parameters
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file
source = Path('E20250729_fractionated_TMTquan_endBiotinNorm_noDur12noScale_GO.csv')

output_folder = source.parent # same as input file

# TMT channel assignments
sample_groups = {
    'Dph2-TurboID': ['126', '127N', '127C', '128N'],
    'TurboID': ['128C', '129N', '129C', '130N']
}

# Optional protein confidence filter
# None includes all confidence levels
# ['High'] includes only high-confidence proteins
# ['High', 'Medium'] excludes low-confidence proteins


#Set to none because export file only has high-confidence proteins
confidence_filter = None

# Plot settings
figure_width = 7
figure_height = 7

point_size = 0.65
point_alpha = 0.65

axis_min = 1
axis_max = 1e6

axis_label_size = 9
tick_label_size = 8
correlation_font_size = 9

#%% Load protein abundance data

def clean_column_name(column):
    return ' '.join(str(column).split())


abundance_columns = []

for sample_group, channels in sample_groups.items():
    for channel in channels:

        column_name = (
            'Abundances (Normalized): F2: {}, Sample, {}'
            .format(channel, sample_group)
        )

        abundance_columns.append(column_name)


columns_to_load = abundance_columns + [
    'Protein FDR Confidence: Combined'
]

protein_data = pd.read_csv(
    source,
    encoding='utf-8-sig',
    usecols=lambda column: clean_column_name(column) in columns_to_load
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


#%% Apply optional confidence filter

# Not need because only high-confidence in export

plot_data = protein_data.copy()

if confidence_filter is not None:

    plot_data = plot_data[
        plot_data['Protein FDR Confidence: Combined'].isin(
            confidence_filter
        )
    ].copy()

print('Protein entries retained:', len(plot_data))


#%% Generate pairwise replicate comparison plots

correlation_results = []

for sample_group, channels in sample_groups.items():

    number_of_replicates = len(channels)
    grid_size = number_of_replicates - 1

    fig, axes = plt.subplots(
        grid_size,
        grid_size,
        figsize=(figure_width, figure_height)
    )

    # Hide all panels initially
    for ax in axes.flat:
        ax.set_visible(False)

    # Generate upper triangular array of comparisons
    for i in range(number_of_replicates - 1):

        for j in range(i + 1, number_of_replicates):

            ax = axes[i, j - 1]
            ax.set_visible(True)

            x_channel = channels[i]
            y_channel = channels[j]

            x_column = (
                'Abundances (Normalized): F2: {}, Sample, {}'
                .format(x_channel, sample_group)
            )

            y_column = (
                'Abundances (Normalized): F2: {}, Sample, {}'
                .format(y_channel, sample_group)
            )

            x = plot_data[x_column].values
            y = plot_data[y_column].values

            # Keep finite, positive abundances in both replicates
            valid_values = (
                np.isfinite(x) &
                np.isfinite(y) &
                (x > 0) &
                (y > 0)
            )

            x = x[valid_values]
            y = y[valid_values]

            number_of_proteins = len(x)

            # Pearson r calculated from untransformed abundances
            pearson_r = np.corrcoef(x, y)[0, 1]

            # Store results
            correlation_results.append({
                'Sample group': sample_group,
                'Replicate 1': i + 1,
                'Replicate 2': j + 1,
                'Channel 1': x_channel,
                'Channel 2': y_channel,
                'Number of proteins': number_of_proteins,
                'Pearson r': pearson_r
            })

            # Scatterplot
            ax.scatter(
                x,
                y,
                s=point_size,
                color='black',
                alpha=point_alpha,
                linewidths=0
            )

            # Logarithmic axes
            ax.set_xscale('log')
            ax.set_yscale('log')

            ax.set_xlim(axis_min, axis_max)
            ax.set_ylim(axis_min, axis_max)

            ax.set_aspect('equal', adjustable='box')

            # Major ticks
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

            # Remove minor ticks
            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_minor_locator(NullLocator())

            ax.tick_params(
                axis='both',
                labelsize=tick_label_size,
                direction='out'
            )

            # Axis labels
            # Axis labels
            ax.set_xlabel(
                '{} {} ({})'.format(sample_group, i + 1, x_channel),
                fontsize=axis_label_size
            )
            
            ax.set_ylabel(
                '{} {} ({})'.format(sample_group, j + 1, y_channel),
                fontsize=axis_label_size
            )

            # Pearson correlation coefficient
            ax.text(
                0.95,
                0.05,
                r'$r$ = {:.4f}'.format(pearson_r),
                transform=ax.transAxes,
                ha='right',
                va='bottom',
                fontsize=correlation_font_size
            )

            # Remove top and right spines
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)

    fig.tight_layout()

    # Save editable SVG and high-resolution PNG
    output_name = sample_group + '_replicate_comparisons'

    fig.savefig(
        output_folder / (output_name + '.svg'),
        bbox_inches='tight'
    )

    fig.savefig(
        output_folder / (output_name + '.png'),
        dpi=300,
        bbox_inches='tight'
    )

    plt.show()


#%% Export correlation coefficients

correlation_summary = pd.DataFrame(correlation_results)

correlation_summary.to_csv(
    output_folder / 'TurboID_replicate_correlation_summary.csv',
    index=False,
    float_format='%.4f'
)

print(correlation_summary.to_string(index=False))