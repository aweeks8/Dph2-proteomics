#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 14:42:31 2026

@author: Amy
"""

#%% Import packages and set parameters

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

#Global plotting parameters
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file--this is the output of TPP package normalization
source = Path('Dph2KO_lysate_fractionated_TPP_revisedNorm_20260813.xlsx')

output_folder = source.parent #same as input file
sheet_name = 'Results'

# TMT channels
tmt_channels = [
    '126', '127N', '127C',
    '128N', '128C', '129N',
    '129C', '130N', '130C',
    '131N', '131C'
]

# Temperatures corresponding to the TMT channels
temperatures = [
    37, 40.5, 43, 46.2, 49.8, 52,
    53.9, 55.5, 58.1, 61.2, 64.9
]

sample_groups = ['WT', 'Dph2KO']
replicates = ['A', 'B', 'C', 'D']

# Use only proteins quantified across all eight plexes?
complete_proteins_only = False

# Plot settings
figure_width = 5
figure_height = 5.5

y_min = 0
y_max = 1.1
y_tick_spacing = 0.2

# Replicate colors
replicate_colors = [
    '#000000',
    '#CF167C',
    '#00A6B5',
    '#8064A2'
]

line_width = 1.25
line_alpha = 1.0

marker_size = 5
markers = ['o', 's', '^', 'D']

axis_label_size = 10
tick_label_size = 10
title_size = 10
legend_font_size = 10


#%% Load normalized relative protein abundances

abundance_columns = []

for sample_group in sample_groups:

    for replicate in replicates:

        for channel in tmt_channels:

            column = (
                'norm_rel_fc_TMT{}_{}_{}'
                .format(channel, sample_group, replicate)
            )

            abundance_columns.append(column)


protein_data = pd.read_excel(
    source,
    sheet_name=sheet_name,
    usecols=['Protein_ID'] + abundance_columns
)

# Convert abundance values to numeric
for column in abundance_columns:

    protein_data[column] = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    )

# Replace infinite values with NaN
protein_data[abundance_columns] = (
    protein_data[abundance_columns]
    .replace([np.inf, -np.inf], np.nan)
)

print('Total protein records:', len(protein_data))

complete_proteins = protein_data[
    abundance_columns
].notna().all(axis=1)

print(
    'Proteins quantified across all eight plexes:',
    complete_proteins.sum()
)


#%% Calculate median relative abundances

if complete_proteins_only:

    analysis_data = protein_data.loc[
        complete_proteins
    ].copy()

else:

    analysis_data = protein_data.copy()


median_profiles = {}
protein_counts = {}

for sample_group in sample_groups:

    for replicate in replicates:

        replicate_name = '{}_{}'.format(
            sample_group, replicate
        )

        columns = [
            'norm_rel_fc_TMT{}_{}_{}'
            .format(channel, sample_group, replicate)
            for channel in tmt_channels
        ]

        # Median abundance at each temperature
        median_profiles[replicate_name] = (
            analysis_data[columns]
            .median(axis=0)
            .values
        )

        # Number of quantified proteins at each temperature
        protein_counts[replicate_name] = (
            analysis_data[columns]
            .count(axis=0)
            .values
        )


median_summary = pd.DataFrame(
    median_profiles,
    index=tmt_channels
)

count_summary = pd.DataFrame(
    protein_counts,
    index=tmt_channels
)

median_summary.index.name = 'TMT channel'
count_summary.index.name = 'TMT channel'

print('\nMedian normalized relative abundances:')
print(median_summary.round(3))

print('\nNumber of quantified proteins:')
print(count_summary)

median_summary.to_csv(
    output_folder / 'TPP_global_melting_profiles.csv',
    float_format='%.4f'
)

count_summary.to_csv(
    output_folder / 'TPP_protein_counts_by_temperature.csv'
)


#%% Generate global melting profile plots

# Determine x-axis values
if temperatures is None:

    x_values = np.arange(len(tmt_channels))
    x_axis_label = 'TMT channel'

else:

    if len(temperatures) != len(tmt_channels):

        raise ValueError(
            'Enter one temperature for each TMT channel.'
        )

    x_values = np.array(temperatures)
    x_axis_label = 'Temperature (°C)'


fig, axes = plt.subplots(
    2, 1,
    figsize=(figure_width, figure_height),
    sharex=True
)

for ax, sample_group in zip(axes, sample_groups):

    for i, replicate in enumerate(replicates):

        replicate_name = '{}_{}'.format(
            sample_group, replicate
        )

        median_abundances = median_profiles[
            replicate_name
        ]

        ax.plot(
            x_values,
            median_abundances,
            color=replicate_colors[i],
            linewidth=line_width,
            alpha=line_alpha,
            marker=markers[i],
            markersize=marker_size,
            label='Replicate {}'.format(i + 1)
        )

    # Axis limits
    ax.set_ylim(y_min, y_max)

    ax.set_xlim(
        min(x_values),
        max(x_values)
    )

    ax.set_yticks(
        np.arange(
            y_min,
            y_max + 0.001,
            y_tick_spacing
        )
    )

    # Axis labels
    ax.set_ylabel(
        'Median relative protein abundance',
        fontsize=axis_label_size
    )

    # Panel titles
    if sample_group == 'WT':

        ax.set_title(
            'WT',
            fontsize=title_size
        )

    else:

        ax.set_title(
            'dph2Δ',
            fontsize=title_size,
            fontstyle='italic'
        )

    # Legend
    ax.legend(
        loc='upper right',
        frameon=False,
        fontsize=legend_font_size
    )

    # Tick formatting
    ax.tick_params(
        axis='both',
        labelsize=tick_label_size,
        direction='out'
    )

    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


# Format x-axis for both panels

for ax in axes:

    ax.set_xlabel(
        'Temperature (°C)',
        fontsize=axis_label_size
    )

    ax.set_xticks(np.arange(35, 66, 5))
    ax.set_xlim(35, 66)

    ax.tick_params(axis='x', labelbottom=True)

fig.tight_layout()

# Save editable SVG and PNG
fig.savefig(
    output_folder / 'TPP_global_melting_profiles.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder / 'TPP_global_melting_profiles.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()