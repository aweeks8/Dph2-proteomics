#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 14:17:50 2026

@author: Amy
"""

#%% Import packages and set parameters

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

# global plotting parameters to avoid Illustrator editing issues
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file
source = Path('E20250729_fractionated_TMTquan_endBiotinNorm_noDur12noScale_GO.csv')

output_folder = source.parent #same as input file

# Sample groups and colors
sample_groups = ['Dph2-TurboID', 'TurboID']

sample_colors = ['#cf167c', '#7dcfd5'] #magenta and cyan

# Plot settings
figure_width = 3.5
figure_height = 3.5

y_min = 0
y_max = 120
y_tick_spacing = 20

violin_width = 0.7
violin_alpha = 0.6

box_width = 0.15
line_width = 0.75

axis_label_size = 10
tick_label_size = 9

#%% Load protein CV data

def clean_column_name(column):
    return ' '.join(str(column).split())


cv_columns = [
    'Abundances (Grouped) CV [%]: ' + sample_group
    for sample_group in sample_groups
]

protein_data = pd.read_csv(
    source,
    encoding='utf-8-sig',
    usecols=lambda column: clean_column_name(column) in cv_columns
)

protein_data.columns = [
    clean_column_name(column)
    for column in protein_data.columns
]

for column in cv_columns:

    protein_data[column] = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    )

print('Total protein entries:', len(protein_data))


#%% Prepare CV distributions and calculate summary statistics

cv_distributions = []
summary_results = []

for sample_group in sample_groups:

    column = 'Abundances (Grouped) CV [%]: ' + sample_group

    cv_values = protein_data[column].values

    # Keep finite, nonnegative CV values
    cv_values = cv_values[
        np.isfinite(cv_values) &
        (cv_values >= 0)
    ]

    cv_distributions.append(cv_values)

    # Calculate summary statistics
    summary_results.append({
        'Sample group': sample_group,
        'Number of proteins': len(cv_values),
        'Mean CV (%)': np.mean(cv_values),
        'Median CV (%)': np.median(cv_values),
        'CV < 10% (%)': 100 * np.mean(cv_values < 10),
        'CV < 15% (%)': 100 * np.mean(cv_values < 15),
        'CV < 20% (%)': 100 * np.mean(cv_values < 20)
    })

    print(sample_group)
    print('Number of proteins:', len(cv_values))
    print('Maximum CV:', np.max(cv_values))


#%% Make violin plots with boxplots

fig, ax = plt.subplots(
    figsize=(figure_width, figure_height)
)

positions = np.arange(1, len(sample_groups) + 1)

# Violin plots
violin_parts = ax.violinplot(
    cv_distributions,
    positions=positions,
    widths=violin_width,
    showmeans=False,
    showmedians=False,
    showextrema=False
)

# Format individual violins
for violin, color in zip(
        violin_parts['bodies'], sample_colors):

    violin.set_facecolor(color)
    violin.set_edgecolor('black')
    violin.set_linewidth(line_width)
    violin.set_alpha(violin_alpha)


# Embedded boxplots
ax.boxplot(
    cv_distributions,
    positions=positions,
    widths=box_width,
    patch_artist=True,
    showfliers=False,
    whis=1.5,

    boxprops=dict(
        facecolor='white',
        edgecolor='black',
        linewidth=line_width
    ),

    medianprops=dict(
        color='black',
        linewidth=line_width
    ),

    whiskerprops=dict(
        color='black',
        linewidth=line_width
    ),

    capprops=dict(
        color='black',
        linewidth=line_width
    )
)

# Axis limits
ax.set_xlim(0.5, len(sample_groups) + 0.5)
ax.set_ylim(y_min, y_max)

# Axis ticks
ax.set_xticks(positions)
ax.set_xticklabels(sample_groups)

ax.set_yticks(
    np.arange(y_min, y_max + 1, y_tick_spacing)
)

ax.tick_params(
    axis='both',
    labelsize=tick_label_size,
    direction='out'
)

# Axis label
ax.set_ylabel(
    'Coefficient of variation (%)',
    fontsize=axis_label_size
)

# Remove top and right spines
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

fig.tight_layout()

# Save figures
fig.savefig(
    output_folder / 'TurboID_protein_CV_distributions.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder / 'TurboID_protein_CV_distributions.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()


#%% Export summary statistics

cv_summary = pd.DataFrame(summary_results)

# Transpose so sample groups are columns
cv_summary = cv_summary.set_index('Sample group').T

cv_summary.to_csv(
    output_folder / 'TurboID_CV_summary_statistics.csv',
    float_format='%.2f',
    encoding='utf-8-sig'
)

print(cv_summary.round(2))