#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 22:03:37 2026

@author: Amy
"""

#%% Import packages and set parameters

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file
source = Path('E20250709-LFQ_endBiotinNorm-(4)_noEV-(1)_GO.csv')
output_folder = source.parent

sample_groups = ['Dph2-TurboID', 'TurboID']

sample_colors = ['#CF167C', '#00DDE0']

# Plot settings
figure_width = 3.5
figure_height = 3.5

y_min = 0
y_max = 200
y_tick_spacing = 40

violin_width = 0.7
violin_alpha = 0.6

box_width = 0.15
line_width = 0.75

axis_label_size = 10
tick_label_size = 9


#%% Load protein-level CVs

def clean_column_name(column):
    return ' '.join(str(column).split())


cv_columns = [
    'Abundances (Grouped) CV [%]: {}'.format(sample_group)
    for sample_group in sample_groups
]

protein_data = pd.read_csv(
    source,
    encoding='utf-8-sig',
    usecols=lambda column: clean_column_name(column)
    in cv_columns
)

protein_data.columns = [
    clean_column_name(column)
    for column in protein_data.columns
]

cv_data = {}

for sample_group in sample_groups:

    column = 'Abundances (Grouped) CV [%]: {}'.format(
        sample_group
    )

    cv_values = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    ).values

    # Exclude missing, nonfinite, and negative values
    valid = np.isfinite(cv_values) & (cv_values >= 0)

    cv_data[sample_group] = cv_values[valid]

    print(sample_group)
    print('Number of proteins:', len(cv_data[sample_group]))
    print('Maximum CV:', np.max(cv_data[sample_group]))


#%% Calculate summary statistics

summary_statistics = {}

for sample_group in sample_groups:

    cv_values = cv_data[sample_group]

    summary_statistics[sample_group] = {
        'Number of proteins': len(cv_values),
        'Mean CV (%)': np.mean(cv_values),
        'Median CV (%)': np.median(cv_values),
        'CV < 10% (%)': 100 * np.mean(cv_values < 10),
        'CV < 15% (%)': 100 * np.mean(cv_values < 15),
        'CV < 20% (%)': 100 * np.mean(cv_values < 20)
    }

cv_summary = pd.DataFrame(summary_statistics)

print(cv_summary.round(2))

cv_summary.to_csv(
    output_folder / 'TurboID_LFQ_CV_summary_statistics.csv',
    float_format='%.2f'
)


#%% Generate violin plots with embedded boxplots

fig, ax = plt.subplots(
    figsize=(figure_width, figure_height)
)

positions = np.arange(1, len(sample_groups) + 1)

plot_data = [
    cv_data[sample_group]
    for sample_group in sample_groups
]

# Violin plots
violins = ax.violinplot(
    plot_data,
    positions=positions,
    widths=violin_width,
    showmeans=False,
    showmedians=False,
    showextrema=False
)

# Format violin bodies 
for body, color in zip(
        violins['bodies'], sample_colors):

    body.set_facecolor(color)
    body.set_edgecolor('black')
    body.set_linewidth(line_width)
    body.set_alpha(violin_alpha)

# Overlay boxplots
ax.boxplot(
    plot_data,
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

# Axis limits and labels
ax.set_xlim(0.4, len(sample_groups) + 0.6)
ax.set_ylim(y_min, y_max)

ax.set_xticks(positions)
ax.set_xticklabels(sample_groups)

ax.set_yticks(
    np.arange(y_min, y_max + 1, y_tick_spacing)
)

ax.set_ylabel(
    'Coefficient of variation (%)',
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
    output_folder / 'TurboID_LFQ_protein_CV_distributions.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder / 'TurboID_LFQ_protein_CV_distributions.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()