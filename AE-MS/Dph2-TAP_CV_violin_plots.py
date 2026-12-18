#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 10 12:23:22 2026

@author: Amy
"""

#%% Import packages

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


#%% File locations

source = Path(
    'E20250902-LFQ_noYpt31-(1)_proteins_repAbundances.xlsx'
)

output_folder = source.parent

output_name = 'LFQ_protein_CV_distributions'


#%% Define experimental groups

sample_groups = [
    'DPH2-TAP',
    'GAL83-TAP',
    'XKS1-TAP'
]

sample_labels = sample_groups.copy()

cv_columns = [
    'Abundances (Grouped) CV [%]: ' + group
    for group in sample_groups
]


#%% Plotting parameters

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

figure_width = 3.5
figure_height = 3.5

axis_label_size = 9
tick_label_size = 8

violin_width = 0.7
violin_alpha = 0.6
violin_linewidth = 0.8

box_width = 0.15
box_linewidth = 0.8

# Colors in the same order as sample_groups

violin_colors = [
    '#cf167c',  # DPH2-TAP
    '#7dcfd5',  # GAL83-TAP
    '#8064A2'   # XKS1-TAP
]

y_limits = (0, 160)
y_tick_spacing = 20

dpi = 600


#%% Read protein CV data

protein_data = pd.read_excel(
    source,
    sheet_name='Proteins',
    usecols=cv_columns
)

protein_data = protein_data.apply(
    pd.to_numeric,
    errors='coerce'
)

print('Total protein entries:', len(protein_data))


#%% Extract valid CV values

cv_data = {}

for sample_name, column_name in zip(
    sample_groups, cv_columns
):

    cv_values = protein_data[column_name].values

    # Exclude missing, infinite, and negative CV values
    # Keep CV values of zero

    valid_cv_values = cv_values[
        np.isfinite(cv_values) &
        (cv_values >= 0)
    ]

    cv_data[sample_name] = valid_cv_values

    print()
    print(sample_name)
    print('Number of proteins:', len(valid_cv_values))
    print('Maximum CV:', valid_cv_values.max())


#%% Calculate summary statistics

summary_statistics = {}

for sample_name in sample_groups:

    cv_values = cv_data[sample_name]

    summary_statistics[sample_name] = {

        'Number of proteins': len(cv_values),

        'Mean CV (%)': np.mean(cv_values),

        'Median CV (%)': np.median(cv_values),

        'Proteins with CV < 10% (%)':
            100 * np.mean(cv_values < 10),

        'Proteins with CV < 15% (%)':
            100 * np.mean(cv_values < 15),

        'Proteins with CV < 20% (%)':
            100 * np.mean(cv_values < 20)

    }

summary_table = pd.DataFrame(summary_statistics)

print()
print(summary_table.round(2))


#%% Export summary statistics

summary_table.to_csv(
    output_folder / 'LFQ_CV_summary_statistics.csv',
    index_label='Statistic',
    float_format='%.2f'
)


#%% Prepare data for plotting

plot_data = [
    cv_data[sample_name]
    for sample_name in sample_groups
]

positions = np.arange(1, len(sample_groups) + 1)


#%% Generate violin plots

fig, ax = plt.subplots(
    figsize=(figure_width, figure_height)
)

violin_parts = ax.violinplot(
    plot_data,
    positions=positions,
    widths=violin_width,
    showmeans=False,
    showmedians=False,
    showextrema=False
)


# Format individual violins.

for body, color in zip(
    violin_parts['bodies'],
    violin_colors
):

    body.set_facecolor(color)
    body.set_edgecolor('black')
    body.set_alpha(violin_alpha)
    body.set_linewidth(violin_linewidth)


#%% Overlay boxplots

# Boxes show the interquartile range
# Whiskers extend to 1.5 times the IQR

ax.boxplot(
    plot_data,
    positions=positions,
    widths=box_width,
    whis=1.5,
    showfliers=False,
    patch_artist=True,

    boxprops=dict(
        facecolor='white',
        edgecolor='black',
        linewidth=box_linewidth
    ),

    medianprops=dict(
        color='black',
        linewidth=box_linewidth
    ),

    whiskerprops=dict(
        color='black',
        linewidth=box_linewidth
    ),

    capprops=dict(
        color='black',
        linewidth=box_linewidth
    )
)


#%% Format axes

ax.set_xticks(positions)
ax.set_xticklabels(sample_labels)

ax.set_ylabel(
    'Coefficient of variation (%)',
    fontsize=axis_label_size
)

ax.set_xlim(0.5, len(sample_groups) + 0.5)

ax.set_ylim(y_limits)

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

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

fig.subplots_adjust(
    left=0.17,
    right=0.97,
    bottom=0.15,
    top=0.97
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