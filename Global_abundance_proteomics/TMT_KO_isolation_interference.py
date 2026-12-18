#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  9 16:17:31 2026

@author: Amy
"""

#%% Import packages

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


#%% File locations and plotting parameters

source = Path('E20231205-_PSMs.xlsx')
output_folder = source.parent #same folder as input file

# Figure size in inches

figure_width = 4.5
figure_height = 3

# Font sizes

axis_label_font_size = 9
tick_font_size = 8
annotation_font_size = 8

# Histogram parameters

bin_width = 5
x_min = 0
x_max = 100
x_tick_spacing = 20

bar_color = 'black'
bar_width = 0.85

line_width = 0.65

# Global formatting parameters

plt.rcParams['svg.fonttype'] = 'none' #keep text editable in Illustrator
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['axes.linewidth'] = line_width


#%% Load PSM data

psm_data = pd.read_excel(
    source,
    sheet_name='PSMs'
)


#%% Extract isolation interference values

isolation_interference = pd.to_numeric(
    psm_data['Isolation Interference [%]'],
    errors='coerce'
).values.astype(float)

# Remove missing and nonfinite values
# Keep values of zero

isolation_interference = isolation_interference[
    np.isfinite(isolation_interference)
]


#%% Calculate summary stats

number_of_psms = len(isolation_interference)

mean_interference = np.mean(isolation_interference)

median_interference = np.median(isolation_interference)

sd_interference = np.std(
    isolation_interference,
    ddof=1
)

percent_zero = 100 * np.mean(
    isolation_interference == 0
)

# Store summary statistics in a dictionary

summary_statistics = {
    'Number of PSMs': number_of_psms,
    'Mean interference (%)': mean_interference,
    'Median interference (%)': median_interference,
    'SD (%)': sd_interference,
    'PSMs with 0% interference (%)': percent_zero
}

# Calculate percentages below interference thresholds

thresholds = [10, 20, 30]

for threshold in thresholds:

    percent_below_threshold = 100 * np.mean(
        isolation_interference < threshold
    )

    summary_statistics[
        'PSMs with interference < {}% (%)'.format(
            threshold
        )
    ] = percent_below_threshold


#%% Export summary statistics


summary_table = pd.DataFrame(
    list(summary_statistics.items()),
    columns=['Statistic', 'Value']
)

summary_table['Value'] = summary_table['Value'].round(2)

print(summary_table.to_string(index=False))

summary_table.to_csv(
    output_folder / 'isolation_interference_summary.csv',
    index=False
)


#%% Define histogram bins

bin_edges = np.arange(
    x_min,
    x_max + bin_width,
    bin_width
)


#%% Create histogram

fig, ax = plt.subplots(
    figsize=(figure_width, figure_height)
)

ax.hist(
    isolation_interference,
    bins=bin_edges,
    color=bar_color,
    rwidth=bar_width,
    linewidth=0
)


#%% Indicate median isolation interference

ax.axvline(
    median_interference,
    color='gray',
    linestyle='--',
    linewidth=1,
    label='Median = {:.2f}%'.format(
        median_interference
    )
)

ax.legend(
    loc='upper right',
    fontsize=annotation_font_size,
    frameon=False
)


#%% Format axes

ax.set_xlim(x_min, x_max)
ax.set_ylim(bottom=0)

ax.set_xticks(
    np.arange(
        x_min,
        x_max + 1,
        x_tick_spacing
    )
)

ax.set_xlabel(
    'Isolation interference (%)',
    fontsize=axis_label_font_size,
    labelpad=3
)

ax.set_ylabel(
    'Number of PSMs',
    fontsize=axis_label_font_size,
    labelpad=3
)

ax.tick_params(
    labelsize=tick_font_size,
    length=3,
    width=line_width,
    pad=3
)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)


#%% Adjust figure spacing

fig.subplots_adjust(
    left=0.20,
    right=0.97,
    bottom=0.17,
    top=0.96
)


#%% Save figure

fig.savefig(
    output_folder / 'isolation_interference.svg'
)

fig.savefig(
    output_folder / 'isolation_interference.png',
    dpi=300
)

plt.show()