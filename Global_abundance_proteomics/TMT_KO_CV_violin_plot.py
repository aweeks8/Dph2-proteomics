#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  9 15:53:53 2026

@author: Amy
"""

#%% Import packages

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


#%% File locations and plotting parameters

source = Path('E20231205-individualChannels.xlsx')
output_folder = source.parent #same directory as input file

# Figure size in inches

figure_width = 3.5
figure_height = 3.5

# Font sizes

axis_label_font_size = 9
tick_font_size = 9

# Genotype colors

colors = [
    '#cf167c',  # dph2 deletion
    '#7dcfd5',  # dph3 deletion
    '#d1d3d4'   # WT
]

# Violin and box plot formatting

violin_width = 0.7
violin_alpha = 0.6
box_width = 0.15
line_width = 0.65

# Global formatting parameters

plt.rcParams['svg.fonttype'] = 'none' #keeps text editable in Illustrator
plt.rcParams['pdf.fonttype'] = 42     #embeds fonts if making pdf
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['axes.linewidth'] = line_width


#%% Load protein abundance data

protein_data = pd.read_excel(
    source,
    sheet_name='Proteins'
)


#%% Column headers and genotype labels

column_headers = [
    'Abundances (Grouped) CV [%]: Dph2-KO',
    'Abundances (Grouped) CV [%]: Dph3-KO',
    'Abundances (Grouped) CV [%]: WT'
]

genotype_labels = [
    'dph2Δ',
    'dph3Δ',
    'WT'
]


#%% Extract CV values

# Make a list containing the CV values for each genotype

cv_data = []

for column in column_headers:

    # Convert abundance CVs to numeric values

    cv_values = pd.to_numeric(
        protein_data[column],
        errors='coerce'
    ).values.astype(float)

    # Remove missing and nonfinite values

    cv_values = cv_values[np.isfinite(cv_values)]

    # Add the CV values to the list

    cv_data.append(cv_values)


#%% Calculate summary statistics

# Define CV thresholds of interest

cv_thresholds = [10, 15, 20]

# Make a list to store summary statistics

summary_statistics = []

for i in range(len(genotype_labels)):

    cv_values = cv_data[i]

    number_of_proteins = len(cv_values)

    mean_cv = np.mean(cv_values)
    median_cv = np.median(cv_values)

    lower_quartile = np.percentile(cv_values, 25)
    upper_quartile = np.percentile(cv_values, 75)

    # Store summary statistics for this genotype

    statistics = {
        'Genotype': genotype_labels[i],
        'Number of proteins': number_of_proteins,
        'Mean CV (%)': mean_cv,
        'Median CV (%)': median_cv,
        '25th percentile (%)': lower_quartile,
        '75th percentile (%)': upper_quartile,
        'IQR (%)': upper_quartile - lower_quartile
    }

    # Calculate the percentage of proteins below each CV threshold

    for threshold in cv_thresholds:

        number_below_threshold = np.sum(
            cv_values < threshold
        )

        percent_below_threshold = (
            100 * number_below_threshold /
            number_of_proteins
        )

        statistics['CV < {}% (% of proteins)'.format(
            threshold
        )] = percent_below_threshold

    summary_statistics.append(statistics)


# Convert summary statistics to a pandas dataframe

cv_summary = pd.DataFrame(summary_statistics)

# Print summary stats

print(cv_summary.round(2).to_string(index=False))

# Save summary stats to a CSV file

cv_summary.to_csv(
    output_folder / 'protein_cv_summary.csv',
    index=False
)


#%% Create violin plot

fig, ax = plt.subplots(
    figsize=(figure_width, figure_height)
)

positions = [1, 2, 3]

violins = ax.violinplot(
    cv_data,
    positions=positions,
    widths=violin_width,
    showmeans=False,
    showmedians=False,
    showextrema=False
)


#%% Format individual violins

for i in range(len(violins['bodies'])):

    violin = violins['bodies'][i]

    violin.set_facecolor(colors[i])
    violin.set_edgecolor('black')
    violin.set_alpha(violin_alpha)
    violin.set_linewidth(line_width)


#%% Add box plots

# Boxes indicate the interquartile range
# Center lines indicate the median
# Whiskers extend to the most extreme values within 1.5 times the IQR

ax.boxplot(
    cv_data,
    positions=positions,
    widths=box_width,
    whis=1.5,
    showfliers=False,
    patch_artist=True,
    boxprops={
        'facecolor': 'white',
        'edgecolor': 'black',
        'linewidth': line_width
    },
    medianprops={
        'color': 'black',
        'linewidth': 1
    },
    whiskerprops={
        'color': 'black',
        'linewidth': line_width
    },
    capprops={
        'color': 'black',
        'linewidth': line_width
    }
)


#%% Format axes

ax.set_xlim(0.5, 3.5)
ax.set_ylim(bottom=0)

ax.set_ylabel(
    'Coefficient of variation (%)',
    fontsize=axis_label_font_size,
    labelpad=4
)

ax.set_xticks(positions)

ax.set_xticklabels(
    genotype_labels,
    fontsize=axis_label_font_size
)

# Italicize deletion strain labels

for i, label in enumerate(ax.get_xticklabels()):

    if i < 2:
        label.set_fontstyle('italic')

ax.tick_params(
    axis='y',
    labelsize=tick_font_size,
    length=3,
    width=line_width
)

ax.tick_params(
    axis='x',
    length=0,
    pad=5
)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)


#%% Adjust figure spacing

fig.subplots_adjust(
    left=0.22,
    right=0.97,
    bottom=0.13,
    top=0.97
)


#%% Save figure

fig.savefig(
    output_folder / 'protein_cv_violin.svg'
)

fig.savefig(
    output_folder / 'protein_cv_violin.png',
    dpi=300
)

plt.show()