#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  9 15:38:42 2026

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

# Figure dimensions in inches

figure_width = 5
figure_height = 7

# Font sizes

axis_label_font_size = 9
tick_font_size = 8
title_font_size = 10

# Histogram parameters

bin_width = 5
x_min = 25
x_max = 190
x_tick_spacing = 20

y_min = 0
y_max = 1500
y_tick_spacing = 500

bar_color = 'black'
bar_width = 0.85

# Global plotting parameters

plt.rcParams['svg.fonttype'] = 'none' #keeps text editable in Illustrator
plt.rcParams['pdf.fonttype'] = 42     #embeds fonts if making pdf
plt.rcParams['font.family'] = 'Arial' #changes from Deja Vu Sans
plt.rcParams['axes.linewidth'] = 0.65


#%% Load protein abundance data

protein_data = pd.read_excel(
    source,
    sheet_name='Proteins'
)


#%% Column headers and genotype labels

column_headers = [
    'Abundances (Grouped): Dph2-KO',
    'Abundances (Grouped): Dph3-KO',
    'Abundances (Grouped): WT'
]

genotype_labels = [
    'dph2Δ',
    'dph3Δ',
    'WT'
]


#%% Define histogram bins

# Use the same bin boundaries for all three genotypes

bin_edges = np.arange(
    x_min,
    x_max + bin_width,
    bin_width
)


#%% Set up figure

fig, axes = plt.subplots(
    3, 1,
    figsize=(figure_width, figure_height)
)


#%% Generate histograms

for i in range(len(column_headers)):

    ax = axes[i]

    # Extract protein abundances for this genotype

    abundances = pd.to_numeric(
        protein_data[column_headers[i]],
        errors='coerce'
    )

    # Remove missing values

    abundances = abundances.dropna()

    # Print summary statistics 

    print(genotype_labels[i])
    print('Number of proteins:', len(abundances))
    print('Minimum abundance:', abundances.min())
    print('Maximum abundance:', abundances.max())
    print('Mean abundance:', abundances.mean())
    print()

    # Plot histogram

    ax.hist(
        abundances,
        bins=bin_edges,
        color=bar_color,
        rwidth=bar_width,
        linewidth=0
    )

    # Set identical axis limits for all panels

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)

    # Set tick positions

    ax.set_xticks(
        np.arange(40, x_max + 1, x_tick_spacing)
    )

    ax.set_yticks(
        np.arange(y_min, y_max + 1, y_tick_spacing)
    )

    # Add axis labels

    ax.set_xlabel(
        'Grouped protein abundance',
        fontsize=axis_label_font_size,
        labelpad=3
    )

    ax.set_ylabel(
        'Number of proteins',
        fontsize=axis_label_font_size,
        labelpad=3
    )

    # Add genotype heading

    ax.set_title(
        genotype_labels[i],
        fontsize=title_font_size,
        fontstyle='italic' if i < 2 else 'normal',
        pad=6
    )

    # Format tick labels

    ax.tick_params(
        labelsize=tick_font_size,
        length=3,
        width=0.65,
        pad=3
    )

    # Remove top and right borders

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


#%% Adjust spacing between panels

fig.subplots_adjust(
    left=0.16,
    right=0.97,
    bottom=0.08,
    top=0.96,
    hspace=0.65
)


#%% Save figure

fig.savefig(
    output_folder / 'protein_abundance_histograms.svg'
)

fig.savefig(
    output_folder / 'protein_abundance_histograms.png',
    dpi=300
)

plt.show()