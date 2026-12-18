#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec  3 23:24:34 2026

@author: Amy
"""


#%% Import packages

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, LogFormatterMathtext, NullLocator
from scipy.stats import pearsonr


#%% File locations and plotting parameters

source = Path('E20231205-individualChannels.xlsx')
output_folder = source.parent #same folder as input file

font_size = 8
tick_font_size = 7
correlation_font_size = 8
axis_label_font_size = 7

point_size = 0.65
point_alpha = 0.65

axis_limits = (1, 1e6)
plot_size = 2.0  # inches per grid cell

# Set global plotting parameters

plt.rcParams['svg.fonttype'] = 'none' #keeps text Illustrator-editable
plt.rcParams['pdf.fonttype'] = 42     #embeds truetype fonts
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = font_size
plt.rcParams['axes.linewidth'] = 0.65


#%% Read normalized abundance data

protein_data = pd.read_excel(source, sheet_name='Proteins')


#%% TMT channels for each genotype


replicate_channels = {
    'Dph2-KO': ['126', '127N', '127C', '128N'],
    'Dph3-KO': ['128C', '129N', '129C', '130N'],
    'WT': ['130C', '131N', '131C']
}

# Names to use when saving the figures

figure_names = {
    'Dph2-KO': 'dph2',
    'Dph3-KO': 'dph3',
    'WT': 'WT'
}

# Genotype labels for plotting

genotype_labels = {
    'Dph2-KO': 'dph2∆',
    'Dph3-KO': 'dph3∆',
    'WT': 'WT'
}

#%% Generate pairwise replicate comparisons

for genotype, channels in replicate_channels.items():

    # Four replicates require a 3 x 3 grid.
    # Three replicates require a 2 x 2 grid.

    grid_size = len(channels) - 1

    fig, axes = plt.subplots(
        grid_size,
        grid_size,
        figsize=(plot_size * grid_size,
                 plot_size * grid_size)
    )

    # Each row corresponds to one x-axis replicate.
    # Each column corresponds to one y-axis replicate.

    for row in range(grid_size):

        for column in range(grid_size):

            ax = axes[row, column]

            # Remove plots below the diagonal.

            if column < row:
                ax.axis('off')
                continue

            # Identify the two channels being compared.

            x_channel = channels[row]
            y_channel = channels[column + 1]

            # Construct the corresponding Excel column headers.

            x_header = (
                'Abundances (Normalized): F13: {}, Sample, {}'
                .format(x_channel, genotype)
            )

            y_header = (
                'Abundances (Normalized): F13: {}, Sample, {}'
                .format(y_channel, genotype)
            )

            # Extract normalized protein abundances.

            x = pd.to_numeric(
                protein_data[x_header],
                errors='coerce'
            ).values.astype(float)

            y = pd.to_numeric(
                protein_data[y_header],
                errors='coerce'
            ).values.astype(float)

            # Remove proteins with missing abundance values
            # in either channel.

            finite = np.isfinite(x) & np.isfinite(y)

            x = x[finite]
            y = y[finite]

            # Remove nonpositive values for logarithmic axes.

            positive = (x > 0) & (y > 0)

            x = x[positive]
            y = y[positive]

            # Calculate Pearson correlation using
            # untransformed normalized abundances.

            r, p_value = pearsonr(x, y)

            print(
                '{}: {} vs {}: n = {}, r = {:.4f}'.format(
                    genotype,
                    x_channel,
                    y_channel,
                    len(x),
                    r
                )
            )

            # Generate scatterplot.

            ax.scatter(
                x,
                y,
                s=point_size,
                color='black',
                alpha=point_alpha,
                linewidths=0
            )

            # Set logarithmic axes and axis limits.

            ax.set_xscale('log')
            ax.set_yscale('log')

            ax.set_xlim(axis_limits)
            ax.set_ylim(axis_limits)

            # Make plotting area square.

            ax.set_aspect('equal', adjustable='box')

            # Label axes with TMT channel numbers.

            # Construct axis labels with genotype,
            # biological replicate number, and TMT channel.
            
            x_replicate = row + 1
            y_replicate = column + 2
            
            x_label = '{} rep {} ({})'.format(
                genotype_labels[genotype],
                x_replicate,
                x_channel
            )
            
            y_label = '{} rep {} ({})'.format(
                genotype_labels[genotype],
                y_replicate,
                y_channel
            )
            
            ax.set_xlabel(x_label, labelpad=2,
              fontsize=axis_label_font_size)

            ax.set_ylabel(y_label, labelpad=2,
              fontsize=axis_label_font_size)

            # Format axis ticks to display powers of ten.

            for axis in [ax.xaxis, ax.yaxis]:

                axis.set_major_locator(
                    LogLocator(base=10, numticks=7)
                )

                axis.set_major_formatter(
                    LogFormatterMathtext()
                )

                axis.set_minor_locator(
                    NullLocator()
                )

            ax.tick_params(
                labelsize=tick_font_size,
                length=2.5,
                pad=2
            )

            # Remove top and right borders.

            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)

            # Display Pearson correlation coefficient.

            ax.text(
                0.96,
                0.055,
                r'$r$ = {:.4f}'.format(r),
                transform=ax.transAxes,
                ha='right',
                va='bottom',
                fontsize=correlation_font_size
            )

    # Adjust spacing between subplots.

    fig.subplots_adjust(
        left=0.13,
        right=0.97,
        bottom=0.12,
        top=0.97,
        wspace=0.55,
        hspace=0.45
    )

    # Save each genotype as a separate figure.

    output_name = 'replicate_qc_' + figure_names[genotype]

    fig.savefig(
        output_folder / (output_name + '.svg')
    )

    fig.savefig(
        output_folder / (output_name + '.png'),
        dpi=200
    )

plt.show()