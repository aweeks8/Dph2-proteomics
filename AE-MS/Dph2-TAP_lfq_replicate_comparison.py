#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 10 11:22:35 2026

@author: Amy
"""

#%% Import packages

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import (
    LogLocator, LogFormatterMathtext, NullLocator
)
from scipy.stats import pearsonr


#%% File locations

source = Path('E20250902-LFQ_noYpt31-(1)_proteins_repAbundances.xlsx')

output_folder = Path('LFQ_replicate_comparisons')
output_folder.mkdir(exist_ok=True)

sheet_name = 'Proteins'


#%% Define experimental groups and replicates

sample_groups = {

    'BY4741': ['F2', 'F7', 'F12'],

    'DPH2-TAP': ['F5', 'F10', 'F15'],

    'GAL83-TAP': ['F4', 'F9', 'F14'],

    'XKS1-TAP': ['F3', 'F8', 'F13']

}


#%% Plotting parameters

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
#plt.rcParams['pdf.fonttype'] = 42

figure_width = 4.5
figure_height = 4.5

point_size = 0.65
point_alpha = 0.65
point_color = 'black'

axis_label_size = 9
tick_label_size = 8
correlation_label_size = 9

abundance_limits = None #None determines automatically from all 4 groups; can set manually

# Include number of paired proteins on each plot

show_protein_count = False 

# PNG resolution

dpi = 600


#%% Read protein abundance data

def clean_column_name(column_name):

    return ' '.join(str(column_name).split())


# Construct list of required abundance columns

abundance_columns = []

for sample_name, fractions in sample_groups.items():

    for fraction in fractions:

        column_name = (
            'Abundance: {}: Sample, {}'.format(
                fraction, sample_name
            )
        )

        abundance_columns.append(column_name)


# Import only the required abundance columns

protein_data = pd.read_excel(
    source,
    sheet_name=sheet_name,
    usecols=lambda column: (
        clean_column_name(column) in abundance_columns
    )
)

protein_data.columns = [
    clean_column_name(column)
    for column in protein_data.columns
]


# Check that all expected columns were imported

missing_columns = [
    column for column in abundance_columns
    if column not in protein_data.columns
]

if len(missing_columns) > 0:

    raise ValueError(
        'Missing abundance columns:\n' +
        '\n'.join(missing_columns)
    )


# Convert abundance values to numeric values

protein_data = protein_data.apply(
    pd.to_numeric,
    errors='coerce'
)

print('Number of protein entries:', len(protein_data))


#%% Determine axis limits

if abundance_limits is None:

    all_abundances = protein_data.values.flatten()

    positive_abundances = all_abundances[
        np.isfinite(all_abundances) &
        (all_abundances > 0)
    ]

    if len(positive_abundances) == 0:

        raise ValueError('No positive abundance values found.')

    lower_limit = 10.0 ** np.floor(
        np.log10(positive_abundances.min())
    )

    upper_limit = 10.0 ** np.ceil(
        np.log10(positive_abundances.max())
    )

    abundance_limits = (lower_limit, upper_limit)

print('Abundance axis limits:', abundance_limits)


#%% Generate replicate comparison plots

correlation_results = []

for sample_name, fractions in sample_groups.items():

    # Construct abundance column names for this group

    sample_columns = [
        'Abundance: {}: Sample, {}'.format(
            fraction, sample_name
        )
        for fraction in fractions
    ]

    number_replicates = len(fractions)

    number_panels = number_replicates - 1

    # Create upper-triangular subplot arrangement

    fig, axes = plt.subplots(
        number_panels,
        number_panels,
        figsize=(figure_width, figure_height),
        squeeze=False
    )

    # Hide all axes initially

    for ax in axes.flatten():

        ax.set_visible(False)


    # Generate all pairwise replicate comparisons

    for first_rep in range(number_replicates - 1):

        for second_rep in range(
            first_rep + 1,
            number_replicates
        ):

            ax = axes[first_rep, second_rep - 1]

            ax.set_visible(True)

            x_column = sample_columns[first_rep]
            y_column = sample_columns[second_rep]

            x_abundance = protein_data[x_column].values
            y_abundance = protein_data[y_column].values

            # Keep proteins with positive, finite abundance values in both replicates.

            valid_proteins = (
                np.isfinite(x_abundance) &
                np.isfinite(y_abundance) &
                (x_abundance > 0) &
                (y_abundance > 0)
            )

            x = x_abundance[valid_proteins]
            y = y_abundance[valid_proteins]

            number_proteins = len(x)

            # Calculate Pearson correlation using untransformed protein abundances

            if (
                number_proteins >= 2 and
                np.std(x) > 0 and
                np.std(y) > 0
            ):

                correlation, p_value = pearsonr(x, y)

            else:

                correlation = np.nan

            # Store correlation results

            correlation_results.append({

                'Sample': sample_name,

                'Replicate 1': first_rep + 1,

                'Replicate 2': second_rep + 1,

                'Fraction 1': fractions[first_rep],

                'Fraction 2': fractions[second_rep],

                'Number of paired proteins': number_proteins,

                'Pearson r': correlation

            })


            # Plot protein abundances

            ax.scatter(
                x,
                y,
                s=point_size,
                alpha=point_alpha,
                color=point_color,
                edgecolors='none'
            )

            ax.set_xscale('log')
            ax.set_yscale('log')

            ax.set_xlim(abundance_limits)
            ax.set_ylim(abundance_limits)

            ax.set_aspect('equal', adjustable='box')


            # Axis labels

            ax.set_xlabel(
                '{} rep {} ({})'.format(
                    sample_name,
                    first_rep + 1,
                    fractions[first_rep]
                ),
                fontsize=axis_label_size
            )

            ax.set_ylabel(
                '{} rep {} ({})'.format(
                    sample_name,
                    second_rep + 1,
                    fractions[second_rep]
                ),
                fontsize=axis_label_size
            )


            # Format logarithmic axis ticks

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

            ax.tick_params(
                axis='both',
                labelsize=tick_label_size
            )


            # Add Pearson correlation coefficient

            correlation_text = (
                '$r$ = {:.4f}'.format(correlation)
            )

            if show_protein_count:

                correlation_text += (
                    '\n$n$ = {:,}'.format(number_proteins)
                )

            ax.text(
                0.95,
                0.05,
                correlation_text,
                transform=ax.transAxes,
                ha='right',
                va='bottom',
                fontsize=correlation_label_size
            )


            # Remove top and right spines

            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)


    # Adjust subplot spacing

    fig.subplots_adjust(
        left=0.15,
        right=0.97,
        bottom=0.12,
        top=0.97,
        wspace=0.45,
        hspace=0.45
    )


    # Save figure

    output_name = (
        sample_name + '_LFQ_replicate_comparisons'
    )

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


#%% Export correlation summary

correlation_summary = pd.DataFrame(
    correlation_results
)

print()
print(correlation_summary.to_string(index=False))

correlation_summary.to_csv(
    output_folder / 'LFQ_replicate_correlation_summary.csv',
    index=False,
    float_format='%.4f'
)