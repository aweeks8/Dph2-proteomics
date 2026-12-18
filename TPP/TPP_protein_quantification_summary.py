#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 18:42:00 2026

@author: Amy
"""

#%% Import packages and data

import numpy as np
import pandas as pd

from pathlib import Path

#For making Supplementary Table S8

output_folder = Path('.')

input_file = Path(
    'Dph2KO_lysate_fractionated_TPP_revisedNorm_20260813.xlsx'
)

sample_groups = ['WT', 'Dph2KO']

replicates = ['A', 'B', 'C', 'D']

channels = [
    '126',
    '127N', '127C',
    '128N', '128C',
    '129N', '129C',
    '130N', '130C',
    '131N', '131C'
]

# Generate list of normalized abundance columns

abundance_columns = []

for sample_group in sample_groups:
    for replicate in replicates:
        for channel in channels:

            column = 'norm_rel_fc_TMT{}_{}_{}'.format(
                channel, sample_group, replicate
            )

            abundance_columns.append(column)

# Import only the required columns

data = pd.read_excel(
    input_file,
    sheet_name='Results',
    usecols=['Protein_ID'] + abundance_columns
)

# Convert abundance columns to numeric values

data[abundance_columns] = data[abundance_columns].apply(
    pd.to_numeric,
    errors='coerce'
)

# Treat infinite values as missing

data[abundance_columns] = data[abundance_columns].replace(
    [np.inf, -np.inf],
    np.nan
)

# Check that each row represents a unique protein entry

assert data['Protein_ID'].notna().all()
assert data['Protein_ID'].is_unique


#%% Calculate protein quantification statistics

summary_rows = []

proteins_per_plex = []
complete_proteins_per_plex = []

for sample_group in sample_groups:

    for replicate in replicates:

        # Select abundance columns for this TMT plex

        replicate_columns = [
            'norm_rel_fc_TMT{}_{}_{}'.format(
                channel, sample_group, replicate
            )
            for channel in channels
        ]

        replicate_abundances = data[replicate_columns]

        # Count available measurements for each protein

        number_of_temperatures = (
            replicate_abundances.notna().sum(axis=1)
        )

        # Proteins quantified at one or more temperatures

        quantified = number_of_temperatures > 0

        number_quantified = quantified.sum()

        # Proteins quantified at all 11 temperatures

        complete = number_of_temperatures == len(channels)

        number_complete = complete.sum()

        # Percentage with complete quantification

        percent_complete = (
            100 * number_complete / number_quantified
        )

        # Store protein IDs for comparisons across plexes

        proteins_per_plex.append(
            set(data.loc[quantified, 'Protein_ID'])
        )

        complete_proteins_per_plex.append(
            set(data.loc[complete, 'Protein_ID'])
        )

        # Store summary statistics

        summary_rows.append({
            'Genotype': sample_group,
            'Replicate': replicate,
            'Proteins quantified': number_quantified,
            'Proteins quantified at all 11 temperatures':
                number_complete,
            'Complete quantification (%)':
                percent_complete
        })


#%% Generate and export summary table

summary_table = pd.DataFrame(summary_rows)

summary_table['Complete quantification (%)'] = (
    summary_table['Complete quantification (%)'].round(2)
)

print(summary_table.to_string(index=False))

summary_table.to_csv(
    output_folder / 'TPP_protein_quantification_summary.csv',
    index=False
)


#%% Calculate protein overlap across TMT plexes

proteins_any_plex = set.union(
    *proteins_per_plex
)

proteins_all_plexes = set.intersection(
    *proteins_per_plex
)

complete_proteins_all_plexes = set.intersection(
    *complete_proteins_per_plex
)

overlap_table = pd.DataFrame({

    'Criterion': [
        'Proteins quantified in at least one TMT plex',
        'Proteins quantified in all eight TMT plexes',
        'Proteins quantified at all 88 temperature measurements'
    ],

    'Number of proteins': [
        len(proteins_any_plex),
        len(proteins_all_plexes),
        len(complete_proteins_all_plexes)
    ]

})

print(overlap_table.to_string(index=False))

overlap_table.to_csv(
    output_folder / 'TPP_protein_quantification_overlap.csv',
    index=False
)