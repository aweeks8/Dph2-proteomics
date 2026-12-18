#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 18:52:52 2026

@author: Amy
"""

#%% Import packages and data

import numpy as np
import pandas as pd

from pathlib import Path

output_folder = Path('.') #current working directory

model_file = Path('modelMetrics_with_R2.xlsx')

fstat_file = Path('fStats_revisedNorm_20260813.csv')

filtered_file = Path('NPARC_good_curve_fits_amy.xlsx')

model_metrics = pd.read_excel(model_file)

f_statistics = pd.read_csv(fstat_file)


#%% Define filtering criteria. Based on Savitski and Vitek papers

r_squared_cutoff = 0.8

plateau_cutoff = 0.3

adjusted_p_cutoff = 0.05


#%% Extract alternative-model fits

alternative_models = model_metrics[
    model_metrics['modelType'] == 'alternative'
].copy()

# Reshape to one row per protein, with separate columns for WT and Dph2KO

protein_metrics = alternative_models.pivot(
    index='id',
    columns='group',
    values=['R_sq', 'pl']
)

# Simplify column names

protein_metrics.columns = [
    '{}_{}'.format(metric, group)
    for metric, group in protein_metrics.columns
]

protein_metrics = protein_metrics.reset_index()

# Merge with NPARC p-values

protein_metrics = protein_metrics.merge(
    f_statistics[['id', 'pVal', 'pAdj']],
    on='id',
    how='outer',
    validate='one_to_one'
)


#%% Apply filtering criteria

has_p_value = np.isfinite(
    protein_metrics['pVal']
)

passes_r_squared = (
    (protein_metrics['R_sq_WT'] > r_squared_cutoff) &
    (protein_metrics['R_sq_Dph2KO'] > r_squared_cutoff)
)

passes_plateau = (
    (protein_metrics['pl_WT'] < plateau_cutoff) &
    (protein_metrics['pl_Dph2KO'] < plateau_cutoff)
)

passes_curve_filters = (
    passes_r_squared & passes_plateau
)

nominal_p_cutoff = 0.05

passes_significance = (
    protein_metrics['pVal'] < nominal_p_cutoff
)

passes_all_filters = (
    passes_curve_filters & passes_significance
)

#%% Generate summary table

summary_table = pd.DataFrame({

    'Criterion': [
        'Proteins analyzed by NPARC',
        'Proteins with calculated p-values',
        'R-squared > 0.8 for both curves',
        'Lower plateau < 0.3 for both curves',
        'Proteins passing both curve-quality filters',
        'Nominal p-value < 0.05',
        'Proteins passing both curve-quality filters and p-value < 0.05'
    ],

    'Number of proteins': [
        len(protein_metrics),
        has_p_value.sum(),
        passes_r_squared.sum(),
        passes_plateau.sum(),
        passes_curve_filters.sum(),
        passes_significance.sum(),
        passes_all_filters.sum()
    ]

})

print(summary_table.to_string(index=False))

summary_table.to_csv(
    output_folder / 'NPARC_filtering_summary.csv',
    index=False
)


#%% Verify agreement with existing filtered protein list

previous_filtered_data = pd.read_excel(
    filtered_file,
    sheet_name='Sheet1'
)

previous_filtered_ids = set(
    previous_filtered_data['id']
)

current_filtered_ids = set(
    protein_metrics.loc[passes_curve_filters, 'id']
)

print('\nVerification of curve-quality filtering:')

print('Previous filtered protein count:',
      len(previous_filtered_ids))

print('Current filtered protein count:',
      len(current_filtered_ids))

print('Protein lists identical:',
      previous_filtered_ids == current_filtered_ids)