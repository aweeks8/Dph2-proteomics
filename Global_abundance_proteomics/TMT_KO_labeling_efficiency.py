#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 10 10:20:32 2026

@author: Amy
"""

#%% Import packages

from pathlib import Path
import pandas as pd
import re


#%% File locations

source = Path(
    'E20231205-labelingEfficiency_v2_peptides.xlsx'
)

output_folder = source.parent #same as input file folder
output_name = 'TMT_labeling_efficiency_summary.csv'


#%% Analysis parameters

# Exclude acetylated peptide N-termini from the total number of potential TMT labeling sites

exclude_blocked_n_termini = True

# Number of decimal places for labeling efficiencies

decimal_places = 2


#%% Read peptide group data

peptide_data = pd.read_excel(
    source,
    sheet_name='PeptideGroups',
    usecols=['Sequence', 'Modifications']
)

# Remove rows without peptide sequences

peptide_data = peptide_data.dropna(
    subset=['Sequence']
).copy()

# Replace missing modification entries with empty strings. These peptides have no reported modifications.

peptide_data['Modifications'] = (
    peptide_data['Modifications'].fillna('')
)

peptide_data['Sequence'] = (
    peptide_data['Sequence'].str.upper()
)

print('Number of peptide groups:', len(peptide_data))


#%% Count potential labeling sites

# Each peptide has one N-terminus

peptide_data['Total N-terminal sites'] = 1

# Count all lysine residues in each peptide sequence

peptide_data['Total lysine sites'] = (
    peptide_data['Sequence'].str.count('K')
)


#%% Identify blocked N-termini

# Find N-terminal acetylation, including methionine loss followed by acetylation.

peptide_data['Blocked N-terminus'] = (
    peptide_data['Modifications'].str.contains(
        r'(?:Met-loss\+)?Acetyl\s*\[N-Term\]',
        regex=True
    )
)

number_blocked = peptide_data['Blocked N-terminus'].sum()

print('Blocked N-termini:', number_blocked)

# Remove blocked N-termini from the denominator, but keep the lysine residues in these peptides.

if exclude_blocked_n_termini:

    peptide_data.loc[
        peptide_data['Blocked N-terminus'],
        'Total N-terminal sites'
    ] = 0


#%% Define function to count TMT-labeled sites

def count_tmt_sites(modifications):

    labeled_n_termini = 0
    labeled_lysines = 0

    # Extract TMT modification counts and site annotations
    #Localization not required
    # Examples:
    # 1xTMT6plex [N-Term]
    # 1xTMT6plex [K16]
    # 2xTMT6plex [K3; K9]
    # TMT6plex [K]

    tmt_entries = re.findall(
        r'(?:(\d+)x)?TMT6plex\s*\[([^\]]+)\]',
        modifications
    )

    for modification_count, sites in tmt_entries:

        # If no multiplicity is specified, count the entry as one modification

        if modification_count == '':

            number_of_labels = 1

        else:

            number_of_labels = int(modification_count)

        # Count labeled N-termini

        if sites == 'N-Term':

            labeled_n_termini += number_of_labels

        # Count labeled lysine residues

        elif re.fullmatch(
            r'K\d*(?:\s*;\s*K\d*)*',
            sites
        ):

            labeled_lysines += number_of_labels

        # Flag unexpected TMT modification annotations

        else:

            raise ValueError(
                'Unexpected TMT modification: ' + sites
            )

    return labeled_n_termini, labeled_lysines


#%% Count TMT-labeled sites for each peptide group

labeled_n_termini = []
labeled_lysines = []

for modifications in peptide_data['Modifications']:

    n_terminal_count, lysine_count = count_tmt_sites(
        modifications
    )

    labeled_n_termini.append(n_terminal_count)
    labeled_lysines.append(lysine_count)

peptide_data['Labeled N-terminal sites'] = labeled_n_termini

peptide_data['Labeled lysine sites'] = labeled_lysines


#%% Check labeling site counts

invalid_peptides = peptide_data[
    (
        peptide_data['Labeled N-terminal sites'] >
        peptide_data['Total N-terminal sites']
    ) |
    (
        peptide_data['Labeled lysine sites'] >
        peptide_data['Total lysine sites']
    )
]

print('Peptide groups with inconsistent counts:',
      len(invalid_peptides))

if len(invalid_peptides) > 0:

    raise ValueError(
        'Inconsistent labeling site counts detected.'
    )


#%% Calculate total labeling site counts

total_n_terminal_sites = (
    peptide_data['Total N-terminal sites'].sum()
)

total_lysine_sites = (
    peptide_data['Total lysine sites'].sum()
)

labeled_n_terminal_sites = (
    peptide_data['Labeled N-terminal sites'].sum()
)

labeled_lysine_sites = (
    peptide_data['Labeled lysine sites'].sum()
)

# Combine N-terminal and lysine site counts

total_sites = (
    total_n_terminal_sites + total_lysine_sites
)

total_labeled_sites = (
    labeled_n_terminal_sites + labeled_lysine_sites
)


#%% Calculate labeling efficiencies

n_terminal_efficiency = (
    100 * labeled_n_terminal_sites /
    total_n_terminal_sites
)

lysine_efficiency = (
    100 * labeled_lysine_sites /
    total_lysine_sites
)

overall_efficiency = (
    100 * total_labeled_sites /
    total_sites
)


#%% Create formatted summary table

summary_table = pd.DataFrame({

    'Labeling site': [
        'N-terminus',
        'Lysine',
        'Overall'
    ],

    'Total sites': [
        total_n_terminal_sites,
        total_lysine_sites,
        total_sites
    ],

    'Labeled sites': [
        labeled_n_terminal_sites,
        labeled_lysine_sites,
        total_labeled_sites
    ],

    'Labeling efficiency (%)': [
        n_terminal_efficiency,
        lysine_efficiency,
        overall_efficiency
    ]

})

summary_table['Labeling efficiency (%)'] = (
    summary_table['Labeling efficiency (%)'].round(
        decimal_places
    )
)

print()
print(summary_table.to_string(index=False))


#%% Export summary table

summary_table.to_csv(
    output_folder / output_name,
    index=False,
    float_format='%.{}f'.format(decimal_places),
    encoding='utf-8-sig'
)

print()
print('Summary table saved to:')
print(output_folder / output_name)