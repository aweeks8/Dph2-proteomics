#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 19:08:46 2026

@author: Amy
"""

#%% Import packages

import pandas as pd
import re

from pathlib import Path

output_folder = Path('.') #working directory

sample_groups = ['WT', 'DPH2']

replicates = ['A', 'B', 'C', 'D']


#%% Calculate labeling efficiencies for each TMT plex

summary_rows = []
detailed_rows = []

for sample_group in sample_groups:

    for replicate in replicates:

        input_file = Path(
            'E20231221-{}{}_labelingEfficiency_peptides.xlsx'
            .format(sample_group, replicate)
        )

        print('Processing:', input_file.name)

        data = pd.read_excel(
            input_file,
            sheet_name='PeptideGroups',
            usecols=['Confidence', 'Sequence', 'Modifications']
        )

        # Keep high-confidence peptide groups

        data = data[data['Confidence'] == 'High'].copy()

        data['Modifications'] = data['Modifications'].fillna('')

        # Initialize labeling site counts

        total_n_termini = 0
        labeled_n_termini = 0

        total_lysines = 0
        labeled_lysines = 0

        acetylated_n_termini = 0

        for sequence, modifications in zip(
            data['Sequence'],
            data['Modifications']
        ):

            # Count lysines in the peptide sequence

            number_of_lysines = sequence.count('K')

            total_lysines += number_of_lysines

            # Exclude acetylated N-termini

            n_terminal_acetylation = bool(
                re.search(
                    r'Acetyl\s*\[N-Term\]',
                    modifications
                )
            )

            if n_terminal_acetylation:
                acetylated_n_termini += 1
            else:
                total_n_termini += 1

            # Identify TMT modifications and keep number of mods per peptide

            tmt_modifications = re.findall(
                r'(?:(\d+)x)?TMT6plex \[([^\]]+)\]',
                modifications
            )

            peptide_labeled_n_termini = 0
            peptide_labeled_lysines = 0

            for multiplicity, sites in tmt_modifications:

                number_of_labels = (
                    int(multiplicity) if multiplicity else 1
                )

                if 'N-Term' in sites:

                    peptide_labeled_n_termini += number_of_labels

                elif sites.startswith('K'):

                    peptide_labeled_lysines += number_of_labels

            # Check that labeling site counts are possible

            assert peptide_labeled_n_termini <= 1

            assert peptide_labeled_lysines <= number_of_lysines

            assert not (
                n_terminal_acetylation and
                peptide_labeled_n_termini > 0
            )

            labeled_n_termini += peptide_labeled_n_termini
            labeled_lysines += peptide_labeled_lysines

        # Calculate overall labeling site counts

        total_sites = total_n_termini + total_lysines

        labeled_sites = labeled_n_termini + labeled_lysines

        # Calculate labeling efficiencies

        n_terminal_efficiency = (
            100 * labeled_n_termini / total_n_termini
        )

        lysine_efficiency = (
            100 * labeled_lysines / total_lysines
        )

        overall_efficiency = (
            100 * labeled_sites / total_sites
        )

        # Assign genotype label

        genotype = (
            'WT' if sample_group == 'WT' else 'dph2Δ'
        )

        # Store labeling efficiency summary

        summary_rows.append({

            'Genotype': genotype,

            'Replicate': replicate,

            'N-terminal labeling (%)':
                n_terminal_efficiency,

            'Lysine labeling (%)':
                lysine_efficiency,

            'Overall labeling (%)':
                overall_efficiency

        })

        # Store underlying site counts

        detailed_rows.append({

            'Genotype': genotype,

            'Replicate': replicate,

            'Peptide groups': len(data),

            'Acetylated N-termini': acetylated_n_termini,

            'Available N-termini': total_n_termini,

            'Labeled N-termini': labeled_n_termini,

            'Total lysines': total_lysines,

            'Labeled lysines': labeled_lysines,

            'Total available labeling sites': total_sites,

            'Total labeled sites': labeled_sites,

            'N-terminal labeling (%)':
                n_terminal_efficiency,

            'Lysine labeling (%)':
                lysine_efficiency,

            'Overall labeling (%)':
                overall_efficiency

        })


#%% Generate summary tables

summary_table = pd.DataFrame(summary_rows).round(2)

detailed_table = pd.DataFrame(detailed_rows).round(2)

print('\nLabeling efficiency summary:\n')

print(summary_table.to_string(index=False))


#%% Export tables

summary_table.to_csv(
    output_folder / 'TPP_labeling_efficiency_summary.csv',
    index=False,
    encoding='utf-8-sig'
)

detailed_table.to_csv(
    output_folder / 'TPP_labeling_efficiency_detailed.csv',
    index=False,
    encoding='utf-8-sig'
)