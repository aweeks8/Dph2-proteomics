#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 20:23:48 2026

@author: Amy
"""

#%% Import packages

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from scipy.stats import ttest_ind
from matplotlib.ticker import ScalarFormatter

#Global plotting parameters

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

# Input file

source = Path('E20250709-LFQ_endBiotinNorm-(4)_noEV-(1).csv')

output_folder = source.parent #same as input file folder

protein_accession = 'TurboID_engineeredBiotinLigase'

# Sample groups and file assignments
sample_groups = {
    'Dph2-TurboID': ['F1', 'F4', 'F7', 'F10'],
    'TurboID': ['F2', 'F5', 'F8', 'F11']
}
sample_colors = ['#cf167c', '#333333']

# Statistical test
# True = Student's t-test
# False = Welch's t-test
equal_variance = True

# Plot settings
figure_width = 2.8
figure_height = 3.5

y_min = 0
y_max = 18000
y_tick_spacing = 5000

bar_width = 0.6
bar_alpha = 1
point_size = 40
line_width = 0.75

axis_label_size = 12
tick_label_size = 12

# Significance bracket
bracket_height = 16000
bracket_depth = 500

#%% Load TurboID abundance data

def clean_column_name(column):
    return ' '.join(str(column).split())


abundance_columns = []

for sample_group, sample_files in sample_groups.items():

    for sample_file in sample_files:

        column = (
            'Abundances (Normalized): {}: Sample, {}'
            .format(sample_file, sample_group)
        )

        abundance_columns.append(column)


protein_data = pd.read_csv(
    source,
    encoding='utf-8-sig',
    usecols=lambda column: clean_column_name(column)
    in ['Accession'] + abundance_columns
)

protein_data.columns = [
    clean_column_name(column)
    for column in protein_data.columns
]

turboid_row = protein_data[
    protein_data['Accession'] == protein_accession
]

if len(turboid_row) != 1:
    raise ValueError(
        'Expected exactly one row matching the accession.'
    )

# Extract individual replicate abundances
abundance_data = {}

for sample_group, sample_files in sample_groups.items():

    columns = [
        'Abundances (Normalized): {}: Sample, {}'
        .format(sample_file, sample_group)
        for sample_file in sample_files
    ]

    abundance_data[sample_group] = (
        turboid_row[columns].iloc[0].astype(float).values
    )

    print(sample_group, abundance_data[sample_group])
#%% Calculate summary statistics

dph2_turboid = abundance_data['Dph2-TurboID']
turboid_control = abundance_data['TurboID']

means = [
    np.mean(dph2_turboid),
    np.mean(turboid_control)
]

standard_deviations = [
    np.std(dph2_turboid, ddof=1),
    np.std(turboid_control, ddof=1)
]

# Unpaired, two-sided t-tests
student_t, student_p = ttest_ind(
    dph2_turboid,
    turboid_control,
    equal_var=True
)

welch_t, welch_p = ttest_ind(
    dph2_turboid,
    turboid_control,
    equal_var=False
)

if equal_variance:
    p_value = student_p
else:
    p_value = welch_p

print('Dph2-TurboID:', dph2_turboid)
print('TurboID:', turboid_control)

print('Means:', means)
print('Standard deviations:', standard_deviations)

print("Student's t-test p-value:", student_p)
print("Welch's t-test p-value:", welch_p)

print('Fold difference:', means[0] / means[1])

# Determine significance annotation
if p_value < 0.0001:
    significance = '****'
elif p_value < 0.001:
    significance = '***'
elif p_value < 0.01:
    significance = '**'
elif p_value < 0.05:
    significance = '*'
else:
    significance = 'ns'


# Automatically determine y-axis limits and bracket position

maximum_abundance = max(
    np.max(dph2_turboid),
    np.max(turboid_control),
    max(np.array(means) + np.array(standard_deviations))
)

y_min = 0
y_max = maximum_abundance * 1.30

bracket_height = maximum_abundance * 1.10
bracket_depth = maximum_abundance * 0.03

p_value_offset = maximum_abundance * 0.015
#%% Generate bar graph

fig, ax = plt.subplots(
    figsize=(figure_width, figure_height)
)

positions = np.arange(len(sample_groups))

# Plot mean +/- SD
ax.bar(
    positions,
    means,
    yerr=standard_deviations,
    width=bar_width,
    color=sample_colors,
    alpha=bar_alpha,
    edgecolor='black',
    linewidth=line_width,
    capsize=3,
    error_kw=dict(
        ecolor='black',
        elinewidth=line_width,
        capthick=line_width
    )
)

# Overlay individual biological replicates
for position, sample_group in zip(
        positions, sample_groups):

    abundances = abundance_data[sample_group]

    # Fixed horizontal offsets for visibility
    offsets = np.linspace(
        -0.12, 0.12, len(abundances)
    )

    ax.scatter(
        position + offsets,
        abundances,
        color='black',
        s=point_size,
        linewidths=0,
        zorder=3
    )

# Significance bracket
ax.plot(
    [positions[0], positions[0],
     positions[1], positions[1]],

    [bracket_height - bracket_depth,
     bracket_height,
     bracket_height,
     bracket_height - bracket_depth],

    color='black',
    linewidth=line_width
)

ax.text(
    np.mean(positions),
    bracket_height + p_value_offset,
    r'$p$ = {:.4f}'.format(p_value),
    ha='center',
    va='bottom',
    fontsize=12
)

# Axis limits and ticks
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(y_min, y_max)

ax.set_xticks(positions)
ax.set_xticklabels(list(sample_groups.keys()))


# Scientific notation on y-axis
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((0, 0))
ax.yaxis.set_major_formatter(formatter)

ax.tick_params(
    axis='both',
    labelsize=tick_label_size,
    direction='out'
)

ax.set_ylabel(
    'Normalized TurboID abundance',
    fontsize=axis_label_size
)

# Remove top and right spines
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

fig.tight_layout()

# Save figures
fig.savefig(
    output_folder / 'TurboID_LFQ_quantification.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder / 'TurboID_LFQ_quantification.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()