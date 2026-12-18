#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 15:23:58 2026

@author: Amy
"""

#%% Import packages and data

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import f, gaussian_kde
from pathlib import Path

#Global plotting parameters
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

output_folder = Path('.')

input_file = Path('fStats_revisedNorm_20260813.csv')

data = pd.read_csv(input_file)

# Extract F-statistics and unadjusted p-values
f_statistics = data['fStat'].dropna().values
p_values = data['pVal'].dropna().values

# Remove nonfinite values
f_statistics = f_statistics[np.isfinite(f_statistics)]
p_values = p_values[np.isfinite(p_values)]

# Extract empirically estimated degrees of freedom
df1 = data['df1'].dropna().iloc[0]
df2 = data['df2'].dropna().iloc[0]

print('Number of F-statistics:', len(f_statistics))
print('Number of p-values:', len(p_values))
print('df1:', df1)
print('df2:', df2)


#%% Plot settings

#size
figure_width = 5
figure_height = 5.5

# Colors
empirical_color = '#595959'
theoretical_color = '#cf167c'

density_alpha = 0.8
histogram_alpha = 0.8

line_width = 1.25

axis_label_size = 9
tick_label_size = 9
legend_size = 9

# F-statistic plot settings
f_x_min = -2
f_x_max = 75
f_x_tick_spacing = 15

f_y_min = 0
f_y_max = None

# KDE bandwidth
kde_bandwidth = 0.1

# p-value histogram settings
p_bin_width = 0.05

p_y_min = 0
p_y_max = 2.0
p_y_tick_spacing = 0.5


#%% Calculate empirical and theoretical distributions

# Kernel density estimate of empirical F-statistics
empirical_kde = gaussian_kde(
    f_statistics,
    bw_method=kde_bandwidth
)

empirical_x = np.linspace(
    f_x_min,
    f_x_max,
    2000
)

empirical_density = empirical_kde(empirical_x)

# Theoretical F-distribution
theoretical_x = np.linspace(
    0,
    f_x_max,
    2000
)

theoretical_density = f.pdf(
    theoretical_x,
    df1,
    df2
)

# p-value histogram bin edges
p_bins = np.arange(
    0,
    1 + p_bin_width / 2,
    p_bin_width
)


#%% Generate plots

#setup two subplots
fig, axes = plt.subplots(
    2, 1,
    figsize=(figure_width, figure_height)
)

# Panel A: F-statistic distribution

ax = axes[0]

ax.fill_between(
    empirical_x,
    empirical_density,
    color=empirical_color,
    alpha=density_alpha,
    linewidth=0,
    label='Empirical distribution'
)

ax.plot(
    theoretical_x,
    theoretical_density,
    color=theoretical_color,
    linewidth=line_width,
    label='F-distribution'
)

ax.set_xlabel(
    'F-statistic',
    fontsize=axis_label_size
)

ax.set_ylabel(
    'Probability density',
    fontsize=axis_label_size
)

ax.set_xticks(
    np.arange(
        0,
        f_x_max + 0.01,
        f_x_tick_spacing
    )
)

ax.set_xlim(f_x_min, f_x_max)
ax.set_ylim(f_y_min, f_y_max)

ax.legend(
    frameon=False,
    fontsize=legend_size,
    loc='upper right'
)


# Panel B: Unadjusted p-value distribution

ax = axes[1]

ax.hist(
    p_values,
    bins=p_bins,
    density=True,
    color=empirical_color,
    alpha=histogram_alpha,
    edgecolor='none',
    rwidth=0.95
)

# Expected density under the null hypothesis
ax.axhline(
    y=1,
    color=theoretical_color,
    linewidth=line_width,
    label='Uniform distribution'
)

ax.set_xlabel(
    r'Unadjusted $p$-value',
    fontsize=axis_label_size
)

ax.set_ylabel(
    'Probability density',
    fontsize=axis_label_size
)

ax.set_xticks(
    np.arange(0, 1.01, 0.2)
)

ax.set_xlim(0, 1)

ax.set_yticks(
    np.arange(
        p_y_min,
        p_y_max + 0.01,
        p_y_tick_spacing
    )
)

ax.set_ylim(p_y_min, p_y_max)

ax.legend(
    frameon=False,
    fontsize=legend_size,
    loc='upper right'
)


# Format both plots

for ax in axes:

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    ax.tick_params(
        axis='both',
        labelsize=tick_label_size,
        direction='out'
    )

fig.tight_layout()


#%% Save figures

fig.savefig(
    output_folder / 'NPARC_statistical_diagnostics.svg',
    bbox_inches='tight'
)

fig.savefig(
    output_folder / 'NPARC_statistical_diagnostics.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()