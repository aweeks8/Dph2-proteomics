# Dph2-proteomics
This repository contains data analysis and visualization scripts accompanying the manuscript "Proteomic and phenotypic profiling link diphthamide biosynthesis proteins to ergosterol and membrane biology".

The scripts were used to analyze proteomics data, assess data quality, and generate figures for the manuscript and supplementary information.

GPT6.2 (OpenAI) was used to improve the scripts. The authors wrote the original draft, edited the improved code, added comments, and take full responsibility for its content.

## Repository organization

```
Dph2-proteomics/
├── README.md
├── Global_abundance_proteomics/
├── AE-MS/
├── TurboID_TMT/
├── TurboID_LFQ/
└── TPP/
```

Each directory contains analysis and plotting scripts and associated input data files for the corresponding proteomics experiment.

## Software requirements

Python scripts use the following packages:

- pandas
- NumPy
- Matplotlib
- SciPy
- openpyxl (for reading Excel files)

## Input data

Input data files are provided in the same folder as the scripts that use them.

## Data availability

Raw mass spectrometry data and associated identification and
quantification results have been deposited in the MassIVE repository.

| Dataset | Accession |
| --- | --- |
| *DPH2* and *DPH3* knockout TMT quantitative proteomics | [MSV000103095](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?task=MSV000103095) |
| Dph2-TAP affinity enrichment-mass spectrometry | [PXD083617](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD083617) |
| Dph2-TurboID proximity biotinylation with label-free quantification | [PXD083707](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD083707) |
| Dph2-TurboID proximity biotinylation with TMT quantification | [PXD083702](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD083702) |
| Thermal proteome profiling of *DPH2* knockout *S. cerevisiae* | [PXD084092](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD084092) |

Processed proteomics results and associated analyses are provided in Supplementary Datasets S1–S5 accompanying the manuscript.

## Running the scripts

The scripts are organized by proteomics experiment and are intended to be run individually. Input filenames and adjustable analysis and plotting parameters are specified within each script.

Before running a script, place the required input files in the working directory or modify the input file paths specified in the script.

The Python scripts can be run in an interactive Python environment, such as Spyder, or from the command line. Output figures and analysis results are saved to the locations specified within each script.

## Citation

If you use these scripts, please cite the associated manuscript.

