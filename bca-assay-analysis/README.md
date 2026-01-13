# BCA Assay Analysis

## Purpose

This tool is for analysis of BCA assays for protein quantification. It performs linear regression from the BCA standard curve and calculates protein concentrations in mg/mL for protein samples analysed

## Set up

1. This tool requires a number of different libraries, please run `pip install -r requirements.txt` before trying to run the tool
2. Change the file path in the script for your standard curve and samples csv files (section 1 and section 5)
3. If required, change the dilution factor for your samples (in section 5)

## Method

1. Peform BCA assay following instructions from manufacturer
2. Export data for standards and samples in .csv format in two separate files (see example files for file formatting)
3. Run `bca-analyser.py` script, changing the imports for your files

## Output

_Output files are saved to your downloads folder by default_

1. Standard curve graph, containing stats for slope and y intercept
2. Output csv file with protein concentrations appended onto raw A595 values
