# ELISA Assay Analysis

## Purpose

This tool is for analysis of ELISA assays which require quantification using fitting from a 4-parameter logistic standard curve. E.g. The [Genscript His Tag ELISA Detection Kit](https://www.genscript.com/kit/L00436-His_Tag_ELISA_Detection_Kit.html).

## Set up

1. This tool requires a number of different libraries, please run `pip install -r requirements.txt` before trying to run the tool
2. Change the file path in the script for your standard curve and samples csv files (in section 1 and section 5)
3. If required, change the dilution factor for your samples (in section 6)

## Method

1. Peform ELISA assay following instructions from manufacturer
2. Export data for standards and samples in .csv format in two separate files (see example files for file formatting)
3. Run `ELISA-analyser.py` script, changing the imports for your files

## Output

_Output files are saved to your downloads folder by default_

1. Standard curve graph, containing stats for curve fitting
2. Output csv file with protein concentrations appended onto raw A450 values
