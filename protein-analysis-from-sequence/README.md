# Protein Analysis From Sequence

## Purpose

This tool is for analysis of protein characteristics from protein sequence. It performs standard calculations without offline, to prevent sensitive protein sequences being uploaded onto web tools.

## How to use

- Simply run the `protein-analysis.py` script, entering your protein sequence when prompted
- The net charge calculation can be adjusted to any pH you require, look for the comments inside the 'calculate protein charge' section

## Output

_Output files are saved to your downloads folder by default_

html file displaying:

1. Protein sequence length
2. Molecular weight
3. Amino acid composition (count and percentage)
4. Net charge at pH7
5. Theoretical pI
6. Extinction coefficient (currently this only provides the value with reduced cys)
