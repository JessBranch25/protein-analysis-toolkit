import os
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

#1. set up dataframe for standard curve
stds_file = os.path.join('BCA_standard_curve_example.csv') #change file name for your std curve file
std_curve_df = pd.read_csv(stds_file)
xdata = std_curve_df['Protein Concentration (mg/mL)']
ydata = std_curve_df['A595']

#2. linear regression 
slope, intercept, r_value, p_value, std_error = stats.linregress(xdata, ydata)

#3. plot standard curve
plt.figure(figsize=(10,5))
plt.scatter(xdata,ydata)
plt.plot(xdata, slope * xdata + intercept)
plt.xlabel('Protein Concentration (mg/mL)')
plt.ylabel('$A_{595}$')
plt.annotate(F'y = {slope:.4f} * x + {intercept:.4f}', xy = (0.25,1))

#4. save fig to downloads folder 
downloads = os.path.join(os.path.expanduser("~"), "Downloads")
file_path = os.path.join(downloads, 'BCA-standard-curve')
plt.savefig(file_path, dpi = 600, bbox_inches='tight')

#5. set up dataframe for samples file
samples_file = os.path.join('BCA_samples_example.csv') #change file name for your samples file
samples_df = pd.read_csv(samples_file)
samples_df.set_index('Sample no', inplace=True)

#6. calculate protein concentration 
dilution_factor = 10 #change this for the dilution factor of your protein samples 
protein_conc = (((samples_df['A595'] - intercept)/slope)*dilution_factor)
samples_df['Protein Concentration (mg/mL)'] = protein_conc

#7. Remove any values that are out of range of the standard curve
samples_df.loc[samples_df['A595'] < std_curve_df['A595'].min(), 'Protein Concentration (mg/mL)'] = np.nan
samples_df.loc[samples_df['A595'] > std_curve_df['A595'].max(), 'Protein Concentration (mg/mL)'] = np.nan

#8. Save the output file 
outputfile = os.path.join(downloads, 'BCA-assay-data.csv')
samples_df.to_csv(outputfile)