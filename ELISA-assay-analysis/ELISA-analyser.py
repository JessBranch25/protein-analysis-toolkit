import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


#1. set up dataframe for standard curve
stds_file = os.path.join('ELISA_standard_curve_example.csv') #change file name for your standard curve file
std_curve_df  = pd.read_csv(stds_file)
xdata = std_curve_df['Protein concentration (ng/mL)']
ydata = std_curve_df['A450']

#2. fit to the 4pl equation 
def four_pl(x, A, B, C, D):
    return D + (A - D)/(1 + (x / C) ** B)

initial_guesses = [0.0, 1.0, 1.0, 1.0]
popt, pcov = curve_fit(four_pl, xdata, ydata, p0=initial_guesses) #curve fit assumes that the first argument of the function is the independent variable 

A, B, C, D = popt

#3. plot standard curve
#smooth curve
xfit = np.linspace(min(xdata), max(xdata), 1000)
yfit = four_pl(xfit, *popt)

#plot curve
plt.figure(figsize=(10,5))
plt.scatter(xdata, ydata, label='Experimental data')
plt.plot(xfit, yfit, color='red', label='4pl fit')
plt.xlabel('Protein Concentration (ng/mL)')
plt.ylabel('$A_{450}$')
plt.legend()
plt.annotate(r"$y=D + \frac{A-D}{1+\left(\frac{x}{C}\right)^{B}}$", xy=(400, 1.75))
plt.annotate(F'A={A:.4f}, B={B:.4f}. C={C:.4f}, D={D:.4f}', xy=(400, 1.5))



#4. save the fig to downloads folder 
downloads = os.path.join(os.path.expanduser("~"), "Downloads")
file_path = os.path.join(downloads, 'ELISA-standard-curve')
plt.savefig(file_path, dpi = 600, bbox_inches='tight')

#5. set up dataframe for samples 
samples_file = os.path.join('ELISA_samples_example.csv') #change file name for your samples file
samples_df = pd.read_csv(samples_file)
samples_df.set_index('Sample no', inplace=True)

#6. calculate protein concentrations 
def inverse_four_pl(y, A, B, C, D):
    y = np.asarray(y, dtype=np.float64)
    x = np.full_like(y, np.nan)

    if B != 0:
        lower = min(A, D)
        upper = max(A, D)
        valid = (y > lower) & (y < upper)
        expr = ((A - D) / (y[valid] - D) -1)
        with np.errstate(invalid='ignore'):
            x[valid] = C * expr ** (1.0 / B )
        
    return x

dilution_factor = 1 #change this for the dilution factor or your protein samples
y_values = samples_df['A450'].values
protein_conc = (inverse_four_pl(y_values, A, B, C, D))*dilution_factor
samples_df['Protein concentration (ng/uL)'] = protein_conc

#7. save the output file
outputfile = os.path.join(downloads, 'ELISA-assay-data.csv')
samples_df.to_csv(outputfile)