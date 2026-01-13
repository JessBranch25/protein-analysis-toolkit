import os

protein_seq = input('Enter your protein sequence ') 
protein_seq = protein_seq.upper()
protein_seq = protein_seq.replace(" ","")

# number of aas
aa_length = len(protein_seq)

## count different aas
aa_list = list('ARNDCQEGHILKMFPSTWYV')
aa_counts = {aa: 0 for aa in aa_list}

for aa in protein_seq:
    if aa in aa_counts:
        aa_counts[aa] += 1

## calculate molecular weights
residue_masses = {
    'A': 71.03711, 
    'R': 156.10111, 
    'N': 114.04293, 
    'D': 115.02694,
    'C': 103.00919, 
    'Q': 128.05858, 
    'E': 129.04259, 
    'G': 57.02146,
    'H': 137.05891, 
    'I': 113.08406, 
    'L': 113.08406, 
    'K': 128.09496,
    'M': 131.04049, 
    'F': 147.06841, 
    'P': 97.05276, 
    'S': 87.03203,
    'T': 101.04768, 
    'W': 186.07931, 
    'Y': 163.06333, 
    'V': 99.06841
}

molecular_weight = sum(aa_counts[aa] * residue_masses[aa] for aa in aa_counts)
molecular_weight += 18.01528 #add one water back to represent lack of peptide bond at the termini

#calculate protein charge
pkas = {
    'D': 3.9, #residue:pKa
    'E': 4.1, 
    'C': 8.3, 
    'Y': 10.1,
    'H': 6.0, 
    'K': 10.5, 
    'R': 12.5
}

acidic_aas = ['D', 'E', 'C', 'Y']
basic_aas = ['H', 'K', 'R']

acidic_res_count = {aa: 0 for aa in acidic_aas}
basic_res_count = {aa: 0 for aa in basic_aas}

for aa in protein_seq:
    if aa in acidic_aas:
        acidic_res_count[aa] += 1
    if aa in basic_aas:
        basic_res_count[aa] += 1

pH = 7 #change this if you want to show charge at a different pH

def acidic_charge(n, pka, pH):
    return -n / (1 + 10**(pka-pH))

def basic_charge(n, pKa, pH):
    return n / (1 + 10**(pH-pKa))

def total_charge_at_pH(pH, acidic_res_count, basic_res_count, pkas):    
    total = 0

    for aa, count in acidic_res_count.items():
        pKa = pkas[aa]
        total += acidic_charge(count, pKa, pH)

    for aa, count in basic_res_count.items():
        pKa = pkas[aa]
        total += basic_charge(count, pKa, pH)
    
    return total

total_charge = total_charge_at_pH(pH, acidic_res_count, basic_res_count, pkas)

#calculate theoretical pI
def find_pI(acidic_res_count, basic_res_count, pkas, pH_min=0.0, pH_max=14.0, tol=1e-4):
    while (pH_max -pH_min) > tol:
        pH_mid = (pH_min + pH_max) / 2
        charge = total_charge_at_pH(pH_mid, acidic_res_count, basic_res_count, pkas)

        if charge > 0:
            pH_min = pH_mid
        else:
            pH_max = pH_mid
    
    return (pH_min + pH_max)/2

pI = find_pI(acidic_res_count, basic_res_count, pkas)

#calculate extinction coefficient - assumes all cysteines are reduced, so doesn't consider them 
ext_coeff_aas = {
    'W': 5500,
    'Y': 1490
}

ext_coeff_res_count = {aa: 0 for aa in ext_coeff_aas}

for aa in protein_seq:
    if aa in ext_coeff_aas:
        ext_coeff_res_count[aa] += 1

ext_coeff = 0

def calculate_ext_coeff(n, res_ext_coeff):
    return n*res_ext_coeff

for aa, count in ext_coeff_res_count.items():
    res_ext_coeff = ext_coeff_aas[aa]
    ext_coeff += calculate_ext_coeff(count, res_ext_coeff)

#output to html file
html = F"""
<!DOCTYPE html>
<html>
<head>
    <title>Protein Analysis</title>
</head>
<body>
    <h1>Protein Results</h1>
    <pre>
        Protein sequence: {protein_seq}      
    
        Number of amino acids: {aa_length}
        Molecular weight: {molecular_weight:.2f} Da

        Amino acid composition
        Ala (A): {aa_counts['A']}   {(aa_counts['A']/aa_length)*100:.2f}%
        Arg (R): {aa_counts['R']}   {(aa_counts['R']/aa_length)*100:.2f}%
        Asn (N): {aa_counts['N']}   {(aa_counts['N']/aa_length)*100:.2f}%
        Asp (D): {aa_counts['D']}   {(aa_counts['D']/aa_length)*100:.2f}%
        Cys (C): {aa_counts['C']}   {(aa_counts['C']/aa_length)*100:.2f}%
        Gln (Q): {aa_counts['Q']}   {(aa_counts['Q']/aa_length)*100:.2f}%
        Glu (E): {aa_counts['E']}   {(aa_counts['E']/aa_length)*100:.2f}%
        Gly (G): {aa_counts['G']}   {(aa_counts['G']/aa_length)*100:.2f}%
        His (H): {aa_counts['H']}   {(aa_counts['H']/aa_length)*100:.2f}%
        Ile (I): {aa_counts['I']}   {(aa_counts['I']/aa_length)*100:.2f}%
        Leu (L): {aa_counts['L']}   {(aa_counts['L']/aa_length)*100:.2f}%
        Lys (K): {aa_counts['K']}   {(aa_counts['K']/aa_length)*100:.2f}%
        Met (M): {aa_counts['M']}   {(aa_counts['M']/aa_length)*100:.2f}%
        Phe (F): {aa_counts['F']}   {(aa_counts['F']/aa_length)*100:.2f}%
        Pro (P): {aa_counts['P']}   {(aa_counts['P']/aa_length)*100:.2f}%
        Ser (S): {aa_counts['S']}   {(aa_counts['S']/aa_length)*100:.2f}%
        Thr (T): {aa_counts['T']}   {(aa_counts['T']/aa_length)*100:.2f}%
        Trp (W): {aa_counts['W']}   {(aa_counts['W']/aa_length)*100:.2f}%
        Tyr (Y): {aa_counts['Y']}   {(aa_counts['Y']/aa_length)*100:.2f}%
        Val (V): {aa_counts['V']}   {(aa_counts['V']/aa_length)*100:.2f}%

        Net charge at pH {pH} = {total_charge:.2f}
        Theoretical pI = {pI:.2f}
        Extinction coefficient (assuming all cys as reduced) = {ext_coeff:.2f} M-1 cm-1
    </pre>
</body>
</html>
"""
downloads = os.path.join(os.path.expanduser("~"), "Downloads", "protein-analysis-results.html")
                         
with open(downloads, "w") as f:
    f.write(html)

print(F'File saved to {downloads}')