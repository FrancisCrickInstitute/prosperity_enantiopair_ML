'''
For enantiopair compound data acquired at two or more concentrations, calculate the area-under-the-curve (AUC) for each compound and then the difference in AUC (dAUC or ΔAUC) between these. 
AUC values are calculated using the mean peptide intensities (% relative to DMSO; "meanPD") at each log10 compound concentration, using the trapezoidal rule. No curve fitting is performed. AUC errors are calculated by propagating the standard deviation values assocaiated with the peptide intensities ("meanPD_stdev"), and dAUC errors are calculated by propagating these AUC errors.
This script also calculates the slope of the data (i.e., the slope of the line drawn between the peptide intensity at the lowest compound concentration and at the highest compound concentration).

Input files:
    - a condensed data table
    - a compound table that annotates the enantiopair "pair_identification" that the compound is associated with and also its chirality. 
Output file:
    - the same condensed data table with the following columns added:
        - pair_identification
        - chirality
        - exclude_from_dAUC_analysis (annotation from Billy on whether to include this compound in dAUC calculations) - not used for dose-response/live cell exps
        - percent_comp = (1-(1/meanCR))*100
        - auc
        - auc_err
        - slope
        - dauc
        - dauc_err
        - max_log2cr - the maximum log2_meanCR value calculated in this experiment for a given peptide+pair combination

Useful links:
    - Trapezoidal rule: https://en.wikipedia.org/wiki/Trapezoidal_rule
    - Error propagation: https://www.geol.lsu.edu/jlorenzo/geophysics/uncertainties/Uncertaintiespart2.html

'''

# %%
import pandas as pd
import numpy as np
import sys
import time #start = time.process_time() #print(time.process_time() - start)


##########################
### Import data and add enantiopair/chirality annotations
##########################
# %%
## infile_annotation = r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Data\unified_first_second_gen_pair_ids.csv"
## infile_annotation = r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Data\dose_response_pair_ids.csv" ' dose-response exps
infile_annotation = r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Data\live_cell_pair_ids.csv"
pair_ids = pd.read_csv(infile_annotation, index_col='compound_number', dtype={'pair_identification': str})
pair_ids = pair_ids[['chirality','pair_identification','experiment']]
chirality_dict = {
    'R':'a', 'S':'b',
    'R,R':'a', 'R,S':'b',
    'S,R':'a', 'S,S':'b',
    'A':'a', 'B':'b',
}
pair_ids['chirality'] = pair_ids['chirality'].map(chirality_dict)
chirality_order = ['a','b'] # order in which to consider different enantiopairs for dAUC calculations

# %%
# Activate the line corresponding to the exp you want to analyse
# original two-concentration screening data
## elb_number = 'ELB00126' # 1st gen screen
## elb_number = 'ELB00473' # 1st gen screen

# dose-response exps
## elb_number = 'ELB00215' # dose-response
## elb_number = 'ELB00532' # dose-response
## elb_number = 'ELB00606' # dose-response
## elb_number = 'ELB00624' # dose-response

# live cell exp
elb_number = 'ELB00682' # live cell

infile_ELB = r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Data\%s_analysed_data_condensed_table.csv" % elb_number
df = pd.read_csv(infile_ELB)
print(df.shape)
## concentrations=[50,200] # dose-response
concentrations=[12.5,50] # dose-response
df = df[ df['compound_concentration_uM'].isin(concentrations) ]
print(df.shape)

df = df.join(pair_ids, on='compound_number')
## df = df[ df['exclude_from_dAUC_analysis']!=True ] # not used for dose-response/live cell exps

df['percent_comp'] = 100*(1-(1/df['meanCR']))
print(df.shape)
print(df.head())


##########################
### Pivot the dataframe for the AUC and AUC error calculations
##########################
# %%
peptide_info_cols = ['unique_peptide']
condition_info_cols = [ 'cell_line',
                        'compound_number',
                        'compound_treatment_time_h',
                        'chirality','pair_identification',
                        ]
pivot_col = 'log_compound_concentration'
pivot_value = 'meanPD'
pivot_index = peptide_info_cols + condition_info_cols

df[pivot_col] = df[pivot_col].astype(str) #turn into string so these values have consistent formatting when being called as column names
concs = sorted(df[pivot_col].unique())
concs = sorted(concs, key=lambda x: float(x))
float_concs = [float(i) for i in concs]

auc_df = df.pivot(index=pivot_index, columns=pivot_col, values=pivot_value)[concs]
print('\nCreated auc_df')

pivot_value = 'meanPD_stdev'
auc_err_df = df.pivot(index=pivot_index, columns=pivot_col, values=pivot_value)[concs]
print('\nCreated auc_err_df')


##########################
### Calculate AUC and AUC error values
##########################
# %%
start = time.process_time()

# auc calculation #
auc_df['auc'] = 0
auc_err_df['auc_err'] = 0
for conc_ind, conc in enumerate(concs[1:],1):
    b_col, a_col = concs[conc_ind], concs[conc_ind-1]
    b, a = float_concs[conc_ind], float_concs[conc_ind-1]
    print(b,a)
    auc_df['auc'] += (b-a)*0.5*(auc_df[a_col]+auc_df[b_col]) #same as the np.trapz function but much faster for dataframes
    constant = (b-a)*0.5
    auc_err_df['auc_err'] += constant*(auc_err_df[a_col]+auc_err_df[b_col])
print('TIME TAKEN', time.process_time() - start)
print('\nCalculated AUC and AUC error values')

# slope calculation
b_col, a_col = concs[-1], concs[0]
b, a = float_concs[-1], float_concs[0]
auc_df['slope']=(auc_df[b_col]-auc_df[a_col])/(b-a) #slope = dY/dX
print('\nCalculated slope values')


##########################
### Pivot the dataframe for the dAUC and dAUC error calculations
##########################
# %%
for col in ['compound_number','chirality']:
    pivot_index.remove(col)
#pivot_index=['unique_peptide', 'cell_line', 'compound_treatment_time_h', 'pair_identification']
pivot_col = 'chirality'
pivot_value = 'auc'

dauc_df = auc_df.reset_index().pivot(index=pivot_index, columns=pivot_col, values=pivot_value)
# print(dauc_df)
# print(dauc_df.columns)
chirality_order = [i for i in chirality_order if i in dauc_df]
dauc_df = dauc_df[chirality_order].dropna(how='any')
# print(dauc_df)
# print(dauc_df.columns)
print('\nCreated dauc_df')

pivot_value = 'auc_err'
dauc_err_df = auc_err_df.reset_index().pivot(index=pivot_index, columns=pivot_col, values=pivot_value)
chirality_order = [i for i in chirality_order if i in dauc_err_df]
dauc_err_df = dauc_err_df[chirality_order].dropna(how='any')
print('\nCreated dauc_err_df')


##########################
### Calculate dAUC and dAUC error values
##########################
# %%
dauc_df['dauc']=dauc_df['a']-dauc_df['b']
dauc_err_df['dauc_err']=dauc_err_df['a']+dauc_err_df['b']
dauc_df = dauc_df.join(dauc_err_df[['dauc_err']], on=dauc_err_df.index.names)
print('\nCalculated dAUC and dAUC error values')

dauc_df.to_csv(r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Outputs\dAUC calculation\%s_dauc_df.csv" % elb_number)
print('\nSaved dauc_df')


##########################
### Add all the new values to the original dataframe
##########################
# %%
auc_df = auc_df.join(dauc_df[['dauc','dauc_err']], on=dauc_df.index.names)
auc_df = auc_df.join(auc_err_df[['auc_err']], on=auc_err_df.index.names)
df = df.join(auc_df[['auc','auc_err','slope','dauc','dauc_err']], on=auc_df.index.names).reset_index()
print(df.columns)
print(df.index.names)
print(df['chirality'].unique())
print(df.shape)

max_log2cr = df[df['chirality'].notna()][['unique_peptide','pair_identification','log2_meanCR']].groupby(['unique_peptide','pair_identification']).max()
min_log2cr = df[df['chirality'].notna()][['unique_peptide','pair_identification','log2_meanCR']].groupby(['unique_peptide','pair_identification']).min()
max_log2cr.columns=['max_log2cr']
min_log2cr.columns=['min_log2cr']
df = df.join(max_log2cr, on=['unique_peptide','pair_identification'])
df = df.join(min_log2cr, on=['unique_peptide','pair_identification'])
print(df.shape)

### Add back in the original chirality assignments
infile_annotation = r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Data\dose_response_pair_ids.csv"
pair_ids = pd.read_csv(infile_annotation, index_col='compound_number', dtype={'pair_identification': str})
pair_ids = pair_ids[['chirality']]
df = df.drop(columns='chirality')
df = df.join(pair_ids, on='compound_number')
print(df.shape)
print('\nPrepared the updated condensed file')

# %%
# export final condensed_data_table with dAUC calculated values
df.to_csv(r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Outputs\dAUC calculation\%s_analysed_data_condensed_table_withAUCcalcs.csv" % elb_number)
print('\nSaved df')
auc_df.to_csv(r"C:\Users\mccartw\OneDrive - The Francis Crick Institute\Desktop\Crick\Crick\Coding\ClAc Enantiopairs\Outputs\dAUC calculation\%s_auc_df.csv" % elb_number)
print('\nSaved auc_df')
# %%
