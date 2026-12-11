# Code to read L4 data on phytoplankton from CVS or excel files into a pandas dataframe
# and then plot the data
# conda activate pyfabm to use the environment with the required packages
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import sys
import argparse
from decimal import Decimal
from scipy.signal import find_peaks
import scipy
from matplotlib.ticker import MaxNLocator
from matplotlib import ticker
from matplotlib.ticker import AutoMinorLocator
import matplotlib.dates as mdates
import matplotlib.cm as cm
import matplotlib.colors as mcolors

def count_decimal_places(number):
    return abs(Decimal(str(number)).as_tuple().exponent)

def read_data(file_name, header=1):
    """
    Read data from a CSV or Excel file into a pandas dataframe
    :param file_name: name of the file to read
    :param header: row of column names
    :return: pandas dataframe
    """
    if file_name.endswith('.csv'):
        # specify row of column names and skip the first row
        df = pd.read_csv(file_name, header=header)
    elif file_name.endswith('.xlsx'):
        df = pd.read_excel(file_name)
    else:
        print('File type not supported')
        sys.exit(1)
    return df
def plot_with_env(df1, df2, x, y, title, xlabel, ylabel, output_file,*, bins=0.1, savefig=False):

    Biomass = x
    env_var = y
    # merge the dataframes with temperature data
    # diat_winter_phototroph_df = pd.merge(diat_winter_phototroph_df, df_temp['10m_mean'], right=True, left_index=True, right_index=True)
    df_combined = pd.merge(df1, df2[env_var],  left_index=True, right_index=True)
    df_combined = df_combined.sort_index()
    # select all values in march 1996
    # df_combined = df_combined.loc['1996-03-01 00:00:00':'1996-03-31 23:59:59']
    # Define what constitutes "high biomass" (e.g., top 25% of biomass values)
    high_biomass_threshold = df_combined[Biomass].quantile(0.75)
    df_combined['High_Biomass'] = df_combined[Biomass] >= high_biomass_threshold
    # drop nans
    df_combined = df_combined.dropna()
    plt.figure(figsize=(10, 6))
    plt.scatter(df_combined[env_var], df_combined[Biomass], alpha=0.5)
    plt.axhline(y=high_biomass_threshold, color='red', linestyle='--')
    plt.xlabel(xlabel)
    plt.ylabel('Biomass')
    plt.title(f'{Biomass} Biomass vs {xlabel} with High Biomass Threshold')
    # make axis tight
    plt.xlim(df_combined[env_var].min(), df_combined[env_var].max())
    plt.ylim(df_combined[Biomass].min(), df_combined[Biomass].max())
    if savefig:
        plt.savefig(f'{output_file.replace('.png', '_scatter.png')}', dpi=300)
    if showfig:
        plt.show()
    else:
        plt.close()

    # Create temperature bins (e.g., 1°C intervals)
    temp_min = int(df_combined[env_var].quantile(0.05))  # 5th percentile
    temp_max = int(df_combined[env_var].max()) + bins
    temp_bins = np.arange(temp_min, temp_max + bins, bins)

    # Calculate probability of high biomass for each temperature bin
    prob_data = []
    for i in range(len(temp_bins) - 1):
        temp_lower = temp_bins[i]
        temp_upper = temp_bins[i + 1]
        
        # Filter data for this temperature bin
        bin_data = df_combined[(df_combined[env_var] >= temp_lower) & (df_combined[env_var] < temp_upper)]
        
        if len(bin_data) > 0:  # Avoid division by zero
            # Calculate probability (proportion of high biomass samples in this bin)
            prob = bin_data['High_Biomass'].mean()
            
            # Store the result
            prob_data.append({
                xlabel: (temp_lower + temp_upper) / 2,  # Midpoint of bin
                'Probability': prob,
                'Count': len(bin_data)  # Number of samples in bin
            })
    prob_df = pd.DataFrame(prob_data)
    # Create the plot
    fig, ax = plt.subplots(figsize=(12, 6))

    # Plot the probability curve
    ax.plot(prob_df[xlabel], prob_df['Probability'], 'o-', color='#1f77b4', lw=2, 
            markersize=8, label='Probability of high biomass')

    # Add a confidence band (optional)
    # Here I use a simple approach - points with few samples get wider error bars
    # For a proper confidence interval, you would use a statistical approach like bootstrap
    for i, row in prob_df.iterrows():
        # Simple approximation of standard error for proportion
        if row['Count'] > 0:
            se = np.sqrt((row['Probability'] * (1 - row['Probability'])) / row['Count'])
            # Plot error bars (95% confidence)
            plt.errorbar(row[xlabel], row['Probability'], yerr=1.96*se, 
                        fmt='none', ecolor='#1f77b4', alpha=0.3)

    # Enhance the plot with a background showing the sample counts
    ax2 = ax.twinx()
    ax2.bar(prob_df[xlabel], prob_df['Count'], alpha=0.2, color='gray', width=0.8*bins, label='Sample count')
    ax2.set_ylabel('Number of samples')
    ax2.grid(False)

    # Make the main plot look nicer
    ax.set_xlabel(xlabel)
    ax.set_ylabel('Probability of high biomass')
    ax.set_title(title)
    ax.set_xlim(temp_min, temp_max)
    ax.set_ylim(0, 1)

    # Add a grid
    ax.grid(True, linestyle='--', alpha=0.7)

    # Create a combined legend
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc='upper right')

    # Add a horizontal line for reference at probability = 0.25
    # (Since we defined "high biomass" as top 25%, if temperature had no effect,
    # we would expect a flat line at p=0.25)
    ax.axhline(y=0.25, color='red', linestyle='--', alpha=0.7, label='Expected (no effect)')

    # Annotate the plot to explain this reference line
    ax.text(temp_min + 1, 0.27, f'Expected probability if {xlabel} had no effect', 
            color='red', fontsize=10)

    plt.tight_layout()
    if savefig:
        plt.savefig(output_file, dpi=300)
        # plt.savefig(f'{output_file}.png', dpi=300)
    if showfig:
        plt.show()
    else:
        plt.close()
    return fig, ax
def plot_lognorm_dist(df, x, title, xlabel, ylabel, output_file, savefig=False):
    fig, ax = plt.subplots()
    # fit a lognormal distribution to the data
    # x = np.log(df[x])
    # drop any NaN values
    df = df.dropna()
    # remove zero values
    df = df[df[x] > 0]
    shape, loc, scale = scipy.stats.lognorm.fit(df[x].values)  # floc=0 fixes location at 0
    # Note: scipy's lognorm parameterization is a bit tricky:
    # - shape is actually the standard deviation of the log of the data
    # - the mean of the log of the data is incorporated into scale as log(scale)
    # So to get the mu and sigma parameters that most people use to describe lognormal:
    sigma = shape  # this is the shape parameter in scipy's parameterization
    mu = np.log(scale)  # this is log(scale) in scipy's parameterization
    print(f"Lognormal parameters: mu = {mu}, sigma = {sigma}")
    print(f"scipy parameters: shape = {shape}, loc = {loc}, scale = {scale}")
    # 2. Create a probability density function (PDF) for visualization
    xdata = np.linspace(df[x].min(), df[x].max(), 100)
    pdf = scipy.stats.lognorm.pdf(xdata, shape, loc, scale)
    ax.hist(df[x].values, bins=50, density=True, alpha=0.6, label='Data histogram')
    plt.plot(xdata, pdf, 'r-', linewidth=2, label='Fitted lognormal PDF')
    # add lognormal parameters to the plot and data mean and std
    data_mean = df[x].mean()
    data_std = df[x].std()
    # 4. Goodness of fit test (optional)
    # Kolmogorov-Smirnov test
    ks_statistic, p_value = scipy.stats.kstest(df[x].values, 'lognorm', args=(shape, loc, scale))
    print(f"Kolmogorov-Smirnov test: statistic={ks_statistic:.4f}, p-value={p_value:.4f}")
    ax.text(0.70, 0.5, f'Mean: {data_mean:.2f}\nStd: {data_std:.2f}\nMu: {mu:.2f}\nSigma: {sigma:.2f}\nk-test:{ks_statistic:.4f}\np-value={p_value:.4f}',
            transform=ax.transAxes, fontsize=12,
            verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.5))
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend()
    if savefig:
        plt.savefig(output_file)
    if showfig:
        plt.show()
    else:
        plt.close()
    return fig, ax
def plot_data(df, x, y, title, xlabel, ylabel, output_file, log=False, marker='.', *, savefig=False):
    fig, ax = plt.subplots()
    ax.plot(df[x], df[y], marker)
    if log:
        ax.set_yscale('log')
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if savefig:
        plt.savefig(output_file)
        plt.show()
    return fig, ax
def plot_bins(df1, df2,total, x, y, title, xlabel, ylabel, output_file,reverseX=False, bins=0.1):
    df_tmp = df1[x]
    # convert df_tmp to a dataframe
    df_tmp = pd.DataFrame(df_tmp)
    # add temperature data to the dataframe
    df_tmp[y] = df2.loc[:, y].div(total)
    df_tmp = df_tmp[(df_tmp[y] != 0)]
    # anything not numeric is set to NaN
    df_tmp[y] = pd.to_numeric(df_tmp[y], errors='coerce')
    df_tmp[x] = pd.to_numeric(df_tmp[x], errors='coerce')
    # average the data on 1 degree temperature range
    df_grp = df_tmp.groupby(pd.cut(df_tmp[x], np.arange(df_tmp[x].min().round(count_decimal_places(bins)), df_tmp[x].max().round(count_decimal_places(bins)), bins)), observed=True).mean()
    # fig, ax = plot_data(df_grp, '10m_mean', name, f'{name} vs 10m_mean temperature', '0-10m Temperature', name, f'{name}_vs_temp.png')
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(df_tmp[x], df_tmp[y], 'o', color='blue', alpha=0.1)
    line1, = ax.plot(df_grp[x], df_grp[y], '-.', label='fraction')
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel + ' proportion', color=line1.get_color())
    # set yticks color to match line color
    ax.yaxis.label.set_color(line1.get_color())
    ax.tick_params(axis='y', colors=line1.get_color())
    # add non averaged data on a twin y axis
    ax2 = ax.twinx()
    df_tmp[y] = df2.loc[:, y]
    df_grp = df_tmp.groupby(pd.cut(df_tmp[x], np.arange(df_tmp[x].min().round(count_decimal_places(bins)), df_tmp[x].max().round(count_decimal_places(bins)), bins)), observed=True).mean()
    line2, = ax2.plot(df_grp[x], df_grp[y], '-x', color='red', label='biomass')
    ax2.set_ylabel(ylabel + ' biomass')
    # set yticks color to match line color
    ax2.yaxis.label.set_color(line2.get_color())
    ax2.tick_params(axis='y', colors=line2.get_color())
    if reverseX:
        ax.set_xlim(df_grp[x].max(), df_grp[x].min())
        ax2.set_xlim(df_grp[x].max(), df_grp[x].min())
    fig.tight_layout()
    # add legend
    lines = [line1, line2]
    labels = [line.get_label() for line in lines]
    ax.legend(lines, labels, loc="upper right")
    plt.savefig(f'{output_file}.png')
    plt.close()
    return fig, ax
def write_gotm_format(outfile:str, df:pd.DataFrame, var_name:str, var_units:str, var_long_name:str, standard_deviation:float):
    """
    Write a dataframe to a file in GOTM format
    :param outfile: name of the file to write
    :param df: dataframe to write
    :param var_name: name of the variable
    :param var_units: units of the variable
    :param var_long_name: long name of the variable
    """
    # Write to file
    with open(outfile, "w") as f:
        f.write(f'# Date as yyyy-mm-dd HH:MM:SS {var_long_name}  {var_units}\n')
        for date, group in df.groupby("Date"):
            num_rows = len(group)
            num_columns = group.shape[1] - 1  # Exclude Date column

            # Write header for each date block
            f.write(f"{date}\t{num_rows}\t{num_columns}\n")

            # Write depth-value data with value to 2 decimal points
            group[["Depth", var_name]] = group[["Depth", var_name]].round(3)
            # add standard deviation as a new column 
            group['STD'] = standard_deviation
            group[["Depth", var_name, 'STD']].to_csv(f, sep="\t", index=False, header=False,float_format="%.4f")
            # group[["Depth", var_name]].to_csv(f, sep="\t", index=False, header=False,float_format="%.4f")
    return
def write_parsac_format(outfile:str, df:pd.DataFrame, var_name:str, var_units:str, var_long_name:str, standard_deviation:float):
    """
    Write a dataframe to a file in GOTM format
    :param outfile: name of the file to write
    :param df: dataframe to write
    :param var_name: name of the variable
    :param var_units: units of the variable
    :param var_long_name: long name of the variable
    """
    # Write to file
    with open(outfile, "w") as f:
        f.write(f'# Date as yyyy-mm-dd HH:MM:SS {var_long_name}  {var_units}\n')
        # write each line as date, depth, value and standard deviation
        for date, group in df.groupby("Date"):
            # Write depth-value data with value to 2 decimal points
            group[["Depth", var_name]] = group[["Depth", var_name]].round(3)
            # add standard deviation as a new column 
            group['STD'] = standard_deviation
            group['Date'] = date
            group[["Date", "Depth", var_name, 'STD']].to_csv(f, sep="\t", index=False, header=False,float_format="%.4f")
def write_parsac_format_singleDepth(outfile:str, df:pd.DataFrame, var_name:str, var_units:str, var_long_name:str):
    """
    Write a dataframe to a file in GOTM format
    :param outfile: name of the file to write
    :param df: dataframe to write
    :param var_name: name of the variable
    :param var_units: units of the variable
    :param var_long_name: long name of the variable
    """
    # Write to file
    with open(outfile, "w") as f:
        f.write(f'# Date as yyyy-mm-dd HH:MM:SS {var_long_name}  {var_units}\n')
        # unset the index
        df = df.reset_index()
        # write each line as date, depth, value and standard deviation
        df[["DATE", var_name, var_name+'_STD']].to_csv(f, sep="\t", index=False, header=False,float_format="%.4f")

# def main():
savefig = True
showfig=False
fig_dir = 'L4_groups_environment/'
if not os.path.exists(fig_dir):
    os.makedirs(fig_dir)
std_min = 0.1
file_name = 'L4_Phytoplankton_BIOMASS_1992-2021_DRAFT.xlsx'
df = read_data(file_name)
# set date as index
df.set_index('DATE', inplace=True)
# read temperature data 
file_name = 'western_channel_observatory_l4_ctd_temperature.csv'
df_temp = read_data(file_name, header=12)
# set Date as index
df_temp.set_index('Date (dd/mm/yyyy)', inplace=True)
df_temp.index = pd.to_datetime(df_temp.index, format='%d/%m/%Y')
# rename index to DATE
df_temp.index.name = 'DATE'
df_temp = df_temp.sort_index()
# select all columns that start with 0m, 5m or 10m together along the row
# calculate the mean of the columns selected
# add the mean values as new columns to the dataframe
# Select all columns that start with "0m"
cols_multi = df_temp.filter(regex=r'^(0m|5m|10m)')
df_temp['10m_mean'] = cols_multi.mean(axis=1)
# Optionally, remove the individual columns after calculating the mean
# df_temp.drop(columns=cols_multi.columns, inplace=True)
# drop the columns that were averaged
# read salinity data
file_name = 'western_channel_observatory_l4_ctd_salinity.csv'
df_sal = read_data(file_name, header=13)
df_sal.set_index('Date (dd/mm/yyyy)', inplace=True)
df_sal.index = pd.to_datetime(df_sal.index, format='%d/%m/%Y')
# rename index to DATE
df_sal.index.name = 'DATE'
df_sal = df_sal.sort_index()
cols_multi = df_sal.filter(regex=r'^(0m|5m|10m)')
df_sal['10m_mean'] = cols_multi.mean(axis=1)

# read nutrients
file_name = 'l4_nutrients.csv'
df_nut = read_data(file_name, header=0)
# set Date as index
df_nut.set_index('Date', inplace=True)# remove rows that have index as NaN
df_nut.index = pd.to_datetime(df_nut.index, format='%d/%m/%Y')
df_nut = df_nut[~df_nut.index.isna()]
# add time to date index for all entries as 10:00:00
df_nut.index = df_nut.index + pd.Timedelta('10 hours')
# keep only entries for Station L4
df_nut = df_nut[df_nut['Station'] == 'L4']
# add depth as a secondary index
df_nut.set_index('Depth', append=True, inplace=True)
# extract all data filtered
df_nut_filtered = df_nut[df_nut['Filtered'] == 'y']
# drop columns that are not numeric
df_nut_filtered = df_nut_filtered.drop(columns=['Filtered', 'Station', 'Frozen'])
df_nut_unfiltered = df_nut[df_nut['Filtered'] == 'n']
df_nut_unfiltered = df_nut_unfiltered.drop(columns=['Filtered', 'Station', 'Frozen'])
# set non numeric values to NaN
df_nut_filtered = df_nut_filtered.apply(pd.to_numeric, errors='coerce')
df_nut_unfiltered = df_nut_unfiltered.apply(pd.to_numeric, errors='coerce')
# average the data for each date and depth
df_nut_filtered = df_nut_filtered.groupby([df_nut_filtered.index.get_level_values(0), df_nut_filtered.index.get_level_values(1)]).mean()
# do the same for unufiltered data
df_nut_unfiltered = df_nut_unfiltered.groupby([df_nut_unfiltered.index.get_level_values(0), df_nut_unfiltered.index.get_level_values(1)]).mean()
# Combine both but if there are duplicates, keep the filtered data
df_nut = pd.concat([df_nut_unfiltered, df_nut_filtered]).sort_index()
# drop duplicate keep last 
df_nut = df_nut[~df_nut.index.duplicated(keep='last')]
# unset secondary index
# get rows with date '2013-19-08 10:00:00' and Depth 0.0
# df_nut.loc[('2013-08-19 10:00:00', 0.0]
# Loop through each column so that we don't drop all rows where only one column has a non-numeric value
for col in df_nut.columns:
    # drop any rows with NaN values
    df_nut_2write = df_nut.reset_index(level=1)
    df_nut_2write = df_nut_2write[['Depth',col]].dropna()
    # make depth negative
    df_nut_2write['Depth'] = df_nut_2write['Depth']*-1
    # make rows with zeros non-negative but only those
    df_nut_2write.loc[df_nut_2write['Depth'] == 0, 'Depth'] = 0
    # write each variable to a GOTM format file
    plot_lognorm_dist(df_nut_2write, col, f'{col} distribution', f'{col} (uMol)','Density', f'{fig_dir}/{col}_distribution.png', savefig=savefig)
    write_parsac_format(f"{col.replace('+','_')}.dat", df_nut_2write, col, 'uMol', col, 0.1)
# write_gotm_format('nitrate.dat', df_nut[['Depth', 'NITRATE+NIT']], 'NITRATE+NIT', 'uMol', 'Nitrate concentration (uMol)')
# write_gotm_format('phosphate.dat', df_nut[['Depth', 'PHOSPHATE']], 'PHOSPHATE', 'uMol', 'Phosphate concentration (uMol)')
# write_gotm_format('silicate.dat', df_nut[['Depth', 'SILICATE']], 'SILICATE', 'uMol', 'Silicate concentration (uMol)')
# write_gotm_format('ammonium.dat', df_nut[['Depth', 'AMMONIA']], 'AMMONIA', 'uMol', 'Ammonium concentration (uMol)')

# select phytoplankton data for DIATOMS
# The diatoms group include all columns to the right of the column DIATOMS until the next group in CAPITAL letters
phyto_names = df.columns
# find the index of the column DIATOMS
grp_names={'DIATOMS':'Diat','DINOFLAGELLATES':'Dino',
           'COCCOLITHOPHORID':'Cocos', 'CILIATES':'Cil', 'FLAGELLATES':'Flag', 'PHAEOCYSTIS':'Phaeo'}
grp_index= {}
for grp_name, shrt_grp_name in grp_names.items():
    phyto_idx = phyto_names.get_loc(grp_name)
    # find the index of the next group
    for i, name in enumerate(phyto_names[phyto_idx+1:]):
        if name.isupper():
            idx_next = i
            break
    idx_next = idx_next + phyto_idx + 1
    # rename idx_next to the name of the column in the dataframe as in Diatoms_idx
    grp_index[grp_name]= np.arange(phyto_idx,idx_next)
    # add STD to the dataframe as the standard deviation of the group
    df[grp_name+'_STD'] = df.iloc[:,grp_index[grp_name]].std(axis=1)
    df_grp = df[[grp_name, grp_name+'_STD']]
    # set the STD column to a minimum of 0.1
    mask = df_grp[grp_name+'_STD'] < std_min
    # if mask are all nans
    if not mask.all():
        df_grp[grp_name+'_STD'] = df_grp[grp_name].mean()*0.1
    else:
        df_grp.loc[mask, grp_name+'_STD'] = std_min
    df_grp.index = df_grp.index + pd.Timedelta('10 hours')
    # drop duplicates
    df_grp = df_grp[~df_grp.index.duplicated(keep='first')]
    # drop nans
    df_grp = df_grp.dropna()
    plot_lognorm_dist(df_grp, grp_name, f'{grp_name} distribution', f'{grp_name} (mg/m3)', 'Density', f'{fig_dir}/{grp_name}_distribution.png', savefig=savefig)
    write_parsac_format_singleDepth(f"{grp_name}.dat", df_grp, grp_name, 'mg/m3',grp_name)



# read dinoflagellates csv file with list of species to group 
diat_modes = pd.read_csv('diatoms_feeding.csv')
# select the species that are stric heterotrophic, mixotrophic and phototrophic
diat_winter_phototroph = diat_modes[(diat_modes['Feeding Mode'] == 'Phototroph') & (diat_modes['Temperature Preference'] == 'Cold')]
diat_winter_mixotroph = diat_modes[(diat_modes['Feeding Mode'] == 'Mixotroph') & (diat_modes['Temperature Preference'] == 'Cold')]
diat_summer_phototroph = diat_modes[(diat_modes['Feeding Mode'] == 'Phototroph') & (diat_modes['Temperature Preference'] == 'Warm')]
diat_summer_mixotroph = diat_modes[(diat_modes['Feeding Mode'] == 'Mixotroph') & (diat_modes['Temperature Preference'] == 'Warm')]
diat_winter_phototroph_df = pd.DataFrame()
diat_winter_mixotroph_df = pd.DataFrame()
diat_summer_phototroph_df = pd.DataFrame()
diat_summer_mixotroph_df = pd.DataFrame()
# replace diat_winter_phototroph with the cvs file
if os.path.exists('diat_winter_phototroph.csv') and os.path.exists('diat_summer_phototroph.csv') > 0:
    diat_winter_phototroph = pd.read_csv('diat_winter_phototroph.csv')
    diat_summer_phototroph = pd.read_csv('diat_summer_phototroph.csv')
else:
    # for each species in diat_winter_phototroph, plot it against temperature and if selected summ it to the dataframe
    for species in diat_winter_phototroph['Species']:
        # check if the species is in the dataframe
        if species in df.columns:
            # plot the species against temperature
            df_combined = pd.merge(df[species], df_temp['10m_mean'],  left_index=True, right_index=True)
            df_combined = df_combined.sort_index()
            # select all values in march 1996
            # df_combined = df_combined.loc['1996-03-01 00:00:00':'1996-03-31 23:59:59']
            # Define what constitutes "high biomass" (e.g., top 25% of biomass values)
            # drop 0 values in the species
            df_combined = df_combined[df_combined[species] > 0]
            high_biomass_threshold = df_combined[species].quantile(0.75)
            df_combined['High_Biomass'] = df_combined[species] >= high_biomass_threshold
            # drop nans
            df_combined = df_combined.dropna()
            plt.figure(figsize=(10, 6))
            plt.scatter(df_combined['10m_mean'], df_combined[species], alpha=0.5)
            plt.axhline(y=high_biomass_threshold, color='red', linestyle='--')
            plt.xlabel('Temperature')
            plt.ylabel('Biomass')
            plt.title(f'{species} Biomass vs Temperature with High Biomass Threshold')
            # make axis tight
            plt.xlim(df_combined['10m_mean'].min(), df_combined['10m_mean'].max())
            plt.ylim(df_combined[species].min(), df_combined[species].max())
            if savefig:
                plt.savefig(f'{fig_dir}/{species}_vs_temp_scatter.png', dpi=300)
            plt.show()
            # fig, ax = plot_with_env(df,df_temp, species,  '10m_mean', f'{species} vs 10m_mean temperature', '0-10m Temperature', f"{species} probability",
            #                          f'{species}_vs_temp.png', bins=1, savefig=savefig)
            # add the species to the dataframe
            # ask if to add the species to the dataframe
            answer = input(f'Add {species} to the warm dataframe? (y/n)')
            if answer == 'y':
                print(f'Adding {species} to the summer species list dataframe')
                diat_summer_phototroph =  pd.concat([diat_summer_phototroph,diat_winter_phototroph.loc[diat_winter_phototroph['Species'] == species]])
                # change Temperature Preference to Warm
                diat_summer_phototroph.loc[diat_summer_phototroph['Species'] == species, 'Temperature Preference'] = 'Warm'
                # remove entry from diat_winter_phototroph
                diat_winter_phototroph = diat_winter_phototroph[diat_winter_phototroph['Species'] != species]
                # diat_winter_phototroph.drop(diat_winter_phototroph[diat_winter_phototroph['Species']==species].index, inplace=True)
            plt.close()
# save new diat_winter_phototroph to a csv file
diat_winter_phototroph.to_csv('diat_winter_phototroph.csv', index=False)
diat_summer_phototroph.to_csv('diat_summer_phototroph.csv', index=False)
diat_winter_phototroph_df['diat_winter_phototroph']= df[diat_winter_phototroph['Species']].sum(axis=1)
diat_winter_mixotroph_df['diat_winter_mixotroph'] = df[diat_winter_mixotroph['Species']].sum(axis=1)
diat_summer_phototroph_df['diat_summer_phototroph'] = df[diat_summer_phototroph['Species']].sum(axis=1)
diat_summer_mixotroph_df['diat_summer_mixotroph'] = df[diat_summer_mixotroph['Species']].sum(axis=1)
# add standard deviation to the dataframe
diat_winter_phototroph_df['diat_winter_phototroph'+'_STD'] = df[diat_winter_phototroph['Species']].std(axis=1).mean()
diat_winter_mixotroph_df['diat_winter_mixotroph'+'_STD'] = df[diat_winter_mixotroph['Species']].std(axis=1).mean()
diat_summer_phototroph_df['diat_summer_phototroph'+'_STD'] = df[diat_summer_phototroph['Species']].std(axis=1).mean()
diat_summer_mixotroph_df['diat_summer_mixotroph'+'_STD'] = df[diat_summer_mixotroph['Species']].std(axis=1).mean()
# # merged dataframes with temperature data
#
plot_with_env(diat_winter_phototroph_df, df_temp,'diat_winter_phototroph' , '10m_mean', 
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/winter_diatoms_phototrophs.png', bins = 1, savefig=savefig)

plot_with_env(diat_winter_mixotroph_df, df_temp,'diat_winter_mixotroph' , '10m_mean', 
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/winter_diatoms_mixotrophs.png', bins = 1,savefig=savefig)

plot_with_env(diat_summer_phototroph_df, df_temp,'diat_summer_phototroph' , '10m_mean', 
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/summer_diatoms_phototrophs.png',bins = 1, savefig=savefig)

plot_with_env(diat_summer_mixotroph_df, df_temp,'diat_summer_mixotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/summer_diatoms_mixotrophs.png',bins = 1, savefig=savefig)

# plot against salinity
plot_with_env(diat_winter_phototroph_df, df_sal,'diat_winter_phototroph' , '10m_mean',
              'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/winter_diatoms_phototrophs_salinity.png',bins = .1, savefig=savefig)
plot_with_env(diat_winter_mixotroph_df, df_sal,'diat_winter_mixotroph' , '10m_mean',
              'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/winter_diatoms_mixotrophs_salinity.png',bins = .1, savefig=savefig)
plot_with_env(diat_summer_phototroph_df, df_sal,'diat_summer_phototroph' , '10m_mean', 
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/summer_diatoms_phototrophs_salinity.png',bins = .1, savefig=savefig)
plot_with_env(diat_summer_mixotroph_df, df_sal,'diat_summer_mixotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/summer_diatoms_mixotrophs_salinity.png',bins = .1, savefig=savefig)
# plot against nutrients
nut_bins = {'NITRITE':0.1, 'NITRATE+NIT':2, 'AMMONIA':.2, 'SILICATE':.5, 'PHOSPHATE':.1}
for col in df_nut.columns:
    # drop any rows with NaN values
    df_nut_2write = df_nut.reset_index(level=1)
    df_nut_2write = df_nut_2write[['Depth',col]].dropna()
    # select depths less than 11
    df_nut_2write = df_nut_2write[df_nut_2write['Depth'] < 11]
    # average the data for each date and depth
    df_nut_2write = df_nut_2write.groupby([df_nut_2write.index.get_level_values(0)]).mean()
    # remove 10:00:00 from the index
    df_nut_2write.index = df_nut_2write.index - pd.Timedelta('10 hours')
    # rename the index to DATE
    df_nut_2write.index.name = 'DATE'
    # drop 
    plot_with_env(diat_winter_phototroph_df, df_nut_2write,'diat_winter_phototroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/winter_diatoms_phototrophs_{col}.png',bins=nut_bins[col], savefig=savefig)

    plot_with_env(diat_winter_mixotroph_df, df_nut_2write,'diat_winter_mixotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/winter_diatoms_mixotrophs{col}.png',bins=nut_bins[col], savefig=savefig)
    plot_with_env(diat_summer_phototroph_df, df_nut_2write,'diat_summer_phototroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/summer_diatoms_phototrophs_{col}.png',bins=nut_bins[col], savefig=savefig)
    plot_with_env(diat_summer_mixotroph_df, df_nut_2write,'diat_summer_mixotroph' , col, f'Probability of high biomass with {col}',
                     col, 'Probability', f'{fig_dir}/summer_diatoms_mixotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)

# merge the dataframes with temperature data
diat_winter_phototroph_df = diat_winter_phototroph_df.sort_index()
diat_winter_mixotroph_df = diat_winter_mixotroph_df.sort_index()
diat_summer_phototroph_df = diat_summer_phototroph_df.sort_index()
diat_summer_mixotroph_df = diat_summer_mixotroph_df.sort_index()


# add 10 hours to the index
diat_winter_phototroph_df.index = diat_winter_phototroph_df.index + pd.Timedelta('10 hours')
diat_winter_mixotroph_df.index = diat_winter_mixotroph_df.index + pd.Timedelta('10 hours')
diat_summer_phototroph_df.index = diat_summer_phototroph_df.index + pd.Timedelta('10 hours')
diat_summer_mixotroph_df.index = diat_summer_mixotroph_df.index + pd.Timedelta('10 hours')
# drop duplicates
diat_winter_phototroph_df = diat_winter_phototroph_df[~diat_winter_phototroph_df.index.duplicated(keep='first')]
diat_winter_mixotroph_df = diat_winter_mixotroph_df[~diat_winter_mixotroph_df.index.duplicated(keep='first')]
diat_summer_phototroph_df = diat_summer_phototroph_df[~diat_summer_phototroph_df.index.duplicated(keep='first')]
diat_summer_mixotroph_df = diat_summer_mixotroph_df[~diat_summer_mixotroph_df.index.duplicated(keep='first')]
# plot lognormal distribution 
plot_lognorm_dist(diat_winter_phototroph_df, 'diat_winter_phototroph', f'Diatom Winter Phototroph distribution', 'Diatom Winter Phototroph (mg/m3)', 'Density', f'{fig_dir}/diat_winter_phototroph_distribution.png', savefig=savefig)
plot_lognorm_dist(diat_winter_mixotroph_df, 'diat_winter_mixotroph', f'Diatom Winter Mixotroph distribution', 'Diatom Winter Mixotroph (mg/m3)', 'Density', f'{fig_dir}/diat_winter_mixotroph_distribution.png', savefig=savefig)
plot_lognorm_dist(diat_summer_phototroph_df, 'diat_summer_phototroph', f'Diatom Summer Phototroph distribution', 'Diatom Summer Phototroph (mg/m3)', 'Density', f'{fig_dir}/diat_summer_phototroph_distribution.png', savefig=savefig)
plot_lognorm_dist(diat_summer_mixotroph_df, 'diat_summer_mixotroph', f'Diatom Summer Mixotroph distribution', 'Diatom Summer Mixotroph (mg/m3)', 'Density', f'{fig_dir}/diat_summer_mixotroph_distribution.png', savefig=savefig)
# write each variable to a GOTM format file
write_parsac_format_singleDepth(f"diat_winter_phototroph.dat", diat_winter_phototroph_df, 'diat_winter_phototroph', 'mg/m3','diat_winter_phototroph')
write_parsac_format_singleDepth(f"diat_winter_mixotroph.dat", diat_winter_mixotroph_df, 'diat_winter_mixotroph', 'mg/m3','diat_winter_mixotroph')
write_parsac_format_singleDepth(f"diat_summer_phototroph.dat", diat_summer_phototroph_df, 'diat_summer_phototroph', 'mg/m3','diat_summer_phototroph')
write_parsac_format_singleDepth(f"diat_summer_mixotroph.dat", diat_summer_mixotroph_df, 'diat_summer_mixotroph', 'mg/m3','diat_summer_mixotroph')

# Split diatoms into summer and winter groups
winter_grp= ["Chaetoceros socialis", "Guinardia delicatula","Lauderia annulata", "Guinardia striata (large)","Guinardia flaccida"]
summer_grp= ["Proboscia alata", "Detonula pumila","Thalassiosira rotula","Chaetoceros debilis","Leptocylindrus danicus","Proboscia alata","Dactyliosolen fragilissimus"]
summer_df_grp = pd.DataFrame()
winter_df_grp = pd.DataFrame()
summer_df_grp['summer_diatoms']= df[summer_grp].sum(axis=1)
winter_df_grp['winter_diatoms'] = df[winter_grp].sum(axis=1)
summer_df_grp['summer_diatoms'+'_STD'] = df[summer_grp].std(axis=1).mean()
winter_df_grp['winter_diatoms'+'_STD'] = df[winter_grp].std(axis=1).mean()
# set the STD column to a minimum of std_min
mask = summer_df_grp['summer_diatoms'+'_STD'] < std_min
summer_df_grp.loc[mask, 'summer_diatoms'+'_STD'] = std_min
mask = winter_df_grp['winter_diatoms'+'_STD'] < std_min
winter_df_grp.loc[mask, 'winter_diatoms'+'_STD'] = std_min
# plot against temperature
plot_with_env(summer_df_grp, df_temp,'summer_diatoms' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/summer_diatoms.png', bins = 1, savefig=savefig)
plot_with_env(winter_df_grp, df_temp,'winter_diatoms' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/winter_diatoms.png', bins = 1, savefig=savefig)
summer_df_grp.index = summer_df_grp.index + pd.Timedelta('10 hours')
winter_df_grp.index = winter_df_grp.index + pd.Timedelta('10 hours')
# drop duplicates
summer_df_grp = summer_df_grp[~summer_df_grp.index.duplicated(keep='first')]
winter_df_grp = winter_df_grp[~winter_df_grp.index.duplicated(keep='first')]
# plot lognormal distribution
plot_lognorm_dist(summer_df_grp, 'summer_diatoms', f'Summer Diatoms distribution', 'Summer Diatoms (mg/m3)', 'Density', f'{fig_dir}/summer_diatoms_distribution.png', savefig=savefig)
plot_lognorm_dist(winter_df_grp, 'winter_diatoms', f'Winter Diatoms distribution', 'Winter Diatoms (mg/m3)', 'Density', f'{fig_dir}/winter_diatoms_distribution.png', savefig=savefig)
# write each variable to a GOTM format file
write_parsac_format_singleDepth(f"summer_diatoms.dat", summer_df_grp, 'summer_diatoms', 'mg/m3','summer_diatoms')
write_parsac_format_singleDepth(f"winter_diatoms.dat", winter_df_grp, 'winter_diatoms', 'mg/m3','winter_diatoms')
# read dinoflagellates csv file with list of species to group 
dino_modes = pd.read_csv('dinoflagellate_trophic_modes.csv')
# select the species that are stric heterotrophic, mixotrophic and phototrophic
dino_heterotroph = dino_modes[dino_modes['Trophic Mode'] == 'Heterotrophic']
dino_mixotroph = dino_modes[dino_modes['Trophic Mode'] == 'Mixotrophic']
dino_phototroph = dino_modes[dino_modes['Trophic Mode'] == 'Phototrophic']
dino_hetero_df_grp = pd.DataFrame()
dino_mixo_df_grp = pd.DataFrame()
dino_photo_df_grp = pd.DataFrame()
dino_hetero_df_grp['dino_heterotroph']= df[dino_heterotroph['Species']].sum(axis=1)
dino_mixo_df_grp['dino_mixotroph'] = df[dino_mixotroph['Species']].sum(axis=1)
dino_photo_df_grp['dino_phototroph'] = df[dino_phototroph['Species']].sum(axis=1)
dino_hetero_df_grp['dino_heterotroph'+'_STD'] = df[dino_heterotroph['Species']].std(axis=1).mean()
dino_mixo_df_grp['dino_mixotroph'+'_STD'] = df[dino_mixotroph['Species']].std(axis=1).mean()
dino_photo_df_grp['dino_phototroph'+'_STD'] = df[dino_phototroph['Species']].std(axis=1).mean()
# # set the STD column to a minimum of 0.1
# mask = dino_hetero_df_grp['dino_heterotroph'+'_STD'] < std_min
# dino_hetero_df_grp.loc[mask, 'dino_heterotroph'+'_STD'] = std_min
# mask = dino_mixo_df_grp['dino_mixotroph'+'_STD'] < std_min
# dino_mixo_df_grp.loc[mask, 'dino_mixotroph'+'_STD'] = std_min
# mask = dino_photo_df_grp['dino_phototroph'+'_STD'] < std_min
# dino_photo_df_grp.loc[mask, 'dino_phototroph'+'_STD'] = std_min
# # limit maximum value of standard deviation to 20% of the mean
# dino_hetero_df_grp['dino_heterotroph'+'_STD'] = np.minimum(dino_hetero_df_grp['dino_heterotroph'+'_STD'], std_min*dino_hetero_df_grp['dino_heterotroph'])
# dino_mixo_df_grp['dino_mixotroph'+'_STD'] = np.minimum(dino_mixo_df_grp['dino_mixotroph'+'_STD'], std_min*dino_mixo_df_grp['dino_mixotroph'])
# dino_photo_df_grp['dino_phototroph'+'_STD'] = np.minimum(dino_photo_df_grp['dino_phototroph'+'_STD'], std_min*dino_photo_df_grp['dino_phototroph'])
# plot against temperature
plot_with_env(dino_hetero_df_grp, df_temp,'dino_heterotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/dino_heterotrophs.png', bins = 1, savefig=savefig)
plot_with_env(dino_mixo_df_grp, df_temp,'dino_mixotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/dino_mixotrophs.png', bins = 1, savefig=savefig)
plot_with_env(dino_photo_df_grp, df_temp,'dino_phototroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/dino_phototrophs.png', bins = 1, savefig=savefig)
# plot against salinity
plot_with_env(dino_hetero_df_grp, df_sal,'dino_heterotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/dino_heterotrophs_salinity.png', bins = .1, savefig=savefig)
plot_with_env(dino_mixo_df_grp, df_sal,'dino_mixotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/dino_mixotrophs_salinity.png', bins = .1, savefig=savefig)
plot_with_env(dino_photo_df_grp, df_sal,'dino_phototroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/dino_phototrophs_salinity.png', bins = .1, savefig=savefig)
# plot against nutrients
for col in df_nut.columns:
    # drop any rows with NaN values
    df_nut_2write = df_nut.reset_index(level=1)
    df_nut_2write = df_nut_2write[['Depth',col]].dropna()
    # select depths less than 11
    df_nut_2write = df_nut_2write[df_nut_2write['Depth'] < 11]
    # average the data for each date and depth
    df_nut_2write = df_nut_2write.groupby([df_nut_2write.index.get_level_values(0)]).mean()
    # remove 10:00:00 from the index
    df_nut_2write.index = df_nut_2write.index - pd.Timedelta('10 hours')
    # rename the index to DATE
    df_nut_2write.index.name = 'DATE'
    # drop 
    plot_with_env(dino_hetero_df_grp, df_nut_2write,'dino_heterotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/dino_heterotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)

    plot_with_env(dino_mixo_df_grp, df_nut_2write,'dino_mixotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/dino_mixotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)
    plot_with_env(dino_photo_df_grp, df_nut_2write,'dino_phototroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/dino_phototrophs_{col}.png',bins=nut_bins[col], savefig=savefig)
# adjust the index to be the same as the original dataframe
dino_hetero_df_grp.index = dino_hetero_df_grp.index + pd.Timedelta('10 hours')
dino_mixo_df_grp.index = dino_mixo_df_grp.index + pd.Timedelta('10 hours')
dino_photo_df_grp.index = dino_photo_df_grp.index + pd.Timedelta('10 hours')
# drop duplicates
dino_hetero_df_grp = dino_hetero_df_grp[~dino_hetero_df_grp.index.duplicated(keep='first')]
dino_mixo_df_grp = dino_mixo_df_grp[~dino_mixo_df_grp.index.duplicated(keep='first')]
dino_photo_df_grp = dino_photo_df_grp[~dino_photo_df_grp.index.duplicated(keep='first')]
# plot lognormal distribution
plot_lognorm_dist(dino_hetero_df_grp, 'dino_heterotroph', f'Dinoflagellate Heterotroph distribution', 'Dinoflagellate Heterotroph (mg/m3)', 'Density', f'{fig_dir}/dino_heterotroph_distribution.png', savefig=savefig)
plot_lognorm_dist(dino_mixo_df_grp, 'dino_mixotroph', f'Dinoflagellate Mixotroph distribution', 'Dinoflagellate Mixotroph (mg/m3)', 'Density', f'{fig_dir}/dino_mixotroph_distribution.png', savefig=savefig)
plot_lognorm_dist(dino_photo_df_grp, 'dino_phototroph', f'Dinoflagellate Phototroph distribution', 'Dinoflagellate Phototroph (mg/m3)', 'Density', f'{fig_dir}/dino_phototroph_distribution.png', savefig=savefig)
write_parsac_format_singleDepth(f"dino_heterotroph.dat", dino_hetero_df_grp, 'dino_heterotroph', 'mg/m3','dino_heterotroph')
write_parsac_format_singleDepth(f"dino_mixotroph.dat", dino_mixo_df_grp, 'dino_mixotroph', 'mg/m3','dino_mixotroph')
write_parsac_format_singleDepth(f"dino_phototroph.dat", dino_photo_df_grp, 'dino_phototroph', 'mg/m3','dino_phototroph')
# Do the same with the ciliates
ciliate_modes = pd.read_csv('ciliate_trophic_modes.csv')
# select the species that are strict heterotrophic or mixotrophic 
ciliate_heterotroph = ciliate_modes[ciliate_modes['Trophic Mode'] == 'Heterotrophic']
ciliate_mixotroph = ciliate_modes[ciliate_modes['Trophic Mode'] == 'Mixotrophic']
ciliate_hetero_df_grp = pd.DataFrame()
ciliate_mixo_df_grp = pd.DataFrame()
ciliate_hetero_df_grp['ciliate_heterotroph']= df[ciliate_heterotroph['Species']].sum(axis=1)
ciliate_mixo_df_grp['ciliate_mixotroph'] = df[ciliate_mixotroph['Species']].sum(axis=1)
ciliate_hetero_df_grp['ciliate_heterotroph'+'_STD'] = df[ciliate_heterotroph['Species']].std(axis=1).mean()
ciliate_mixo_df_grp['ciliate_mixotroph'+'_STD'] = df[ciliate_mixotroph['Species']].std(axis=1).mean()
# # set the STD column to a minimum of 0.1
# mask = ciliate_hetero_df_grp['ciliate_heterotroph'+'_STD'] < std_min
# ciliate_hetero_df_grp.loc[mask, 'ciliate_heterotroph'+'_STD'] = std_min
# mask = ciliate_mixo_df_grp['ciliate_mixotroph'+'_STD'] < std_min
# ciliate_mixo_df_grp.loc[mask, 'ciliate_mixotroph'+'_STD'] = std_min
# # limit maximum value of standard deviation to 20% of the mean
# ciliate_hetero_df_grp['ciliate_heterotroph'+'_STD'] = np.minimum(ciliate_hetero_df_grp['ciliate_heterotroph'+'_STD'], std_min*ciliate_hetero_df_grp['ciliate_heterotroph'])
# ciliate_mixo_df_grp['ciliate_mixotroph'+'_STD'] = np.minimum(ciliate_mixo_df_grp['ciliate_mixotroph'+'_STD'], std_min*ciliate_mixo_df_grp['ciliate_mixotroph'])
# plot against temperature
plot_with_env(ciliate_hetero_df_grp, df_temp,'ciliate_heterotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/ciliate_heterotrophs.png', bins = 1, savefig=savefig)
plot_with_env(ciliate_mixo_df_grp, df_temp,'ciliate_mixotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/ciliate_mixotrophs.png', bins = 1, savefig=savefig)
# plot against salinity
plot_with_env(ciliate_hetero_df_grp, df_sal,'ciliate_heterotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/ciliate_heterotrophs_salinity.png', bins = .1, savefig=savefig)
plot_with_env(ciliate_mixo_df_grp, df_sal,'ciliate_mixotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/ciliate_mixotrophs_salinity.png', bins = .1, savefig=savefig)
# plot against nutrients
for col in df_nut.columns:
    # drop any rows with NaN values
    df_nut_2write = df_nut.reset_index(level=1)
    df_nut_2write = df_nut_2write[['Depth',col]].dropna()
    # select depths less than 11
    df_nut_2write = df_nut_2write[df_nut_2write['Depth'] < 11]
    # average the data for each date and depth
    df_nut_2write = df_nut_2write.groupby([df_nut_2write.index.get_level_values(0)]).mean()
    # remove 10:00:00 from the index
    df_nut_2write.index = df_nut_2write.index - pd.Timedelta('10 hours')
    # rename the index to DATE
    df_nut_2write.index.name = 'DATE'
    # drop 
    plot_with_env(ciliate_hetero_df_grp, df_nut_2write,'ciliate_heterotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/ciliate_heterotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)

    plot_with_env(ciliate_mixo_df_grp, df_nut_2write,'ciliate_mixotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/ciliate_mixotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)
# adjust the index to be the same as the original dataframe
ciliate_hetero_df_grp.index = ciliate_hetero_df_grp.index + pd.Timedelta('10 hours')
ciliate_mixo_df_grp.index = ciliate_mixo_df_grp.index + pd.Timedelta('10 hours')
# drop duplicates
ciliate_hetero_df_grp = ciliate_hetero_df_grp[~ciliate_hetero_df_grp.index.duplicated(keep='first')]
ciliate_mixo_df_grp = ciliate_mixo_df_grp[~ciliate_mixo_df_grp.index.duplicated(keep='first')]
# plot lognormal distribution
plot_lognorm_dist(ciliate_hetero_df_grp, 'ciliate_heterotroph', f'Ciliate Heterotroph distribution', 'Ciliate Heterotroph (mg/m3)', 'Density', f'{fig_dir}/ciliate_heterotroph_distribution.png', savefig=savefig)
plot_lognorm_dist(ciliate_mixo_df_grp, 'ciliate_mixotroph', f'Ciliate Mixotroph distribution', 'Ciliate Mixotroph (mg/m3)', 'Density', f'{fig_dir}/ciliate_mixotroph_distribution.png', savefig=savefig)
# write each variable to a GOTM format file
write_parsac_format_singleDepth(f"ciliate_heterotroph.dat", ciliate_hetero_df_grp, 'ciliate_heterotroph', 'mg/m3','ciliate_heterotroph')
write_parsac_format_singleDepth(f"ciliate_mixotroph.dat", ciliate_mixo_df_grp, 'ciliate_mixotroph', 'mg/m3','ciliate_mixotroph')
# read marine flagellates
flagellate_modes =  pd.read_csv('marine_flagellates_trophic_modes.csv')
# select the species that are strict heterotrophic, mixotrophic and phototrophic
flagellate_heterotroph = flagellate_modes[flagellate_modes['Trophic Mode'] == 'Heterotroph']
flagellate_mixotroph = flagellate_modes[flagellate_modes['Trophic Mode'] == 'Mixotroph']
flagellate_phototroph = flagellate_modes[flagellate_modes['Trophic Mode'] == 'Autotroph']
flagellate_hetero_df_grp = pd.DataFrame()
flagellate_mixo_df_grp = pd.DataFrame()
flagellate_photo_df_grp = pd.DataFrame()
flagellate_hetero_df_grp['flagellate_heterotroph']= df[flagellate_heterotroph['Species']].sum(axis=1)
flagellate_mixo_df_grp['flagellate_mixotroph'] = df[flagellate_mixotroph['Species']].sum(axis=1)
flagellate_photo_df_grp['flagellate_phototroph'] = df[flagellate_phototroph['Species']].sum(axis=1)
flagellate_hetero_df_grp['flagellate_heterotroph'+'_STD'] = df[flagellate_heterotroph['Species']].std(axis=1).mean()
flagellate_mixo_df_grp['flagellate_mixotroph'+'_STD'] = df[flagellate_mixotroph['Species']].std(axis=1).mean()
flagellate_photo_df_grp['flagellate_phototroph'+'_STD'] = df[flagellate_phototroph['Species']].std(axis=1).mean()
# # set the STD column to a minimum of 0.1
# mask = flagellate_hetero_df_grp['flagellate_heterotroph'+'_STD'] < std_min
# flagellate_hetero_df_grp.loc[mask, 'flagellate_heterotroph'+'_STD'] = std_min
# mask = flagellate_mixo_df_grp['flagellate_mixotroph'+'_STD'] < std_min
# flagellate_mixo_df_grp.loc[mask, 'flagellate_mixotroph'+'_STD'] = std_min
# mask = flagellate_photo_df_grp['flagellate_phototroph'+'_STD'] < std_min
# flagellate_photo_df_grp.loc[mask, 'flagellate_phototroph'+'_STD'] = std_min
# # limit maximum value of standard deviation to 20% of the mean
# flagellate_hetero_df_grp['flagellate_heterotroph'+'_STD'] = np.minimum(flagellate_hetero_df_grp['flagellate_heterotroph'+'_STD'], std_min*flagellate_hetero_df_grp['flagellate_heterotroph'])
# flagellate_mixo_df_grp['flagellate_mixotroph'+'_STD'] = np.minimum(flagellate_mixo_df_grp['flagellate_mixotroph'+'_STD'], std_min*flagellate_mixo_df_grp['flagellate_mixotroph'])
# flagellate_photo_df_grp['flagellate_phototroph'+'_STD'] = np.minimum(flagellate_photo_df_grp['flagellate_phototroph'+'_STD'], std_min*flagellate_photo_df_grp['flagellate_phototroph'])
# plot against temperature
plot_with_env(flagellate_hetero_df_grp, df_temp,'flagellate_heterotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/flagellate_heterotrophs.png', bins = 1, savefig=savefig)
plot_with_env(flagellate_mixo_df_grp, df_temp,'flagellate_mixotroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/flagellate_mixotrophs.png', bins = 1, savefig=savefig)
plot_with_env(flagellate_photo_df_grp, df_temp,'flagellate_phototroph' , '10m_mean',
              'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/flagellate_phototrophs.png', bins = 1, savefig=savefig)
# plot against salinity
plot_with_env(flagellate_hetero_df_grp, df_sal,'flagellate_heterotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/flagellate_heterotrophs_salinity.png', bins = .1, savefig=savefig)
plot_with_env(flagellate_mixo_df_grp, df_sal,'flagellate_mixotroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/flagellate_mixotrophs_salinity.png', bins = .1, savefig=savefig)
plot_with_env(flagellate_photo_df_grp, df_sal,'flagellate_phototroph' , '10m_mean',
                'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/flagellate_phototrophs_salinity.png', bins = .1, savefig=savefig)
# plot against nutrients
for col in df_nut.columns:
    # drop any rows with NaN values
    df_nut_2write = df_nut.reset_index(level=1)
    df_nut_2write = df_nut_2write[['Depth',col]].dropna()
    # select depths less than 11
    df_nut_2write = df_nut_2write[df_nut_2write['Depth'] < 11]
    # average the data for each date and depth
    df_nut_2write = df_nut_2write.groupby([df_nut_2write.index.get_level_values(0)]).mean()
    # remove 10:00:00 from the index
    df_nut_2write.index = df_nut_2write.index - pd.Timedelta('10 hours')
    # rename the index to DATE
    df_nut_2write.index.name = 'DATE'
    # drop 
    plot_with_env(flagellate_hetero_df_grp, df_nut_2write,'flagellate_heterotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/flagellate_heterotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)

    plot_with_env(flagellate_mixo_df_grp, df_nut_2write,'flagellate_mixotroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/flagellate_mixotrophs_{col}.png',bins=nut_bins[col], savefig=savefig)
    plot_with_env(flagellate_photo_df_grp, df_nut_2write,'flagellate_phototroph' , col, f'Probability of high biomass with {col}',
                   col, 'Probability', f'{fig_dir}/flagellate_phototrophs_{col}.png',bins=nut_bins[col], savefig=savefig)
# adjust the index to be the same as the original dataframe
flagellate_hetero_df_grp.index = flagellate_hetero_df_grp.index + pd.Timedelta('10 hours')
flagellate_mixo_df_grp.index = flagellate_mixo_df_grp.index + pd.Timedelta('10 hours')
flagellate_photo_df_grp.index = flagellate_photo_df_grp.index + pd.Timedelta('10 hours')
# drop duplicates
flagellate_hetero_df_grp = flagellate_hetero_df_grp[~flagellate_hetero_df_grp.index.duplicated(keep='first')]
flagellate_mixo_df_grp = flagellate_mixo_df_grp[~flagellate_mixo_df_grp.index.duplicated(keep='first')]
flagellate_photo_df_grp = flagellate_photo_df_grp[~flagellate_photo_df_grp.index.duplicated(keep='first')]
# plot lognormal distribution
plot_lognorm_dist(flagellate_hetero_df_grp, 'flagellate_heterotroph', f'Flagellate Heterotroph distribution', 'Flagellate Heterotroph (mg/m3)', 'Density', f'{fig_dir}/flagellate_heterotroph_distribution.png', savefig=savefig)
plot_lognorm_dist(flagellate_mixo_df_grp, 'flagellate_mixotroph', f'Flagellate Mixotroph distribution', 'Flagellate Mixotroph (mg/m3)', 'Density', f'{fig_dir}/flagellate_mixotroph_distribution.png', savefig=savefig)
plot_lognorm_dist(flagellate_photo_df_grp, 'flagellate_phototroph', f'Flagellate Phototroph distribution', 'Flagellate Phototroph (mg/m3)', 'Density', f'{fig_dir}/flagellate_phototroph_distribution.png', savefig=savefig)
# write each variable to a GOTM format file
write_parsac_format_singleDepth(f"flagellate_heterotroph.dat", flagellate_hetero_df_grp, 'flagellate_heterotroph', 'mg/m3','flagellate_heterotroph')
write_parsac_format_singleDepth(f"flagellate_mixotroph.dat", flagellate_mixo_df_grp, 'flagellate_mixotroph', 'mg/m3','flagellate_mixotroph')
write_parsac_format_singleDepth(f"flagellate_phototroph.dat", flagellate_photo_df_grp, 'flagellate_phototroph', 'mg/m3','flagellate_phototroph')

# read chlorophyll data from excel file
df_chla =  pd.read_excel("CHN_L4_1988-2019.xlsx")  
grp_name = ' chl a (ug L-1)'
# set date as index
df_chla.set_index('Date', inplace=True)
# extract grp biomass        # remove rows that have index as NaN
df_chla = df_chla[~df_chla.index.isna()]
# filtered values only appear since 2004
# rename Depth (metres) to Depth
df_chla.rename(columns={' Depth (metres)':'Depth'}, inplace=True)
# add time to date index for all entries as 10:00:00
df_chla.index = df_chla.index + pd.Timedelta('10 hours')
df_chla.rename(columns={grp_name:'total_chl'}, inplace=True)
grp_name = 'total_chl'
df_chla['Depth'] = df_chla['Depth']*-1
# make rows with zeros non-negative but only those
# df_chla.loc[df_chla['Depth'] == 0, 'Depth'] = 0
# write each variable to a GOTM format file

# force column to numeric
df_chla = df_chla.apply(pd.to_numeric, errors='coerce')
# df_chla[grp_name+'_STD'] = df_chla[grp_name].std(axis=0)
df_chla = df_chla[['Depth',grp_name]]
# convert non numeric values to NaNs
# drop rows with NaNs
df_chla = df_chla.dropna()
# plot lognormal distribution
plot_lognorm_dist(df_chla, grp_name, f'Chlorophyll distribution', 'Chlorophyll (mg/m3)', 'Density', f'{fig_dir}/chl_distribution.png', savefig=savefig)
# for L4 only: data is over the full water column so needs scaling back to top 10m to match phytoplankton?
write_parsac_format(f"{grp_name}.dat", df_chla, grp_name, 'mg/m3', grp_name, 0.1)

# write_parsac_format_singleDepth("CHLOROPHYL.dat", df_chla, grp_name, 'mg/m3',grp_name)

""" reads L4 zooplankton biomass data from BODC"""
inputfile = 'L4_zooplankton_time_series_biomass_1988-2020_v24112021.xlsx'
# read in the zooplankton data
sheetname = 'biomass micrograms C m-3' 
colnames_row = 22
cols2read = 'D,BB,BC,BD,BE,BF,BH,BI,BJ,BK,BL,BM,BN,BO,BP'
# add columns BE, BI, BL, BM, BN, BO and BP together at readtime
grp = ['BI','BL','BM','BN','BO','BP']
# convert column names in excel to numbers
df_zoo = pd.read_excel(inputfile, sheet_name=sheetname, header=colnames_row, usecols=cols2read)
# rename columns 'name' and 'Unnamed: 4' to 'DATE' and 'season'
df_zoo.rename(columns={'name':'DATE'}, inplace=True)
# drop rows with NaNs in 'season' column or drop rows 0:2
# df = df.dropna(subset=['season'])
df_zoo = df_zoo.drop(df_zoo.index[0:3])
# set date as index
df_zoo.set_index('DATE', inplace=True)
# make DATE index a datetime object
df_zoo.index = pd.to_datetime(df_zoo.index)
df_zoo.index = df_zoo.index + pd.Timedelta('10 hours')
# add columns in grp using the indices in cols2read 
# Print actual column names to check their positions
print("Actual column names:", df_zoo.columns.tolist())
# Define column indices to sum by comparing cols2read with entries in grp
# minus one to accound for not reading column D which is the index
grp_indices = [col-1 for col, idx in enumerate(cols2read.split(',')) if idx in grp]
# Get actual column names by position
grp_columns = [df_zoo.columns[i] for i in grp_indices if i < len(df_zoo.columns)]
# drop duplicates
df_zoo = df_zoo[~df_zoo.index.duplicated(keep='first')]

grp_name = 'total_mid_metazoa'
# Sum the selected columns and create a new column
df_zoo[grp_name] = df_zoo[grp_columns].sum(axis=1)
df_zoo[grp_name+'_STD'] = df_zoo[grp_name].std(axis=0)/2
# set the STD column to a minimum of 0.1
mask = df_zoo[grp_name+'_STD'] < std_min
df_zoo.loc[mask, grp_name+'_STD'] = std_min
# limit maximum value of standard deviation to 20% of the mean
df_zoo[grp_name+'_STD'] = np.minimum(df_zoo[grp_name+'_STD'], std_min*df_zoo[grp_name])
grp_name2 = 'total_large_metazoa'
# Sum the selected columns and create a new column
df_zoo[grp_name2] = df_zoo[['Total Chaetognath','Total Siphonophorae']].sum(axis=1)
# standard deviation
df_zoo[grp_name2+'_STD'] = df_zoo[grp_name2].std(axis=0)/2
# set the STD column to a minimum of 0.1
mask = df_zoo[grp_name2+'_STD'] < std_min
df_zoo.loc[mask, grp_name2+'_STD'] = std_min
# limit maximum value of standard deviation to 20% of the mean
df_zoo[grp_name2+'_STD'] = np.minimum(df_zoo[grp_name2+'_STD'], std_min*df_zoo[grp_name2])
grp_name3 = 'total_decapoda_metazoa'
# Sum the selected columns and create a new column
df_zoo[grp_name3] = df_zoo['Total Decapoda']
# standard deviation
df_zoo[grp_name3+'_STD'] = std_min*df_zoo[grp_name3].mean(axis=0)
grp_name4 = 'total_appendicularia'
df_zoo[grp_name4] = df_zoo['Total Appendicularia']
# standard deviation
df_zoo[grp_name4+'_STD'] = std_min*df_zoo[grp_name4].mean(axis=0)

for grp_name in [grp_name, grp_name2, grp_name3, grp_name4]:
    # extract grp biomass
    df_zoo_grp = df_zoo[[grp_name, grp_name+'_STD']]
    # apply scaling factor for ug to mg
    # convert ug to mg
    df_zoo_grp.loc[:,grp_name] = df_zoo_grp.loc[:,grp_name]/1000
    df_zoo_grp.loc[:,grp_name+'_STD'] = df_zoo_grp.loc[:,grp_name+'_STD']/1000
    # mean STD the median value
    df_zoo_grp[grp_name+'_STD'] = df_zoo_grp[grp_name+'_STD'].median()
    # force column to numeric
    # df_zoo = pd.to_numeric(df_zoo, errors='coerce')
    # drop rows with NaNs
    df_zoo_grp = df_zoo_grp.dropna()
    # coarce to numeric
    df_zoo_grp = df_zoo_grp.apply(pd.to_numeric, errors='coerce')
    # plot lognormal distribution
    plot_lognorm_dist(df_zoo_grp, grp_name, f'Zooplankton {grp_name} distribution', 'Zooplankton (mg/m3)', 'Density', f'{fig_dir}/{grp_name}_distribution.png', savefig=savefig)
    # for L4 only: data is over the full water column so needs scaling back to top 10m to match phytoplankton?
    write_parsac_format_singleDepth(f"{grp_name}.dat", df_zoo_grp, grp_name, 'mg/m3',grp_name)
    # remove the 10:00:00 from the index
    df_zoo_grp.index = df_zoo_grp.index - pd.Timedelta('10 hours')
    # plot against temperature
    plot_with_env(df_zoo_grp, df_temp,grp_name , '10m_mean',
                  f'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/{grp_name}.png', bins = 1, savefig=savefig)
    # plot against salinity
    plot_with_env(df_zoo_grp, df_sal,grp_name , '10m_mean',
                    f'Probability of high biomass with Salinity', 'Salinity', 'Probability', f'{fig_dir}/{grp_name}_salinity.png', bins = .1, savefig=savefig)




# Read AFC data from L4 data request
# list files in L4_AFC starting with L4_AFC*csv or xlss
csvfiles = [f for f in os.listdir('L4_AFC') if f.startswith('L4_AFC') and (f.endswith('.csv') or f.endswith('.xlsx'))]
# conversion factors from cell numbers to mg C/m3
# Description in L4_Medians_Summy_WCO_Data_Paper.xlsx
AFC_ESD = {'SYN':1.72,'PEUK':1.83,'NEUK':5.40,'COCCO':11.90,'CRYPTO':5.48,'PCYSTIS':4.95,'DINO':15.05,'HNAN':0.5,'HNA':0.5,'LNA':0.5}
AFC_C = {'SYN':0.22,'PEUK':0.22,'NEUK':0.22,'COCCO':0.285,'CRYPTO':0.22,'PCYSTIS':0.22,'DINO':0.22,'HNAN':0.22,'HNA':0.22,'LNA':0.22}
# include conversion from pg to mg C
# 1 pg = 1e-12 g = 1e-9 mg and ml tp m3
# 1 ml = 1e-6 m3

convert_cells2C = lambda x,y:  1e-3*x*AFC_C[y]*4/3*np.pi * (AFC_ESD[y]/2)**3 
# read each file into a dataframe and concatenate
df_a = pd.DataFrame()
# columns to keep in each dataframe
cols2keep = ['Depth'] + list(AFC_C.keys()) + [name+"_var" for name in list(AFC_C.keys())]
for file in csvfiles:
    file_path = os.path.join('L4_AFC', file)
    if file.endswith('.csv'):
        # file formats change over time so check the year in the file name
        # format 1 is for years 2007 to 2010 inclusive
        if '2007' in file or '2008' in file or '2009' in file or '2010' in file:
            # skip 13 rows and next line is the header
            df_tmp = pd.read_csv(file_path, skiprows=13, encoding='latin1')
        # format 2 is for years 2011 to 2013 inclusive
        elif '2011' in file or '2012' in file:
            # skip 12 rows and next line is the header
            df_tmp = pd.read_csv(file_path, skiprows=14, encoding='latin1')
        # format 3 is for years 2014 to 2015 inclusive
        elif '2013' in file or '2014' in file or '2015' in file:
            # skip 12 rows and next line is the header
            df_tmp = pd.read_csv(file_path, skiprows=13, encoding='latin1')
        # Rename columns with Date in name to Date
        for col in df_tmp.columns:
            if 'Date' in col or 'DATE' in col or 'yyyy-mm' in col:
                df_tmp.rename(columns={col:'Date'}, inplace=True)
            # rename duplicate columns names (they have .1 in the name) to name subsituting the .1 with _var
            elif '.1' in col:
                df_tmp.rename(columns={col:col.replace('.1','_var')}, inplace=True)
            elif '_Var' in col:
                df_tmp.rename(columns={col:col.replace('_Var', '_var')}, inplace=True)
            elif '[cells/mL]' in col:
                df_tmp.rename(columns={col:col.replace('[cells/mL]','')}, inplace=True)
            elif "DEPTH" in col.upper():
            # rename Depth [m] to Depth
                df_tmp.rename(columns={col:'Depth'}, inplace=True)
        # set Date as index
        df_tmp.set_index('Date', inplace=True)
        # convert date index to datetime
        try:
            df_tmp.index = pd.to_datetime(df_tmp.index, format='%d/%m/%Y')
        except ValueError:
            # try another format
            df_tmp.index = pd.to_datetime(df_tmp.index, format='%Y-%m-%d')
        # df_tmp.index = pd.to_datetime(df_tmp.index)
        # add time to date index for all entries as 10:00:00
        df_tmp.index = df_tmp.index + pd.Timedelta('10 hours')
        # remove "?" from column names
        df_tmp.columns = df_tmp.columns.str.replace('?', '')
        # drop columns that are not numeric
        df_tmp = df_tmp.apply(pd.to_numeric, errors='coerce')
        # convert any negative numbers to NaN
        df_tmp[df_tmp < 0] = np.nan
        # convert cell concentration to mg C/m3 on the column names in AFC_R
    elif file.endswith('.xlsx'):
        df_tmp = pd.read_excel(file_path, sheet_name='AFC_Data')
        # rename columns
        for col in df_tmp.columns:
            if 'Date' in col or 'DATE' in col or 'yyyy-mm' in col:
                df_tmp.rename(columns={col:'Date'}, inplace=True)
            # rename duplicate columns names (they have .1 in the name) to name subsituting the .1 with _var
            elif '.1' in col:
                df_tmp.rename(columns={col:col.replace('.1','_var')}, inplace=True)
            elif '_Var' in col:
                df_tmp.rename(columns={col:col.replace('_Var', '_var')}, inplace=True)
            elif '[cells/mL]' in col:
                df_tmp.rename(columns={col:col.replace('[cells/mL]','')}, inplace=True)
            elif "DEPTH" in col.upper():
            # rename Depth [m] to Depth
                df_tmp.rename(columns={col:'Depth'}, inplace=True)
        # set Date as index
        df_tmp.set_index('Date', inplace=True)
        # convert date index to datetime
        df_tmp.index = pd.to_datetime(df_tmp.index, format='%d/%m/%Y')
        # add time to date index for all entries as 10:00:00
        df_tmp.index = df_tmp.index + pd.Timedelta('10 hours')
        # drop columns that are not numeric
        df_tmp = df_tmp.apply(pd.to_numeric, errors='coerce')
        # remove "?" from column names
        df_tmp.columns = df_tmp.columns.str.replace('?', '')
        # convert any negative numbers to NaN
        df_tmp[df_tmp < 0] = np.nan
    else:
        print('File type not supported')
        sys.exit(1)
    # convert cell concentration to mg C/m3 on the column names in AFC_R
    for col in df_tmp.columns:
        if col in AFC_C.keys() or col.strip('_var') in AFC_C.keys():
            # convert the column name to mg C/m3
            df_tmp[col] = df_tmp[col].apply(lambda x: convert_cells2C(x, col.strip('_var')))
            # keep columns in cols2keep
    df_tmp = df_tmp[cols2keep]
    # drop duplicates
    df_tmp = df_tmp.dropna()
    # add depth as a secondary index
    df_tmp.set_index('Depth', append=True, inplace=True)
    # drop duplicates
    df_tmp = df_tmp[~df_tmp.index.duplicated(keep='first')]
    # remove Depth as index
    df_tmp = df_tmp.reset_index(level=1)
    # add the dataframe to the list
    df_a = pd.concat([df_a, df_tmp])
# order df_a by index
df_a.sort_index(inplace=True)
# write out each column to a file
# Add total bacteria as LNA+HNA
df_a['bacteria'] = df_a['LNA'] + df_a['HNAN']
df_a['bacteria_var'] = df_a['LNA_var'] + df_a['HNAN_var']
for grp_name in list(AFC_C.keys())+  list(['bacteria']):
    # check if the column name is in the dataframe
    if grp_name in df_a.columns:
        df_a_grp = df_a[['Depth', grp_name, grp_name+'_var']]
        # limit _var to 0.1
        mask = df_a_grp[grp_name+'_var'] < std_min
        # set the value to 0.1
        df_a_grp.loc[mask, grp_name+'_var'] = std_min
        # convert depth to negative
        # df_a_grp['Depth'] = df_a_grp['Depth'].apply(lambda x: x*-1)
        df_a_grp.loc[:,'Depth'] = df_a_grp.loc[:,'Depth']*-1
        # write each variable to a GOTM format file
        with open(grp_name+'.dat', "w") as f:
            f.write(f'# Date as yyyy-mm-dd HH:MM:SS {grp_name}  mg/m3 standard_deviation \n')
            # write each line as date, depth, value and standard deviation
            for date, group in df_a_grp.groupby("Date"):
                # Write depth-value data with value to 2 decimal points
                group = group.round(2)
                # reset index
                group = group.reset_index()
                # add standard deviation as a new column 
                group['Date'] = date
                group[['Date', "Depth", grp_name, grp_name+'_var']].to_csv(f, sep="\t", index=False, header=False,float_format="%.4f")
        # plot against temperature
        # remove 10:00:00 from the index
        df_a_grp.index = df_a_grp.index - pd.Timedelta('10 hours')
        # rename the index to DATE
        df_a_grp.index.name = 'DATE'
        # reset Depth index
        # df_a_grp = df_a_grp.reset_index(level=1)
        # select depths less than 11
        df_a_grp = df_a_grp[-df_a_grp['Depth'] < 11]
        # average the data for each date and depth
        df_a_grp = df_a_grp.groupby([df_a_grp.index.get_level_values(0)]).mean()
        # plot lognormal distribution
        plot_lognorm_dist(df_a_grp, grp_name, f'AFC {grp_name} distribution', 'AFC (mg/m3)', 'Density', f'{fig_dir}/{grp_name}_distribution.png', savefig=savefig)
        plot_with_env(df_a_grp, df_temp,grp_name , '10m_mean',
                      f'Probability of high biomass with Temperature', 'Temperature C', 'Probability', f'{fig_dir}/{grp_name}.png', bins = 1, savefig=savefig)


# df.index = df.index + pd.Timedelta('10 hours')

# # select index from df_a that is in df
# df_with_df_a = df[df.index.isin(df_a.index)]
# # rename 'DEPTH (m)' to Depth
# df_with_df_a.rename(columns={'DEPTH (m)':'Depth'}, inplace=True)
# # select depths less than 15 and average 
# # select depths less than 15 and average
# df_a_10m = df_a[df_a['Depth'] < 15].groupby('Date').mean()
# # plot some data on a 3x1 grid
# fig, ax = plt.subplots(3, 1, figsize=(10, 6), sharex=True)
# # plot df_a10m and df_with_df_a for each PCYSTIS, DINOS and COCCO
# vars2plot = {'PCYSTIS':'PHAEOCYSTIS', 'DINO':'DINOFLAGELLATES', 'COCCO':'COCCOLITHOPHORID'}
# idx = 0
# for i, (var_a, var_df) in enumerate(vars2plot.items()):
#     df_merged = pd.merge(df_with_df_a[var_df], df_a_10m[var_a], left_index=True, right_index=True, suffixes=('_df', '_df_a'))
#     # drop nans
#     df_merged = df_merged.dropna()
#     ax[i].plot(df_merged[var_a], df_merged[var_df], '.', color='blue',  label=var_df)
#     # plot the line of best fit
#     m, b = np.polyfit(df_merged[var_a], df_merged[var_df], 1)
#     ax[i].plot(df_merged[var_a], m*df_merged[var_a] + b, color='blue', label=f'fit: {m:.2f}x + {b:.2f}')
#     # set figure tight
#     ax[i].set_title(f'{var_a} vs {var_df}')
#     ax[i].set_ylabel('Microscopy')
#     ax[i].legend()

# ax[i].set_xlabel('AFC')
# if savefig:
#     plt.savefig(f'{fig_dir}/AFC_vs_microscopy.png')
#     plt.show()


# # plot df_a  PCYSTIS and 'PHAEOCYSTIS' in df
# fig, ax = plt.subplots(figsize=(10, 6))
# # plot one line per depth in each dataframe 
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['PCYSTIS'], '.-', color='blue',  label='AFC PCYSTIS')
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['PCYSTIS'], '.', color='blue')
# ax.plot(df.index, df['PHAEOCYSTIS'], '--', color='red', label='Microscopy PHAEOCYSTIS')
# # set xlimit to limit of df_a
# ax.set_xlim(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.min(), df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.max())
# ax.set_title('AFC vs microscopy')
# ax.set_xlabel('Date')
# ax.set_ylabel('Carbon biomass (mg/m3)')
# ax.legend()
# if savefig:
#     plt.savefig(f'{fig_dir}/Phaeocystis_AFC_vs_microscopy.png')
#     plt.show()


# # plot some data 
# # plot df_a  PCYSTIS and 'PHAEOCYSTIS' in df
# fig, ax = plt.subplots(figsize=(10, 6))
# # plot one line per depth in each dataframe 
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['DINO'], '.-', color='blue',  label='AFC DINO')
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['DINO'], '.', color='blue')
# ax.plot(df.index, df['DINOFLAGELLATES'], '--', color='red', label='Microscopy DINOFLAGELLATES')
# # set xlimit to limit of df_a
# ax.set_xlim(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.min(), df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.max())
# ax.set_title('AFC vs microscopy')
# ax.set_xlabel('Date')
# ax.set_ylabel('Carbon biomass (mg/m3)')
# ax.legend()
# if savefig:
#     plt.savefig(f'{fig_dir}/Dinoflagellates_AFC_vs_microscopy.png')
#     plt.show()

# # plot some data 
# # plot df_a  PCYSTIS and 'PHAEOCYSTIS' in df
# fig, ax = plt.subplots(figsize=(10, 6))
# # plot one line per depth in each dataframe 
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['COCCO'], '.-', color='blue',  label='AFC COCCO')
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['COCCO'], '.', color='blue')
# ax.plot(df.index, df['COCCOLITHOPHORID'], '--', color='red', label='Microscopy COCCOLITHOPHORID')
# # set xlimit to limit of df_a
# ax.set_xlim(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.min(), df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.max())
# ax.legend()
# ax.set_title('AFC vs microscopy')
# ax.set_xlabel('Date')
# ax.set_ylabel('Carbon biomass (mg/m3)')
# if savefig:
#     plt.savefig(f'{fig_dir}/Coccos_AFC_vs_microscopy.png')
#     plt.show()

# # plot some data 
# # plot df_a  PCYSTIS and 'PHAEOCYSTIS' in df
# fig, ax = plt.subplots(figsize=(10, 6))
# # plot one line per depth in each dataframe 
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['NEUK'], '.-', color='blue',  label='AFC NEUK')
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['NEUK'], '.', color='blue')
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['PEUK'], '.-', color='green',  label='AFC PEUK')
# ax.plot(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index, df_a[(df_a['Depth']>10) & (df_a['Depth']<30)]['PEUK'], '.', color='blue')
# ax.plot(df.index, df['FLAGELLATES'], '--', color='red', label='Microscopy FLAGELLATES')
# # set xlimit to limit of df_a
# ax.set_xlim(df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.min(), df_a[(df_a['Depth']>10) & (df_a['Depth']<30)].index.max())
# ax.legend()
# ax.set_title('AFC vs microscopy')
# ax.set_xlabel('Date')
# ax.set_ylabel('Carbon biomass (mg/m3)')
# if savefig:
#     plt.savefig(f'{fig_dir}/Flagellates_AFC_vs_microscopy.png')
#     plt.show()



file_name = 'WCO_L4_DIC_TA_Complete_Data_data.csv' 
df_dic_ph = read_data(file_name, header=0)
# set Date as index
df_dic_ph.set_index('Date', inplace=True)
# convert date index to datetime
df_dic_ph.index = pd.to_datetime(df_dic_ph.index, format='%d/%m/%Y')
# add time to date index for all entries as 10:00:00
df_dic_ph.index = df_dic_ph.index + pd.Timedelta('10 hours')
# columns to plot and print as csv 
columns2process = ['DIC', 'TA', 'calc. pH', 'calc. pCO2']
colunits = {'DIC':'mmol/kg', 'TA':'mmol/kg', 'calc. pH':'pH', 'calc. pCO2':'uatm'}
for col in columns2process:
    # convert column to numeric
    df_dic_ph_filtered = df_dic_ph[['Depth', col]]
    # drop rows with NaNs
    df_dic_ph_filtered = df_dic_ph_filtered.dropna()
    # plot lognormal distribution of variables at Depth 10
    df_tmp = df_dic_ph_filtered[df_dic_ph_filtered['Depth'] < 10]
    plot_lognorm_dist(df_tmp, col, f' {col} distribution', col, 'Density', f'{fig_dir}/{col.replace(" ", "")}_distribution.png', savefig=savefig)
    # convert depth to negative
    df_dic_ph_filtered['Depth'] = df_dic_ph_filtered['Depth']*-1
    # add standard deviation
    df_dic_ph_filtered[col+'_STD'] = df_dic_ph_filtered[col].std(axis=0)
    df_dic_ph_filtered.index = pd.to_datetime(df_dic_ph_filtered.index, format='%d/%m/%Y')
    # rename Date to DATE
    # write each variable to a GOTM format file with depth
    write_parsac_format(col.replace(" ", "")+'.dat', df_dic_ph_filtered, col, colunits[col], col,df_dic_ph_filtered[col].std(axis=0))
# remove "?" from column names