#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Merges dataframes from different samples
Filters the variant and coverage parquet files by placing a threshold on the depth at each base, and the number of bases passing per cell
Saves the thresholds, coverage, and variants to a H5 file
"""

import numpy as np
import os
import pandas as pd
import glob
import matplotlib.pyplot as plt

if __name__ == '__main__':
    import argparse
    from time import time
    import warnings

    plt.rcParams['axes.facecolor']='white'
    plt.rcParams['savefig.facecolor']='white'

    warnings.simplefilter("ignore")
    parser = argparse.ArgumentParser(
        description="Create the filtered dataframes based on input thresholds. Saves plots of coverage as well")
    parser.add_argument('-inputDir', default=None, type=str,
        help="Path to files for filtering")
    parser.add_argument('-metadataFile', default=None, type=str,
        help="Path to metadata parquet")
    parser.add_argument('-outputDir', default=None, type=str,
        help="Path to save outputs")    
    parser.add_argument('-figDir', default=None, type=str,
        help="Path to save figures")  
    parser.add_argument('-figPrefix', default=None, type=str,
        help="Name to append to figure files")  
    parser.add_argument('-saveName', default=None, type=str,
        help="File name of the final file")
    parser.add_argument('-figExt', default='png', type=str, choices=['png', 'pdf', 'svg'],
        help="File save type of figure")

    parser.add_argument('-barcode_list', default=None, type=str,
        help="List of valid barcodes")
    parser.add_argument('-min_hf', default=0.1, type=float,
        help="Minimum heteroplasmy frequency to call a heteroplasmy")
    parser.add_argument('-min_depth', default=10, type=int,
        help="Minimum read depth to accept a position")
    parser.add_argument('-min_sites', default=100, type=int,
        help="Minimum bases needed to accept a cell")


    args = parser.parse_args()

    inputFolder = args.inputDir
    outputFolder = args.outputDir
    figureFolder = args.figDir
    saveName = args.saveName
    figPrefix = args.figPrefix
    figExt = args.figExt

    barcode_list = args.barcode_list
    meta_file = args.metadataFile
    bases_threshold = args.min_sites
    depth_threshold = args.min_depth
    heteroplasmy_threshold = args.min_hf
    
    # Load the files in.
    try: 
        os.mkdir(outputFolder) 
    except OSError as error: 
        print(error)  
        

    try: 
        os.mkdir(figureFolder) 
    except OSError as error: 
        print(error)  

    # create the h5 file with metadata if provided
    if meta_file != None:
        meta = pd.read_parquet(meta_file)
        meta.to_hdf(f'{outputFolder}/{saveName}', 'metadata', mode = 'a', complevel=5)
    else:
        print('No metadata provided')
        
    # read and concatenate outputs from Variant Caller

    depth_files = glob.glob(f'{inputFolder}/*_Depth.pq') 
    coverage_files = glob.glob(f'{inputFolder}/*_CoverageUnfiltered.pq') 
    variant_files = glob.glob(f'{inputFolder}/*_VariantsUnfiltered.pq') 

    depth_all  = pd.concat((pd.read_parquet(f) for f in depth_files),  ignore_index=False, sort = False)
    cov_all  = pd.concat((pd.read_parquet(f) for f in coverage_files),  ignore_index=False, sort = False, axis =1)
    variants_all  = pd.concat((pd.read_parquet(f) for f in variant_files),  ignore_index=False, sort = False)

    # If you provide a barcode list from your expression matrix filtering
    if barcode_list != None:
        print('Filtering valid barcodes')
        valid_barcodes = pd.read_parquet(barcode_list)['Barcodes']
        cov_all = cov_all.iloc[:, cov_all.columns.get_level_values('cell_id').isin(valid_barcodes)]
    else:
        print('No barcode list provided!')
        
    # define thresholds
    # initialize H5 file
    thresh = pd.DataFrame.from_dict({'minHF':heteroplasmy_threshold, 'minDF':depth_threshold, 'minSites':bases_threshold,'creationDate':str(pd.to_datetime('today').date())},orient='index', columns=['Values']).T
    thresh.to_hdf(f'{outputFolder}/{saveName}', 'variantThresholds', mode = 'a', complevel=5)

    # plot a histogram of the total depth across all donors

    bin_arr = [0]
    bin_arr.extend(np.logspace(np.log10(1),np.log10(1000000), 50)) # This may need a higher upper limit if you have really good quality data

    depth_all.total_depth.hist(bins=bin_arr)
    plt.xscale('log')
    plt.title('Total Depth')
    plt.xlabel('Total Depth')
    plt.ylabel('Number of cells')
    plt.savefig(f'{figureFolder}/{figPrefix}_totalDepth.{figExt}')


    # The first plot is a histogram of the number of sites passing the depth threshold per cell 
    # This first plot we only filter out the zeros to make the plot visible

    # each element in cov_all which is the read depth of a (donor,cell) at a base 
    # bases passing: find number of bases in each (donor,cell) that pass the depth_threshold 
    # cells passing: take cells with more than 1 bases passing for the purpose of this plot
    # cells passing and bases passing have .index multi index donor id, cell id

    bases_passing = (cov_all>=depth_threshold).sum(axis=0)
    cells_passing = bases_passing[bases_passing > 1]
    cell_ids_passing = cells_passing.index.get_level_values('cell_id') # This will be used later to filter out all cells which were excluded here from the variant dataframe

    # here, we filter by cells with at least 1 base passing
    cov_filtered = cov_all[cells_passing.index]
    mito_len = cov_filtered.shape[0]
    
    fig, ax = plt.subplots(1,3,figsize=(3*5, 1*5))
    fig.suptitle(f'Depth threshold: {depth_threshold}')

    bin_arr = [0]
    bin_arr.extend(np.logspace(np.log10(1),np.log10(17000), 50))
    # this y will be used for the first plot, which is a histogram
    y=(cov_filtered>=depth_threshold).sum(axis=0)

    # Now that we have a y for the plot we can filter the rest of the cells below bases_threshold out
    # similar to above, except this time we take cells with more than 'bases_threshold' bases passing

    bases_passing = (cov_filtered>=depth_threshold).sum(axis=0)

    # 'cells_passing' and 'cell_ids_passing' will be used to filter out all cells 
    # which were excluded here from the variant dataframe because they dont pass the thresholds
    cells_passing = bases_passing[bases_passing>bases_threshold]
    cell_ids_passing = cells_passing.index.get_level_values('cell_id') 

    # create cov and variants filtered using the cells_passing and cell_ids_passing
    cov_filtered = cov_all[cells_passing.index]
    variants_filtered = variants_all[(variants_all.cell_id.isin(cell_ids_passing))&(variants_all.DF>=depth_threshold)&(variants_all.HF>heteroplasmy_threshold)].copy()

    # save coverage in the h5
    # variants need further processing
    cov_filtered.to_hdf(f'{outputFolder}/{saveName}', 'coverage', mode = 'a', complevel=5)

    # code to make depth / diagnostic plots

    # first plot: histogram of number of sites passing
    ax[0].hist(y, bins=bin_arr)
    ax[0].set_title(f'Number of cells with X sites\n above depth threshold')
    ax[0].annotate(f'Total cells: {cov_all.shape[1]}', xy=(0.03,0.9), xycoords = 'axes fraction',bbox=dict(facecolor='white', edgecolor='white', alpha=0.5))
    ax[0].annotate(f'Cells > 100 sites:\n{cells_passing.shape[0]}', xy=(0.03,0.8), xycoords = 'axes fraction',bbox=dict(facecolor='white', edgecolor='white', alpha=0.5))
    ax[0].set_xlabel('Sites passing')
    ax[0].set_ylabel('Count of cells')
    ax[0].axvline(mito_len, c='black')
    ax[0].axvline(mito_len*0.1, c= 'grey', linestyle='--')
    ax[0].axvline(bases_threshold, c='red')
    ax[0].set_xscale('log')

    y=(cov_filtered>=depth_threshold).sum(axis=1)

    # second plot: showing number of cells passing the depth threshold at each mito position
    ax[1].plot(y.index, y)
    ax[1].set_title(f'Number of cells above depth\n threshold at position')
    ax[1].set_xlabel('Position on genome')
    ax[1].set_ylabel('Number of cells passing')

    LQ= cov_filtered.fillna(0).quantile(q=0.25,axis=1)
    UQ= cov_filtered.fillna(0).quantile(q=0.75,axis=1)
    Median= cov_filtered.fillna(0).median(axis=1)
    IQR= UQ - LQ

    # third plot, showing coverage between 25% and 75% quantiles across mito position
    ax[2].fill_between(cov_filtered.index, LQ, UQ, color='grey', alpha=0.5)
    ax[2].plot(cov_all.index, Median )
    ax[2].set_title(f'Median Coverage')
    ax[2].set_xlabel('Position')
    ax[2].set_ylabel('Median coverage') 

    # save figure
    plt.tight_layout()
    plt.savefig(f'{figureFolder}/{figPrefix}_bases_passing_thresh_{depth_threshold}_filtered.{figExt}')

    # cell_base is a dictionary with keys of the form 'DONOR_POS'
    # values in cell_base are basically - the number of cells with depth > thresh at each base for a donor
    cell_base = {}
    for donor_id in cov_filtered.columns.get_level_values('donor_id').unique():
        cov_donor_df = cov_filtered[cov_filtered>=depth_threshold].T.xs(donor_id, level= 1)
        donor_pos = [donor_id +'_' +  str(i) for i in list(cov_donor_df.count().index)]
        num_cell_passing = cov_donor_df.count()
        cell_base.update(dict(zip(donor_pos, num_cell_passing)))

    # add some columns to variants
    # MUT column: make mutations of the form <reference base> position <observed base>, e.g. A42C
    variants_filtered['MUT'] = variants_filtered['REF']+variants_filtered['POS'].apply(str)+variants_filtered['ALT']

    # map cell_base to variants_filtered
    # this gives the number of cells passing at a given position for a given donor, useful for prevalence
    variants_filtered['donor_POS'] =  variants_filtered['donor_id'].astype(str)+'_'+variants_filtered['POS'].astype(str)
    variants_filtered[f'cells_possible_{depth_threshold}'] = variants_filtered.donor_POS.map(cell_base)

    # now we want to look at the prevalence of each mutation in a given donor
    # the following code is identifying the proportion of mutated bases out of cells possible, 
    # i.e. the possible number of cells that could've had a mutation at that base

    variants_filtered['donor_mut'] = variants_filtered['donor_id'].astype(str)+variants_filtered['MUT']

    # for a given mutation in a donor - how many cell ids does it occur in / what's the number of cells passing at that base
    # cell prop is dict with 'DONOR_MUT' as keys and value is prevalence of the mutation in that donor
    num_cells_with_mut = variants_filtered.groupby('donor_mut').count()['cell_id']
    num_cells_possible = variants_filtered.groupby('donor_mut').mean(numeric_only=True)[f'cells_possible_{depth_threshold}']
    cell_prop = dict(num_cells_with_mut/num_cells_possible)

    # store the mutant prevalence in a column
    variants_filtered['mutant_sequenced_prop']=variants_filtered['donor_mut'].map(cell_prop)

    # label mutations by prevalence:

    # Find all the Cryptic mutations
    singletons = variants_filtered.drop_duplicates(subset = ['donor_mut'], keep = False).copy()
    singletons['single']='Cryptic'
    single_dict = dict(zip(singletons.donor_mut,singletons.single))

    # Find Maximally prevalent
    others = variants_filtered[(~variants_filtered['donor_mut'].isin(singletons['donor_mut']))].copy()
    maxtype = others[((others.mutant_sequenced_prop==1.0))].copy()
    maxtype['maximal'] = 'Maximally prevalent'
    maxtype_dict = dict(zip(maxtype.donor_mut,maxtype.maximal))

    # Find Partially prevalent
    developmental = others[~others['donor_mut'].isin(maxtype['donor_mut'])].copy()
    developmental['partial'] = 'Partially prevalent'
    dev_dict = dict(zip(developmental.donor_mut,developmental.partial))

    # Label all the mutation types in the full frame
    mut_type_dict = {**single_dict, **maxtype_dict, **dev_dict}
    variants_filtered['mutant_type'] = variants_filtered['donor_mut'].map(mut_type_dict)

    # retain only the relevant columns
    # sort values in variants by donor, cell barcode, and position
    variants_filtered = variants_filtered.drop(columns=['donor_mut','donor_POS']).reset_index(drop=True)
    variants_filtered = variants_filtered[['sample_id','donor_id','cell_id','POS', 'REF', 'ALT', 'DF_F', 'DF_R', 'DF', 'HF_F', 'HF_R', 'HF',
            'mutant_type', f'cells_possible_{depth_threshold}',
        'mutant_sequenced_prop', 'MUT']].sort_values(['donor_id', 'cell_id', 'POS'])

    # save variants to the H5 file
    variants_filtered.to_hdf(f'{outputFolder}/{saveName}', 'variants', mode = 'a', complevel=5)