#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
filters gene expression according to list of inputs
"""

# ~~~~ imports ~~~~~
import scanpy as sc
from anndata import AnnData
import os
import pandas as pd
import numpy as np
from matplotlib import rcParams
import matplotlib.pyplot as plt

if __name__ == '__main__':
    import argparse
    from time import time
    import warnings

    warnings.simplefilter("ignore")
    parser = argparse.ArgumentParser(
        description="")
    parser.add_argument('-inputFile', default=None, type=str, required=True,
        help="Path to filtered_feature_bc_matrix")
    parser.add_argument('-figureDir', default=None, type=str, required=True,
        help="Path to save outputs for the plots")    
    parser.add_argument('-outputDirData', default=None, type=str, required=True,
        help="Path to save outputs for the filtered data, i.e. the filtered gene expression")    
    parser.add_argument('-outputDirBarcodes', default=None, type=str, required=True,
        help="Path to save outputs for the barcodes that are used further in variant calling")    

    parser.add_argument('-figurePrefix', default=None, type=str,
        help="Prefix for plots")
    parser.add_argument('-outputExpressionFile', default=None, type=str, required=True,
        help="File name for the filtered expression matrix")
    parser.add_argument('-barcodeFile', default='filtered_barcodes.pq', type=str,
        help="File name to store the barcodes")
    
    parser.add_argument('-numGenesByCounts', default=None, type=float, required=True,
        help="Number of genes expressed in a cell")
    parser.add_argument('-totalCounts', default=None, type=float, required=True,
        help="Total counts expressed in a cell")
    parser.add_argument('-percentMito', default=None, type=float, required=True,
        help="Percent of mitochondrial genes expressed in a cell")
    parser.add_argument('-isDonorSpecific', default=None, type=int, required=True, choices=[0,1],
        help="1 if the thresholds are donor specific, 0 otherwise")

    parser.add_argument('-mitoGenePrefix', default='MT-', type=str,
        help="Prefix of the mitochondrial gene, may change with species")    
    parser.add_argument('-minGenes', default=200, type=int,
        help="Min genes expressed in a cell")
    parser.add_argument('-minCells', default=3, type=int,
        help="Min cells a gene must be expressed in")
    parser.add_argument('-figExt', default='png', type=str, choices=['png', 'pdf', 'svg'],
        help="File save type of figure")

    args = parser.parse_args()

    inputFile = args.inputFile
    outputFolder = args.figureDir
    outputFolderData = args.outputDirData
    outputFolderBarcodes = args.outputDirBarcodes
    outputExpressionFile = args.outputExpressionFile

    figurePrefix = args.figurePrefix
    barcodeFile = args.barcodeFile
    figExt = args.figExt
    
    nGeneByCount = args.numGenesByCounts
    totCount = args.totalCounts
    pctMito = args.percentMito
    isDonorSpecific = (args.isDonorSpecific==1)

    # Scenario that may cause an error (code in properly)    
    # if the thresholds are donor specific, they MUST be quantiles
    if(isDonorSpecific):
        if(nGeneByCount > 1 or totCount > 1 or pctMito > 1):
            print("ERROR")            

    # if the thresholds are quantiles, and they're not donor specific, 
    # then we set the flag to true
    isAllQuantile = False
    if(nGeneByCount <= 1 and totCount <= 1 and pctMito <= 1):
        if(isDonorSpecific==False):
            isAllQuantile = True

    mitoPrefix = args.mitoGenePrefix

    minGenes = args.minGenes
    minCells = args.minCells

    try: 
        os.mkdir(outputFolder) 
    except OSError as error: 
        print(error)  

    gex_adata = sc.read_10x_h5(inputFile)
    gex_adata.var_names_make_unique()

    # baseline filtering
    sc.pp.filter_cells(gex_adata, min_genes=minGenes)
    sc.pp.filter_genes(gex_adata, min_cells=minCells)

    # calculate percent mito content
    gex_adata.var["mt"] = gex_adata.var_names.str.startswith(mitoPrefix)
    sc.pp.calculate_qc_metrics(gex_adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    # for each donor
    gex_adata.obs['donor_num']=gex_adata.obs.index.str.split('-').str[1]

    # first find the list of accepted barcodes
    accepted_barcodes = []

    for donor_num in [int(x) for x in gex_adata.obs['donor_num'].unique()]:
        # donor_inx = donor_num-1

        donor_ngene = None
        donor_tot = None
        donor_mito = None
        gex_donor_subset = gex_adata[gex_adata.obs_names.str.endswith(f'-{donor_num}')]

        if(isDonorSpecific):        
            # since the inputs are a quantile, find the donor specific quantiles
            donor_ngene = np.quantile(gex_donor_subset.obs.n_genes_by_counts,nGeneByCount)
            donor_tot = np.quantile(gex_donor_subset.obs.total_counts,totCount)
            donor_mito = np.quantile(gex_donor_subset.obs.pct_counts_mt,pctMito)
        elif(isAllQuantile):
            donor_ngene = np.quantile(gex_adata.obs.n_genes_by_counts,nGeneByCount)
            donor_tot = np.quantile(gex_adata.obs.total_counts,totCount)
            donor_mito = np.quantile(gex_adata.obs.pct_counts_mt,pctMito)
        else:
            donor_ngene = nGeneByCount
            donor_tot = totCount
            donor_mito = pctMito

        gex_donor_subset = gex_donor_subset[gex_donor_subset.obs.n_genes_by_counts < donor_ngene, :]
        gex_donor_subset = gex_donor_subset[gex_donor_subset.obs.total_counts < donor_tot, :]
        gex_donor_subset = gex_donor_subset[gex_donor_subset.obs.pct_counts_mt < donor_mito, :].copy()
        accepted_barcodes.extend(list(gex_donor_subset.obs_names))


    # subset by accepted barcodes
    gex_adata = gex_adata[gex_adata.obs_names.isin(accepted_barcodes)]

    # then make violin plots

    sc.pl.violin(
        gex_adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.2,
        multi_panel=True,
        show=False          
    )
    plt.title(f'{figurePrefix} - filtered')
    plt.tight_layout()
    plt.savefig(f'{outputFolder}/{figurePrefix}_filtered_all_donors.{figExt}')

    gex_adata.obs['donor_num']=gex_adata.obs.index.str.split('-').str[1]

    sc._settings.figdir = outputFolder
    rcParams["figure.figsize"] = (2*gex_adata.obs['donor_num'].nunique(), 10)

    for plot_type in ["n_genes_by_counts", "total_counts", "pct_counts_mt"]:
        sc.pl.violin(
            gex_adata,
            plot_type,
            jitter=0.2,
            groupby='donor_num',
            rotation=90,
            show=False         
        )
        plt.title(f'{figurePrefix} - filtered')
        plt.tight_layout()
        plt.savefig(f'{outputFolder}/{figurePrefix}_filtered_all_donor_{plot_type}.{figExt}')

    # add thresholds to the anndata
    # add flag: is donor specific filter
    # if less than 1, it's a quantile

    thresh_dict = {
        'isDonorSpecific': str(isDonorSpecific),
        'nGeneByCount': nGeneByCount,
        'totCount': totCount,
        'pctMito': pctMito,
        'minGenes': minGenes,
        'minCells': minCells, 
        'creationDate':str(pd.to_datetime('today').date())}
    gex_adata.uns["expressionThresholds"] = pd.DataFrame.from_dict(thresh_dict,orient='index', columns=['Values']).T.astype(str)

    # save the relevant bits
    os.makedirs(outputFolderData,exist_ok=True)

    # updated gex save:
    gex_adata.write_h5ad(
        os.path.join(outputFolderData,f"{outputExpressionFile}")
    )

    # barcodes parquet of all donors:
    os.makedirs(outputFolderBarcodes,exist_ok=True)

    pd.DataFrame({"Barcodes" : gex_adata.obs_names}).to_parquet(
        os.path.join(outputFolderBarcodes,f"{barcodeFile}")
    )
