#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
diagnostic plots for the unfiltered gene expression data
"""

# ~~~~ imports ~~~~~
import scanpy as sc
from anndata import AnnData
import os
from matplotlib import rcParams
import matplotlib.pyplot as plt

if __name__ == '__main__':
    import argparse
    from time import time
    import warnings

    warnings.simplefilter("ignore")
    parser = argparse.ArgumentParser(
        description="")
    parser.add_argument('-inputDir', default=None, type=str,
        help="Path to filtered_feature_bc_matrix")
    parser.add_argument('-figureDir', default=None, type=str,
        help="Path to save outputs")    
    parser.add_argument('-figurePrefix', default=None, type=str,
        help="Prefix for plots")    
    parser.add_argument('-mitoGenePrefix', default='MT-', type=str,
        help="Prefix of the mitochondrial gene, may change with species")    
    parser.add_argument('-minGenes', default=200, type=int,
        help="Min genes expressed in a cell")
    parser.add_argument('-minCells', default=3, type=int,
        help="Min cells a gene must be expressed in")
    parser.add_argument('-figExt', default='png', type=str, choices=['png', 'pdf', 'svg'],
        help="File save type of figure")
    
    args = parser.parse_args()

    inputFolder = args.inputDir
    outputFolder = args.figureDir
    minGenes = args.minGenes
    minCells = args.minCells
    mitoPrefix = args.mitoGenePrefix
    figurePrefix = args.figurePrefix
    figExt = args.figExt
    
    try: 
        os.mkdir(outputFolder) 
    except OSError as error: 
        print(error)  

    gex_adata = sc.read_10x_h5(inputFolder)
    gex_adata.var_names_make_unique()

    # baseline filtering
    sc.pp.filter_cells(gex_adata, min_genes=minGenes)
    sc.pp.filter_genes(gex_adata, min_cells=minCells)

    # calculate percent mito content
    gex_adata.var["mt"] = gex_adata.var_names.str.startswith(mitoPrefix)
    sc.pp.calculate_qc_metrics(gex_adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    # set figure output directory
    sc._settings.figdir = outputFolder

    # plot violin
    sc.pl.violin(
        gex_adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.2,
        multi_panel=True,
        show=False
    )
    plt.title(f'{figurePrefix} unfiltered')
    plt.savefig(f'{outputFolder}/{figurePrefix}_all_donors.{figExt}')

    # for each donor

    gex_adata.obs['donor_num']=gex_adata.obs.index.str.split('-').str[1]

    rcParams["figure.figsize"] = (2*gex_adata.obs['donor_num'].nunique(), 10)
    sc._settings.figdir = outputFolder

    for plot_type in ["n_genes_by_counts", "total_counts", "pct_counts_mt"]:
        sc.pl.violin(
            gex_adata,
            plot_type,
            jitter=0.2,
            groupby='donor_num',
            rotation=90,
            show=False          
        )
        plt.title(f'{figurePrefix} unfiltered')
        plt.savefig(f'{outputFolder}/{figurePrefix}_all_donor_{plot_type}.{figExt}')


    # # TODO:
    # prettify for donors
    # sc.pl.stacked_violin(gex_adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"], groupby='donor_num',jitter=0.2,figsize=(5*3,5*17),yticklabels=True)

