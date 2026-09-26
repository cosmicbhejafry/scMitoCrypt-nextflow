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

if __name__ == '__main__':
    import argparse
    from time import time
    import warnings
    
    warnings.simplefilter("ignore")
    parser = argparse.ArgumentParser(
        description="")
    parser.add_argument('-inputExpression', default=None, type=str, required=True,
        help="Path to the input expression h5ad")
    parser.add_argument('-inputVariant', default=None, type=str, required=True,
        help="Path to input variant and coverage hdf file")    
    parser.add_argument('-outputDir', default=None, type=str, required=True,
        help="Path to output directory")    
    parser.add_argument('-outputFile', default=None, type=str, required=True,
        help="Name of the output file")    

    args = parser.parse_args()

    expressionFile = args.inputExpression
    variantFile = args.inputVariant
    outputFolder = args.outputDir
    outputFile = args.outputFile
    
    try: 
        os.mkdir(outputFolder) 
    except OSError as error: 
        print(error)  
        
    # Read in the expression matrix first
    adata = sc.read_h5ad(expressionFile)
    
    # Read in all keys from the variant file
    variants = pd.read_hdf(variantFile, 'variants')
    coverage = pd.read_hdf(variantFile, 'coverage')
    metadata = pd.read_hdf(variantFile, 'metadata')
    variantThresh = pd.read_hdf(variantFile, 'variantThresholds')
    
    # The coverage dataframe is too large to store as one member of the file, so we split in 4 to let it fit.
    cov = coverage.T
    cov.columns = cov.columns.map(str)
    cols = cov.columns
    colSplits = np.array_split(cols, 6)
    
    # Add in all the dataframes
    adata.uns['variants'] = variants
    adata.uns['metadata'] = metadata
    adata.uns['variantThresholds'] = variantThresh.T.astype(str)
    
    for i, cin in enumerate(colSplits):
        adata.uns[f'coverage{i}'] = cov[cin].reset_index()
        
    adata.write_h5ad(os.path.join(outputFolder, outputFile))
    