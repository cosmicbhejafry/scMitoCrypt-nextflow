#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Input - variants called on each cell barcode in each donor
Output - concatenates the variant files and generates parquets for coverage, variants and depth
"""

import numpy as np
import os
import pandas as pd 
import glob

if __name__ == '__main__':
    import argparse
    from time import time
    import warnings

    warnings.simplefilter("ignore")
    parser = argparse.ArgumentParser(
        description="Concatenate all files from variant caller in a folder")
    parser.add_argument('-inputDir', default=None, type=str,
        help="Path to files for concatenation")
    parser.add_argument('-outputDir', default=None, type=str,
        help="Path to save outputs")    
    parser.add_argument('-saveName', default=None, type=str,
        help="Prefix for saved files")

    args = parser.parse_args()

    inputFolder = args.inputDir
    outputFolder = args.outputDir
    saveName = args.saveName

    depth_files = glob.glob(f"{inputFolder}/*depth.csv") 
    depth_gen = (pd.read_csv(f) for f in depth_files)
    depth_all  = pd.concat(depth_gen, ignore_index=False, sort = False)
    depth_all.to_parquet(f'{outputFolder}/{saveName}_Depth.pq')

    passed_samples = depth_all[depth_all['total_depth']>=1]
    variant_files = list(f'{inputFolder}/' + passed_samples['cell_id'] + '_variants.csv')
    coverage_files = list(f'{inputFolder}/' + passed_samples['cell_id'] + '_coverage.pq')

    cov_gen = (pd.read_parquet(f) for f in coverage_files)
    cov_all  = pd.concat(cov_gen, ignore_index=False, sort = False, axis= 1)
    cov_all = cov_all.fillna(0)
    cov_all.to_parquet(f'{outputFolder}/{saveName}_CoverageUnfiltered.pq')

    var_gen = (pd.read_csv(f) for f in variant_files)
    d_donor_all  = pd.concat(var_gen, ignore_index=False, sort = False)
    d_donor_all.to_parquet(f'{outputFolder}/{saveName}_VariantsUnfiltered.pq')