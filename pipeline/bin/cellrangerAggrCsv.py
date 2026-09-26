if __name__ == '__main__':
    import argparse
    from time import time
    import warnings
    import pandas as pd

    warnings.simplefilter("ignore")
    parser = argparse.ArgumentParser(
        description="Create csv for cellranger aggr")
    parser.add_argument('-gsm_file', default=None, type=str, required=True,
        help="Path to gsm file needed for variant calling")
    parser.add_argument('-output_file', default=None, type=str, required=True,
        help="Path to output csv")    
    parser.add_argument('-file_prefix', default=None, type=str, required=True,
        help="Path to the top level directory of storage")
    parser.add_argument('-file_name', default=None, type=str, required=True,
        help="Name of h5 file to be aggregated")

    args = parser.parse_args()

    gsm_file = args.gsm_file
    output_file = args.output_file
    file_prefix = args.file_prefix
    file_name = args.file_name
    
    with open(output_file, "w") as outfile:
        
        outfile.write('sample_id,molecule_h5\n')
        for gsm in pd.read_csv(gsm_file, header=None)[0]:
            outfile.write(f'{gsm},{file_prefix}/{gsm}/outs/{file_name}\n')
        