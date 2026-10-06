#!/usr/bin/env python3
"""Assign R1/R2/index to each SRR's fastqs by read length and symlink them with 10x names.
One SRR = one lane:  {sample}_S1_L{lane:03d}_{R1|R2}_001.fastq.gz
THIS WONT WORK FOR 10X 3' V1 DATASETS, BECAUSE R1 IS ~10+BP SINCE THE CB AND UMI ARE IN DIFF READS
If a gsm has multiple srr's then even 1 srr failing will raise an error and require manual inspection
"""

import argparse, gzip, itertools, os, sys

INDEX_LENGTHS = {8, 10}
MIN_R1 = 26 # usually cb >= 16bp and umi >= 10bp
MIN_R2 = 30

def max_read_len(path, n=2500):
    """Longest read among the first n reads."""
    with gzip.open(path, "rt") as f:
        return max(len(s.strip()) for s in itertools.islice(f, 1, n * 4, 4))

def classify(srr, lengths):
    """
    look at each valid fastq from the srr folder, and assign it to R1 / R2 / I1
    
    lengths: {file: max_len}  ->  {file: 'R1' | 'R2' | 'INDEX'}

      1. files with length in INDEX_LENGTHS -> 'INDEX'
      2. exactly 2 files must remain, otherwise fail
      3. if their lengths differ: shorter -> 'R1', longer -> 'R2'
         if equal: fail ("same length, needs whitelist check")
      4. R1 shorter than MIN_R1: fail ("R1 too short, truncated barcode/UMI?")
    Use fail(srr, lengths, "reason") for every failure.
    """
    
    file_roles = {}
    
    # parse the length for index files first
    num_index = 0
    non_index_files = []
        
    for fastq_file in lengths.keys():
        max_rl = lengths[fastq_file]
        
        if max_rl in INDEX_LENGTHS:
            file_roles[fastq_file] = 'INDEX'
            num_index+=1
        
        else:
            non_index_files.append(fastq_file)
        
    if num_index >= 3:
        fail(srr,lengths,'More than 2 index files found')
                           
    if len(non_index_files)!= 2:
        fail(srr,lengths,'Cannot find R1, R2 at this srr')

    # parse the lengths for read files now
    assert len(non_index_files)==2

    # https://kb.10xgenomics.com/s/article/115004506263-What-is-a-barcode-inclusion-list-formerly-barcode-whitelist
    
    r1, r2 = sorted(non_index_files, key=lambda f: lengths[f])
    if lengths[r1] == lengths[r2]:
        fail(srr, lengths, "R1/R2 same length; need to match fles wth 10x barcodes to find R1")
    if lengths[r1] < MIN_R1:
        fail(srr, lengths, f"R1 too short ({lengths[r1]}bp < {MIN_R1}), truncated barcode/UMI?")
    if lengths[r2] < MIN_R2:
        fail(srr, lengths, f"R2 too short ({lengths[r2]}bp < {MIN_R2}), cDNA read missing?")

    file_roles[r1] = 'R1'
    file_roles[r2] = 'R2'
    
    return file_roles

def fail(srr, lengths, reason):
    table = "\n".join(f"  {os.path.basename(f)}\t{l}bp" for f, l in sorted(lengths.items()))
    sys.exit(f"ERROR [{srr}]: {reason}\n{table}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sample", required=True)
    p.add_argument("--srrs", required=True, help="comma-separated")
    p.add_argument("--outdir", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("fastqs", nargs="+")
    a = p.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    rows = []

    for lane, srr in enumerate(sorted(a.srrs.split(",")), start=1):
        files = [f for f in a.fastqs if os.path.basename(f).startswith(srr + "_")]
        if not files:
            fail(srr, {}, "no fastq files found for this SRR")

        # find max read length from first 2500 reads for each fastq
        lengths = {f: max_read_len(f) for f in files}
        # assign whether each fastq is r1, r2 or index
        roles = classify(srr, lengths)

        for f in sorted(files):
            role = roles[f]
            new = ""
            if role in ("R1", "R2"):
                # rename the file in the 10x format
                # cellranger v4.0 onwards accept names without lane L00, but adding the number can help distinguish bw srr's in the websummary
                # https://kb.10xgenomics.com/s/article/115003802691-How-do-I-prepare-Sequence-Read-Archive-SRA-data-from-NCBI-for-Cell-Ranger
                new = f"{a.sample}_S1_L{lane:03d}_{role}_001.fastq.gz"
                os.symlink(os.path.abspath(f), os.path.join(a.outdir, new))
            rows.append((a.sample, srr, lane, os.path.basename(f), lengths[f], role, new))

    with open(a.report, "w") as out:
        out.write("sample\tsrr\tlane\tfile\tmax_len\trole\tnew_name\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()