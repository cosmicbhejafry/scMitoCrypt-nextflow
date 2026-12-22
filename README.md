Work In Progress: Migration of GEO-GUESS / scMitoCrypt Pipeline to Nextflow. Used for cryptic mtDNA variant calling. 

This repo contains a Nextflow pipeline for processing 10x genomics 3' / 5' scRNA-seq and scATAC-seq data. The pipeline currently handles fastq validation, renaming, cellranger alignment and aggregation, and specialised mitochondrial variant calling with UMI deduplication for scRNA-seq data. The python code files are developed by me and Alistair Green, and is being ported to NF by me.

TODO: integrate the mitochondrial feature extraction, variant filtering, GEX quality control and cell type annotation steps from Python+Bash repo.

### quick start (current steps, can change)

- clone and set up the git repo
- test workflow using `exampleDatasets/GSE197452_10x3p5pSamples/test.config` with the `-stub` flag
- 
#### set up a new project

- copy the datasetTemplate file to your project: ```cp -r pipeline/datasetTemplate my_project```
- interactively explore and download metadata in `my_project/metadata`
- edit `my_project/dataset.config` and `my_project/sample_list.csv`
- run using:
   ```bash
   nextflow run pipeline/main.nf -params-file my_project/dataset.config -profile docker -resume
   ```

### repository structure

```text
├── pipeline/                    # CORE NF PIPELINE
│   ├── main.nf                  # main workflow
│   ├── nextflow.config          # global config (profiles, resources)
│   ├── bin/                     # custom python scripts (auto-added to PATH)
│   │   ├── rename10xFastq.py    # semi-automatic fastq naming
│   │   ├── mitoVariantCaller_*.py  # in-house mito variant callers
│   │   ├── variantFilterAndClassify.py  # variant filtering and classification
│   │   └── ...                  # scripts for GEX + variant aggregation, GEX processing, etc. (in progress of being ported)
│   ├── datasetTemplate/         # FOLDER TEMPLATE FOR NEW ANALYSIS
│   └── genomePrep/              # tutorial on prepping genome incl NUMT masking if needed
│
├── exampleDatasets/             # example validation data with test config for stub testing
├── nextflowStubTesting/         # outs from stub runs
├── notebooksInteractiveTesting/ # interactive nb's
...
```

### current outputs

generates a `results/` directory containing
- `rename_reports/` - tsv of fastq renaming operations
- `cellranger_metrics_*/` - qc metrics, web summaries, unfiltered expression plots
- `variants/` - per sample parquet files for coverage, depth and unfiltered variants

will be expanded to include processed variants, GEX data, and final aggregated `.h5ad`

currently preprocessing can be done interactively by creating a new notebook in `pipeline/datasetTemplate/analysis_notebooks`

### requirements

- Nextflow ($\ge$ 22.10)
- Conda for env management
- Cell Ranger (v7.0+)