## DNAseq Scripts Documentation

## The scripts in this folder perform a variety of tasks related to processing exomes, short-read genomes, and long-read genomes for the SickKids Translational Genomics Node. 

### get_HPO_pedigree_genome_clinic.py 
A Python script that retrieves pedigree information and HPO terms from Genome Clinic Phenotips. Contains functions to:
- Get pedigree information including family relationships
- Map pedigree nodes to C4R IDs
- Retrieve affected status and sex information
- Get parental relationships
- Takes two arguments: 
    - `-sample_sheet`: Tab-separated sample sheet with at minimum Family_ID, Sample_ID, and Decoder_ID columns
    - `-credentials`: CSV file containing Phenotips username and password

Usage:
`python3 get_HPO_pedigree_genome_clinic.py  -sample_sheet <sample sheet TSV> -credentials <credentials CSV>`

### HPO_excel_to_text.py
Converts HPO terms stored in Excel format to text files. Specifically:
- Reads HPO terms from Excel sheets for clinical samples
- Cleans data by removing header rows and empty entries
- Outputs tab-separated text files with gene symbols, IDs, and HPO terms

Usage:
`python3 HPO_excel_to_text.py`

### query_files_from_irods.sh
A bash script that queries iRODS for PacBio or DRAGEN input files.
- Takes three arguments:
    - `LIMSID`: sequencing batch ID, e.g. COS30304
    - `project`: i.e. DECODER or genesteps
    - `pipeline`: `pacbio` or `dragen`
- Outputs filepaths to `/hpf/largeprojects/tgnode/sandbox/mcouse_analysis/files_from_irods/${PROJECT}/iRods_paths/${LIMSID}_PacBio_files.txt` or `${LIMSID}_DRAGEN_files.txt`.

Usage: 
`sh query_files_from_irods.sh <LIMSID> <project> <pacbio|dragen>`

### PacBio_setup.sh
A bash script that calls `PacBio_setup.py` to set up analysis directories and configuration for PacBio LRWGS processing:
- Takes two arguments:
    - `analyses`: Tab-separated sample sheet with Family_ID, Sample_ID, and Decoder_ID columns
    - `project`: Project name (e.g., genesteps or DECODER)
    - `cphi`: True if CPHI/PCHSeq project, otherwise False
- Sets up analysis directories with required pipeline files
- Configures HPO terms and pedigree information
- Uses `Sample_ID` from the analyses TSV in `samples.tsv`
- For non-CPHI runs, copies the Phenotips PED into the analysis directory and maps PED IDs to `Sample_ID`
- Requires small-variant, structural-variant, and CNV VCF headers to already contain the corresponding `Sample_ID`; source VCFs are not reheadered

Usage:
`sh PacBio_setup.sh <analyses TSV> <project> <cphi>`

### run_TRGT_repeat_outliers_and_denovo.sh
Sets up and configures TRGT outlier and de novo repeat analyses for a family:
- Takes two arguments:
    - `family`: Family ID
    - `project`: Project name
- Configures HPO terms and pedigree information
- Sets up TRGT-denovo analysis

Usage:
`sh run_TRGT_repeat_outliers_and_denovo.sh <family> <project>`

### visualize_TRGT_repeat.sh
Creates visualization plots for repeat regions:
- Takes three arguments:
    - `VCF`: Input VCF file
    - `BAM`: BAM file with spanning reads
    - `REPEAT_ID`: ID of repeat to visualize
- Generates SVG plots showing repeat structure and methylation
- Uses TRGT plotting functionality

Usage:
`sh visualize_repeat.sh <VCF> <BAM> <REPEAT_ID>`

### WGS_reanalysis_DPLM_input.sh
Sets up CRG2 pipeline reanalysis for sequences (WES or WGS) from SickKids DPLM clinical genetics lab:
- Takes sample TSV file and project name (e.g. DECODER) as input
- Validates input files and directories
- Processes sample IDs and sets up analysis directories
- Handles DECODER ID formatting for pipeline compatibility

Usage:
`sh WGS_reanalysis_DPLM_input.sh <sample TSV> <project name>`

### WGS_reanalysis_C4R.sh
Sets up CRG2 pipeline reanalysis for genomes from C4R:
- Takes sample TSV file and project name (e.g. DECODER) as input
- Validates input files and directories
- Processes sample IDs and sets up analysis directories
- Handles DECODER ID formatting for pipeline compatibility
- Looks for files in /hpf/largeprojects/tgnode/data/C4R/

Usage:
`sh WGS_reanalysis_C4R.sh <sample TSV> <project name>`

### cleanup.py
Pulls completed analyses from sample sheet with input files from DPLM, GeneDx, and Prevention Genetics, and moves input files to trash directory `/hpf/largeprojects/tgnode/trash`. 

Usage:
`python3 cleanup.py`

### DRAGEN_setup.py
Sets up CPHI-DRAGEN-anno pipeline runs for PCHseq data.

Usage:
`python3 DRAGEN_setup.py --analyses <sample_metadata_TSV> --project <project_ID> [--creds <phenotips_credentials_CSV>] [--cphi-dragen-anno <CPHI-DRAGEN-anno_repo_path>] [--today <YYYY-MM-DD>]`

- `--analyses`: Path to sample metadata TSV file
- `--project`: Project ID (e.g., DECODER)
- `--creds`: (Optional) Phenotips credentials CSV (default: PT_credentials.csv)
- `--cphi-dragen-anno`: (Optional) Path to CPHI-DRAGEN-anno repo (default: ~/CPHI-DRAGEN-anno)
- `--today`: (Optional) Override date stamp (YYYY-MM-DD). Default: today.

### get_phased_variants.sh
Query all SNVs in a specified phase block (haplotype block) that are in phase with a variant of interest. 
To obtain the phase set ID and phased genotype, first query the variant coordinates, i.e. tabix $VCF chr:pos-end

- Accepts a VCF file, sample name, phase set ID, and phased genotype as inputs
- Filters variants with phased genotype and a valid PS tag
- Outputs a table of phased variants for downstream analysis

Usage:
`sh get_phased_variants.sh <input.vcf> <phase set ID> <sample name> <genotype, e.g. "0|1">`