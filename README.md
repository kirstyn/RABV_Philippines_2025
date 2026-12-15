# README
phl_ritm_rabv_n359.aln.fasta  
Alignment manually edited to remove 3bp gap 11665-10667 created by one sequence R6-21-4511

## To do
- obtain metadata for sequences from Wellcome paper and upload to redcap
- upload the associated sequences
- update records that have accession numbers
- pull together ncbi, bea and redcap data and filter to remove duplicates
- merge the redcap ready data for Bea so forms are combined

# Getting data
## redcap data
Run the script scripts/R/redcap/redcap-download_best_sequence.R   

## rabv-gdb data
Download all sequences from Asian SEA4 subclade with at least 90% genome coverage. Also check that there are no Philippines sequences from other clades. 

# Preparing data
## Filter the rabv-gdb data to remove duplicates that are already in redcap data
Run the script scripts/R/redcap/redcap-redcap-matchncbidata.R

## Add the redcap sequences to the backbone alignment from rabv-gdb
 mafft --add raw_data/redcap_sequences_and_metadata/20261207_0907_redcap_sequences.fasta processed_data/processed_sequences/20261207_filtered_ncbi_alignment_trimmed.fasta > processed_data/processed_sequences/20261207_updated_alignment.fasta
 
## Add outgroups

## Remove all Ns from sequence alignment. Ns are causing big problems- traced back to primer scheme reference issues. This is a fix. 
Run the R script scripts/R/remove_aln_Ns.R

## Important- realign the output from prev step
 mafft processed_data/processed_sequences/20261209_updated_alignment_wOutgroups_no_Ns.fasta > processed_data/processed_sequences/20261209_updated_alignment_wOutgroups_no_Ns.aln.fasta

## Still needs some manual editing
site ~3794bp: misalignment caused by few seqs fixed
??? deal with ? 3bp gap 11665-10667 created by one sequence R6-21-4511
??11737
# Preparing metadata   
This workflow gathers and standardises metadata from multiple sources into a unified dataset.

Step 1 – Gather and Standardise Metadata

Script: scripts/R/gather-epi-metadata.R
Purpose:
    •    Combine metadata from various sources.
    •    Standardise entries (e.g., parsing multiple date formats, trimming whitespace).
    •    Remove duplicate entries.
    •    Apply host standardisation (sourced from standalone function):
            - Convert host entries to standard scientific names.
            - Generate corresponding common names.
            - Categorise hosts as Domestic, Wildlife, or Human.

Outputs:
    1.    Complete, standardised metadata for all sequences, including host standardisations.
    2.    As above but with additional RADDL corrections applied.
    3.    As above but with manual corrections applied (currently pending full validation).

⸻

Step 2 – Compare Metadata Versions

Script: scripts/R/compare_metadata_versions.R
Purpose:
    •    Compare successive metadata outputs to verify that corrections have been incorporated correctly.
    •    Identify additions, deletions, or changes between versions.


⸻

Step 3 – Standardise Administrative Levels

Script: scripts/R/standardise_adm_levels.R
Purpose:
    •    Populate missing Region values for VGTK sequences using the Province column.
    •    Standardise Municipality and Province entries to match the ADM levels defined in the shapefiles.
    •    Apply string-distance matching to correct typos or variant spellings.
    
Outputs:
     1.    Updated CSV file with both original and std columns, placing standardised columns next to their original counterparts for traceability.
    Standardised columns include:
    •    Region_std → Standardised Region names
    •    Province_std → Corrected Province names
    •    Municipality_std → Corrected Municipality names

