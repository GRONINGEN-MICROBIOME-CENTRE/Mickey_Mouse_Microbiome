# Accessing NeoLifeS Mickey Mouse Microbiome data from EGA

This page explains how to request and download the sample metadata and the quality-trimmed metagenomic sequencing reads of the **NeoLifeS Mickey Mouse Microbiome** study (gut microbiome development in preterm-born infants). The data are stored at the [European Genome-phenome Archive (EGA)](https://ega-archive.org/). Access is controlled by the NeoLifeS Data Access Committee.

## Available data

| Dataset | Content | EGA accession |
|---|---|---|
| Metagenomic sequencing data | Raw shotgun metagenomic (MGS) reads, with human reads and adapters removed | [EGAD_XXXXXXXXXXX](https://ega-archive.org/datasets/EGAD_XXXXXXXXXXX) |
| Metadata | Sample metadata and phenotypes | [EGAD_XXXXXXXXXXX](https://ega-archive.org/datasets/EGAD_XXXXXXXXXXX) |

## How to get access: overview

You need to do **three things**. You can do them in parallel:

1. Register an EGA account
2. Read the Data Access Agreement and fill in our application form
3. Request access to the dataset(s) on EGA

The Data Access Committee only reviews your request once it has **both** your EGA access request **and** your completed application form.

---

## Step 1: Register an EGA account

[Register and validate an account at EGA](https://ega-archive.org/register/). EGA usually validates new accounts within 18–24 hours.

## Step 2: Read the Data Access Agreement and fill in the application form

While you wait for your EGA account:

**a.** Read the **[NeoLifeS Mickey Mouse Data Access Agreement](https://github.com/GRONINGEN-MICROBIOME-CENTRE/Mickey_Mouse_Microbiome/blob/main/EGA_NLMM_082026.docx)** (Word document, in this repository). Access is granted to qualified researchers under the terms of this agreement.

**b.** Fill in the **[Application Form: Data Access NeoLifeS Mickey Mouse Microbiome](https://docs.google.com/forms/d/e/1FAIpQLSeKkXmdJPxahME_-vfNl3v5MxFFe8IGGh9v-1UiPyP5P9eCjg/viewform)**.

Have this information ready before you start the form:

- Name of the applicant and of the principal investigator (PI)
- Position and affiliation, plus the PI's contact details
- Study title (max. 150 characters)
- Research plan (max. 4000 characters): study aim, design and methods, how you will use the data, and a timeline
- Which data you are applying for (MGS sequence data and/or metadata)
- Resources, feasibility and expertise (max. 2000 characters)

In the form you also confirm that:
- you will not use the data for commercial purposes, and
- you have read and agree to the Data Access Agreement.

## Step 3: Request access on EGA

1. Log in to EGA.
2. Go to the page of each dataset you need (see [Available data](#available-data)).
3. Click **Request Access**.

## What happens next

The Data Access Committee reviews your EGA request together with your application form. We aim to decide within **2 weeks**.

If you have not heard from us **within 3 weeks** of your EGA access request, or if you have questions, email:

- e.kooi@umcg.nl
- d.h.klerk@umcg.nl

---

## Working with the data after approval

EGA's data formats can be awkward to work with. The notes below may help.

### Metadata (phenotypes)

The metadata file has the phenotypes stored as JSON-like strings in the `extra_attributes` column. This R code turns them into normal columns:

```r
# Required packages
library(jsonlite)
library(data.table)

# Read the sample metadata
DF <- read.table("samples.tsv", header = TRUE, sep = "\t", quote = "")

# Get the JSON-like strings
json_strings <- as.character(DF[, "extra_attributes"])

# Parse each string
parsed_json <- lapply(json_strings, function(x) jsonlite::fromJSON(x))

# Reshape each parsed entry into a one-row data frame
result_list <- lapply(parsed_json, function(json_obj) {
  buffer <- as.data.frame(t(as.data.table(json_obj)))
  colnames(buffer) <- buffer[1, ]
  buffer <- buffer[3, , drop = FALSE]
  return(buffer)
})

# Combine and add to the original table
combined_df <- do.call(rbind, result_list)
result_df <- cbind(DF, combined_df)
row.names(result_df) <- NULL

# Turn "NA" text into real NA values
result_df[result_df == "NA"] <- NA
```

#### Linking metadata to sequencing files

To match samples to their FASTQ files, take the sequencing IDs from the file list:

```r
seq_names <- read.table("sample_file.tsv", sep = "\t", header = TRUE)

# Strip the file suffix to get the sequencing ID
# NOTE: adjust the pattern to the file names in this dataset
seq_names$Sequencing_ID <- gsub("_R[12].fastq.gz$", "", seq_names$file_name)

seq_names <- seq_names[!duplicated(seq_names$sample_alias), c("sample_alias", "Sequencing_ID")]
colnames(seq_names)[1] <- "alias"

# Final metadata table with sequencing IDs and phenotypes
metadata <- merge(seq_names, result_df, by = "alias")
```

### Sequencing data

Download the reads with the EGA download client **[pyEGA3](https://github.com/EGA-archive/ega-download-client)**. Its README has full installation and usage instructions. A short version:

```bash
# Install (Python 3 required)
pip install pyega3

# Check the installation
pyega3 --help

# Create a credentials file
cat > credential_file.json << 'EOF'
{
  "username": "email address used for your EGA account",
  "password": "your EGA password"
}
EOF
chmod 600 credential_file.json   # keep your password private

# List the datasets you have been given access to
pyega3 -cf credential_file.json datasets

# Download a dataset
pyega3 -cf credential_file.json fetch EGAD_XXXXXXXXXXX --output-dir NLMM_MGS
pyega3 -cf credential_file.json fetch EGAD_XXXXXXXXXXX --output-dir NLMM_metadata
```

> **Tip for HPC users:** if you cannot use `pip install`, clone the repository and run the client as a module:
> `git clone https://github.com/EGA-archive/ega-download-client.git`, then `python -m pyega3.pyega3 --help`.
> On systems without root access, remove `sudo` from `red_hat_dependency_install.sh` before you run it.

**Never commit `credential_file.json` to a repository.**

---

## Citation

If you use these data, please cite:

> *[Reference to the NeoLifeS Mickey Mouse Microbiome paper will be added after publication.]*

*Based on the Lifelines NEXT EGA access instructions by Sana Garmaeva and Trishla Sinha.*
