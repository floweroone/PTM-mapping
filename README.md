# PTM-mapping

Repository for PTM code

This R script does three main things: sets up sequence alignment processing, builds a master alignment map, and loads TMT proteomics data.

## Step 1: Build a cross-species alignment:

- AgSp1 ONLY: Use `updates-cross-species-code.R`
- AgSp1 and AgSp2: Use `cross-species-agsp1-agsp2.R`

This code will take a long time to run, so look through each section to see what you would want to run before sourcing the whole script.

- **1-4:** basic setup for the alignments. I would run this in one section at a time when using new alignment data to manage any errors that may occur, but after, feel free to run this as one chunk
- **5:** this details all the ordering schemes that will be used for alingments. this is the most editable part of the pipeline, feel free to add/subtract species, change alignment orders, or add new ordering formats
- **6:** this creates an ouput directory for all the
- **7:** this will create the cross species alignment fasta files for each category, in accordance to each ordering scheme outlined earlier
- **(Optional) 8:** msapretty print is an easy way to visualize all the alingments without using jalview. this is extremely helpful for checking the alingment work before going over to formatting for jalview. this should only be run when making final visual checks for necessary corrections to alingments.

**Note:** it is EXTREMELY IMPORTANT to correct any errors that the script identifies. I would not personally work past chunk 4 as long as errors are coming up. This will save a lot of time as the end half of the script is computationally intensive

THEN, 
- AgSp1 and AgSp2: `PTM-alignment.R`

Use this code to map all the PTMs onto the MASTER-MAP alignment

`Sequence`: Sequence name from FASTA line name
`SeqIndex`: Number of FASTA sequence (line 1, 2, 3...)
`AlnLength`: total length of ungapped sequence, good to check against sequence length of DELMOD files
`Residue`: The animo acid or gap
`AlnCol`: Residue count within each FASTA sequence (restarts at 1 with each new FASTA line)
`MasterID`: Residue count within the entire protein sequence (needed to match up TMT data)

## Step 2: format cross species alignments to be compatible with jalview:

This is compatible with both AgSp1 and AgSp2 as it reads everything within the folders it searches (alignment)

Make sure to complete all of step 1 before moving on to this, as we will need the major .csv files created from `cross-species-agsp1-agsp2.R` and `PTM-alignment.R`

Use `jalview-formatting.R` to convert % identified of PTM to feature data compatible with Jalview software

- you should be able to run the full script after getting the cross species alignments and create a folder called `jalview-formatting` that included all the `.features` files
- since all misalignment errors should be identified in the earlier script, this one does not check for misalignment errors.

`residue-sanity-check.R`: use this to make sure that the .features files created all correspond with the correct amino acid. we ran into problems the first few times with shifting

## Step 3: Build alignments with annotations in Jalview (not in R)

Load in individual fasta files into jalview, and then load in the features file by going within the fasta file window and searching for the corresponding `.featues` file (file>load annotations/features)

PTMs will become populated in their assigned color and gradient as long as they pass previous checks within the original script