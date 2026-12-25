# Middle-Down Analyzer

 <p align="center">
<img src="https://img.shields.io/badge/python-3.9.13+-blue.svg" alt="Python Version"> 
<img src="https://img.shields.io/badge/license-BSD--3--Clause-blue.svg" alt="License: BSD 3-Clause">
</p>


## Contents
- [Abstract](#abstract)
- [Technical Description](#technical-description)
- [Requirements](#requirements)
    - [Packages](#packages)
- [How to run the Script](#how-to-run-the-script)
- [Input Data](#input-data)
    - [Identified Middle-Down Peptides](#identified-middle-down-peptides)
    - [Fasta File](#fasta-file)
- [Graphical User Interface](#graphical-user-interface)
    - [Input](#input)
    - [Results](#results)
- [Data Sets for Testing](#data-sets-for-testing)
- [Output](#output)
    - [Potential cleavage analysis of subsequence proteoforms](#potential-cleavage-analysis-of-subsequence-proteoforms)
    - [Cleavage Specificity](#cleavage-specificity)
    - [Analyze Potential Cleavage Fasta File](#analyze-potential-cleavage-fasta-file)
    - [Number of Missed Cleavages](#number-of-missed-cleavages)
    - [Proteoform Information: C- and N-terminal peptides](#proteoform-information-c--and-n-terminal-peptides)
    - [Visualization of Identified Peptides for Specific Proteins](#visualization-of-identified-peptides-for-specific-proteins)
- [Troubleshooting](#troubleshooting)
- [Contributions](#contributions)
- [Changelog](#changelog)
- [How to cite](#how-to-cite)
- [Use of AI](#use-of-ai)
- [License](#license)




## Abstract

Middle-down proteomics aims to identify peptides in the range of 3-10 kDa. The tool analyzes the identified middle-down peptides and graphically displays various properties . The following analyses can be performed:

- Specificity analysis: Two-dimensional histogram of cleavage sites of the identified peptides. Determination of full-, semi- and un-specific peptides.
- Determination of the sequence coverage of all proteins. 
- Analysis of N-terminal Methionine Excision. 
- Visualization of identified peptides in respect to the full-length protein. 

The entire script is based on the script "Potential Cleavage Analyzer" (PTK, 2021). 



## Technical Description

For each peptide, the tool searches the corresponding full length protein in the fasta database and the peptides are examined for their cleavage sites (**Figure 1**). If the peptide can be assigned to multiple proteins, the tool checks if the corresponding amino acids N- and C-terminal are the same for all assigned proteins. If this is not the case, the peptide is not considered further due to ambiguity. N-terminally non-truncated peptides (or with only start methionine cleaved) are used for start methionine cleavage analysis. 

<img src="Various\TechnicalDescription.png" style="zoom:57%" alt="Result_Methionin_Cleavage"/>

**Figure 1**: Determination of potential cleavage sites by analyzing the identified peptides. The tool searches for each peptide their corresponding full length protein in the fasta file and identifies the potential cleavage sites. 



## Requirements

- Python 3.9.13 or higher

### Packages 

- biopython
- logomaker (only for `createIcelogo.py`)
- matplotlib
- numpy
- pandas
- PyQt5 (not version 5.15.12, see [Troubleshooting](#troubleshooting))
- seaborn

Install all packages with `pip install -r requirements.txt`.

  

## How to run the Script

Installation and use of Anaconda Distribution and its build-in command line prompt is highly recommended. In case you don't use Anaconda, make sure all required packages are installed upfront.

````powershell
$ cd <PATH/TO/SOURCES>
$ python GUI.py
````

 

## Input Data

### Identified Middle-Down Peptides 

The tool allows different input formats for the identified proteoforms: 

- Proteome Discoverer database results. Exported "proteoform results" as txt-files. If the search was performed within Proteome Discoverer, use the "File->Export->To Text" function to export the proteoform results as txt-file.

- TopPIC proteoform results (csv or tsv, column `cleanSeq` or `Proteoform`).
- Sequence list: a csv/tsv file with a column `Sequence` and optionally a column `#PrSMs`. Sequences in the format `M.PEPTIDE.K` and modifications in square brackets are cleaned automatically. 

### Fasta File

Fasta file, which was also used for database search. If database search was performed against a XML file, download the corresponding Fasta-file from UniProt. 

  

## Graphical User Interface 

<center> <img src="Various\GUI.PNG" style="zoom:100%" alt="Graphical User Interface"/></center>

**Figure 2**: Graphical User Interface.

The window is organized in two steps. Hover over any button to see a short description.

### Input

1. FASTA database: protein database used for the search, see [Input Data](#input-data).
2. Search results: identified peptides, see [Input Data](#input-data).
3. Result format: ProSight PD (with version), TopPIC or Sequence list.
4. Protease: "GluC (D, E)" (cleavage C-terminal to aspartate and glutamate, e.g. phosphate buffer) or "GluC (E)" (cleavage C-terminal to glutamate, e.g. ammonium bicarbonate buffer). The protease is used for the specificity, the missed cleavages and the peptide visualization.
5. Run analysis: reads the input files and runs all analyses. A progress bar shows the progress. 

Files can also be dropped onto the window (`.fasta` files are used as database, all other files as search results). If an input changes, the analysis has to be run again. 

### Results

After the analysis, a summary (number of peptides, proteins, cleavage sites, full-specific peptides and median sequence coverage) is shown and all buttons are enabled:

- Plots
    - Cleavage sites: heatmap of the amino acids in X and X' position of the cleavage sites.
    - Specificity: pie chart of full-, semi- and un-specific peptides.
    - Missed cleavages: histogram of the number of missed cleavages per peptide.
    - Peptide types: pie chart of N-terminal, C-terminal, internal and full-length peptides.
    - Methionine excision: N-terminal methionine excision depending on the second amino acid.
    - Sequence coverage table: sequence coverage and number of peptides for each protein. Click on a column header to sort, filter by accession, copy cells with Ctrl+C or save the table as csv file.
- Protein view: enter a protein accession (auto-completion, case-insensitive) and press "Show peptides" or Enter to plot the identified peptides along the full-length protein.  
- Export
    - All results: creates a new folder `<file name>_results` with all tables (csv), all plots (png and pdf) and the file `settings.txt`. The latter contains the program version, protease, result format and the names and SHA-256 checksums of the input files, so that the analysis can be reproduced. Existing folders are not overwritten.
    - Cleavage sites: X|X' counts of the heatmap (csv).
    - IceLogo windows (csv): sequence windows (P5-P5') around all N- and C-terminal cleavage sites. Positions beyond the protein termini are filled with "-". A sequence logo can be created with `python createIcelogo.py <file.csv> N-term`.

The menu "Tools → Theoretical cleavage sites of the FASTA database" counts all theoretically possible cleavage sites (X|X') of the database; only a FASTA file is needed. Errors (e.g. a wrong file format) are shown in a message box.



## Data Sets for Testing

To test the script, you can download the datasets in the Datasets folder, which contains an human fasta-file and a Dataset Demo file containing peptide identifications exported from ProSightPD results. A detailed description of the expected output results after running the script is shown in [Output](#output). 



 ## Output 

 Settings: 

- FASTA database "Datasets/20210709_Uniprot_Human_reviewed.fasta" 
- Search results "Datasets/DEMO_Human_GluC.txt"
- Result format "ProSight PD", "ProSight v4.2"
- Protease "GluC (D, E)"

Press "Run analysis" to start the analysis. The number of peptides that cannot be assigned to a protein is shown below the input files, examples are printed in the command line. 

 All charts can be exported in different file formats. 



### Potential cleavage analysis of subsequence proteoforms

The tool identifies the X and X’ cleavage site of identified peptides, whereby X represents the N-terminal and X’ the C-terminal cleavage position, respectively. 

<img src="Various\Result_Heatmap.png" style="zoom:70%" alt="Result Heatmap"/>

**Figure 3**: Potential cleavage analysis plot. The heatmap shows the potential cleavage sites between two amino acids determined by the peptides, with the X site shown vertically and the X' site shown horizontally. The histograms show the total number of amino acids determined at the X' site (right) or at the X site (top). 



<img src="Various\CMD_Output.PNG" style="zoom:70%" alt="CMD Output"/>



**Figure 4:** Potential cleavage analysis command line output. The command line shows the loaded input files (fasta- and peptide txt-file), the number of considered peptides and the number of cleavage events.  



### Cleavage Specificity 

The tool determines the specificity of the middle-down peptides, depending on the selected protease. For full specific peptides, both the N- and C-termini, for semi-specific peptides either the N- or the C-termini, and for un-specific none of the termini can be explained by the protease specificty. 

<img src="Various\Result_Specificity.png" style="zoom:20%" alt="Protease Specificity" width="50%"/>

**Figure 5**: Protease Specificity. 



### Analyze Potential Cleavage Fasta File

The tool calculates all theoretical possible cleavages of all proteins in the database (that is, it basically calculates the number of all dipeptide combinations in the database). 

<img src="Various\Result_AnalyzeFastaFile.png" style="zoom:75%" alt="Result_Methionin_Cleavage"/>

**Figure 6**: Theoretical possible cleavage events in the entire fasta file. 



### Number of Missed Cleavages

The tool analyzes the number of missed cleavages and displays them as a histogram. The missed cleavages are calculated based on the enzyme specificity. For example, for GluC digestion in ammonium bicarbonate buffer, all glutamate residues present in the peptide sequence are counted, except for the glutamate residue at the C-terminus. 

<img src="Various\Results_MissedCleavages.png" style="zoom:57%" alt="Results_MissedCleavages"/>

**Figure 7**: Histogram of missed cleavages of the identified peptides.   



### Proteoform Information: C- and N-terminal peptides 

The tool identifies the number of annotated (full-length), N-terminal truncated, C-terminal truncated, and N- and C-terminal truncated proteoforms. 

<img src="Various\Result_Truncation_PieChart.png" style="zoom:70%" alt="Result_ProteoformVisualization" width="50%"/>

**Figure 8**: Percentage of identified C-terminal, N-terminal, C- and N-terminal or non-truncated (full length) proteoforms displayed as a pie chart. 



### Visualization of Identified Peptides for Specific Proteins

The tool visualizes the identified peptides of a given protein accession in terms of their localization within the protein sequence and their specificity (fully specific, semispecific N-terminal, semispecific C-terminal, non-specific).  

<img src="Various\Result_SeqCovVisualization_1.png" style="zoom:75%" alt="Result_SequenceCoverageVisualization"/>

**Figure 9**: Visualization of the identified peptides compared to the full-length protein. The x-axis shows the amino acid position of the full-length protein (as deposited in the fasta file). The identified peptide are plotted as bars along the y-axis. The color of each bar represents the specificity of the identified peptide: full specific (black), only N-terminal specific (orange), only C-terminal specific (red), unspecific (blue). 


<img src="Various\Result_ProteoformVisualization_CMD.png" style="zoom:60%" alt="Result_ProteoformVisualization"/>

**Figure  10**: Visualization of the identified peptides compared to the full-length protein in the command line window. The first row shows the full-length protein  (as deposited in the fasta file) and the following rows show the identified peptides. The columns show 1) the index of teh start amino acid of the identified peptide (compared to the full-length protein), 2) the index of teh end amino acid of the peptide, 3) the peptide sequence, and 4) the number of associated PSMs. 



### Calculation of the Sequence Coverage for all Proteins within the Database

The tool assigns the identified peptides to proteins in the database (caution: this is not a sophisticated protein inference! The peptides can be assigned to multiple proteins), determines the number of assigned peptides, the sequence coverage and visualizes the position of the peptides in the protein sequence.  

<img src="Various\Result_SequenceCoverage.png" style="zoom:80%" alt="Result_ProteoformVisualization"/>

**Figure 11**: Sequence coverage table. The last column shows the covered parts of the protein sequence in blue. 





## Troubleshooting

- **The program closes immediately without an error message:** PyQt5 5.15.12 can crash on Windows as soon as a window is created. Check the version with `pip show PyQt5` and install another one with `pip install PyQt5==5.15.11`.
- **`ModuleNotFoundError`:** install all packages with `pip install -r requirements.txt` in the same Python environment that is used to start the program.
- **"None of the sequences was found in the FASTA database":** the FASTA file has to be the one used for the database search (same organism and sequences).
- **Some sequences are not found:** proteins with non-standard amino acids (e.g. U or X) are skipped, and the FASTA file may be a different version than the one used for the search.
- **"Column(s) ... not found":** the selected result format does not match the file, see [Input Data](#input-data).
- **A csv file cannot be saved:** close the file in Excel and try again.

For other problems, please open an [issue](https://github.com/PhilippKaulich/MiddleDownAnalyzer/issues) and include the text shown in the command line.


## Contributions 

PTK, Python script written, basic ideas 

AT, Many ideas for data visualization 




## Changelog

- v1.0.0 (February 2023) First release (based on "Potential Cleavage Analyzer")
- v2.1.0 Bugfixes: cleavage site heatmap was empty with pandas >= 3, IceLogo export lost and mismatched rows, missed cleavage histogram merged the two highest values, sequence coverage visualization was shifted, TopPIC import did not work. Peptides that map to multiple proteins are only counted if all proteins share the same cleavage site (heatmap, IceLogo) or the same truncation (peptide types). New: redesigned GUI (clear input/results layout, summary, progress bar, drag & drop, error messages), protease selection, methionine excision, faster fasta search.
- v2.2.0 New: export of all results including the settings, own sequence coverage table (pandasgui is no longer required, pandas 3 is supported). Bugfix: clicking a plot button again while its window was open drew the new plot over the old one. Removed unused code and the pyteomics dependency.


## How to cite

If you use this tool, please cite:

> Takemori A, Kaulich PT, Konno R, Kawashima Y, Hamazaki Y, Hoshino A, Tholey A, Takemori N. GeLC-FAIMS-MS workflow for in-depth middle-down proteomics. *Proteomics* 2024, 24 (3-4), 2200431. https://doi.org/10.1002/pmic.202200431

Please also state the version of the tool (shown in the window title) and the link to this repository.


## Use of AI

The code and parts of the texts added since version 2.1.0 (bug fixes, the redesigned graphical user interface, the export and parts of this README) were generated with the help of Claude (Anthropic), an AI assistant. The author is responsible for the content.


## License

The tool is available under the BSD license. See the LICENSE file for more info.

 
