Network Modeling of Strong Correlations Between Host and Viral Genes
Overview

This repository contains a graph-based correlation analysis workflow for modeling relationships between host genes and viral genes using transcriptomic expression data. The notebook combines statistical correlation analysis with network science techniques to identify and visualize strong host–viral associations.

The project focuses on:

Extracting host and viral gene expression profiles
Computing pairwise host–viral correlations
Evaluating statistical significance
Constructing weighted biological interaction networks
Visualizing correlation-driven connectivity patterns

Using Pandas, SciPy, NetworkX, and Matplotlib, the notebook transforms correlation matrices into interpretable network structures that highlight strongly associated host and viral genes.

Dataset Structure

The analysis assumes a gene expression matrix where:

Rows correspond to genes
Columns correspond to samples or observations
The final rows represent viral genes
Remaining rows represent host genes

The workflow separates host and viral genes directly from the expression matrix and performs downstream correlation analysis between the two groups.

Workflow Summary
1. Data Loading and Preprocessing

The notebook begins by loading a transcriptomic dataset into a Pandas dataframe.

Key preprocessing steps include:

Reading the expression matrix
Separating host and viral genes
Extracting viral gene identifiers
Preparing selected host genes for downstream analysis

The workflow is structured to allow rapid modification of gene subsets and correlation targets.

2. Host Gene Selection

A subset of host genes showing strong relationships with viral gene activity is selected for focused analysis.

The notebook investigates the following host genes:

UBA7
DNAJC15
SRGAP2D
MCM9
PIP4K2C
IL17RB
RIC8B
MED24
ANO5
SLC4A11
COPS9
GAD1
PEX11B
SLC38A8

These genes are evaluated against all viral genes present in the dataset.

Correlation Analysis
Spearman Correlation Modeling

The notebook computes pairwise Spearman rank correlations between:

Selected host genes
Viral genes

For every host–viral pair, the workflow calculates:

Correlation coefficient
Statistical significance (p-value)

The use of Spearman correlation allows the analysis to capture monotonic relationships without assuming linearity in gene expression patterns.

Statistical Result Aggregation

All computed relationships are consolidated into a structured dataframe containing:

Column	Description
gene1	Host gene
gene2	Viral gene
coef	Spearman correlation coefficient
p	Statistical significance value

Descriptive statistics are also generated to summarize the distribution of correlation strengths across the network.

Network Construction

The notebook converts correlation results into graph representations using NetworkX.

Graph Representation
Nodes represent genes
Edges represent significant host–viral correlations
Edge weights store correlation coefficients

Both undirected and directed graph representations are explored within the workflow.

The network modeling stage enables:

Structural visualization of host–viral associations
Weighted connectivity analysis
Exploration of interaction topology
Weighted Network Modeling

The notebook applies weighted graph techniques to emphasize stronger biological relationships.

Key operations include:

Extraction of weighted edges
Weight transformation for visual scaling
Degree computation for node connectivity analysis
Graph layout generation for spatial organization

Edge weighting is incorporated into the visualization pipeline to improve interpretability of correlation intensity.

Visualization

The project includes customized network visualizations using Matplotlib and NetworkX.

Visualization features include:

Weighted edge rendering
Node scaling based on connectivity
Customized node coloring
Label visualization
Force-directed graph layouts

The generated figures provide an interpretable overview of the correlation structure between host and viral genes.

Technologies Used
Core Libraries
Python
Pandas
NumPy
SciPy
Matplotlib
NetworkX
Project Structure
.
├── Network Modeling of Strong Correlations Between Host and Viral Genes.ipynb
└── README.md
Running the Notebook
1. Clone the Repository
git clone <repository-url>
cd <repository-folder>
2. Install Dependencies
pip install pandas numpy scipy matplotlib networkx
3. Launch Jupyter Notebook
jupyter notebook

Then open:

Network Modeling of Strong Correlations Between Host and Viral Genes.ipynb
Analytical Focus

This notebook is designed as an exploratory computational biology workflow demonstrating how correlation analysis and graph modeling can be integrated for host–virus interaction studies.

The project emphasizes:

Statistical association modeling
Biological network representation
Weighted graph visualization
Host–viral interaction exploration

rather than predictive modeling or causal inference.

Potential Extensions

Possible future enhancements include:

Differential expression integration
Multi-omics network fusion
Community detection in host–viral subnetworks
Centrality-based biomarker analysis
Dynamic or temporal interaction modeling
Weighted threshold optimization
Functional enrichment analysis
Interactive visualization dashboards
Graph machine learning approaches
Contact

For questions or collaboration:

Shayan Rokhva
shayanrokhva1999@gmail.com
