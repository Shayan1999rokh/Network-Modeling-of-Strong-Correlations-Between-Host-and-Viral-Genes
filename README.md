# Network Modeling of Strong Correlations Between Host and Viral Genes

## Overview

This project performs **network-based correlation analysis** between **host genes** and **viral genes** using transcriptomic expression data.

The workflow:

1. Loads a dual RNA-seq gene expression dataset
2. Separates host and viral genes
3. Identifies selected host genes strongly associated with viral gene **S**
4. Computes pairwise **Spearman correlations**
5. Builds a **gene interaction network**
6. Visualizes host–virus relationships using graph theory

The project uses:

* [Pandas](https://pandas.pydata.org?utm_source=chatgpt.com)
* [NumPy](https://numpy.org?utm_source=chatgpt.com)
* [SciPy](https://scipy.org?utm_source=chatgpt.com)
* [NetworkX](https://networkx.org?utm_source=chatgpt.com)
* [Matplotlib](https://matplotlib.org?utm_source=chatgpt.com)

---

# Biological Background

Dual RNA-seq allows simultaneous measurement of:

* **Host gene expression**
* **Viral gene expression**

By correlating expression patterns between host and viral genes, we can identify:

* Potential host response mechanisms
* Viral dependency pathways
* Candidate biomarkers
* Host–virus interaction modules

This project specifically investigates host genes strongly correlated with the viral spike gene:

* **S (Spike protein)**

from a viral genome containing:

* ORF1ab
* S
* ORF3a
* E
* M
* ORF6
* ORF7a
* ORF7b
* ORF8
* N
* ORF10

---

# Dataset Structure

The dataset:

```python
Dual_F20_QN.csv
```

contains:

* Rows → genes
* Columns → samples

Example:

| Gene   | SRR14267546 | SRR14267547 | ... |
| ------ | ----------- | ----------- | --- |
| WASH7P | 1.94        | 4.02        | ... |
| TGIF1  | 6.01        | 6.94        | ... |
| ORF1ab | 10.29       | 6.03        | ... |

---

# Project Workflow

# 1. Install Required Libraries

```python
!pip install networkx
!pip install pandas
!pip install numpy
!pip install matplotlib
!pip install scipy
```

---

# 2. Import Libraries

```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import networkx as nx
import itertools

from scipy.stats import spearmanr
```

---

# 3. Load Dataset

```python
path = r"C:\Users\User\Desktop\Dataset\Dual_F20_QN.csv"

df = pd.read_csv(path, index_col=0)
```

## Important

Update the dataset path according to your local machine.

---

# 4. Separate Host and Viral Genes

The last 11 rows are assumed to correspond to viral genes.

```python
host = df.iloc[0:-11, :]
guest = df.iloc[-11:, :]
```

## Host Genes

All rows except the final 11 rows.

## Viral Genes

The last 11 rows:

```python
guest
```

contains:

* ORF1ab
* S
* ORF3a
* E
* M
* ORF6
* ORF7a
* ORF7b
* ORF8
* N
* ORF10

---

# 5. Extract Viral Gene Names

```python
guest_genes = guest.index.tolist()
```

---

# 6. Select Strongly Correlated Host Genes

The following host genes were previously identified as strongly correlated with viral gene **S**:

```python
cor_genes = [
    "UBA7", "DNAJC15", "SRGAP2D", "MCM9", "PIP4K2C",
    "IL17RB", "RIC8B", "MED24", "ANO5", "SLC4A11",
    "COPS9", "GAD1", "PEX11B", "SLC38A8"
]
```

These genes are used for downstream pairwise correlation analysis.

---

# 7. Compute Spearman Correlations

## Why Spearman Correlation?

Spearman correlation:

* Measures monotonic relationships
* Is non-parametric
* Is robust for transcriptomic data
* Works well with non-normal distributions

The analysis computes:

* Correlation coefficient (`r`)
* Statistical significance (`p-value`)

for every:

```text
Host gene × Viral gene
```

pair.

---

## Correlation Computation

```python
for v1, v2 in itertools.product(cor_genes, guest_genes):

    r, p_value = spearmanr(df.loc[v1, :], df.loc[v2, :])
```

---

# 8. Store Results in a DataFrame

```python
Res = pd.DataFrame(
    [gene1, gene2, coef, p],
    index=['gene1', 'gene2', 'coef', 'p']
).T
```

Example output:

| gene1 | gene2  | coef     | p        |
| ----- | ------ | -------- | -------- |
| UBA7  | ORF1ab | 0.987879 | 0.0      |
| UBA7  | S      | 0.975758 | 0.000001 |

---

# Statistical Summary

```python
Res.describe()
```

Observation:

```text
All combinations satisfy p < 0.05
```

This indicates statistically significant host–viral relationships across all analyzed pairs.

---

# 9. Build the Correlation Network

## Create Graph

```python
G = nx.from_pandas_edgelist(
    Res,
    source="gene1",
    target="gene2",
    edge_attr="coef"
)
```

---

# Directed Weighted Graph

```python
G_practice = nx.DiGraph()

G_practice.add_weighted_edges_from(
    RES.values.tolist()
)
```

Where:

* Nodes = genes
* Edges = host–viral interactions
* Edge weight = correlation coefficient

---

# 10. Graph Visualization

## Edge Weight Processing

```python
weights = tuple(x**2 for x in weights)
```

Squaring edge weights emphasizes stronger correlations visually.

---

## Node Degree

```python
d = nx.degree(G_practice)
```

Node degree indicates:

* Number of connections
* Interaction importance

---

## Graph Layout

```python
pos = nx.circular_layout(G_practice)
```

A circular layout is used for balanced visualization.

---

# Visualization Parameters

## Nodes

```python
nx.draw_networkx_nodes(
    ...
    node_color='#4DB6AC',
    alpha=0.85
)
```

## Labels

```python
nx.draw_networkx_labels(...)
```

## Edges

```python
nx.draw_networkx_edges(
    ...
    edge_color=weights,
    edge_cmap=plt.cm.viridis
)
```

---

# Final Network Output

The resulting graph visualizes:

* Host genes
* Viral genes
* Correlation strengths
* Network connectivity

Thicker/brighter edges indicate stronger correlations.

---

# Interpretation of Results

## Positive Correlations

Strong positive correlations may suggest:

* Host genes activated during viral replication
* Shared regulatory pathways
* Immune response activation

Example:

```text
UBA7 ↔ ORF1ab
r = 0.987879
```

indicates an extremely strong positive association.

---

## Negative Correlations

Negative correlations may indicate:

* Suppression mechanisms
* Antiviral responses
* Opposing transcriptional regulation

Example:

```text
SLC38A8 ↔ ORF7a
r = -0.830303
```

---

# Potential Biological Significance

Several identified host genes are biologically important:

| Gene    | Possible Role                         |
| ------- | ------------------------------------- |
| UBA7    | Interferon-induced antiviral pathways |
| IL17RB  | Immune signaling                      |
| MED24   | Transcription regulation              |
| PEX11B  | Peroxisome organization               |
| DNAJC15 | Stress response                       |

These relationships may help identify:

* Viral dependency factors
* Host defense pathways
* Therapeutic targets

---

# Example Network Interpretation

A highly connected host gene may represent:

* A regulatory hub
* A key antiviral mediator
* A viral exploitation target

High-degree viral genes may indicate:

* Broad host interaction potential
* Central viral regulatory roles

---

# File Structure

```text
project/
│
├── Dual_F20_QN.csv
├── correlation_network.ipynb
├── README.md
└── figures/
    └── network_graph.png
```

---

# Requirements

## Python Version

Recommended:

```text
Python 3.10+
```

## Required Packages

```text
pandas
numpy
matplotlib
networkx
scipy
```

Install all dependencies:

```bash
pip install pandas numpy matplotlib networkx scipy
```

---

# Future Improvements

Possible extensions include:

## 1. Correlation Thresholding

Filter edges:

```python
abs(r) > 0.8
```

to simplify the network.

---

## 2. Community Detection

Use:

* Louvain clustering
* Modularity analysis

to identify biological modules.

---

## 3. Centrality Analysis

Calculate:

* Degree centrality
* Betweenness centrality
* Eigenvector centrality

to identify hub genes.

---

## 4. Advanced Visualization

Possible tools:

* Cytoscape
* Gephi
* Plotly interactive graphs

---

## 5. Functional Enrichment

Perform:

* GO enrichment
* KEGG pathway analysis
* Reactome analysis

for correlated host genes.

---

# Limitations

* Small sample size (10 samples)
* Correlation does not imply causation
* Biological validation is required
* Viral rows are assumed to be the final 11 rows

---
!!! ReadMe is generated by GPT. Check the important infomation !!!

* [NetworkX](https://networkx.org?utm_source=chatgpt.com)
* [Matplotlib](https://matplotlib.org?utm_source=chatgpt.com)
