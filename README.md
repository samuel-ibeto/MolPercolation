# MolPercolation

**Graph-based molecular network connectivity, periodic percolation, and robustness analysis of molecular dynamics trajectories.**


## Overview

MolPercolation is a standalone Python tool for investigating the spatial organization, connectivity, and persistence of molecular networks in bulk liquids, polymers, hydrated ionomers, ionic liquids, and other molecular systems. It transforms atom selections from molecular dynamics trajectories into undirected contact graphs and quantifies their topology under periodic boundary conditions.

The tool distinguishes **large connected clusters** from **true periodic percolation** and evaluates the resilience of networks to degree-based pruning. It supports one or two molecular species, allowing individual and combined networks to be compared without modifying the core algorithms.

## Key features

| Analysis | Description |
|---|---|
| Connectivity | Largest and second-largest connected components (LCC and SLCC), cluster counts, and species participation in the combined LCC. |
| Periodic percolation | Integer lattice winding along periodic directions; independent multidirectional winding; percolation probabilities and wrapping-node fractions. |
| k-stub | One-pass pruning based on the degree of each node in the original graph. |
| k-core | Recursive pruning until every retained node has at least k neighbors in the retained graph. |
| Critical connection radius | Minimum eligible contact distance producing periodic winding, computed using lattice-potential union-find. |
| Cluster and degree distributions | Cluster-count and node-weighted size distributions, mean cluster sizes, and unique-neighbor degree distributions. |
| Network persistence | Consecutive sampled wrapping episodes, duration distributions, and boundary-censoring flags. |
| Cutoff sensitivity | LCC, SLCC, mean degree, mean cluster size, and wrapping statistics across user-defined connection distances. |

Additional capabilities include orthorhombic and triclinic cells, partial periodicity, optional hydrogen-bond angular filtering, contiguous-block statistics, replica averaging, and parallel execution across independent trajectories. Outputs include CSV tables, PNG and optional PDF figures, and Grace-compatible `.agr` files.

## Installation

Python 3.10 or newer is required. 

On an HPC system, an existing Python or Conda environment with the listed dependencies can be used instead. Supported topology and trajectory formats depend on the installed MDAnalysis version.

## Quick start

**1. Validate the installation and algorithms**

```bash
python molecular_network_percolation.py --self-test
```

**2. Configure your system**

Edit only `USER CONFIGURATION` and `USER OUTPUT CONFIGURATION` in `molecular_network_percolation.py`. The full scientific methodology and parameter explanations are embedded in the script.

Example: a hydrated thin film with water and bromide representative sites:

```python
SYSTEM_NAME = "Hydrated_Polymer"
TOPOLOGY_FILE = "prod.tpr"
TRAJECTORY_FILE = "prod.xtc"
BATCH_ANALYSIS = False

PERIODIC_AXES = (True, True, False)

SPECIES_1_NAME = "Water"
SPECIES_1_SELECTION = "resname SOL and name OW"
ANALYZE_SECOND_SPECIES = True
SPECIES_2_NAME = "Anion"
SPECIES_2_SELECTION = "resname Bro or name Bro"

CUTOFF_11_NM = 0.40
CUTOFF_22_NM = 0.40
CUTOFF_12_NM = 0.40

INCLUDE_11_EDGES = True
INCLUDE_22_EDGES = False
INCLUDE_12_EDGES = True

EDGE_MODE = "distance_shell"
OUTPUT_DIR = "Percolation_Results"
```

The selections must match your topology. Each selected atom is one graph node; choose one representative atom per molecule, ion, or functional site. The cutoffs above are examples, not universal physical constants. Select chemically justified distances, for example from relevant radial distribution functions. Set `ANALYZE_SECOND_SPECIES = False` for single-species analysis. For bulk systems, typically use `(True, True, True)` if all directions are physically periodic.

**3. Perform a short test and then a full calculation**

```bash
python molecular_network_percolation.py --max-frames 20
# Change OUTPUT_DIR to a fresh directory before the full run.
python molecular_network_percolation.py
```

The output directory is relative to the current working directory unless an absolute path is supplied. Existing nonempty output directories are protected by default. Enable `BATCH_ANALYSIS` for multiple systems or replicas; `PARALLEL_EXECUTION` distributes only independent trajectory jobs, never frames of a single trajectory.

## Scientific methodology

### Individual and combined networks

The script constructs up to three graphs: species 1, species 2, and the combined population. The combined graph includes both populations, including isolated nodes, and only the explicitly enabled pair types (`11`, `22`, `12`). Independent connectivity and species participation within a combined network are separate quantities.


<img width="836" height="331" alt="image" src="https://github.com/user-attachments/assets/2b637ae5-6e85-428c-bb60-7d95a46db9b7" />

**Figure.1** *Individual and combined molecular networks constructed
from two molecular species and their permitted pairwise contacts.* 

The LCC fraction is $f_{\mathrm{LCC}}=N_{\mathrm{LCC}}/N$. The second LCC uses the same denominator. A combined LCC can be large even if one species has weak independent connectivity.

### Periodic winding

For an edge from node $i$ to node $j$ with integer lattice shift
$\mathbf{n}_{ij}$, graph traversal assigns the lattice-image
coordinate of an unvisited node as

$$
\mathbf{q}_j = \mathbf{q}_i + \mathbf{n}_{ij}
$$

When an already visited node is encountered, a winding residual
is calculated as

$$
\mathbf{w} = \mathbf{q}_i + \mathbf{n}_{ij} - \mathbf{q}_j
$$

A nonzero winding vector ($\mathbf{w} \neq \mathbf{0}$)
indicates that the connected component forms a periodically
wrapping pathway through the simulation cell indicating a genuine periodic cycle. Independent multidirectional winding requires the corresponding rank of projected winding vectors within one connected component. A single diagonal cycle is not equivalent to independent XY winding. Percolation probability is the fraction of analyzed frames that exhibit the specified wrapping state.

<img width="818" height="364" alt="image" src="https://github.com/user-attachments/assets/73cdc724-b2eb-4ce9-b6b4-917adaad5ff9" />

**Figure 2.** *A large connected cluster is not necessarily a percolating
network. True periodic percolation requires a nonzero lattice
winding vector.*
### Robust network connectivity

Both pruning metrics use the original node population as the denominator:

$$P_k^{\mathrm{core/stub}}=\frac{N_{\mathrm{LCC},k}^{\mathrm{core/stub}}}{N_{\mathrm{original}}}.$$

The k-core recursively removes nodes with fewer than $k$ remaining neighbors. The k-stub retains nodes with at least $k$ neighbors in the original network in a single pass. Consequently, $P_k^{\mathrm{core}}\leq P_k^{\mathrm{stub}}\leq f_{\mathrm{LCC}}$.

<img width="819" height="454" alt="image" src="https://github.com/user-attachments/assets/334b42e8-4b99-4ee2-b717-d0de30b39945" />

**Figure 3.** *Comparison of one-pass k-stub and recursive k-core pruning
for k = 2. Both network strengths are normalized by the
original number of nodes. Gray nodes represent removed nodes. The k-core removes an additional node after its remaining degree falls below two.*

#### Directional and independent multidirectional wrapping 

Directional wrapping occurs when a winding vector has a nonzero projection along a periodic lattice direction. However, simultaneous wrapping along multiple directions does not necessarily imply independent multidirectional percolation. For example, a winding vector $\mathbf{w}=(1,1,0)$ 
indicates wrapping along both X and Y, but represents only one independent winding direction.

Independent XY wrapping requires at least two linearly independent winding vectors in the XY projection within the same connected component. Similarly, independent XYZ wrapping requires three linearly independent winding vectors within a single connected component.

<img width="813" height="346" alt="image" src="https://github.com/user-attachments/assets/d06835fa-0155-4327-8e23-f5edd20f3b75" />

**Figure 4.** *Schematic illustration of directional and independent multidirectional wrapping under periodic boundary conditions.
Left: unidirectional X wrapping with winding rank 1.
Middle: diagonal wrapping along X and Y with winding rank 1.
Right: independent XY wrapping with winding rank 2.
Simultaneous directional wrapping does not necessarily establish
independent multidirectional percolation.*

### Critical radius and cutoff sensitivity

The critical connection radius is the first eligible contact distance at which a specified winding state appears. Unresolved radii remain missing; a separate capped radius is a lower-bound diagnostic. Fixed-cutoff scans evaluate network properties at specified radii. Combined scans, when enabled, use a common absolute trial radius for all allowed pair types rather than the nominal pair-specific cutoffs.

### Persistence

Persistence describes consecutive sampled wrapping states, not molecular residence times, hydrogen-bond lifetimes, or the lifetime of an identical microscopic pathway. Boundary-censored episodes are identified, and events between saved frames cannot be resolved.

## Output organization

```text
Percolation_Results/
├── MASTER_SUMMARY.csv
├── analysis_metadata.json
├── analysis.log
├── 01_LCC/
├── 02_KSTUB/
├── 03_KCORE/
├── 04_PERIODIC_PERCOLATION/
├── 05_CRITICAL_RADIUS/
├── 06_CLUSTER_DISTRIBUTION/
├── 07_DEGREE_DISTRIBUTION/
├── 08_NETWORK_PERSISTENCE/
└── 09_CUTOFF_SENSITIVITY/
```

Only applicable, enabled analyses produce directories. Each contains numerical summaries and the requested per-frame tables, block statistics, and figures where data exist. In batch mode, system/replica subdirectories and system-level summary tables are added. Metadata records the configuration, sampling, software versions, and script hash.

## Scope and limitations

- One or two species per run; representative atoms rather than molecular centers of mass.
- Every active search cutoff must be strictly below half the perpendicular cell height along each periodic lattice direction.
- Hydrogen-bond mode requires chemically meaningful donors and acceptors, a donor–acceptor distance cutoff and a D–H···A angle threshold; no separate H–A cutoff is imposed. Check donor-hydrogen mapping, especially if residue-based fallback is used.
- Nonperiodic spanning is not calculated. Periodic winding does not by itself establish transport or conductivity.
- Block SEM is a temporal diagnostic, not a substitute for independent replica uncertainty. The critical-radius resolved-only mean may be biased by unresolved frames.


