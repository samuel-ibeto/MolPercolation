#!/usr/bin/env python3
"""
MOLECULAR NETWORK CONNECTIVITY AND PERIODIC PERCOLATION ANALYZER
==============================================================
Version 2.1.0 (validation candidate)

Purpose
-------
Analyze one or two species (water, ions, neutral molecules or functional sites)
from molecular dynamics trajectories. Each selected atom is one graph node.
The three possible graphs are species 1, species 2 and their combined graph.
A combined graph contains both populations, including isolated nodes, and only
those pair types explicitly enabled in the configuration.

Scientific methodology
----------------------
Connectivity: f_LCC = N_LCC / N_original. The second largest component and
species participation in the combined LCC are also reported. If several
components tie for largest, the component with the lowest local node index is
selected for composition reporting. Each species' participation uses its own
population as denominator. Independent LCC and combined participation differ.

Periodic winding: an edge i -> j has integer lattice shift n_ij. Traversal
assigns q_j = q_i + n_ij. A revisited node yields w = q_i + n_ij - q_j.
Nonzero w indicates genuine periodic winding, not merely a boundary contact.
Directional wrapping means a nonzero projection. Independent XY/XZ/YZ/XYZ
requires the corresponding projected winding rank within ONE component.
Percolation probability is the fraction of analyzed frames with that state.
Wrapping-node fraction includes all nodes in any winding component.

Robust connectivity: k-stub retains nodes with >= k original neighbors;
k-core recursively removes nodes with fewer than k remaining neighbors.
P_k = N_LCC_after_pruning / N_original for both. Surviving fractions include
all surviving nodes, not just the LCC. Unique neighbors define degree.

Cluster statistics: S = sum(s*s*n_s)/sum(s*n_s) excluding one largest cluster;
nonwrapping S excludes all winding components. Empty remainder returns zero,
matching the original script. P_cluster is cluster-count weighted; P_node is
node weighted. Distributions pool counts across sampled frames per trajectory.

Critical radius: incrementally add edges in ascending distance using union-find
with lattice potentials. r* is the first distance producing winding. An
unresolved r* is NaN; a separate capped value min(r*, r_max) is a lower-bound
diagnostic. Combined scans apply one common radius to all allowed pair types,
not their distinct nominal cutoffs. Nominal consistency is checked only where
these definitions coincide. Angular filtering is identical for nominal and
scanned graphs. A critical radius is a contact threshold, not a pore radius.

Hydrogen bonds: D--A distance <= pair cutoff AND D-H...A angle >= threshold.
The angle is evaluated at H, with H and acceptor imaged consistently relative
to the donor. Either valid donor-to-acceptor direction can establish an
undirected edge. Donor hydrogens are mapped by topology bonds when available,
otherwise by residue (one donor per residue, user must verify assignment).
Pairs without an eligible donor/acceptor produce no edges in this mode, not
fallback distance contacts. No H--A distance criterion is imposed.

Geometry: orthorhombic and triclinic cells, including partial periodicity.
For safe finite image enumeration, every active search cutoff must be strictly
below half the perpendicular cell height for each periodic lattice direction.
This conservative condition ensures at most one image per pair and excludes
self-image contacts. Unsupported cutoffs fail rather than silently miscount.
A nonperiodic cell can omit box dimensions; no nonperiodic spanning test is
performed. Distances are in nm (MDAnalysis coordinates converted from A).

Persistence: consecutive sampled wrapping states, not molecular lifetimes.
Complete episodes use the next sampled nonwrapping timestamp minus the first
wrapping timestamp. A right-censored episode retains the original convention
of adding the median sampling interval to the last observed time; that final
interval is an extrapolation and is explicitly flagged. Single-frame durations
are undefined. No unsampled interruptions can be detected. Censored and
uncensored descriptive means are not survival-analysis estimates.

Statistics: frame means, sample SD, quantiles, contiguous-block SEM (diagnostic,
not guaranteed independent; missing observations remain in their original time
blocks), and equal-weight means of replica means with
sample between-replica SD. No replica pooling across different systems.

Requirements / installation
---------------------------
Python 3.10+, numpy, pandas, scipy, MDAnalysis, matplotlib, threadpoolctl.
    pip install numpy pandas scipy MDAnalysis matplotlib threadpoolctl

Usage
-----
1. Edit only USER CONFIGURATION and USER OUTPUT CONFIGURATION below.
2. Run built-in validation: python molecular_network_percolation.py --self-test
3. Trial run: python molecular_network_percolation.py --max-frames 20
4. Production: python molecular_network_percolation.py
Use a fresh output directory for production. Relative paths resolve from the
current working directory. Batch parallelism is exclusively across independent
complete trajectories. One trajectory is always analyzed serially.

Outputs
-------
MASTER_SUMMARY.csv, metadata and logs, and enabled analysis directories 01--09.
Each per-frame table uses frame, time_ps, time_ns and network identifiers.
Batch runs add system/replica directories and a root replica/system summary.
CSV distributions and numerical summaries are independent of figures/Grace.
Version 2.1: explicit second-LCC comparison columns and plots, additional
cutoff-sensitivity figures, grouped directional figures by network, and
independent PNG/PDF switches. Time-series wrapping states are binary samples,
not probabilities. Critical-radius CDFs are conditional on resolved frames.
No coordination motifs, ion exchange, diffusion or conductivity are inferred.

Change notes relative to the original AEI script
-----------------------------------------------
Retains lattice traversal, union-find, k-stub/core and cluster definitions;
adds individual species-2 and general combined graphs, fixes angular scan
inconsistency, guards finite image searches, uses unique degrees, and handles
nonuniform timestamps without treating the median as every elapsed interval.
Original production equivalence must be checked on original trajectories.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sys
import tempfile
import warnings
from collections import Counter, defaultdict, deque
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from dataclasses import dataclass
from itertools import product
from multiprocessing import get_context
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy
from scipy.spatial import cKDTree
import MDAnalysis as mda
from MDAnalysis.exceptions import NoDataError
import matplotlib
from threadpoolctl import threadpool_limits


# =============================================================================
# USER CONFIGURATION
# =============================================================================
# Modify this section and USER OUTPUT CONFIGURATION only.
# Distance: nm; time: ps; angle: degrees.
# One or two species; individual and combined networks are constructed automatically.


# -----------------------------------------------------------------------------
# 1. SYSTEM AND INPUT FILES
# -----------------------------------------------------------------------------
# Relative or absolute paths; formats supported by MDAnalysis (.tpr, .gro,
# .pdb, .psf; .xtc, .trr, .dcd). Ignored when BATCH_ANALYSIS = True.

SYSTEM_NAME = "AEI-Utr-W"

TOPOLOGY_FILE = (
    "/data3/samuel/PROJECTS/Collaborations/ANION-EXCHANGE-IONOMERS/"
    "interface/untreated/polymer-water-interface/6nm/"
    "equil-after-ann-freeze/prod.tpr"
)

TRAJECTORY_FILE = (
    "/data3/samuel/PROJECTS/Collaborations/ANION-EXCHANGE-IONOMERS/"
    "interface/untreated/polymer-water-interface/6nm/"
    "equil-after-ann-freeze/prod.xtc"
)


# -----------------------------------------------------------------------------
# 2. OPTIONAL MULTIPLE SYSTEMS AND REPLICAS
# -----------------------------------------------------------------------------
# False: use Section 1 only. True: process the systems below, each with one
# or more independent trajectories. All must share compatible selections and
# contact definitions. Replicas are averaged only within their own system.

BATCH_ANALYSIS = False

SYSTEMS = {

    "System_1": {

        "rep1": (
            "system1/rep1/prod.tpr",
            "system1/rep1/prod.xtc",
        ),

        "rep2": (
            "system1/rep2/prod.tpr",
            "system1/rep2/prod.xtc",
        ),

    },

    # "System_2": {
    #     "rep1": ("system2/rep1/prod.tpr", "system2/rep1/prod.xtc"),
    #     "rep2": ("system2/rep2/prod.tpr", "system2/rep2/prod.xtc"),
    # },

}


# -----------------------------------------------------------------------------
# 3. TRAJECTORY INTERVAL AND SAMPLING
# -----------------------------------------------------------------------------
# None starts at the first available frame or ends at the last frame.
# Stride applies to eligible frames in the inclusive time window.
# Example: saved interval 10 ps and stride 10 gives 100 ps resolution.

BEGIN_TIME_PS = 0.0

END_TIME_PS = None

TRAJECTORY_STRIDE = 10


# -----------------------------------------------------------------------------
# 4. PERIODIC BOUNDARY CONDITIONS
# -----------------------------------------------------------------------------
# Bulk: (True, True, True); XY film: (True, True, False);
# XZ film: (True, False, True); YZ film: (False, True, True);
# nonperiodic: (False, False, False). For triclinic cells these are lattice axes.

PERIODIC_AXES = (True, True, False)

# Optional overrides, used only in batch mode.
SYSTEM_PERIODIC_AXES = {

    # "System_1": (True, True, True),
    # "System_2": (True, True, False),

}


# -----------------------------------------------------------------------------
# 5. MOLECULAR SPECIES AND ATOM SELECTIONS
# -----------------------------------------------------------------------------
# One representative atom per molecule, ion or functional site.
# Examples: water OW, PF6 P, BF4 B, CO2 CZ, cationic site N.
# Actual topology atom/residue names must match. Selections must be disjoint.
# Names are used in output labels. If Species 2 is disabled, its settings and
# combined-network settings are ignored.

SPECIES_1_NAME = "Water"

SPECIES_1_SELECTION = "resname SOL and name OW"


ANALYZE_SECOND_SPECIES = True

SPECIES_2_NAME = "Anion"

SPECIES_2_SELECTION = "resname Bro or name Bro"


# -----------------------------------------------------------------------------
# 6. NETWORK CONSTRUCTION AND CONTACT CUTOFFS
# -----------------------------------------------------------------------------
# 11: Species 1--Species 1; 22: Species 2--Species 2; 12: cross-species.
# Use physically justified cutoffs, e.g. RDF first minima. Values are examples.

CUTOFF_11_NM = 0.40

CUTOFF_22_NM = 0.40

CUTOFF_12_NM = 0.40


# Individual networks use only their own species' contacts.
# Both species enabled -> all three networks by default.
ANALYZE_SPECIES_1_NETWORK = True

ANALYZE_SPECIES_2_NETWORK = True

ANALYZE_COMBINED_NETWORK = True


# Combined network edge rules (do not affect the independent graphs).
# Original water-bromide network: 11=True, 22=False, 12=True.
# All contacts: all True. Cross-only bipartite network: only 12=True.
# If 12=False the two species cannot share a connected component.
INCLUDE_11_EDGES = True

INCLUDE_22_EDGES = False

INCLUDE_12_EDGES = True


# -----------------------------------------------------------------------------
# 7. NETWORK EDGE DEFINITION
# -----------------------------------------------------------------------------
# distance_shell: representative-atom distances only (original production mode).
# hbond_geometry: D--A distance plus D-H...A angle; use meaningful donors and
# acceptors. Hydrogen and acceptor settings are ignored in distance mode.

EDGE_MODE = "distance_shell"

# Set donor H selection to None for a nondonor. The node must be the donor atom.
SPECIES_1_H_SELECTION = "resname SOL and name HW1 HW2"

SPECIES_2_H_SELECTION = None

# Acceptor eligibility is independent of donor eligibility.
SPECIES_1_IS_ACCEPTOR = True

SPECIES_2_IS_ACCEPTOR = True

# Angle at H; a linear D-H...A is 180 degrees.
HBOND_DHA_MIN_DEG = 150.0


# -----------------------------------------------------------------------------
# 8. ANALYSIS SWITCHES
# -----------------------------------------------------------------------------
# True: calculate and export. False: omit the corresponding outputs.
# Shared graph information may be computed internally for enabled analyses.

ANALYZE_LCC = True

ANALYZE_KSTUB = True

ANALYZE_KCORE = True

ANALYZE_PERIODIC_PERCOLATION = True

ANALYZE_CRITICAL_RADIUS = True

ANALYZE_CLUSTER_DISTRIBUTION = True

ANALYZE_DEGREE_DISTRIBUTION = True

ANALYZE_NETWORK_PERSISTENCE = True

ANALYZE_CUTOFF_SENSITIVITY = True


# -----------------------------------------------------------------------------
# 9. LARGEST CONNECTED COMPONENT (LCC)
# -----------------------------------------------------------------------------
# f_LCC = N_LCC/N_original. In the combined network, separately report each
# species' participation (number in combined LCC / original species count).
# These differ from the independent species LCC fractions.

REPORT_SECOND_LCC = True

REPORT_LCC_SPECIES_PARTICIPATION = True


# -----------------------------------------------------------------------------
# 10. ROBUST NETWORK ANALYSIS: k-STUB AND k-CORE
# -----------------------------------------------------------------------------
# k-stub: one-pass original-degree threshold. k-core: recursive pruning.
# Both strengths use the original population. P_core <= P_stub <= f_LCC.
# Ignored when both robustness analyses are disabled.

K_VALUES = (1, 2, 3, 4, 5)

REPORT_PRUNED_SPECIES_PARTICIPATION = True

ANALYZE_PRUNED_NETWORK_WRAPPING = True


# -----------------------------------------------------------------------------
# 11. PERIODIC PERCOLATION
# -----------------------------------------------------------------------------
# Nonzero integer lattice winding, not a cluster touching box boundaries.
# Independent 2D/3D wrapping requires projected winding rank 2/3 within one
# component. Only periodic directions are reported.

ANALYZE_INDEPENDENT_2D_WRAPPING = True

ANALYZE_INDEPENDENT_3D_WRAPPING = True

REPORT_WRAPPING_SPECIES_PARTICIPATION = True


# -----------------------------------------------------------------------------
# 12. CRITICAL CONNECTION RADIUS
# -----------------------------------------------------------------------------
# First connection radius yielding winding; unresolved = NaN. Report resolved
# fraction, conditional mean and capped r* separately. Combined scans use a
# common absolute radius rather than pair-specific nominal cutoffs.
# Ignored when ANALYZE_CRITICAL_RADIUS = False.

CRITICAL_RADIUS_MAX_NM = 0.50

CRITICAL_RADIUS_SPECIES_1 = True

CRITICAL_RADIUS_SPECIES_2 = True

CRITICAL_RADIUS_COMBINED = False

# Warn if the resolved-frame mean is based on fewer than this fraction.
MIN_RESOLVED_FRACTION = 0.95


# -----------------------------------------------------------------------------
# 13. CUTOFF SENSITIVITY ANALYSIS
# -----------------------------------------------------------------------------
# Trial radii in nm; one common radius for all allowed pairs in combined scans.
# Ignored when ANALYZE_CUTOFF_SENSITIVITY = False.

CUTOFF_SCAN_NM = (

    0.32, 0.34, 0.35, 0.36,
    0.38, 0.40, 0.42, 0.45, 0.50,

)

CUTOFF_SCAN_SPECIES_1 = True

CUTOFF_SCAN_SPECIES_2 = True

CUTOFF_SCAN_COMBINED = False


# -----------------------------------------------------------------------------
# 14. NETWORK PERSISTENCE
# -----------------------------------------------------------------------------
# Consecutive sampled wrapping states; boundary episodes are censored.
# False: descriptive mean of complete episodes only.
# True: include observed/capped-at-window episode durations in that mean.
# Neither option is a censoring-corrected lifetime estimate.

INCLUDE_CENSORED_EPISODES_IN_MEAN = False


# -----------------------------------------------------------------------------
# 15. PARALLEL EXECUTION
# -----------------------------------------------------------------------------
# False: sequential jobs; all parallel parameters ignored.
# True: independent systems/replicas in separate processes only.
# A single trajectory is always serial; frames are never divided into jobs.
# Set workers <= allocated CPUs (e.g. SLURM --cpus-per-task=6).
# Actual workers <= number of independent trajectories.

PARALLEL_EXECUTION = False

N_WORKERS = 6

LIMIT_INNER_THREADS = True


# -----------------------------------------------------------------------------
# 16. STATISTICAL REPORTING
# -----------------------------------------------------------------------------
# Contiguous blocks provide convergence diagnostics; between-replica SD is
# separately calculated from independent replica means, not from frame SD.

N_TIME_BLOCKS = 5

PRINT_EVERY_N_ANALYZED_FRAMES = 20


# -----------------------------------------------------------------------------
# 17. COMPOSITION AND GRAPH VALIDATION
# -----------------------------------------------------------------------------
# None disables expected-count check. Empty/overlapping selections always fail.
# In batch mode expected counts apply to every trajectory.
# STRICT_COUNTS=False warns instead of failing on count mismatch.

EXPECTED_N_SPECIES_1 = None

EXPECTED_N_SPECIES_2 = None

STRICT_COUNTS = True

# Check pruning hierarchy, winding consistency and equivalent radius thresholds.
VALIDATE_GRAPH_INVARIANTS = True


# =============================================================================
# USER OUTPUT CONFIGURATION
# =============================================================================


# -----------------------------------------------------------------------------
# 18. OUTPUT DIRECTORY
# -----------------------------------------------------------------------------
# Relative path is resolved from the current working directory; absolute path
# also accepted. Analysis directories are created only for enabled calculations.
# False protects nonempty output directories. True replaces named output files
# but never deletes unrelated files; use a fresh directory to avoid stale files.

OUTPUT_DIR = "Percolation_Results"

OVERWRITE_RESULTS = True


# -----------------------------------------------------------------------------
# 19. DATA EXPORT
# -----------------------------------------------------------------------------
# Numerical summaries, metadata and logs are always written.
# Optional per-frame and block CSVs and Grace plotting data.

SAVE_PER_FRAME_DATA = True

SAVE_BLOCK_STATISTICS = True

WRITE_AGR_FILES = True


# -----------------------------------------------------------------------------
# 20. FIGURE GENERATION
# -----------------------------------------------------------------------------
# False: no Python figures, all figure settings ignored; Grace independent.
# SHOW_FIGURES=False is recommended for HPC/SLURM.

GENERATE_FIGURES = True

SAVE_FIGURES = True

SHOW_FIGURES = False

# Independent image-format switches (Grace export is separate).
SAVE_PNG_FIGURES = True

SAVE_PDF_FIGURES = False

PLOT_DPI = 600


# -----------------------------------------------------------------------------
# 21. FIGURE APPEARANCE
# -----------------------------------------------------------------------------
# Visualization only; ignored when GENERATE_FIGURES=False.

PLOT_FIGSIZE = (8.5, 6.5)

PLOT_PK_FIGSIZE = (9.2, 6.8)

PLOT_BAR_WIDTH = 0.65

PLOT_FONT_FAMILY = "DejaVu Sans"

PLOT_AXIS_LABEL_SIZE = 24

PLOT_TICK_LABEL_SIZE = 22

PLOT_LEGEND_SIZE = 18

PLOT_SPINE_LINEWIDTH = 3.0

PLOT_LINEWIDTH = 2.5

PLOT_MARKER_SIZE = 7

PLOT_BAR_EDGE_WIDTH = 1.2

PLOT_ERROR_LINEWIDTH = 2.0

PLOT_TICK_WIDTH = 1.5

PLOT_CAPSIZE = 7

PLOT_SHOW_TITLES = False

PLOT_SHOW_GRID = False

PLOT_Y_HEADROOM = 1.20

# Individual and combined network colors, line styles and markers.
SPECIES_1_COLOR = "blue"

SPECIES_2_COLOR = "red"

COMBINED_COLOR = "black"

SPECIES_1_LINESTYLE = "-"

SPECIES_2_LINESTYLE = "--"

COMBINED_LINESTYLE = "-"

SPECIES_1_MARKER = "o"

SPECIES_2_MARKER = "s"

COMBINED_MARKER = "^"


# =============================================================================
# END OF USER CONFIGURATION -- NO USER MODIFICATIONS BELOW
# =============================================================================

ANALYSIS_VERSION = "2.1.0"

# =============================================================================
# 4. GRAPH DATA TYPES
# =============================================================================

@dataclass
class Edge:
    i: int
    j: int
    shift: np.ndarray
    distance_nm: float
    kind: str = "generic"


@dataclass
class ComponentInfo:
    nodes: List[int]
    winding_vectors: List[np.ndarray]
    rank_xyz: int
    rank_xy: int
    wrap_x: bool
    wrap_y: bool
    wrap_z: bool


# =============================================================================
# CELL / PBC UTILITIES
# =============================================================================

def cell_matrix_nm(dimensions_A: Sequence[float]) -> np.ndarray:
    """
    Build a triclinic cell matrix H (rows = a,b,c) in nm from
    MDAnalysis dimensions [lx,ly,lz,alpha,beta,gamma].
    """
    d = np.asarray(dimensions_A, dtype=float)
    if d.shape != (6,) or not np.all(np.isfinite(d)):
        raise RuntimeError("Frame has incomplete box dimensions.")

    a, b, c = d[:3] / 10.0
    if np.any(d[3:6] <= 0) or np.any(d[3:6] >= 180):
        raise ValueError("Invalid cell angles.")
    alpha, beta, gamma = np.deg2rad(d[3:6])

    if min(a, b, c) <= 0:
        raise RuntimeError(f"Invalid box lengths in Angstrom: {d[:3]}")

    sg = math.sin(gamma)
    if abs(sg) < 1e-12:
        raise RuntimeError("Degenerate cell: sin(gamma) approximately zero.")

    va = np.array([a, 0.0, 0.0])
    vb = np.array([b * math.cos(gamma), b * sg, 0.0])

    cx = c * math.cos(beta)
    cy = c * (math.cos(alpha) - math.cos(beta) * math.cos(gamma)) / sg
    cz2 = c*c - cx*cx - cy*cy
    if cz2 < -1e-10:
        raise RuntimeError("Invalid triclinic box geometry.")
    vc = np.array([cx, cy, math.sqrt(max(0.0, cz2))])

    H = np.vstack((va, vb, vc))
    if abs(np.linalg.det(H)) < 1e-12:
        raise RuntimeError("Singular simulation cell.")
    return H


def fractional_coordinates(positions_nm: np.ndarray, H: np.ndarray) -> np.ndarray:
    return np.asarray(positions_nm, dtype=float) @ np.linalg.inv(H)


def wrap_positions(
    positions_nm: np.ndarray,
    H: np.ndarray,
    pbc: Sequence[bool],
) -> Tuple[np.ndarray, np.ndarray]:
    s = fractional_coordinates(positions_nm, H)
    sw = s.copy()
    for axis, use_pbc in enumerate(pbc):
        if use_pbc:
            sw[:, axis] -= np.floor(sw[:, axis])
    return sw @ H, sw


def mic_vector(r_from, r_to, H, pbc):
    """Exact minimum image, including skew cells and partial periodicity.

    A rounded fractional candidate gives an upper bound R. Any better
    image must satisfy |fractional displacement| <= R * ||H^-1_column||.
    Enumerating those integer shifts is sufficient; no orthogonal assumption.
    """
    inv = np.linalg.inv(H)
    ds = (np.asarray(r_to) - np.asarray(r_from)) @ inv
    shift = np.array([int(np.rint(ds[i])) if pbc[i] else 0 for i in range(3)])
    best = (ds - shift) @ H
    radius = np.linalg.norm(best)
    bounds = radius * np.linalg.norm(inv, axis=0) + 1e-12
    ranges = [range(math.ceil(ds[i]-bounds[i]), math.floor(ds[i]+bounds[i])+1)
              if pbc[i] else (0,) for i in range(3)]
    for candidate in product(*ranges):
        v = (ds - candidate) @ H
        if np.dot(v, v) < np.dot(best, best):
            best = v
    return best


def image_shifts(pbc: Sequence[bool]) -> np.ndarray:
    vals = [(-1, 0, 1) if use else (0,) for use in pbc]
    return np.asarray(
        [(i, j, k) for i in vals[0] for j in vals[1] for k in vals[2]],
        dtype=int,
    )

# =============================================================================
# NEIGHBOR SEARCH -- PERIODIC IMAGE CONTACTS
# =============================================================================


def _replicated_points(
    positions_nm: np.ndarray,
    H: np.ndarray,
    pbc: Sequence[bool],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Explicitly replicate primary-cell positions along periodic axes.
    Returns:
       replicated_xyz
       original_index
       lattice_shift
    """
    pos = positions_nm  # Already wrapped by caller; do not wrap twice.
    shifts = image_shifts(pbc)

    xyz = []
    ids = []
    shs = []
    base = np.arange(len(pos), dtype=int)

    for sh in shifts:
        xyz.append(pos + sh @ H)
        ids.append(base)
        shs.append(np.repeat(sh[None, :], len(pos), axis=0))

    return np.vstack(xyz), np.concatenate(ids), np.vstack(shs)


def same_set_distance_edges(
    positions_nm: np.ndarray,
    H: np.ndarray,
    pbc: Sequence[bool],
    cutoff_nm: float,
    kind: str,
) -> List[Edge]:
    """
    Unique pair edges among one node set, with periodic lattice shift stored.
    """
    pos, _ = wrap_positions(positions_nm, H, pbc)
    if len(pos) == 0:
        return []

    rep_xyz, rep_ids, rep_sh = _replicated_points(pos, H, pbc)
    tree = cKDTree(rep_xyz)
    neigh = tree.query_ball_point(pos, r=cutoff_nm + 1e-12)

    edge_map: Dict[Tuple[int, int, int, int, int], float] = {}

    for i, matches in enumerate(neigh):
        for idx in matches:
            j = int(rep_ids[idx])
            sh = rep_sh[idx].astype(int)

            if i == j:
                continue

            dist = float(np.linalg.norm(rep_xyz[idx] - pos[i]))
            if dist > cutoff_nm + 1e-12:
                continue

            if i < j:
                a, b, csh = i, j, sh
            else:
                a, b, csh = j, i, -sh

            key = (a, b, int(csh[0]), int(csh[1]), int(csh[2]))
            if key not in edge_map or dist < edge_map[key]:
                edge_map[key] = dist

    edges = [
        Edge(
            i=k[0], j=k[1],
            shift=np.array(k[2:5], dtype=int),
            distance_nm=d,
            kind=kind,
        )
        for k, d in edge_map.items()
    ]
    edges.sort(key=lambda e: e.distance_nm)
    return edges


def cross_set_distance_edges(
    pos_A_nm: np.ndarray,
    pos_B_nm: np.ndarray,
    H: np.ndarray,
    pbc: Sequence[bool],
    cutoff_nm: float,
    b_index_offset: int,
    kind: str,
) -> List[Edge]:
    """
    Edges between node sets A and B.
    Nodes A use [0..nA-1]; nodes B use [b_index_offset..].
    Stored shift is applied to B relative to A.
    """
    A, _ = wrap_positions(pos_A_nm, H, pbc)
    B, _ = wrap_positions(pos_B_nm, H, pbc)

    if len(A) == 0 or len(B) == 0:
        return []

    rep_B, rep_ids, rep_sh = _replicated_points(B, H, pbc)
    tree = cKDTree(rep_B)
    neigh = tree.query_ball_point(A, r=cutoff_nm + 1e-12)

    edge_map: Dict[Tuple[int, int, int, int, int], float] = {}

    for ia, matches in enumerate(neigh):
        for idx in matches:
            jb_local = int(rep_ids[idx])
            sh = rep_sh[idx].astype(int)
            dist = float(np.linalg.norm(rep_B[idx] - A[ia]))
            if dist > cutoff_nm + 1e-12:
                continue

            jb = b_index_offset + jb_local
            key = (ia, jb, int(sh[0]), int(sh[1]), int(sh[2]))
            if key not in edge_map or dist < edge_map[key]:
                edge_map[key] = dist

    return [
        Edge(
            i=k[0], j=k[1],
            shift=np.array(k[2:5], dtype=int),
            distance_nm=d,
            kind=kind,
        )
        for k, d in edge_map.items()
    ]

# =============================================================================
def angle_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 <= 1e-15 or n2 <= 1e-15:
        return np.nan
    c = float(np.dot(v1, v2) / (n1*n2))
    c = min(1.0, max(-1.0, c))
    return math.degrees(math.acos(c))


# =============================================================================
# GRAPH TOPOLOGY AND PERIODIC WINDING
# =============================================================================


def adjacency_from_edges(
    n_nodes: int,
    edges: Sequence[Edge],
    active: Optional[np.ndarray] = None,
) -> List[List[Tuple[int, np.ndarray, float, str]]]:
    if active is None:
        active = np.ones(n_nodes, dtype=bool)
    else:
        active = np.asarray(active, dtype=bool)

    adj: List[List[Tuple[int, np.ndarray, float, str]]] = [
        [] for _ in range(n_nodes)
    ]
    for e in edges:
        if not (active[e.i] and active[e.j]):
            continue
        adj[e.i].append((e.j, e.shift.copy(), e.distance_nm, e.kind))
        adj[e.j].append((e.i, -e.shift.copy(), e.distance_nm, e.kind))
    return adj


def integer_rank(vectors: Sequence[np.ndarray], axes: Sequence[int]) -> int:
    """Exact rank of projected integer winding vectors (at most 3 columns).

    Use integer elimination instead of a floating-point singular-value test.
    Python integers avoid overflow in cross-products during elimination.
    """
    basis = []
    for v in vectors:
        row = [int(v[a]) for a in axes]
        for pivot, b in basis:
            if row[pivot]:
                x, y = b[pivot], row[pivot]
                row = [x*r - y*t for r, t in zip(row, b)]
        if any(row):
            pivot = next(i for i, val in enumerate(row) if val)
            divisor = math.gcd(*row)
            row = [r//divisor for r in row]
            basis.append((pivot, row))
            if len(basis) == len(axes):
                break
    return len(basis)


def canonical_winding(v: np.ndarray) -> np.ndarray:
    r = np.asarray(v, dtype=int).copy()
    nz = np.flatnonzero(r)
    if nz.size and r[nz[0]] < 0:
        r = -r
    return r


def connected_components_with_winding(
    n_nodes: int,
    edges: Sequence[Edge],
    active: Optional[np.ndarray] = None,
) -> Tuple[List[ComponentInfo], np.ndarray, List[List[Tuple[int, np.ndarray, float, str]]]]:
    """
    Exact graph traversal with lattice-image coordinates q.

    For edge i -> j carrying lattice shift n:
         q_j = q_i + n

    Revisiting j yields cycle winding:
         w = q_i + n - q_j

    w != 0 => genuine periodic winding.
    """
    if active is None:
        active = np.ones(n_nodes, dtype=bool)
    else:
        active = np.asarray(active, dtype=bool)

    adj = adjacency_from_edges(n_nodes, edges, active)

    visited = np.zeros(n_nodes, dtype=bool)
    q = np.zeros((n_nodes, 3), dtype=int)
    comp_id = np.full(n_nodes, -1, dtype=int)
    comps: List[ComponentInfo] = []

    for start in range(n_nodes):
        if not active[start] or visited[start]:
            continue

        queue = deque([start])
        visited[start] = True
        q[start] = 0
        nodes: List[int] = []
        winds: List[np.ndarray] = []

        while queue:
            i = queue.popleft()
            nodes.append(i)

            for j, shift, _, _ in adj[i]:
                expected = q[i] + shift

                if not visited[j]:
                    visited[j] = True
                    q[j] = expected
                    queue.append(j)
                else:
                    residual = expected - q[j]
                    if np.any(residual != 0):
                        w = canonical_winding(residual)
                        if not any(np.array_equal(w, old) for old in winds):
                            winds.append(w)

        info = ComponentInfo(
            nodes=nodes,
            winding_vectors=winds,
            rank_xyz=integer_rank(winds, (0,1,2)),
            rank_xy=integer_rank(winds, (0,1)),
            wrap_x=any(w[0] != 0 for w in winds),
            wrap_y=any(w[1] != 0 for w in winds),
            wrap_z=any(w[2] != 0 for w in winds),
        )
        cid = len(comps)
        for node in nodes:
            comp_id[node] = cid
        comps.append(info)

    return comps, comp_id, adj


# =============================================================================
# DEGREE-BASED ROBUSTNESS: k-STUB AND k-CORE
# =============================================================================

def simple_neighbor_sets(n_nodes: int, edges: Sequence[Edge]) -> List[set]:
    nbr = [set() for _ in range(n_nodes)]
    for e in edges:
        nbr[e.i].add(e.j)
        nbr[e.j].add(e.i)
    return nbr


def static_k_stub_mask(
    n_nodes: int,
    edges: Sequence[Edge],
    k: int,
) -> np.ndarray:
    """
    k-stub:
    retain nodes with >= k neighbors in ORIGINAL graph.
    Neighbor nodes do not need to survive.
    """
    nbr = simple_neighbor_sets(n_nodes, edges)
    degree = np.asarray([len(x) for x in nbr], dtype=int)
    return degree >= k


def iterative_k_core_mask(
    n_nodes: int,
    edges: Sequence[Edge],
    k: int,
) -> np.ndarray:
    """
    Recursive pruning:
    repeatedly remove nodes with current degree < k.

    This reproduces the operational description in the reference AEM paper.
    """
    nbr = simple_neighbor_sets(n_nodes, edges)
    degree = np.asarray([len(x) for x in nbr], dtype=int)
    active = np.ones(n_nodes, dtype=bool)

    queue = deque(np.flatnonzero(degree < k).tolist())
    while queue:
        i = queue.popleft()
        if not active[i]:
            continue

        active[i] = False
        for j in nbr[i]:
            if active[j]:
                degree[j] -= 1
                if degree[j] == k - 1:
                    queue.append(j)

    return active


def lcc_size(
    n_nodes: int,
    edges: Sequence[Edge],
    active: Optional[np.ndarray] = None,
) -> int:
    comps, _, _ = connected_components_with_winding(n_nodes, edges, active)
    return max((len(c.nodes) for c in comps), default=0)


def _graph_wrap_flags(components: Sequence[ComponentInfo]) -> Tuple[bool, bool, bool]:
    """Return x, y, and independent-xy wrapping flags for a component collection."""
    return (
        any(c.wrap_x for c in components),
        any(c.wrap_y for c in components),
        any(c.rank_xy >= 2 for c in components),
    )


# GENERAL GRAPH METRICS
# =============================================================================

def truncated_mean_cluster_size(components: Sequence[ComponentInfo]) -> float:
    """
    Standard truncated mean cluster size S.

    The largest connected component is excluded, consistent with the conventional
    finite-system percolation definition:
        S = sum_s s^2 n_s / sum_s s n_s
    with the largest cluster omitted.
    """
    if not components:
        return np.nan

    largest_index = max(
        range(len(components)),
        key=lambda idx: len(components[idx].nodes),
    )
    finite_sizes = [
        len(c.nodes)
        for idx, c in enumerate(components)
        if idx != largest_index
    ]
    if not finite_sizes:
        return 0.0

    counts = Counter(finite_sizes)
    numerator = sum(s * s * n for s, n in counts.items())
    denominator = sum(s * n for s, n in counts.items())
    return float(numerator / denominator) if denominator else 0.0


def nonwrapping_mean_cluster_size(components: Sequence[ComponentInfo]) -> float:
    """
    Diagnostic mean size of strictly nonwrapping clusters.

    All components carrying a non-zero winding vector are excluded. This is retained
    as a topology-specific diagnostic, but the standard truncated mean cluster size
    is the primary reported susceptibility-like quantity.
    """
    if not components:
        return np.nan

    finite_sizes = [
        len(c.nodes)
        for c in components
        if c.rank_xyz == 0
    ]
    if not finite_sizes:
        return 0.0

    counts = Counter(finite_sizes)
    numerator = sum(s * s * n for s, n in counts.items())
    denominator = sum(s * n for s, n in counts.items())
    return float(numerator / denominator) if denominator else 0.0


def general_graph_metrics(
    n_nodes: int,
    edges: Sequence[Edge],
    reference_node_count: Optional[int] = None,
) -> Tuple[Dict[str, float], List[ComponentInfo], Counter, List[int]]:
    comps, comp_id, adj = connected_components_with_winding(n_nodes, edges)

    sizes = sorted((len(c.nodes) for c in comps), reverse=True)
    lcc = sizes[0] if sizes else 0
    slcc = sizes[1] if len(sizes) > 1 else 0
    degrees = np.asarray([len(x) for x in simple_neighbor_sets(n_nodes, edges)], dtype=int)

    winding_nodes = set()
    for c in comps:
        if c.rank_xyz > 0:
            winding_nodes.update(c.nodes)

    out = {
        "n_nodes": n_nodes,
        "n_edges": len(edges),
        "n_components": len(comps),
        "lcc_size": lcc,
        "lcc_fraction": lcc / n_nodes if n_nodes else np.nan,
        "second_lcc_size": slcc,
        "second_lcc_fraction": slcc / n_nodes if n_nodes else np.nan,
        "truncated_mean_cluster_size": truncated_mean_cluster_size(comps),
        "nonwrapping_mean_cluster_size": nonwrapping_mean_cluster_size(comps),
        "mean_degree": float(np.mean(degrees)) if len(degrees) else np.nan,
        "degree0_fraction": float(np.mean(degrees == 0)) if len(degrees) else np.nan,
        "degree1_fraction": float(np.mean(degrees == 1)) if len(degrees) else np.nan,
        "degree2_fraction": float(np.mean(degrees == 2)) if len(degrees) else np.nan,
        "degree_ge3_fraction": float(np.mean(degrees >= 3)) if len(degrees) else np.nan,
        "wrap_x": int(any(c.wrap_x for c in comps)),
        "wrap_y": int(any(c.wrap_y for c in comps)),
        "wrap_z": int(any(c.wrap_z for c in comps)),
        "wrap_xy_independent": int(any(c.rank_xy >= 2 for c in comps)),
        "wrap_xyz_independent": int(any(c.rank_xyz >= 3 for c in comps)),
        "wrap_xz_independent": int(any(integer_rank(c.winding_vectors, (0,2)) >= 2 for c in comps)),
        "wrap_yz_independent": int(any(integer_rank(c.winding_vectors, (1,2)) >= 2 for c in comps)),
        "max_winding_rank_xyz": max((c.rank_xyz for c in comps), default=0),
        "max_winding_rank_xy": max((c.rank_xy for c in comps), default=0),
        "wrapping_node_fraction": (
            len(winding_nodes) / n_nodes if n_nodes else np.nan
        ),
    }

    if reference_node_count is not None and reference_node_count > 0:
        winding_reference = sum(1 for i in winding_nodes if i < reference_node_count)
        out["wrapping_reference_fraction"] = winding_reference / reference_node_count

    return out, comps, Counter(degrees.tolist()), sizes


# =============================================================================
# CRITICAL CONNECTION RADIUS -- LATTICE-POTENTIAL UNION-FIND
# =============================================================================

class WindingDSU:
    """
    Union-find with integer lattice potentials for incremental percolation.

    offset[x] = q_x - q_parent[x]
    Edge relation: q_j = q_i + shift
    """

    def __init__(self, n: int):
        self.parent = np.arange(n, dtype=int)
        self.rank = np.zeros(n, dtype=int)
        self.offset = np.zeros((n, 3), dtype=int)
        self.winds: List[List[np.ndarray]] = [[] for _ in range(n)]

    def find(self, x: int) -> Tuple[int, np.ndarray]:
        p = int(self.parent[x])
        if p == x:
            return x, np.zeros(3, dtype=int)

        root, p_to_root = self.find(p)
        old = self.offset[x].copy()
        self.parent[x] = root
        self.offset[x] = old + p_to_root
        return root, self.offset[x].copy()

    @staticmethod
    def _add_wind(store: List[np.ndarray], v: np.ndarray) -> None:
        if not np.any(v):
            return
        w = canonical_winding(v)
        if not any(np.array_equal(w, old) for old in store):
            store.append(w)

    def union(self, i: int, j: int, shift: np.ndarray) -> int:
        ri, oi = self.find(i)
        rj, oj = self.find(j)
        shift = np.asarray(shift, dtype=int)

        if ri == rj:
            self._add_wind(self.winds[ri], oi + shift - oj)
            return ri

        # q_rj - q_ri = oi + shift - oj
        relation = oi + shift - oj

        if self.rank[ri] >= self.rank[rj]:
            self.parent[rj] = ri
            self.offset[rj] = relation
            for w in self.winds[rj]:
                self._add_wind(self.winds[ri], w)
            self.winds[rj] = []
            if self.rank[ri] == self.rank[rj]:
                self.rank[ri] += 1
            return ri

        self.parent[ri] = rj
        self.offset[ri] = -relation
        for w in self.winds[ri]:
            self._add_wind(self.winds[rj], w)
        self.winds[ri] = []
        return rj


def edges_below(edges: Sequence[Edge], cutoff_nm: float) -> List[Edge]:
    return [e for e in edges if e.distance_nm <= cutoff_nm + 1e-12]


# =============================================================================
# INPUT VALIDATION AND JOB CONFIGURATION
# =============================================================================


@dataclass(frozen=True)
class Job:
    """One complete trajectory; never split into parallel frame jobs."""

    system: str
    replica: str
    topology: str
    trajectory: str
    pbc: tuple
    output: Path


@dataclass(frozen=True)
class Network:
    """Network identifier, node species, allowed pair types and scan switches."""

    name: str
    species: tuple
    pairs: tuple
    critical: bool
    scan: bool


PAIR_TYPES = {"11": (1, 1), "22": (2, 2), "12": (1, 2)}


def network_definitions():
    """Derive the three graphs automatically from the user's switches."""
    definitions = []
    if ANALYZE_SPECIES_1_NETWORK:
        definitions.append(Network("Species_1", (1,), ("11",),
                                   ANALYZE_CRITICAL_RADIUS and CRITICAL_RADIUS_SPECIES_1,
                                   ANALYZE_CUTOFF_SENSITIVITY and CUTOFF_SCAN_SPECIES_1))
    if ANALYZE_SECOND_SPECIES:
        if ANALYZE_SPECIES_2_NETWORK:
            definitions.append(Network("Species_2", (2,), ("22",),
                                       ANALYZE_CRITICAL_RADIUS and CRITICAL_RADIUS_SPECIES_2,
                                       ANALYZE_CUTOFF_SENSITIVITY and CUTOFF_SCAN_SPECIES_2))
        if ANALYZE_COMBINED_NETWORK:
            pairs = tuple(p for p, enabled in (("11", INCLUDE_11_EDGES),
                                               ("22", INCLUDE_22_EDGES),
                                               ("12", INCLUDE_12_EDGES)) if enabled)
            definitions.append(Network("Combined", (1, 2), pairs,
                                       ANALYZE_CRITICAL_RADIUS and CRITICAL_RADIUS_COMBINED,
                                       ANALYZE_CUTOFF_SENSITIVITY and CUTOFF_SCAN_COMBINED))
    return definitions


def pair_cutoffs():
    return {"11": CUTOFF_11_NM, "22": CUTOFF_22_NM, "12": CUTOFF_12_NM}


def species_names():
    return {1: SPECIES_1_NAME, 2: SPECIES_2_NAME}


def network_labels():
    return {"Species_1": SPECIES_1_NAME, "Species_2": SPECIES_2_NAME,
            "Combined": f"{SPECIES_1_NAME} + {SPECIES_2_NAME}"}


def safe_label(label):
    """Job labels are directory names, not paths or shell expressions."""
    if not isinstance(label, str) or not label.strip() or label in (".", "..") or not re.fullmatch(r"[\w .-]+", label):
        raise ValueError(f"Unsafe/empty system or replica label: {label!r}")


def check_pbc(pbc):
    if not isinstance(pbc, (tuple, list)) or len(pbc) != 3 or any(type(x) is not bool for x in pbc):
        raise ValueError("PERIODIC_AXES must contain exactly three Boolean flags.")


def positive(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive.")


def validate_config():
    """Check only active options. Inactive optional parameters are ignored."""
    networks = network_definitions()
    if not networks:
        raise ValueError("Enable at least one network.")
    switches = (ANALYZE_LCC, ANALYZE_KSTUB, ANALYZE_KCORE,
                ANALYZE_PERIODIC_PERCOLATION, ANALYZE_CLUSTER_DISTRIBUTION,
                ANALYZE_DEGREE_DISTRIBUTION, ANALYZE_NETWORK_PERSISTENCE,
                any(n.critical for n in networks), any(n.scan for n in networks))
    if not any(switches):
        raise ValueError("Enable at least one analysis.")
    if type(TRAJECTORY_STRIDE) is not int or TRAJECTORY_STRIDE < 1:
        raise ValueError("TRAJECTORY_STRIDE must be a positive integer.")
    for t in (BEGIN_TIME_PS, END_TIME_PS):
        if t is not None and not np.isfinite(t):
            raise ValueError("Time bounds must be finite or None.")
    if BEGIN_TIME_PS is not None and END_TIME_PS is not None and BEGIN_TIME_PS > END_TIME_PS:
        raise ValueError("BEGIN_TIME_PS exceeds END_TIME_PS.")
    if type(N_TIME_BLOCKS) is not int or N_TIME_BLOCKS < 2:
        raise ValueError("N_TIME_BLOCKS must be at least two.")
    if type(PRINT_EVERY_N_ANALYZED_FRAMES) is not int or PRINT_EVERY_N_ANALYZED_FRAMES < 0:
        raise ValueError("Progress interval must be a nonnegative integer.")
    if ANALYZE_KCORE or ANALYZE_KSTUB:
        if not K_VALUES or any(type(k) is not int or k < 1 for k in K_VALUES) or len(set(K_VALUES)) != len(K_VALUES):
            raise ValueError("K_VALUES must contain unique positive integers.")
    if EDGE_MODE not in ("distance_shell", "hbond_geometry"):
        raise ValueError("Unknown EDGE_MODE.")
    if EDGE_MODE == "hbond_geometry" and not 0 <= HBOND_DHA_MIN_DEG <= 180:
        raise ValueError("H-bond angle must lie between 0 and 180 degrees.")
    if not isinstance(SPECIES_1_NAME, str) or not SPECIES_1_NAME.strip():
        raise ValueError("Species 1 needs a name.")
    if ANALYZE_SECOND_SPECIES and (not isinstance(SPECIES_2_NAME, str) or not SPECIES_2_NAME.strip() or SPECIES_1_NAME == SPECIES_2_NAME):
        raise ValueError("Species 2 needs a distinct name.")
    for count in (EXPECTED_N_SPECIES_1, EXPECTED_N_SPECIES_2 if ANALYZE_SECOND_SPECIES else None):
        if count is not None and (type(count) is not int or count < 1):
            raise ValueError("Expected counts must be positive integers or None.")
    for net in networks:
        if not net.pairs:
            raise ValueError("Combined network must permit at least one edge type.")
        for p in net.pairs:
            positive(pair_cutoffs()[p], f"CUTOFF_{p}_NM")
        if net.critical:
            positive(CRITICAL_RADIUS_MAX_NM, "CRITICAL_RADIUS_MAX_NM")
            if CRITICAL_RADIUS_MAX_NM < max(pair_cutoffs()[p] for p in net.pairs):
                raise ValueError(f"Critical radius maximum must cover nominal cutoffs for {net.name}.")
            if not 0 <= MIN_RESOLVED_FRACTION <= 1:
                raise ValueError("MIN_RESOLVED_FRACTION must be in [0,1].")
        if net.scan:
            if not CUTOFF_SCAN_NM or len(set(CUTOFF_SCAN_NM)) != len(CUTOFF_SCAN_NM):
                raise ValueError("Scan distances must be nonempty and unique.")
            for r in CUTOFF_SCAN_NM:
                positive(r, "CUTOFF_SCAN_NM")
    check_pbc(PERIODIC_AXES)
    if GENERATE_FIGURES and SAVE_FIGURES:
        positive(PLOT_DPI, "PLOT_DPI")
        if not active_figure_formats():
            raise ValueError("Enable PNG or PDF saving, or set SAVE_FIGURES=False.")
    return networks


def build_jobs(root):
    """Normalize single and batch configurations into independent jobs."""
    source = SYSTEMS if BATCH_ANALYSIS else {SYSTEM_NAME: {"single": (TOPOLOGY_FILE, TRAJECTORY_FILE)}}
    if not source:
        raise ValueError("No systems configured.")
    if BATCH_ANALYSIS and set(SYSTEM_PERIODIC_AXES) - set(source):
        raise ValueError("Unknown system in SYSTEM_PERIODIC_AXES.")
    jobs = []
    seen = set()
    for system, replicas in source.items():
        safe_label(system)
        pbc = SYSTEM_PERIODIC_AXES.get(system, PERIODIC_AXES) if BATCH_ANALYSIS else PERIODIC_AXES
        check_pbc(pbc)
        if not replicas:
            raise ValueError(f"No trajectories for {system}.")
        for replica, files in replicas.items():
            safe_label(replica)
            if not isinstance(files, (tuple, list)) or len(files) != 2:
                raise ValueError(f"Provide topology and trajectory for {system}/{replica}.")
            paths = tuple(str(Path(x).expanduser().resolve()) for x in files)
            for f in paths:
                if not Path(f).is_file():
                    raise FileNotFoundError(f)
            if paths in seen:
                raise ValueError(f"Repeated topology/trajectory pair: {system}/{replica}. Replicas must be independent.")
            seen.add(paths)
            out = root / system / replica if BATCH_ANALYSIS else root
            jobs.append(Job(system, replica, *paths, tuple(pbc), out))
    return jobs


def check_cell(H, pbc, cutoff):
    """Sufficient condition for complete +/-1 image enumeration.

    For a contact vector v, |(v H^-1)_i| <= |v| / h_i, where h_i is
    perpendicular cell height. Wrapped coordinate differences are in (-1,1)
    on periodic axes. If cutoff < h_i/2, only shifts -1,0,1 are possible,
    and two images of a pair cannot both lie within the cutoff.
    """
    if not np.all(np.isfinite(H)):
        raise ValueError("Nonfinite cell.")
    heights = 1 / np.linalg.norm(np.linalg.inv(H), axis=0)
    for i, periodic in enumerate(pbc):
        if periodic and cutoff + 1e-12 >= heights[i] / 2:
            raise ValueError(f"Search cutoff {cutoff:g} nm must be below half periodic cell height {heights[i]/2:g} nm (axis {i}).")


# =============================================================================
# HYDROGEN-BOND MAPPING AND ANGULAR EDGE FILTER
# =============================================================================


def hydrogen_map(universe, group, selection):
    """Associate donor atoms with selected hydrogens using bonds if present.

    For topology files without bonds, a residue-level mapping is permitted
    only when one donor is selected per residue. Hydrogens must not be shared
    between donors. Users are responsible for chemical selection validity.
    """
    hyd = universe.select_atoms(selection)
    if len(hyd) == 0:
        raise ValueError(f"Empty donor-H selection: {selection}")
    hids = set(map(int, hyd.indices))
    if hids.intersection(map(int, group.indices)):
        raise ValueError("Donor and hydrogen selections overlap.")
    try:
        mapping = [np.array([int(h.index) for h in atom.bonded_atoms if int(h.index) in hids], dtype=int)
                   for atom in group]
    except NoDataError:
        if len(set(group.resindices)) != len(group):
            raise ValueError("Residue fallback requires one donor per residue. Supply bonded topology.")
        by_residue = defaultdict(list)
        for h in hyd:
            by_residue[int(h.resindex)].append(int(h.index))
        mapping = [np.asarray(by_residue[int(atom.resindex)], dtype=int) for atom in group]
    if any(len(x) == 0 for x in mapping):
        raise ValueError("At least one donor lacks a mapped selected hydrogen.")
    used = [int(i) for ids in mapping for i in ids]
    if len(used) != len(set(used)):
        raise ValueError("A selected H was assigned to multiple donors.")
    return mapping


def donor_hbond_exists(donor_to_acceptor, donor_to_hydrogens, min_angle_deg):
    """Evaluate D-H...A using a consistent donor-centered periodic image.

    dH is the bonded H position relative to D, and dA the particular edge's
    acceptor image relative to D. At H the two vectors are -dH and dA-dH.
    Independently minimum-imaging H--A would potentially choose another image.
    """
    for dH in donor_to_hydrogens:
        ang = angle_deg(-dH, donor_to_acceptor - dH)
        if np.isfinite(ang) and ang >= min_angle_deg:
            return True
    return False


def angular_filter(edges, a, b, wrapped, hydrogen_vectors, H):
    """Keep contacts satisfying either chemically allowed donor direction."""
    acceptors = {1: SPECIES_1_IS_ACCEPTOR, 2: SPECIES_2_IS_ACCEPTOR}
    forward = a in hydrogen_vectors and acceptors[b]
    reverse = b in hydrogen_vectors and acceptors[a]
    if not (forward or reverse):
        return []
    kept = []
    for e in edges:
        dA = wrapped[b][e.j] + e.shift @ H - wrapped[a][e.i]
        if ((forward and donor_hbond_exists(dA, hydrogen_vectors[a][e.i], HBOND_DHA_MIN_DEG)) or
            (reverse and donor_hbond_exists(-dA, hydrogen_vectors[b][e.j], HBOND_DHA_MIN_DEG))):
            kept.append(e)
    return kept


# =============================================================================
# NETWORK CONSTRUCTION -- REUSE PAIR CONTACTS FOR ALL THREE GRAPHS
# =============================================================================


def search_cutoffs(networks, pbc):
    """Use the largest required radius for each pair, including sensitivity."""
    radii = {}
    for net in networks:
        for pair in net.pairs:
            r = pair_cutoffs()[pair]
            if net.critical and any(pbc):
                r = max(r, CRITICAL_RADIUS_MAX_NM)
            if net.scan:
                r = max(r, max(CUTOFF_SCAN_NM))
            radii[pair] = max(radii.get(pair, 0), r)
    return radii


def build_pair_edges(positions, hydrogen_vectors, H, pbc, radii):
    """Generate contact candidates once, then apply optional angular filtering.

    Store local indices and integer lattice shifts. Copy/remap these edges
    into each individual/combined graph without mutating the shared cache.
    """
    check_cell(H, pbc, max(radii.values()))
    wrapped = {s: wrap_positions(pos, H, pbc)[0] for s, pos in positions.items()}
    result = {}
    for pair, cutoff in radii.items():
        a, b = PAIR_TYPES[pair]
        if a == b:
            candidates = same_set_distance_edges(positions[a], H, pbc, cutoff, pair)
        else:
            candidates = cross_set_distance_edges(positions[a], positions[b], H, pbc, cutoff, 0, pair)
        if EDGE_MODE == "hbond_geometry":
            candidates = angular_filter(candidates, a, b, wrapped, hydrogen_vectors, H)
        result[pair] = candidates
    return result


def assemble_network(net, counts, pair_edges):
    """Construct broad and nominal graphs with a consistent local node order."""
    offsets = {}
    n = 0
    for s in net.species:
        offsets[s] = n
        n += counts[s]
    broad, nominal = [], []
    for pair in net.pairs:
        a, b = PAIR_TYPES[pair]
        for e in pair_edges[pair]:
            new = Edge(e.i + offsets[a], e.j + offsets[b], e.shift,
                       e.distance_nm, pair)
            broad.append(new)
            if e.distance_nm <= pair_cutoffs()[pair] + 1e-12:
                nominal.append(new)
    return n, offsets, nominal, sorted(broad, key=lambda e: e.distance_nm)


# =============================================================================
# FRAME-LEVEL WINDING, CONNECTIVITY AND ROBUSTNESS
# =============================================================================


def winding_axes(pbc):
    """Return valid directions; independent rank is evaluated in one component."""
    choices = {"x": (0,), "y": (1,), "z": (2,)}
    if ANALYZE_INDEPENDENT_2D_WRAPPING:
        choices.update(xy=(0, 1), xz=(0, 2), yz=(1, 2))
    if ANALYZE_INDEPENDENT_3D_WRAPPING:
        choices["xyz"] = (0, 1, 2)
    return {a: ix for a, ix in choices.items() if all(pbc[i] for i in ix)}


def wrap_key(axis):
    return "wrap_" + axis + ("_independent" if len(axis) > 1 else "")


def winding_flags(components, axes):
    return {wrap_key(a): int(any(integer_rank(c.winding_vectors, ix) >= len(ix)
                                 for c in components)) for a, ix in axes.items()}


def species_fractions(nodes, offsets, counts, suffix):
    """Population participation in a node subset, normalized species by species."""
    nodes = set(nodes)
    result = {}
    for s, start in offsets.items():
        num = sum(start <= i < start + counts[s] for i in nodes)
        result[f"species_{s}_{suffix}_count"] = num
        result[f"species_{s}_{suffix}_fraction"] = num / counts[s]
    return result


def robustness_metrics(n, edges, components, offsets, counts, axes):
    """Compute masks once per k; reuse components for strengths and winding.

    Validate subset nesting and strength inequalities without recomputing the
    full graph for every check. This preserves the original denominator.
    """
    result = {}
    base = max(len(c.nodes) for c in components) / n
    base_flags = winding_flags(components, axes)
    previous = {}
    for k in sorted(K_VALUES):
        masks, strengths = {}, {}
        for kind, enabled, method in (("kstub", ANALYZE_KSTUB, static_k_stub_mask),
                                       ("kcore", ANALYZE_KCORE, iterative_k_core_mask)):
            if not enabled:
                continue
            mask = method(n, edges, k)
            comps, _, _ = connected_components_with_winding(n, edges, mask)
            strength = max((len(c.nodes) for c in comps), default=0) / n
            row = {"k": k, "strength": strength, "surviving_node_fraction": float(np.mean(mask))}
            if ANALYZE_PRUNED_NETWORK_WRAPPING:
                flags = winding_flags(comps, axes)
                row.update(flags)
                if VALIDATE_GRAPH_INVARIANTS and any(v > base_flags[key] for key, v in flags.items()):
                    raise AssertionError("Pruned graph wraps without original winding.")
            if REPORT_PRUNED_SPECIES_PARTICIPATION and len(offsets) == 2:
                row.update(species_fractions(np.flatnonzero(mask), offsets, counts, "surviving"))
            if VALIDATE_GRAPH_INVARIANTS:
                if strength > base + 1e-12:
                    raise AssertionError("Pruned LCC exceeds original LCC.")
                if kind in previous and np.any(mask & ~previous[kind]):
                    raise AssertionError("Pruning is not nested with increasing k.")
            previous[kind] = mask
            masks[kind], strengths[kind] = mask, strength
            result.setdefault(kind, []).append(row)
        if VALIDATE_GRAPH_INVARIANTS and len(masks) == 2:
            if np.any(masks["kcore"] & ~masks["kstub"]) or strengths["kcore"] > strengths["kstub"]:
                raise AssertionError("k-core must be a subset of k-stub.")
    return result


# =============================================================================
# CRITICAL CONNECTION RADIUS AND CUTOFF SENSITIVITY
# =============================================================================


def critical_metrics(n, broad, axes, net, nominal_flags):
    """Insert sorted edges incrementally with the original winding DSU."""
    if not axes:
        return {}
    dsu = WindingDSU(n)
    critical = {a: np.nan for a in axes}
    for e in broad:
        if e.distance_nm > CRITICAL_RADIUS_MAX_NM + 1e-12:
            break
        root = dsu.union(e.i, e.j, e.shift)
        for a, ix in axes.items():
            if np.isnan(critical[a]) and integer_rank(dsu.winds[root], ix) >= len(ix):
                critical[a] = e.distance_nm
        if all(np.isfinite(v) for v in critical.values()):
            break
    result = {}
    cutoffs = {pair_cutoffs()[p] for p in net.pairs}
    for a, radius in critical.items():
        prefix = f"critical_connection_radius_{a}"
        resolved = np.isfinite(radius)
        result[prefix + "_nm"] = radius
        result[prefix + "_resolved_fraction"] = int(resolved)
        result[prefix + "_truncated_nm"] = radius if resolved else CRITICAL_RADIUS_MAX_NM
        if VALIDATE_GRAPH_INVARIANTS and len(cutoffs) == 1:
            nominal = next(iter(cutoffs))
            if bool(nominal_flags[wrap_key(a)]) != bool(resolved and radius <= nominal + 1e-12):
                raise AssertionError(f"Critical radius disagrees with nominal wrapping ({net.name}, {a}).")
    return result


def cutoff_sensitivity(n, broad, axes):
    """Apply a common trial radius to all permitted contact types."""
    rows = []
    last_lcc, last_flags = 0, {}
    for r in sorted(CUTOFF_SCAN_NM):
        gm, comps, _, _ = general_graph_metrics(n, edges_below(broad, r))
        flags = winding_flags(comps, axes)
        row = {"cutoff_nm": r, "lcc_fraction": gm["lcc_fraction"],
               "second_lcc_fraction": gm["second_lcc_fraction"],
               "mean_degree": gm["mean_degree"],
               "truncated_mean_cluster_size": gm["truncated_mean_cluster_size"],
               "wrapping_node_fraction": gm["wrapping_node_fraction"], **flags}
        if VALIDATE_GRAPH_INVARIANTS:
            if row["lcc_fraction"] < last_lcc or any(flags[k] < v for k, v in last_flags.items()):
                raise AssertionError("LCC and winding must be monotone under edge addition.")
        last_lcc, last_flags = row["lcc_fraction"], flags
        rows.append(row)
    return rows


# =============================================================================
# NETWORK PERSISTENCE -- SAMPLED STATE EPISODES
# =============================================================================


def episode_distribution(table, binary_col, system, replica):
    """Extract contiguous episodes, respecting actual frame timestamps.

    Complete durations use the first subsequent zero-state timestamp.
    Right boundary estimates add the median spacing, preserving the original
    regular-sampling convention; the extrapolation is reported explicitly.
    The last-observed minus first-observed span is also retained.
    """
    x = table[binary_col].to_numpy(int)
    t = table["time_ns"].to_numpy(float)
    dt = float(np.median(np.diff(t))) if len(t) > 1 else np.nan
    rows = []
    start = None
    for i, value in enumerate(x):
        if value == 1 and start is None:
            start = i
        if start is None or (value == 1 and i < len(x)-1):
            continue
        stop = i-1 if value == 0 else i
        left, right = start == 0, stop == len(x)-1
        duration = t[stop+1]-t[start] if not right else t[stop]-t[start]+dt
        rows.append({"system": system, "replica": replica, "metric": binary_col,
                     "episode": len(rows)+1, "start_time_ns": t[start],
                     "end_time_ns": t[stop], "n_analyzed_frames": stop-start+1,
                     "duration_ns": duration, "observed_span_ns": t[stop]-t[start],
                     "last_interval_extrapolated": int(right and np.isfinite(dt)),
                     "left_censored": int(left), "right_censored": int(right),
                     "complete_episode": int(not (left or right))})
        start = None
    return pd.DataFrame(rows, columns=["system", "replica", "metric", "episode",
        "start_time_ns", "end_time_ns", "n_analyzed_frames", "duration_ns",
        "observed_span_ns", "last_interval_extrapolated", "left_censored",
        "right_censored", "complete_episode"])


# =============================================================================
# TRAJECTORY ANALYSIS -- ONE COMPLETE TRAJECTORY PER JOB
# =============================================================================


def analyze_trajectory(job, networks, max_frames):
    """Read, validate and analyze a complete trajectory in chronological order.

    Pair contact lists are shared between graphs within each frame. Results
    are collected by scientific analysis; no frame-level parallelism occurs.
    """
    universe = mda.Universe(job.topology, job.trajectory)
    tables = defaultdict(list)
    cluster_counts, degree_counts = defaultdict(Counter), defaultdict(Counter)
    states = defaultdict(list)
    messages = []
    axes = winding_axes(job.pbc)
    active = (1, 2) if ANALYZE_SECOND_SPECIES else (1,)
    selections = {1: SPECIES_1_SELECTION, 2: SPECIES_2_SELECTION}
    expected = {1: EXPECTED_N_SPECIES_1, 2: EXPECTED_N_SPECIES_2}
    hselections = {1: SPECIES_1_H_SELECTION, 2: SPECIES_2_H_SELECTION}
    radii = search_cutoffs(networks, job.pbc)
    try:
        groups = {s: universe.select_atoms(selections[s]) for s in active}
        indices = [int(i) for g in groups.values() for i in g.indices]
        if any(not len(g) for g in groups.values()) or len(indices) != len(set(indices)):
            raise ValueError("Species selections must be nonempty and disjoint.")
        counts = {s: len(g) for s, g in groups.items()}
        for s, count in counts.items():
            if expected[s] is not None and expected[s] != count:
                msg = f"Species {s}: expected {expected[s]}, selected {count}."
                if STRICT_COUNTS:
                    raise ValueError(msg)
                messages.append(msg)
        messages.append(f"Selected node counts: {counts}")
        print(f"{job.system}/{job.replica}: {counts}", flush=True)
        hmap = {}
        if EDGE_MODE == "hbond_geometry":
            hmap = {s: hydrogen_map(universe, g, hselections[s]) for s, g in groups.items() if hselections[s] is not None}
            mapped = [int(i) for maps in hmap.values() for ids in maps for i in ids]
            if len(mapped) != len(set(mapped)) or set(mapped).intersection(indices):
                raise ValueError("Hydrogen mapping overlaps nodes or other donors.")
            acceptors = {1: SPECIES_1_IS_ACCEPTOR, 2: SPECIES_2_IS_ACCEPTOR}
            for pair in radii:
                a, b = PAIR_TYPES[pair]
                if not ((a in hmap and acceptors[b]) or (b in hmap and acceptors[a])):
                    messages.append(f"Pair {pair} has no eligible H-bond donor/acceptor; no edges will be formed.")
        eligible = analyzed = 0
        times = []
        last_time = -np.inf
        for ts in universe.trajectory:
            t = float(ts.time)
            if not np.isfinite(t) or t <= last_time:
                raise ValueError("Trajectory timestamps must be finite and strictly increasing.")
            last_time = t
            if (BEGIN_TIME_PS is not None and t < BEGIN_TIME_PS) or (END_TIME_PS is not None and t > END_TIME_PS):
                continue
            eligible += 1
            if (eligible-1) % TRAJECTORY_STRIDE:
                continue
            H = cell_matrix_nm(ts.dimensions) if any(job.pbc) else np.eye(3)
            positions = {s: g.positions.astype(float)/10 for s, g in groups.items()}
            if any(not np.all(np.isfinite(p)) for p in positions.values()):
                raise ValueError("Nonfinite coordinates.")
            # Map each H into the donor's nearest image before evaluating angles.
            hvec = {}
            for s, maps in hmap.items():
                hvec[s] = []
                for i, ids in enumerate(maps):
                    xyz = universe.atoms[ids].positions.astype(float)/10
                    if not np.all(np.isfinite(xyz)):
                        raise ValueError("Nonfinite hydrogen coordinates.")
                    hvec[s].append([mic_vector(positions[s][i], h, H, job.pbc) for h in xyz])
            pair_edges = build_pair_edges(positions, hvec, H, job.pbc, radii)
            for net in networks:
                n, offsets, nominal, broad = assemble_network(net, counts, pair_edges)
                gm, comps, degree, sizes = general_graph_metrics(n, nominal)
                base = {"frame": int(ts.frame), "time_ps": t, "time_ns": t/1000,
                        "network": net.name, "network_label": network_labels()[net.name]}
                flags = winding_flags(comps, axes)
                if VALIDATE_GRAPH_INVARIANTS:
                    if sum(sizes) != n or sum(degree.values()) != n:
                        raise AssertionError("Graph population not conserved.")
                    if any(gm["wrap_"+a] for a, periodic in zip("xyz", job.pbc) if not periodic):
                        raise AssertionError("Winding found on nonperiodic axis.")
                if ANALYZE_LCC:
                    row = {k: gm[k] for k in ("n_nodes", "n_edges", "n_components", "lcc_size", "lcc_fraction")}
                    if REPORT_SECOND_LCC:
                        row.update({k: gm[k] for k in ("second_lcc_size", "second_lcc_fraction")})
                    if REPORT_LCC_SPECIES_PARTICIPATION and len(offsets) == 2:
                        largest = min(comps, key=lambda c: (-len(c.nodes), min(c.nodes)))
                        row.update(species_fractions(largest.nodes, offsets, counts, "in_combined_lcc"))
                    tables["01_LCC"].append({**base, **row})
                if ANALYZE_KSTUB or ANALYZE_KCORE:
                    for kind, rows in robustness_metrics(n, nominal, comps, offsets, counts, axes).items():
                        key = "02_KSTUB" if kind == "kstub" else "03_KCORE"
                        tables[key].extend({**base, **row} for row in rows)
                if ANALYZE_PERIODIC_PERCOLATION:
                    row = {**flags, "wrapping_node_fraction": gm["wrapping_node_fraction"],
                           "max_winding_rank_xyz": gm["max_winding_rank_xyz"]}
                    if job.pbc[0] and job.pbc[1] and ANALYZE_INDEPENDENT_2D_WRAPPING:
                        row["max_winding_rank_xy"] = gm["max_winding_rank_xy"]
                    if REPORT_WRAPPING_SPECIES_PARTICIPATION and len(offsets) == 2:
                        nodes = [i for c in comps if c.rank_xyz for i in c.nodes]
                        row.update(species_fractions(nodes, offsets, counts, "wrapping"))
                    tables["04_PERIODIC_PERCOLATION"].append({**base, **row})
                if net.critical and axes:
                    tables["05_CRITICAL_RADIUS"].append({**base, **critical_metrics(n, broad, axes, net, flags)})
                if ANALYZE_CLUSTER_DISTRIBUTION:
                    cluster_counts[net.name].update(sizes)
                    tables["06_CLUSTER_DISTRIBUTION"].append({**base, "truncated_mean_cluster_size": gm["truncated_mean_cluster_size"],
                        "nonwrapping_mean_cluster_size": gm["nonwrapping_mean_cluster_size"]})
                if ANALYZE_DEGREE_DISTRIBUTION:
                    degree_counts[net.name].update(degree)
                    tables["07_DEGREE_DISTRIBUTION"].append({**base, **{k: gm[k] for k in ("mean_degree", "degree0_fraction", "degree1_fraction", "degree2_fraction", "degree_ge3_fraction")}})
                if ANALYZE_NETWORK_PERSISTENCE and axes:
                    states[net.name].append({**base, **flags})
                if net.scan:
                    tables["09_CUTOFF_SENSITIVITY"].extend({**base, **row} for row in cutoff_sensitivity(n, broad, axes))
            times.append(t)
            analyzed += 1
            if PRINT_EVERY_N_ANALYZED_FRAMES and analyzed % PRINT_EVERY_N_ANALYZED_FRAMES == 0:
                print(f"{job.system}/{job.replica}: {analyzed} frames; {t/1000:.3f} ns", flush=True)
            if max_frames is not None and analyzed >= max_frames:
                break
        if not analyzed:
            raise ValueError("No frames in requested time window.")
        dt = np.diff(times)
        sampling = {"n_frames": analyzed, "first_time_ps": times[0], "last_time_ps": times[-1],
                    "median_interval_ps": float(np.median(dt)) if len(dt) else None,
                    "min_interval_ps": float(min(dt)) if len(dt) else None,
                    "max_interval_ps": float(max(dt)) if len(dt) else None,
                    "uniform_sampling": bool(np.allclose(dt, np.median(dt), rtol=1e-5, atol=1e-6)) if len(dt) else None}
        if sampling["uniform_sampling"] is False:
            messages.append("Irregular analyzed timestamps: wrapping probabilities are frame-weighted; episode durations use actual time differences.")
        if not axes and (ANALYZE_CRITICAL_RADIUS or ANALYZE_NETWORK_PERSISTENCE):
            messages.append("No periodic axes: critical-radius and wrapping-persistence outputs are not applicable.")
        return tables, cluster_counts, degree_counts, states, counts, sampling, messages
    finally:
        universe.trajectory.close()


# =============================================================================
# OUTPUT ORGANIZATION AND STATISTICAL SUMMARIES
# =============================================================================

# Each directory contains all enabled networks, distinguished by explicit
# network identifiers. Grouped summaries never average unlike k or cutoffs.
OUTPUT_STEMS = {
    "01_LCC": "LCC",
    "02_KSTUB": "Kstub",
    "03_KCORE": "Kcore",
    "04_PERIODIC_PERCOLATION": "Wrapping",
    "05_CRITICAL_RADIUS": "Critical_radius",
    "06_CLUSTER_DISTRIBUTION": "Mean_cluster_size",
    "07_DEGREE_DISTRIBUTION": "Degree",
    "09_CUTOFF_SENSITIVITY": "Cutoff_scan",
}


def summarize_table(table, job, analysis):
    """Return long-form frame statistics and optional contiguous-block data.

    Preserve chronological order within each network, k and cutoff. Missing
    critical radii remain NaN; resolved counts and capped radii are separate.
    """
    groupcols = [c for c in ("network", "network_label", "k", "cutoff_nm") if c in table]
    metrics = [c for c in table if c not in groupcols + ["frame", "time_ps", "time_ns"]]
    summaries, blocks = [], []
    for key, group in table.groupby(groupcols, sort=False, dropna=False):
        group = group.sort_values("frame")
        key = key if isinstance(key, tuple) else (key,)
        identity = {"system": job.system, "replica": job.replica, "analysis": analysis,
                    **dict(zip(groupcols, key))}
        for col in metrics:
            x = group[col].to_numpy(float)
            # Structurally absent species-participation columns should not be
            # confused with all-unresolved critical radii, which are meaningful.
            if np.all(np.isnan(x)) and col.startswith("species_") and group["network"].iloc[0] != "Combined":
                continue
            finite = x[np.isfinite(x)]
            nb = min(N_TIME_BLOCKS, len(x))
            chunks = np.array_split(np.arange(len(x)), nb)
            means = []
            for i, indices in enumerate(chunks, 1):
                vals = x[indices]
                vals = vals[np.isfinite(vals)]
                mean = float(np.mean(vals)) if len(vals) else np.nan
                if np.isfinite(mean):
                    means.append(mean)
                if SAVE_BLOCK_STATISTICS:
                    blocks.append({**identity, "metric": col, "block": i,
                                   "first_time_ps": group.iloc[indices[0]]["time_ps"],
                                   "last_time_ps": group.iloc[indices[-1]]["time_ps"],
                                   "n_frames": len(indices), "n_valid": len(vals), "mean": mean})
            summaries.append({**identity, "metric": col,
                "mean": float(np.mean(finite)) if len(finite) else np.nan,
                "frame_sd": float(np.std(finite, ddof=1)) if len(finite)>1 else np.nan,
                "block_sem": float(np.std(means, ddof=1)/math.sqrt(len(means))) if len(means)>1 else np.nan,
                "median": float(np.median(finite)) if len(finite) else np.nan,
                "q25": float(np.quantile(finite, .25)) if len(finite) else np.nan,
                "q75": float(np.quantile(finite, .75)) if len(finite) else np.nan,
                "n_frames": len(x), "n_valid": len(finite),
                "finite_fraction": len(finite)/len(x)})
    return pd.DataFrame(summaries), pd.DataFrame(blocks)


def write_csv(table, path):
    """Use explicit NaN markers and retain floating-point precision."""
    table.to_csv(path, index=False, na_rep="NaN")


def distribution_table(counters, kind):
    """Counts pooled over frames per network; no cross-replica pooling."""
    rows = []
    for network, counter in counters.items():
        total = sum(counter.values())
        nodes = sum(s*c for s, c in counter.items()) if kind == "cluster" else total
        for s, count in sorted(counter.items()):
            row = {"network": network, "network_label": network_labels()[network],
                   "count": count}
            if kind == "cluster":
                row.update(cluster_size=s, P_cluster=count/total, P_node=s*count/nodes)
            else:
                row.update(degree=s, probability=count/total)
            rows.append(row)
    return pd.DataFrame(rows)


def persistence_outputs(states, job, path):
    """Write observed wrapping-state episodes and descriptive statistics.

    Every applicable direction gets a summary even when zero episodes occur.
    No-episode mean is undefined rather than zero. Censored events remain in
    the episode table regardless of the averaging option.
    """
    episodes, summaries, state_tables = [], [], []
    for network, rows in states.items():
        table = pd.DataFrame(rows).sort_values("frame")
        state_tables.append(table)
        for metric in (c for c in table if c.startswith("wrap_")):
            e = episode_distribution(table, metric, job.system, job.replica)
            e.insert(2, "network", network)
            e.insert(3, "network_label", network_labels()[network])
            episodes.append(e)
            complete = e[e["complete_episode"] == 1]
            chosen = e if INCLUDE_CENSORED_EPISODES_IN_MEAN else complete
            duration = chosen["duration_ns"].dropna().to_numpy(float)
            summaries.append({"system": job.system, "replica": job.replica,
                "analysis": "08_NETWORK_PERSISTENCE", "network": network,
                "network_label": network_labels()[network], "direction": metric,
                "n_episodes": len(e), "n_complete": len(complete),
                "n_censored": len(e)-len(complete), "n_durations_in_mean": len(duration),
                "mean_duration_ns": float(np.mean(duration)) if len(duration) else np.nan,
                "duration_sd_ns": float(np.std(duration, ddof=1)) if len(duration)>1 else np.nan,
                "median_duration_ns": float(np.median(duration)) if len(duration) else np.nan,
                "percolation_probability": float(table[metric].mean())})
    nonempty = [e for e in episodes if not e.empty]
    ep = pd.concat(nonempty, ignore_index=True) if nonempty else episodes[0].iloc[:0].copy()
    summary = pd.DataFrame(summaries)
    write_csv(ep, path/"Percolation_episodes.csv")
    write_csv(summary, path/"Persistence_summary.csv")
    if SAVE_PER_FRAME_DATA:
        write_csv(pd.concat(state_tables, ignore_index=True), path/"Persistence_states_per_frame.csv")
    # Histogram-like discrete distribution of exact observed durations, with
    # censoring separated. Round only the grouping key to remove FP noise.
    if len(ep):
        dist = ep.assign(duration_ns=ep["duration_ns"].round(12)).dropna(subset=["duration_ns"])
        dist = dist.groupby(["network", "network_label", "metric", "complete_episode", "duration_ns"], as_index=False).size().rename(columns={"size": "count"})
        if len(dist):
            dist["probability"] = dist["count"] / dist.groupby(["network", "metric", "complete_episode"])["count"].transform("sum")
    else:
        dist = pd.DataFrame(columns=["network", "network_label", "metric", "complete_episode", "duration_ns", "count", "probability"])
    write_csv(dist, path/"Persistence_distribution.csv")
    return ep, summary, dist


# =============================================================================
# GRACE EXPORT AND PYTHON FIGURES
# =============================================================================


def active_figure_formats():
    """Return enabled image formats; Grace export remains independent."""
    return tuple(fmt for fmt, enabled in (("png", SAVE_PNG_FIGURES),
                                         ("pdf", SAVE_PDF_FIGURES)) if enabled)


# Consistent directional colors, line styles and markers in every analysis.
DIRECTION_STYLES = {
    "x":   ("#2166ac", "-",  "o"),
    "y":   ("#b2182b", "--", "s"),
    "z":   ("#238b45", "-.", "^"),
    "xy":  ("black",   ":",  "D"),
    "xz":  ("#762a83", "--", "v"),
    "yz":  ("#e08214", "-.", "P"),
    "xyz": ("#008b8b", ":",  "X"),
}


def direction_label(axis):
    return axis.upper() + (" (independent)" if len(axis) > 1 else "")


def network_style(network):
    """Plot styling has no influence on graph calculations."""
    return {
        "Species_1": (SPECIES_1_COLOR, SPECIES_1_LINESTYLE, SPECIES_1_MARKER),
        "Species_2": (SPECIES_2_COLOR, SPECIES_2_LINESTYLE, SPECIES_2_MARKER),
        "Combined": (COMBINED_COLOR, COMBINED_LINESTYLE, COMBINED_MARKER),
    }[network]


def write_agr(path, series, xlabel, ylabel, title):
    """Grace project data: one independent xy (or xydy) dataset per series."""
    def escaped(s):
        return str(s).replace('"', "'").replace('\n', ' ')
    with path.open("w") as f:
        f.write('@version 50125\n@with g0\n')
        f.write(f'@ title "{escaped(title)}"\n@ xaxis label "{escaped(xlabel)}"\n@ yaxis label "{escaped(ylabel)}"\n')
        for i, item in enumerate(series):
            x, y = np.asarray(item["x"], float), np.asarray(item["y"], float)
            # Grace omits missing points; consult the CSV for unresolved frames.
            # If error values are unavailable (single frame), write xy instead.
            err = item.get("err")
            has_err = err is not None and np.all(np.isfinite(err))
            f.write(f'@ s{i} legend "{escaped(item["label"])}"\n@target G0.S{i}\n@type {"xydy" if has_err else "xy"}\n')
            for j in range(len(x)):
                if np.isfinite(x[j]) and np.isfinite(y[j]):
                    f.write(f"{x[j]:.12g} {y[j]:.12g}" + (f" {err[j]:.12g}" if has_err else "") + "\n")
            f.write("&\n")


def plot_series(path, series, xlabel, ylabel, title, mode="line", fraction=False,
                tick_labels=None):
    """Write Grace independently of Matplotlib; honor all plot switches.

    Series can use independent x grids. Error bars are descriptive frame SD,
    not between-replica uncertainty. Time-series lines preserve NaN gaps.
    """
    series = [s for s in series if len(s["x"]) and np.any(np.isfinite(s["y"]))]
    if not series:
        return
    if WRITE_AGR_FILES:
        write_agr(path.with_suffix(".agr"), series, xlabel, ylabel, title)
    if not GENERATE_FIGURES or not (SAVE_FIGURES or SHOW_FIGURES):
        return
    if not SHOW_FIGURES:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with plt.rc_context({"font.family": PLOT_FONT_FAMILY}):
        fig, ax = plt.subplots(figsize=PLOT_PK_FIGSIZE if mode == "pk" else PLOT_FIGSIZE)
        try:
            for i, s in enumerate(series):
                color, line, marker = (DIRECTION_STYLES[s["direction"]]
                                       if "direction" in s else network_style(s["network"]))
                x, y = np.asarray(s["x"], float), np.asarray(s["y"], float)
                err = s.get("err")
                if mode == "bar":
                    offset = (i - (len(series)-1)/2)*PLOT_BAR_WIDTH/len(series)
                    ax.bar(x+offset, y, width=PLOT_BAR_WIDTH/len(series), color=color,
                           edgecolor="black", linewidth=PLOT_BAR_EDGE_WIDTH, label=s["label"])
                elif mode == "pk":
                    ax.errorbar(x, y, yerr=None if err is None or not np.any(np.isfinite(err)) else err,
                                color=color, linestyle=line, marker=marker, markersize=PLOT_MARKER_SIZE,
                                linewidth=PLOT_LINEWIDTH, elinewidth=PLOT_ERROR_LINEWIDTH,
                                capsize=PLOT_CAPSIZE, label=s["label"])
                else:
                    ax.plot(x, y, color=color, linestyle=line, linewidth=PLOT_LINEWIDTH,
                            drawstyle="steps-post" if mode == "state" else "default",
                            marker=marker if mode in ("distribution", "state") else None,
                            markevery=max(1, len(x)//20) if mode == "state" else None,
                            markersize=PLOT_MARKER_SIZE, label=s["label"])
            ax.set_xlabel(xlabel, fontsize=PLOT_AXIS_LABEL_SIZE)
            ax.set_ylabel(ylabel, fontsize=PLOT_AXIS_LABEL_SIZE)
            ax.tick_params(labelsize=PLOT_TICK_LABEL_SIZE, width=PLOT_TICK_WIDTH)
            if tick_labels is not None:
                ax.set_xticks(list(tick_labels), list(tick_labels.values()),
                              rotation=30 if len(tick_labels) > 3 else 0,
                              ha="right" if len(tick_labels) > 3 else "center")
            for spine in ax.spines.values():
                spine.set_linewidth(PLOT_SPINE_LINEWIDTH)
            ax.grid(PLOT_SHOW_GRID)
            if PLOT_SHOW_TITLES:
                ax.set_title(title)
            if len(series) > 1 or any("direction" in s for s in series):
                ax.legend(fontsize=PLOT_LEGEND_SIZE, frameon=False)
            if fraction:
                top = max(1.0, ax.get_ylim()[1])
                if mode == "bar":
                    top = max(top, max(float(np.nanmax(s["y"])) for s in series)*PLOT_Y_HEADROOM)
                ax.set_ylim(0, top)
            elif mode == "bar":
                ax.set_ylim(0, max(1e-12, ax.get_ylim()[1]*PLOT_Y_HEADROOM))
            fig.tight_layout()
            if SAVE_FIGURES:
                for fmt in active_figure_formats():
                    fig.savefig(path.with_suffix("."+fmt), dpi=PLOT_DPI, bbox_inches="tight")
            if SHOW_FIGURES:
                plt.show()
        finally:
            plt.close(fig)


def make_series(table, xcol, ycol, error=None, label_suffix=""):
    """Convert an analysis table to aligned series, one per network."""
    series = []
    if ycol not in table or xcol not in table:
        return series
    for network, g in table.groupby("network", sort=False):
        g = g.sort_values(xcol)
        series.append({"network": network, "label": network_labels()[network]+label_suffix,
                       "x": g[xcol].to_numpy(float), "y": g[ycol].to_numpy(float),
                       "err": g[error].to_numpy(float) if error and error in g else None})
    return series


def directional_series(table, xcol, metric_columns):
    """Build directional curves for one network; omit unavailable directions.

    Missing critical radii remain NaN. The plotting helper skips all-NaN curves.
    """
    series = []
    if table.empty or xcol not in table:
        return series
    g = table.sort_values(xcol)
    for axis, column in metric_columns.items():
        if column in g:
            series.append({"network": g.network.iloc[0], "direction": axis,
                           "label": direction_label(axis), "x": g[xcol].to_numpy(float),
                           "y": g[column].to_numpy(float)})
    return series


def directional_summary_series(summary, xcol):
    """Convert frame-averaged directional flags into probability curves."""
    series = []
    if summary.empty or xcol not in summary:
        return series
    for axis in DIRECTION_STYLES:
        g = summary[summary.metric == wrap_key(axis)].sort_values(xcol)
        if len(g):
            series.append({"network": g.network.iloc[0], "direction": axis,
                           "label": direction_label(axis), "x": g[xcol].to_numpy(float),
                           "y": g["mean"].to_numpy(float)})
    return series


def make_analysis_plots(directory, analysis, table, summary, distribution=None):
    """Provide directly comparable network plots and raw Grace data."""
    if not (GENERATE_FIGURES or WRITE_AGR_FILES):
        return
    if analysis == "01_LCC":
        plot_series(directory/"LCC_time_series", make_series(table, "time_ns", "lcc_fraction"),
                    "Time (ns)", "LCC fraction", "Largest connected component", fraction=True)
        s = summary[summary.metric == "lcc_fraction"].copy()
        s["network_index"] = s.network.map({"Species_1": 1, "Species_2": 2, "Combined": 3})
        plot_series(directory/"LCC_comparison", make_series(s, "network_index", "mean"),
                    "Network (1, 2, combined=3)", "Mean LCC fraction", "LCC comparison", mode="bar", fraction=True)
        if REPORT_SECOND_LCC and "second_lcc_fraction" in table:
            # Separate plot keeps small second-LCC fractions visible.
            plot_series(directory/"Second_LCC_time_series",
                        make_series(table, "time_ns", "second_lcc_fraction"),
                        "Time (ns)", "Second LCC fraction", "Second-largest connected component")
            second = summary[summary.metric == "second_lcc_fraction"].copy()
            second["network_index"] = second.network.map({"Species_1": 1, "Species_2": 2, "Combined": 3})
            plot_series(directory/"Second_LCC_comparison", make_series(second, "network_index", "mean"),
                        "Network (1, 2, combined=3)", "Mean second LCC fraction",
                        "Second LCC comparison", mode="bar")
        if REPORT_LCC_SPECIES_PARTICIPATION:
            for sp in (1, 2):
                col = f"species_{sp}_in_combined_lcc_fraction"
                plot_series(directory/f"Species_{sp}_in_combined_LCC", make_series(table, "time_ns", col),
                            "Time (ns)", "Participation fraction", f"Species {sp} in combined LCC", fraction=True)
    elif analysis in ("02_KSTUB", "03_KCORE"):
        stem = OUTPUT_STEMS[analysis]
        s = summary[summary.metric == "strength"]
        plot_series(directory/(stem+"_strength"), make_series(s, "k", "mean", "frame_sd"),
                    "k", "Network strength", stem+" strength (frame SD)", mode="pk", fraction=True)
        s = summary[summary.metric == "surviving_node_fraction"]
        plot_series(directory/(stem+"_surviving_fraction"), make_series(s, "k", "mean", "frame_sd"),
                    "k", "Surviving node fraction", stem+" surviving fraction", mode="pk", fraction=True)
        # Compare directional wrapping probabilities at each pruning threshold.
        if ANALYZE_PRUNED_NETWORK_WRAPPING:
            for network, g in summary.groupby("network", sort=False):
                plot_series(directory/f"{stem}_wrapping_probability_{network}",
                            directional_summary_series(g, "k"), "k", "Wrapping probability",
                            f"{stem} wrapping: {network_labels()[network]}",
                            mode="distribution", fraction=True)
    elif analysis == "04_PERIODIC_PERCOLATION":
        s = summary[summary.metric.str.startswith("wrap_")].copy()
        axes = [a for a in DIRECTION_STYLES if wrap_key(a) in set(s.metric)]
        if axes:
            s["direction_index"] = s.metric.map({wrap_key(a): i+1 for i, a in enumerate(axes)})
            write_csv(pd.DataFrame({"direction_index": range(1,len(axes)+1),
                                    "direction": [wrap_key(a) for a in axes]}), directory/"Direction_index.csv")
            plot_series(directory/"Percolation_probability", make_series(s, "direction_index", "mean"),
                        "Winding direction (multi-axis: independent)", "Wrapping probability",
                        "Periodic percolation", mode="bar", fraction=True,
                        tick_labels={i+1: a.upper() for i,a in enumerate(axes)})
        # Binary frame states, not time-dependent probabilities.
        for network, g in table.groupby("network", sort=False):
            columns = {a: wrap_key(a) for a in DIRECTION_STYLES}
            plot_series(directory/f"Wrapping_states_vs_time_{network}",
                        directional_series(g, "time_ns", columns), "Time (ns)",
                        "Sampled wrapping state (0/1)", f"Winding: {network_labels()[network]}",
                        mode="state", fraction=True)
        plot_series(directory/"Wrapping_node_fraction", make_series(table, "time_ns", "wrapping_node_fraction"),
                    "Time (ns)", "Wrapping-node fraction", "Wrapping participation", fraction=True)
    elif analysis == "05_CRITICAL_RADIUS":
        # One plot per network, with all available directional radii.
        columns = {a: f"critical_connection_radius_{a}_nm" for a in DIRECTION_STYLES}
        for network, g in table.groupby("network", sort=False):
            plot_series(directory/f"Critical_radius_vs_time_{network}",
                        directional_series(g, "time_ns", columns), "Time (ns)",
                        "Critical radius (nm)", f"Critical radii: {network_labels()[network]}")
            cdf = []
            for axis, col in columns.items():
                if col not in g:
                    continue
                x = np.sort(g[col].dropna().to_numpy(float))
                if len(x):
                    cdf.append({"network": network, "direction": axis, "label": direction_label(axis),
                                "x": x, "y": np.arange(1,len(x)+1)/len(x)})
            plot_series(directory/f"Critical_radius_resolved_CDF_{network}", cdf,
                        "Critical radius (nm)", "Conditional CDF", "Resolved critical radii only", fraction=True)
            # Unresolved radii appear at the cap ONLY in this lower-bound plot.
            capped = {a: f"critical_connection_radius_{a}_truncated_nm" for a in DIRECTION_STYLES}
            plot_series(directory/f"Critical_radius_truncated_vs_time_{network}",
                        directional_series(g, "time_ns", capped), "Time (ns)",
                        "Truncated critical radius (nm)", "Capped radius (lower-bound diagnostic)")
    elif analysis == "06_CLUSTER_DISTRIBUTION":
        for col in ("P_cluster", "P_node"):
            plot_series(directory/("Cluster_distribution_"+col), make_series(distribution, "cluster_size", col),
                        "Cluster size", col, "Cluster distribution", mode="distribution", fraction=True)
    elif analysis == "07_DEGREE_DISTRIBUTION":
        plot_series(directory/"Degree_distribution", make_series(distribution, "degree", "probability"),
                    "Degree", "Probability", "Degree distribution", mode="distribution", fraction=True)
    elif analysis == "09_CUTOFF_SENSITIVITY":
        # Scalar metrics compare all enabled scan networks on one figure.
        metrics = {
            "lcc_fraction": ("LCC fraction", True),
            "second_lcc_fraction": ("Second LCC fraction", False),
            "truncated_mean_cluster_size": ("Truncated mean cluster size (nodes)", False),
            "mean_degree": ("Mean degree (neighbors per node)", False),
            "wrapping_node_fraction": ("Wrapping-node fraction", True),
        }
        for col, (ylabel, fraction) in metrics.items():
            selected = summary[summary.metric == col]
            plot_series(directory/("Cutoff_"+col), make_series(selected, "cutoff_nm", "mean"),
                        "Connection cutoff (nm)", ylabel, "Cutoff sensitivity",
                        mode="distribution", fraction=fraction)
        # All permitted directional probabilities together, separately for each
        # network. No artificial zero is assigned to a nonperiodic direction.
        for network, g in summary.groupby("network", sort=False):
            plot_series(directory/f"Cutoff_wrapping_probability_{network}",
                        directional_summary_series(g, "cutoff_nm"),
                        "Connection cutoff (nm)", "Wrapping probability",
                        f"Cutoff sensitivity: {network_labels()[network]}",
                        mode="distribution", fraction=True)


# =============================================================================
# EXPORT ONE TRAJECTORY AND AGGREGATE INDEPENDENT REPLICAS
# =============================================================================


def export_trajectory(job, results):
    """Write enabled analysis folders; return numerical summaries to parent."""
    tables, clusters, degrees, states, counts, sampling, messages = results
    job.output.mkdir(parents=True, exist_ok=True)
    summaries = []
    for analysis, rows in tables.items():
        directory = job.output/analysis
        directory.mkdir(exist_ok=True)
        table = pd.DataFrame(rows)
        stem = OUTPUT_STEMS[analysis]
        summary, blocks = summarize_table(table, job, analysis)
        if SAVE_PER_FRAME_DATA:
            write_csv(table, directory/(stem+"_per_frame.csv"))
            # The LCC comparison file is intentionally wide for convenience.
            if analysis == "01_LCC":
                wide = table.pivot(index=["frame", "time_ps", "time_ns"], columns="network", values="lcc_fraction")
                wide.columns = [f"{c}_LCC_fraction" for c in wide.columns]
                if REPORT_SECOND_LCC and "second_lcc_fraction" in table:
                    second = table.pivot(index=["frame", "time_ps", "time_ns"],
                                         columns="network", values="second_lcc_fraction")
                    second.columns = [f"{c}_second_LCC_fraction" for c in second.columns]
                    wide = wide.join(second)
                if REPORT_LCC_SPECIES_PARTICIPATION:
                    participation = [c for c in table if c.endswith("_in_combined_lcc_fraction")]
                    if participation:
                        combined = table[table.network == "Combined"].set_index(["frame", "time_ps", "time_ns"])
                        wide = wide.join(combined[participation])
                write_csv(wide.reset_index(), directory/"LCC_comparison_per_frame.csv")
        write_csv(summary, directory/(stem+"_summary.csv"))
        if SAVE_BLOCK_STATISTICS:
            write_csv(blocks, directory/(stem+"_block_statistics.csv"))
        distribution = None
        if analysis in ("02_KSTUB", "03_KCORE"):
            # Empirical distribution of the normalized pruned LCC, grouped by k.
            dist = (table.groupby(["network", "network_label", "k", "strength"], as_index=False)
                    .size().rename(columns={"size": "count"}))
            dist["probability"] = dist["count"] / dist.groupby(["network", "k"])["count"].transform("sum")
            write_csv(dist, directory/(stem+"_strength_distribution.csv"))
        if analysis == "06_CLUSTER_DISTRIBUTION":
            distribution = distribution_table(clusters, "cluster")
            write_csv(distribution, directory/"Cluster_size_distribution.csv")
        elif analysis == "07_DEGREE_DISTRIBUTION":
            distribution = distribution_table(degrees, "degree")
            write_csv(distribution, directory/"Degree_distribution.csv")
        elif analysis == "04_PERIODIC_PERCOLATION":
            prob = summary[summary.metric.str.startswith("wrap_")].copy()
            write_csv(prob, directory/"Percolation_probability.csv")
        elif analysis == "05_CRITICAL_RADIUS":
            # Export resolved-only empirical distribution and counts, avoiding
            # silent substitution of unresolved radii with the search cap.
            distrows = []
            for col in (c for c in table if c.endswith("_nm") and not c.endswith("_truncated_nm")):
                for network, g in table.groupby("network", sort=False):
                    x = np.sort(g[col].dropna().to_numpy(float))
                    if len(x):
                        distrows.extend({"network": network, "metric": col, "radius_nm": v,
                                         "conditional_CDF": i/len(x)} for i,v in enumerate(x,1))
            write_csv(pd.DataFrame(distrows, columns=["network", "metric", "radius_nm", "conditional_CDF"]), directory/"Critical_radius_distribution.csv")
            resolved = summary[summary.metric.str.endswith("_resolved_fraction")]
            for r in resolved.itertuples():
                if r.mean < MIN_RESOLVED_FRACTION:
                    messages.append(f"{r.network}: {r.metric}={r.mean:.3f}; resolved-only mean may be selection-biased.")
        make_analysis_plots(directory, analysis, table, summary, distribution)
        summaries.append(summary)
    if states:
        directory = job.output/"08_NETWORK_PERSISTENCE"
        directory.mkdir(exist_ok=True)
        ep, ps, dist = persistence_outputs(states, job, directory)
        # All available directions on one plot per network and censoring class.
        # Complete and censored episode distributions remain separate.
        for (network, complete), part in dist.groupby(["network", "complete_episode"]):
            series = []
            for axis in DIRECTION_STYLES:
                g = part[part.metric == wrap_key(axis)].sort_values("duration_ns")
                if len(g):
                    series.append({"network": network, "direction": axis,
                                   "label": direction_label(axis),
                                   "x": g.duration_ns.to_numpy(float),
                                   "y": g.probability.to_numpy(float)})
            plot_series(directory/f"Persistence_{network}_{'complete' if complete else 'censored'}",
                        series, "Duration (ns)", "Probability",
                        "Sampled percolation episode durations", mode="distribution", fraction=True)
        # Store trajectory-level persistence scalars using same summary schema.
        rows = []
        for r in ps.to_dict("records"):
            for metric in ("mean_duration_ns", "median_duration_ns", "percolation_probability", "n_episodes", "n_complete", "n_censored"):
                rows.append({k: r[k] for k in ("system", "replica", "analysis", "network", "network_label", "direction")} |
                            {"metric": metric, "mean": r[metric], "n_valid": r["n_durations_in_mean"] if "duration" in metric else np.nan})
        summaries.append(pd.DataFrame(rows))
    combined = pd.concat(summaries, ignore_index=True) if summaries else pd.DataFrame(columns=["system", "replica", "analysis", "network", "metric", "mean"])
    write_csv(combined, job.output/"MASTER_SUMMARY.csv")
    metadata = {"system": job.system, "replica": job.replica, "topology": job.topology,
                "trajectory": job.trajectory, "periodic_axes": job.pbc, "node_counts": counts,
                "sampling": sampling, "messages": messages, "status": "complete"}
    (job.output/"trajectory_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    (job.output/"trajectory.log").write_text("\n".join(messages)+"\n")
    return combined, metadata


def run_job(job, networks, max_frames, limit_threads=False, config=None):
    """One independent worker. Restrict inner BLAS threads only when requested."""
    if config is not None:
        globals().update(config)
    context = threadpool_limits(limits=1) if limit_threads else nullcontext()
    with context:
        results = analyze_trajectory(job, networks, max_frames)
        return export_trajectory(job, results)


def system_summary(table):
    """Equal-weight mean of independent replica means; SD is NaN for n=1.

    Never average different systems, networks, k, cutoffs or wrapping states.
    Missing (unresolved) means are excluded and valid replica count reported.
    """
    groups = [c for c in ("system", "analysis", "network", "network_label", "k", "cutoff_nm", "direction", "metric") if c in table]
    if not len(table):
        return pd.DataFrame(columns=groups+["mean", "replica_sd", "n_replicas", "n_valid_replicas"])
    rows = []
    for key, g in table.groupby(groups, dropna=False, sort=False):
        x = g["mean"].dropna().to_numpy(float)
        rows.append(dict(zip(groups,key)) | {"mean": float(np.mean(x)) if len(x) else np.nan,
            "replica_sd": float(np.std(x,ddof=1)) if len(x)>1 else np.nan,
            "replica_sem": float(np.std(x,ddof=1)/math.sqrt(len(x))) if len(x)>1 else np.nan,
            "n_replicas": len(g), "n_valid_replicas": len(x)})
    return pd.DataFrame(rows)


# =============================================================================
# MAIN EXECUTION AND REPRODUCIBILITY METADATA
# =============================================================================


def configuration_snapshot():
    """Capture the editable configuration, not private runtime variables."""
    source = Path(__file__).read_text()
    section = source.split('# USER CONFIGURATION\n',1)[1].split('# END OF USER CONFIGURATION',1)[0]
    names = re.findall(r'^([A-Z][A-Z_0-9]*)\s*=', section, re.M)
    return {name: globals()[name] for name in names}


def execute(max_frames=None):
    """Validate all job paths before execution; protect previous outputs.

    Parallel processing uses spawn for portable independent readers. Only the
    number of complete trajectory jobs determines whether a pool is created.
    """
    networks = validate_config()
    root = Path(OUTPUT_DIR).expanduser().resolve()
    jobs = build_jobs(root)
    parallel = PARALLEL_EXECUTION and len(jobs)>1
    if parallel and (type(N_WORKERS) is not int or N_WORKERS<1):
        raise ValueError("N_WORKERS must be a positive integer when parallelism is active.")
    workers = min(N_WORKERS, len(jobs)) if parallel else 1
    parallel = parallel and workers>1
    if parallel and GENERATE_FIGURES and SHOW_FIGURES:
        raise ValueError("Interactive plotting is not supported in parallel workers; set SHOW_FIGURES=False.")
    if root.exists() and (not root.is_dir() or (any(root.iterdir()) and not OVERWRITE_RESULTS)):
        raise FileExistsError(f"Output directory is nonempty or not a directory: {root}")
    # Prevent accidental writes over inputs or the script, even with overwrite.
    if any(root == Path(p).parent and Path(p).name in ("MASTER_SUMMARY.csv", "analysis_metadata.json", "analysis.log") for j in jobs for p in (j.topology,j.trajectory)):
        raise ValueError("An input would conflict with an output filename.")
    root.mkdir(parents=True, exist_ok=True)
    metadata = {"version": ANALYSIS_VERSION, "status": "running", "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "configuration": configuration_snapshot(), "networks": [vars(n) for n in networks],
                "parallel": bool(parallel), "workers": workers, "max_frames": max_frames,
                "software": {"python": sys.version, "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
                             "MDAnalysis": mda.__version__, "matplotlib": matplotlib.__version__}, "jobs": []}
    def save_meta():
        (root/"analysis_metadata.json").write_text(json.dumps(metadata, indent=2, default=str)+"\n")
    save_meta()
    log = root/"analysis.log"
    log.write_text(f"Version {ANALYSIS_VERSION}\nIndependent jobs: {len(jobs)}\nWorkers: {workers}\n")
    results = {}
    try:
        if parallel:
            with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
                futures = {pool.submit(run_job, j, networks, max_frames, LIMIT_INNER_THREADS, configuration_snapshot()): j for j in jobs}
                for future in as_completed(futures):
                    j = futures[future]
                    results[(j.system,j.replica)] = future.result()
        else:
            for j in jobs:
                results[(j.system,j.replica)] = run_job(j, networks, max_frames)
        # Deterministic ordering, irrespective of worker completion order.
        ordered = [results[(j.system,j.replica)] for j in jobs]
        table = pd.concat([s for s,m in ordered], ignore_index=True)
        metadata["jobs"] = [m for s,m in ordered]
        write_csv(table, root/"MASTER_SUMMARY.csv")
        if BATCH_ANALYSIS:
            write_csv(table, root/"replica_summary.csv")
            write_csv(system_summary(table), root/"system_summary.csv")
        metadata["status"] = "complete"
        with log.open("a") as f:
            for m in metadata["jobs"]:
                f.write(f"\n{m['system']}/{m['replica']}: {m['sampling']}\n"+"\n".join(m["messages"])+"\n")
            f.write("Analysis completed.\n")
    except BaseException as exc:
        metadata["status"] = "failed"
        metadata["error"] = repr(exc)
        with log.open("a") as f:
            f.write(f"FAILED: {exc!r}\n")
        raise
    finally:
        save_meta()
    print(f"Analysis complete: {root}", flush=True)
    return table


# =============================================================================
# EMBEDDED VALIDATION TESTS
# =============================================================================


def run_self_tests():
    """Test known graph solutions, geometry and synthetic trajectories."""
    original = configuration_snapshot()
    passed = []

    def check(condition, name):
        if not condition:
            raise AssertionError(name)
        passed.append(name)
        print('PASS: '+name, flush=True)

    def edge(i, j, shift=(0,0,0), d=.30):
        return Edge(i,j,np.array(shift,dtype=int),d)

    try:
        globals().update(ANALYZE_KCORE=True, ANALYZE_KSTUB=True, K_VALUES=(1,2,3,4,5),
            ANALYZE_PRUNED_NETWORK_WRAPPING=True, VALIDATE_GRAPH_INVARIANTS=True,
            ANALYZE_INDEPENDENT_2D_WRAPPING=True, ANALYZE_INDEPENDENT_3D_WRAPPING=True,
            CRITICAL_RADIUS_MAX_NM=.50, CUTOFF_11_NM=.40, CUTOFF_22_NM=.40, CUTOFF_12_NM=.40,
            HBOND_DHA_MIN_DEG=150., SPECIES_1_IS_ACCEPTOR=True, SPECIES_2_IS_ACCEPTOR=True)
        axes=winding_axes((True,True,True))
        chain=[edge(0,1),edge(1,2),edge(2,3)]
        gm,comps,*_=general_graph_metrics(4,chain)
        check(gm['lcc_fraction']==1 and not gm['wrap_x'],'Connected finite chain')
        gm,*_=general_graph_metrics(2,[edge(0,1,(1,0,0))])
        check(gm['lcc_fraction']==1 and not gm['wrap_x'],'Boundary contact is not winding')
        loop=[edge(0,1,d=.28),edge(1,2,d=.30),edge(2,0,(1,0,0),.34)]
        gm,comps,*_=general_graph_metrics(3,loop)
        check(gm['wrap_x']==1 and not gm['wrap_xy_independent'],'True periodic winding')
        gm,*_=general_graph_metrics(3,[edge(0,1),edge(1,2),edge(2,0,(1,1,0))])
        check(gm['wrap_x']==gm['wrap_y']==1 and not gm['wrap_xy_independent'],'Diagonal vs independent winding')
        gm,*_=general_graph_metrics(5,loop+[edge(0,3),edge(3,2,(0,1,0)),edge(0,4),edge(4,2,(0,0,1))])
        check(gm['wrap_xyz_independent']==1,'Independent XYZ winding')
        gm,*_=general_graph_metrics(6,loop+[edge(3,4),edge(4,5),edge(5,3,(0,1,0))])
        check(gm['wrap_x']==gm['wrap_y']==1 and not gm['wrap_xy_independent'],'Independent winding must be in one component')
        gm,comps,*_=general_graph_metrics(3,loop)
        cr=critical_metrics(3,loop,axes,Network('Species_1',(1,),('11',),True,False),winding_flags(comps,axes))
        check(abs(cr['critical_connection_radius_x_nm']-.34)<1e-12,'Exact critical radius')
        check(np.isnan(cr['critical_connection_radius_y_nm']) and cr['critical_connection_radius_y_truncated_nm']==.5,'Unresolved radius censoring')
        check(np.array_equal(static_k_stub_mask(4,chain,2),[False,True,True,False]),'One-pass k-stub')
        check(not np.any(iterative_k_core_mask(4,chain,2)),'Recursive chain k-core')
        check(np.all(iterative_k_core_mask(3,loop,2)),'Triangle k-core')
        e=loop+[edge(2,3)];gm,comps,*_=general_graph_metrics(4,e)
        r=robustness_metrics(4,e,comps,{1:0},{1:4},axes)
        check(r['kcore'][1]['strength']==.75 and r['kstub'][1]['strength']==.75,'Original population normalization')
        check(all(a['strength']<=b['strength'] for a,b in zip(r['kcore'],r['kstub'])),'Robustness hierarchy')
        cs=[ComponentInfo(list(range(n)),[],0,0,False,False,False) for n in (3,2,4)]
        check(abs(truncated_mean_cluster_size(cs)-2.6)<1e-12,'Truncated cluster size')
        H=cell_matrix_nm([10,10,10,90,90,90])
        check(np.allclose(mic_vector([.1,.1,.1],[.9,.1,.1],H,(True,True,True)),[-.2,0,0]),'Orthorhombic MIC')
        Hs=cell_matrix_nm([20,23,25,75,82,61]);rng=np.random.default_rng(42)
        good=True
        for pbc in ((True,True,True),(True,True,False),(False,True,False)):
            for _ in range(8):
                delta=rng.uniform(-1.8,1.8,3)@Hs
                got=mic_vector(np.zeros(3),delta,Hs,pbc)
                ref=min(np.linalg.norm(delta-np.array(s)@Hs) for s in product(*[range(-5,6) if f else (0,) for f in pbc]))
                good &= abs(np.linalg.norm(got)-ref)<1e-10
        check(good,'Triclinic/partial-PBC MIC against brute force')
        good=True
        for pbc in ((True,True,True),(True,True,False),(False,False,False)):
            xyz=rng.uniform(0,1,(20,3))@Hs
            got={(e.i,e.j):e.distance_nm for e in same_set_distance_edges(xyz,Hs,pbc,.5,'11')}
            ref={}
            for i in range(len(xyz)):
                for j in range(i+1,len(xyz)):
                    d=np.linalg.norm(mic_vector(xyz[i],xyz[j],Hs,pbc))
                    if d<=.5:ref[i,j]=d
            good &= got.keys()==ref.keys() and all(abs(got[k]-ref[k])<1e-10 for k in ref)
        check(good,'Triclinic contact search against brute force')
        try:check_cell(H,(True,True,True),.5)
        except ValueError:rejected=True
        else:rejected=False
        check(rejected,'Unsafe cutoff rejected')
        check(donor_hbond_exists(np.array([.3,0,0]),[np.array([.1,0,0])],150),'Linear H-bond accepted')
        check(not donor_hbond_exists(np.array([0,.3,0]),[np.array([.1,0,0])],150),'Bent H-bond rejected')
        wrapped={1:np.array([[.95,.5,.5]]),2:np.array([[.20,.5,.5]])}
        cand=cross_set_distance_edges(wrapped[1],wrapped[2],H,(True,True,True),.4,0,'12')
        hv={1:[[np.array([.1,0,0])]]}
        check(len(angular_filter(cand,1,2,wrapped,hv,H))==1,'Across-boundary H-bond geometry')
        globals()['SPECIES_2_IS_ACCEPTOR']=False
        check(not angular_filter(cand,1,2,wrapped,hv,H),'Acceptor eligibility')
        globals()['SPECIES_2_IS_ACCEPTOR']=True
        ep=episode_distribution(pd.DataFrame({'time_ns':[0,1,3,4,7,8,10],'state':[1,1,0,1,0,1,1]}),'state','test','rep')
        check(len(ep)==3 and ep.iloc[0].left_censored==1 and ep.iloc[1].duration_ns==3 and ep.iloc[2].right_censored==1,'Irregular timestamps and censoring')
        # Four waters in a periodic ring and one anion; all files temporary.
        with tempfile.TemporaryDirectory(prefix='percolation_test_') as tmp:
            tmp=Path(tmp)
            u=mda.Universe.empty(13,n_residues=5,atom_resindex=[0,0,0,1,1,1,2,2,2,3,3,3,4],trajectory=True)
            for attr,vals in [('names',['OW','HW1','HW2']*4+['Bro']),('resnames',['SOL']*4+['Bro']),('resids',[1,2,3,4,5]),('ids',list(range(1,14))),('elements',['O','H','H']*4+['Br']),('bonds',[(3*i,3*i+j) for i in range(4) for j in (1,2)])]:
                u.add_TopologyAttr(attr,vals)
            u.dimensions=[13.6,30,30,90,90,90]
            pos=[]
            for i in range(4):
                x=.5+i*3.4;pos.extend([[x,10,10],[x+1,10,10],[x,11,10]])
            pos.append([.5,13,10]);u.atoms.positions=np.array(pos)
            top=tmp/'test.pdb'
            with warnings.catch_warnings():
                warnings.simplefilter('ignore');u.atoms.write(str(top))
            trajectories=[]
            coordinates=np.repeat(np.array(pos,dtype=np.float32)[None,:,:],4,axis=0)
            coordinates[2,6:9,1]+=6
            u.load_new(coordinates,format=mda.coordinates.memory.MemoryReader,dt=10.,
                       dimensions=np.tile([13.6,30,30,90,90,90],(4,1)))
            for rep in (1,2):
                traj=tmp/f'test{rep}.xtc'
                with mda.Writer(str(traj),n_atoms=13) as w:
                    for ts in u.trajectory:
                        w.write(u.atoms)
                trajectories.append(traj)
            globals().update(SYSTEM_NAME='test',TOPOLOGY_FILE=str(top),TRAJECTORY_FILE=str(trajectories[0]),
                BATCH_ANALYSIS=False,PERIODIC_AXES=(True,True,False),SYSTEM_PERIODIC_AXES={},BEGIN_TIME_PS=0.,END_TIME_PS=None,TRAJECTORY_STRIDE=1,
                SPECIES_1_NAME='Water',SPECIES_1_SELECTION='resname SOL and name OW',ANALYZE_SECOND_SPECIES=True,SPECIES_2_NAME='Anion',SPECIES_2_SELECTION='name Bro',
                ANALYZE_SPECIES_1_NETWORK=True,ANALYZE_SPECIES_2_NETWORK=True,ANALYZE_COMBINED_NETWORK=True,INCLUDE_11_EDGES=True,INCLUDE_22_EDGES=False,INCLUDE_12_EDGES=True,
                EDGE_MODE='distance_shell',SPECIES_1_H_SELECTION='resname SOL and name HW1 HW2',SPECIES_2_H_SELECTION=None,
                ANALYZE_LCC=True,REPORT_SECOND_LCC=True,REPORT_LCC_SPECIES_PARTICIPATION=True,ANALYZE_PERIODIC_PERCOLATION=True,ANALYZE_CRITICAL_RADIUS=True,
                ANALYZE_INDEPENDENT_2D_WRAPPING=True,ANALYZE_INDEPENDENT_3D_WRAPPING=True,ANALYZE_PRUNED_NETWORK_WRAPPING=True,
                ANALYZE_CLUSTER_DISTRIBUTION=True,ANALYZE_DEGREE_DISTRIBUTION=True,ANALYZE_NETWORK_PERSISTENCE=True,ANALYZE_CUTOFF_SENSITIVITY=True,
                CRITICAL_RADIUS_SPECIES_1=True,CRITICAL_RADIUS_SPECIES_2=True,CRITICAL_RADIUS_COMBINED=False,CUTOFF_SCAN_SPECIES_1=True,CUTOFF_SCAN_SPECIES_2=True,CUTOFF_SCAN_COMBINED=False,
                CUTOFF_SCAN_NM=(.32,.40,.50),MIN_RESOLVED_FRACTION=.95,EXPECTED_N_SPECIES_1=4,EXPECTED_N_SPECIES_2=1,STRICT_COUNTS=True,
                N_TIME_BLOCKS=2,PRINT_EVERY_N_ANALYZED_FRAMES=0,REPORT_PRUNED_SPECIES_PARTICIPATION=True,REPORT_WRAPPING_SPECIES_PARTICIPATION=True,
                INCLUDE_CENSORED_EPISODES_IN_MEAN=False,GENERATE_FIGURES=True,SAVE_FIGURES=True,SHOW_FIGURES=False,SAVE_PNG_FIGURES=True,SAVE_PDF_FIGURES=True,PLOT_DPI=60,WRITE_AGR_FILES=True,
                SAVE_PER_FRAME_DATA=True,SAVE_BLOCK_STATISTICS=True,OVERWRITE_RESULTS=False,PARALLEL_EXECUTION=True,N_WORKERS=2,LIMIT_INNER_THREADS=True,OUTPUT_DIR=str(tmp/'distance'))
            execute();out=Path(OUTPUT_DIR)
            lcc=pd.read_csv(out/'01_LCC/LCC_comparison_per_frame.csv');cr=pd.read_csv(out/'05_CRITICAL_RADIUS/Critical_radius_per_frame.csv')
            meta=json.loads((out/'analysis_metadata.json').read_text())
            check(len(lcc)==4 and lcc.iloc[0].Species_1_LCC_fraction==1 and lcc.iloc[0].Combined_LCC_fraction==1,'Three-network trajectory and combined LCC')
            check(np.isclose(cr[cr.network=='Species_1'].iloc[0].critical_connection_radius_x_nm,.34,atol=.002),'Synthetic trajectory critical radius 0.34 nm')
            check(meta['workers']==1 and not meta['parallel'],'Single trajectory stays serial')
            check(all((out/folder).is_dir() for folder in (*OUTPUT_STEMS,'08_NETWORK_PERSISTENCE')),'Nine analysis folders')
            check(all((out/f'01_LCC/LCC_time_series.{fmt}').is_file() for fmt in ('png','pdf','agr')),'PNG, PDF and Grace exports')
            check(all(f'{n}_second_LCC_fraction' in lcc for n in ('Species_1','Species_2','Combined')),
                  'Second-LCC wide comparison columns')
            check(all((out/f'01_LCC/Second_LCC_time_series.{fmt}').is_file() for fmt in ('png','pdf','agr')),
                  'Second-LCC time-series exports')
            scan_dir = out/'09_CUTOFF_SENSITIVITY'
            check(all((scan_dir/f'Cutoff_{metric}.png').is_file() for metric in
                      ('second_lcc_fraction','truncated_mean_cluster_size','mean_degree')),
                  'Additional cutoff plots')
            grouped = (scan_dir/'Cutoff_wrapping_probability_Species_1.agr').read_text()
            check(all(f'legend "{label}"' in grouped for label in ('X','Y','XY (independent)'))
                  and 'legend "Z"' not in grouped, 'Thin-film X/Y/XY grouped on one figure')
            check((out/'04_PERIODIC_PERCOLATION/Wrapping_states_vs_time_Species_1.png').is_file()
                  and (out/'03_KCORE/Kcore_wrapping_probability_Species_1.png').is_file()
                  and (out/'02_KSTUB/Kstub_wrapping_probability_Species_1.png').is_file(),
                  'Grouped wrapping in nominal and pruned networks')
            globals()['SAVE_PDF_FIGURES'] = False
            plot_series(tmp/'png_only', [{'network':'Species_1','label':'test','x':[0,1],'y':[0,1]}],
                        'x','y','format test')
            check((tmp/'png_only.png').is_file() and not (tmp/'png_only.pdf').exists(),
                  'PDF export independently disabled')
            # A synthetic bulk summary must expose all seven winding directions,
            # even if some probabilities are zero or curves overlap.
            bulk_summary = pd.DataFrame([
                {"network": "Species_1", "metric": wrap_key(a),
                 "cutoff_nm": r, "mean": 0.0}
                for a in winding_axes((True, True, True)) for r in (.32, .40)
            ])
            bulk_series = directional_summary_series(bulk_summary, "cutoff_nm")
            check([v["direction"] for v in bulk_series] == list(DIRECTION_STYLES),
                  'Bulk grouping includes all seven winding directions')
            globals()['SAVE_PNG_FIGURES'] = False
            globals()['SAVE_PDF_FIGURES'] = True
            plot_series(tmp/'pdf_only', bulk_series, 'Cutoff (nm)', 'Probability', 'Bulk test')
            check((tmp/'pdf_only.pdf').is_file() and not (tmp/'pdf_only.png').exists(),
                  'PDF-only export supported')
            globals()['SAVE_PNG_FIGURES'] = True
            globals()['SAVE_PDF_FIGURES'] = False
            try:execute()
            except FileExistsError:protected=True
            else:protected=False
            check(protected,'Previous outputs protected')
            globals().update(EDGE_MODE='hbond_geometry',GENERATE_FIGURES=False,WRITE_AGR_FILES=False,OUTPUT_DIR=str(tmp/'angular'))
            execute();ang=pd.read_csv(Path(OUTPUT_DIR)/'05_CRITICAL_RADIUS/Critical_radius_per_frame.csv')
            check(np.isclose(ang[ang.network=='Species_1'].iloc[0].critical_connection_radius_x_nm,.34,atol=.002),'Angular trajectory and scan consistency')
            globals().update(EDGE_MODE='distance_shell',ANALYZE_SECOND_SPECIES=False,ANALYZE_KSTUB=False,ANALYZE_KCORE=False,ANALYZE_PERIODIC_PERCOLATION=False,
                ANALYZE_CRITICAL_RADIUS=False,ANALYZE_CLUSTER_DISTRIBUTION=False,ANALYZE_DEGREE_DISTRIBUTION=False,ANALYZE_NETWORK_PERSISTENCE=False,ANALYZE_CUTOFF_SENSITIVITY=False,
                SAVE_PER_FRAME_DATA=False,SAVE_BLOCK_STATISTICS=False,OUTPUT_DIR=str(tmp/'single_species'))
            execute(max_frames=2);out=Path(OUTPUT_DIR)
            check({p.name for p in out.iterdir() if p.is_dir()}=={'01_LCC'} and not (out/'01_LCC/LCC_per_frame.csv').exists(),'Single species and disabled outputs')
            globals().update(BATCH_ANALYSIS=True,SYSTEMS={'test':{'rep1':(str(top),str(trajectories[0])),'rep2':(str(top),str(trajectories[1]))}},
                ANALYZE_SECOND_SPECIES=True,SAVE_PER_FRAME_DATA=True,PARALLEL_EXECUTION=False,OUTPUT_DIR=str(tmp/'serial_batch'),
                ANALYZE_KSTUB=True,ANALYZE_KCORE=True,ANALYZE_PERIODIC_PERCOLATION=True,ANALYZE_CRITICAL_RADIUS=True,
                ANALYZE_CLUSTER_DISTRIBUTION=True,ANALYZE_DEGREE_DISTRIBUTION=True,ANALYZE_NETWORK_PERSISTENCE=True,
                ANALYZE_CUTOFF_SENSITIVITY=True)
            serial=execute(max_frames=2)
            globals().update(PARALLEL_EXECUTION=True,OUTPUT_DIR=str(tmp/'parallel_batch'))
            parallel=execute(max_frames=2);pd.testing.assert_frame_equal(serial,parallel)
            check(json.loads((Path(OUTPUT_DIR)/'analysis_metadata.json').read_text())['workers']==2,'Replica-only parallel equals serial')
            agg=pd.read_csv(Path(OUTPUT_DIR)/'system_summary.csv')
            check((agg.n_replicas==2).all() and (agg.loc[agg.n_valid_replicas==2,'replica_sd']==0).all() and agg.loc[agg.n_valid_replicas==0,'replica_sd'].isna().all(),'Replica mean and sample SD')
    finally:
        globals().update(original)
    print(f'All {len(passed)} validation checks passed.',flush=True)


# =============================================================================
# COMMAND-LINE ENTRY POINT
# =============================================================================


def main():
    parser=argparse.ArgumentParser(description='Molecular network connectivity and periodic percolation')
    parser.add_argument('--self-test',action='store_true',help='Run embedded tests without production files.')
    parser.add_argument('--max-frames',type=int,default=None,help='Limit analyzed frames per trajectory.')
    args=parser.parse_args()
    if args.max_frames is not None and args.max_frames<1:
        parser.error('--max-frames must be positive.')
    if args.self_test:
        run_self_tests()
    else:
        execute(args.max_frames)


if __name__=='__main__':
    main()
