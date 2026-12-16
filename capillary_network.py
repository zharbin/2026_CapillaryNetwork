# -*- coding: utf-8 -*-
"""
capillary_network.py
====================

Capillary network generation framework for estimating volumetric capillary
density from histological %CD31+ measurements.

Accompanies:
    Harbin Z, Fisher C, Morrison RA, Gomez H, Voytik-Harbin S, Buganza Tepole A.
    "Capillary Network Generation Framework for Estimating Volumetric Capillary
    Density from Histological Vascular Measurements."

This module holds the same algorithm as the original script used for the paper
(``original/Capillary Network Histology Code.py``), split into documented
functions so that the inputs can be changed in one place. The order of random
draws is unchanged, so with the same random seed this module and the original
script produce identical networks.

Overview of the method (paper Sec. 2.2 and Fig. 1)
---------------------------------------------------
For one target %CD31+ value (measured on one 500 x 500 um histology cross-section):

1. Start with an empty cubic representative volume element (RVE), 500 um per side.
2. Add one "capillary branch structure" at a time:
     a. sample a branch order k (1-5) from microCT data [Urao et al. 2016, ref 19]
     b. place a first segment at a random location/direction in the RVE
     c. for k >= 2, grow further segments outward from the existing structure,
        never pointing back toward the parent segment
     d. for k >= 3, enforce at least one junction and give every other node a
        50% chance of becoming a junction
     e. every segment gets a length sampled from microCT data
        [Okonkwo et al. 2020, ref 20] and a cross-section (minimum Feret
        diameter + wall thickness) sampled from the histology distributions for
        the chosen timepoint (paper Fig. 2)
3. After each structure is added, cut a virtual histology slice (4 um thick,
   through the RVE centre, z = 250 um) and compute the simulated %CD31+ as
   (capillary wall volume inside slice) / (slice volume) x 100.
4. Repeat step 2-3 until the simulated %CD31+ is within 1% (relative) of the
   target. If the target is overshot, that network is discarded and restarted.
5. Volumetric capillary density = number of capillary segments / RVE volume
   (capillaries per mm^3).
6. Repeat for ``n_networks`` independent networks (50 in the paper) and report
   mean +/- SD.

Results are stochastic: re-running gives values within the reported mean +/- SD,
not the identical numbers. Set ``seed`` to make a run repeatable.
"""

import time

import numpy as np
import networkx as nx


# =============================================================================
# 1. Input distributions
# =============================================================================
# Every distribution is stored as histogram bins + counts. A value is sampled by
# (i) picking a bin with probability proportional to its count, then
# (ii) drawing uniformly within that bin. The same data are provided as CSV
# files in data/ for reference.

# --- Branch segment length (um) -- microCT of wound microvasculature [ref 20] --
BRANCH_LENGTH_BINS = [(5, 10), (10, 50), (50, 100), (100, 300)]
BRANCH_LENGTH_COUNTS = [3218, 5540, 1701, 1310]
# For the microCT validation (paper Sec. 3.2, Fig. 3) the larger cylindrical
# domain used the full length distribution from [ref 20]:
#   bins   = [(5, 10), (10, 50), (50, 100), (100, 500), (500, 1000)]
#   counts = [3218, 5540, 1701, 1264, 46]

# --- Branch order -- microCT of wound vasculature [ref 19] --------------------
BRANCH_ORDER_VALUES = [1, 2, 3, 4, 5]
BRANCH_ORDER_COUNTS = [10, 46, 32, 9, 3]

# --- Capillary wall thickness (um) -- histology, paper Fig. 2(ii) ------------
# Keys are the timepoint: 0 = healthy tissue, 4 = week 4, 16 = week 16.
WALL_THICKNESS_BINS = [(0.5, 1), (1, 1.5), (1.5, 2), (2, 2.5), (2.5, 3),
                       (3, 3.5), (3.5, 4), (4, 4.5), (4.5, 5)]
WALL_THICKNESS_COUNTS = {
    0:  [0, 6, 6, 6, 13, 5, 6, 2, 3],
    1:  [0, 0, 3, 2, 12, 20, 7, 4, 4],   # not used: week 1 %CD31+ = 0 (no capillaries)
    4:  [0, 6, 9, 29, 11, 5, 3, 1, 0],
    16: [0, 2, 7, 15, 15, 15, 5, 1, 0],
}

# --- Capillary minimum Feret diameter (um) -- histology, paper Fig. 2(i) ------
FERET_DIAMETER_BINS = [(0, 4), (4, 8), (8, 12), (12, 16), (16, 20), (20, 24),
                       (24, 28), (28, 32), (32, 36), (36, 40)]
FERET_DIAMETER_COUNTS = {
    0:  [0, 15, 13, 10, 4, 2, 0, 0, 2, 1],
    1:  [0, 0, 11, 15, 12, 6, 5, 1, 2, 1],  # not used: week 1 %CD31+ = 0 (no capillaries)
    4:  [0, 6, 25, 14, 11, 3, 2, 0, 1, 3],
    16: [0, 8, 17, 11, 8, 13, 1, 1, 1, 0],
}


def _sample_from_histogram(bin_ranges, counts):
    """Pick a bin with probability proportional to its count, then draw
    uniformly inside that bin."""
    total_counts = sum(counts)
    pdf = [c / total_counts for c in counts]
    selected_bin = bin_ranges[np.random.choice(len(bin_ranges), p=pdf)]
    return np.random.uniform(selected_bin[0], selected_bin[1])


def random_branch_length():
    """Sample one capillary segment length (um) [ref 20]."""
    return _sample_from_histogram(BRANCH_LENGTH_BINS, BRANCH_LENGTH_COUNTS)


def random_branch_order():
    """Sample the branch order k (1-5) of a new branch structure [ref 19]."""
    total_counts = sum(BRANCH_ORDER_COUNTS)
    pdf = [c / total_counts for c in BRANCH_ORDER_COUNTS]
    return BRANCH_ORDER_VALUES[np.random.choice(len(BRANCH_ORDER_VALUES), p=pdf)]


def capillary_thickness(week):
    """Sample a capillary wall thickness (um) for the given timepoint."""
    return _sample_from_histogram(WALL_THICKNESS_BINS, WALL_THICKNESS_COUNTS[week])


def capillary_feret_diameter(week):
    """Sample a capillary minimum Feret (outer) diameter (um) for the given timepoint."""
    return _sample_from_histogram(FERET_DIAMETER_BINS, FERET_DIAMETER_COUNTS[week])


# =============================================================================
# 2. Geometry helpers
# =============================================================================

def generate_cylinder_points(start, end, diameter, thickness, num_points):
    """
    Monte Carlo points uniformly distributed inside a hollow cylinder
    (the capillary wall). Used to find what fraction of a capillary segment's
    wall volume falls inside the virtual histology slice.

    Parameters
    ----------
    start, end : (x, y, z) of the segment centreline endpoints (um)
    diameter   : outer diameter (um) -- the sampled minimum Feret diameter
    thickness  : wall thickness (um)
    num_points : number of random points

    Returns
    -------
    (num_points, 3) array of points inside the capillary wall
    """
    r_outer = diameter / 2
    r_inner = r_outer - thickness
    length_vector = np.array(end) - np.array(start)
    cylinder_length = np.linalg.norm(length_vector)
    unit_vector = length_vector / cylinder_length

    # Positions along the centreline
    t_vals = np.random.uniform(0, cylinder_length, num_points)
    points_on_axis = np.array(start) + t_vals[:, None] * unit_vector

    # Radial positions (uniform in area of the annulus)
    radii = np.sqrt(np.random.uniform(r_inner**2, r_outer**2, num_points))
    angles = np.random.uniform(0, 2 * np.pi, num_points)
    x_offsets = radii * np.cos(angles)
    y_offsets = radii * np.sin(angles)

    # Orthonormal basis perpendicular to the centreline
    v = np.array([1, 0, 0]) if np.abs(unit_vector[2]) > 0.99 else np.array([0, 0, 1])
    perp1 = np.cross(unit_vector, v)
    perp1 /= np.linalg.norm(perp1)
    perp2 = np.cross(unit_vector, perp1)

    return points_on_axis + x_offsets[:, None] * perp1 + y_offsets[:, None] * perp2


def _random_segment(base_pos):
    """Random direction (spherical coordinates) and sampled length from base_pos.
    Returns the new end point and its unit direction."""
    theta = np.random.uniform(0, 2 * np.pi)   # azimuthal angle
    phi = np.random.uniform(0, np.pi)         # polar angle
    branch_length = random_branch_length()
    dx = branch_length * np.sin(phi) * np.cos(theta)
    dy = branch_length * np.sin(phi) * np.sin(theta)
    dz = branch_length * np.cos(phi)
    new_pos = (base_pos[0] + dx, base_pos[1] + dy, base_pos[2] + dz)
    new_dir = np.array([dx, dy, dz])
    new_dir /= np.linalg.norm(new_dir)
    return new_pos, new_dir


def _inside_cube(p, L):
    return 0 < p[0] < L and 0 < p[1] < L and 0 < p[2] < L


def _same_octant(d1, d2):
    """Outward-growth constraint: the child segment must point into the same
    octant as its parent segment (all three direction components share sign),
    so it never grows back toward the parent."""
    return (np.sign(d1[0]) == np.sign(d2[0]) and np.sign(d1[1]) == np.sign(d2[1])
            and np.sign(d1[2]) == np.sign(d2[2]))


# =============================================================================
# 3. One capillary network (one RVE) matched to one target %CD31+
# =============================================================================

def generate_network(target_cd31, timepoint, cube_length=500.0,
                     slice_thickness=4.0, slice_z=250.0, tolerance=0.01,
                     verbose=False):
    """
    Grow one capillary network until its virtual histology slice matches
    ``target_cd31`` within ``tolerance`` (relative).

    Parameters
    ----------
    target_cd31     : experimental %CD31+ of the histology cross-section (percent)
    timepoint       : which morphology distributions to use
                      (0 = healthy, 4 = week 4, 16 = week 16)
    cube_length     : RVE side length (um); 500 matches the histology ROIs
    slice_thickness : histology section thickness (um); 4 in the paper
    slice_z         : z-position of the virtual slice (um); RVE centre
    tolerance       : relative convergence tolerance (0.01 = 1%)

    Returns
    -------
    dict with keys
      converged             : False if the target was overshot (network discarded)
      sim_cd31              : simulated %CD31+ of the virtual slice
      n_capillaries         : number of capillary segments in the RVE
      capillaries_in_slice  : number of segments that appear in the slice
      density               : volumetric capillary density (capillaries / mm^3)
      graph                 : networkx Graph; node attribute 'pos' = (x, y, z) um
      diameters, thicknesses: per-segment sampled geometry (same order as edges)
      slice_points          : list of (N, 3) arrays of wall points inside the slice
                              (used to draw the virtual histology image)
    """
    Hist_SA_Per = target_cd31
    G = nx.Graph()

    cur_branch_num = 0      # number of capillary segments in the network
    node_id = 0
    CD31_slice_avg = 0
    Est_Capillary_Den = 0

    capillary_diameter_list = []
    capillary_thickness_list = []
    branches_in_slice = 0
    Histology_Slice_Points = []
    total_volume_in_slice = 0
    converged = True

    def add_segment_geometry():
        capillary_diameter_list.append(capillary_feret_diameter(timepoint))
        capillary_thickness_list.append(capillary_thickness(timepoint))

    while abs(CD31_slice_avg - Hist_SA_Per) / Hist_SA_Per > tolerance:
        # Overshot the target: discard this network (caller starts a new one)
        if CD31_slice_avg > (1 + tolerance) * Hist_SA_Per:
            if verbose:
                print('  overshoot - network discarded and restarted')
            converged = False
            break

        branch_order = random_branch_order()
        num_branches_added = 0

        # ---- Order 1: first segment at a random point / direction ----------
        if branch_order >= 1:
            starting_node_position = tuple(np.random.uniform(0, cube_length) for _ in range(3))
            G.add_node(node_id, pos=starting_node_position)
            starting_node_id = node_id
            node_id += 1

            while True:   # resample until the end point is inside the RVE
                new_position, _ = _random_segment(starting_node_position)
                if _inside_cube(new_position, cube_length):
                    break

            G.add_node(node_id, pos=new_position)
            new_node_id = node_id
            node_id += 1
            G.add_edge(starting_node_id, new_node_id)
            cur_branch_num += 1
            num_branches_added += 1
            add_segment_geometry()

        # ---- Order 2: two children from the end of the first segment -------
        if branch_order >= 2:
            prev_edge_dir = np.array(new_position) - np.array(starting_node_position)
            prev_edge_dir /= np.linalg.norm(prev_edge_dir)

            for _ in range(2):
                for attempts in range(100):
                    pos2, dir2 = _random_segment(new_position)
                    if _same_octant(prev_edge_dir, dir2) and _inside_cube(pos2, cube_length):
                        break
                else:
                    continue   # no valid direction in 100 tries: skip this child

                G.add_node(node_id, pos=pos2)
                G.add_edge(new_node_id, node_id)
                node_id += 1
                cur_branch_num += 1
                num_branches_added += 1
                add_segment_geometry()

        # ---- Order 3: one or both order-2 tips sprout two children (50%) ---
        if branch_order >= 3:
            nodes_in_graph = list(G.nodes())
            node1_id, node2_id = nodes_in_graph[-2], nodes_in_graph[-1]
            node1_pos, node2_pos = G.nodes[node1_id]['pos'], G.nodes[node2_id]['pos']

            if np.random.rand() < 0.5:
                selected_nodes = [(node1_id, node1_pos), (node2_id, node2_pos)]
                third_order_branches = 4
            else:
                chosen = np.random.choice([node1_id, node2_id])
                selected_nodes = [(chosen, G.nodes[chosen]['pos'])]
                third_order_branches = 2

            for base_node_id, base_pos in selected_nodes:
                _, connected_node_id = list(G.edges(base_node_id))[0]
                existing_branch_dir = np.array(base_pos) - np.array(G.nodes[connected_node_id]['pos'])
                existing_branch_dir /= np.linalg.norm(existing_branch_dir)

                for _ in range(2):
                    for attempts in range(100):
                        pos3, dir3 = _random_segment(base_pos)
                        if _same_octant(existing_branch_dir, dir3) and _inside_cube(pos3, cube_length):
                            break
                    else:
                        continue

                    G.add_node(node_id, pos=pos3)
                    G.add_edge(base_node_id, node_id)
                    node_id += 1
                    cur_branch_num += 1
                    num_branches_added += 1
                    add_segment_geometry()

        # ---- Orders 4 and 5: >=1 tip must sprout, others sprout with 50% ----
        prev_tip_count = third_order_branches if branch_order >= 4 else None
        for order in (4, 5):
            if branch_order < order:
                break
            nodes_in_graph = list(G.nodes())
            tip_nodes = nodes_in_graph[-prev_tip_count:]

            forced = np.random.choice(tip_nodes)            # guaranteed junction
            sprouting = [forced]
            for node in tip_nodes:
                if node != forced and np.random.rand() < 0.5:
                    sprouting.append(node)
            prev_tip_count = len(sprouting)
            # NOTE: as in the original script, the next order takes its tips
            # from the last len(sprouting) nodes added.

            for base_node_id in sprouting:
                base_pos = np.array(G.nodes[base_node_id]['pos'])
                _, connected_node_id = list(G.edges(base_node_id))[0]
                existing_branch_dir = base_pos - np.array(G.nodes[connected_node_id]['pos'])
                existing_branch_dir /= np.linalg.norm(existing_branch_dir)

                for _ in range(2):
                    for attempts in range(100):
                        posn, dirn = _random_segment(base_pos)
                        if _same_octant(existing_branch_dir, dirn) and _inside_cube(posn, cube_length):
                            break
                    else:
                        continue

                    G.add_node(node_id, pos=posn)
                    G.add_edge(base_node_id, node_id)
                    node_id += 1
                    cur_branch_num += 1
                    num_branches_added += 1
                    add_segment_geometry()

        # ---- Virtual histology slice: add the new segments' wall volume ----
        new_edges = list(G.edges)[-num_branches_added:]
        diam_subset = capillary_diameter_list[-num_branches_added:]
        thick_subset = capillary_thickness_list[-num_branches_added:]

        # Segments are clipped to a z-band widened by the largest radius so that
        # any wall material that could reach the slice is included.
        z_min = slice_z - slice_thickness / 2 - max(capillary_diameter_list) / 2
        z_max = slice_z + slice_thickness / 2 + max(capillary_diameter_list) / 2
        z_min_hist = slice_z - slice_thickness / 2
        z_max_hist = slice_z + slice_thickness / 2

        for k, (u, v) in enumerate(new_edges):
            pos_u = np.array(G.nodes[u]['pos'])
            pos_v = np.array(G.nodes[v]['pos'])
            z_u, z_v = pos_u[2], pos_v[2]
            D, T = diam_subset[k], thick_subset[k]

            intersects = ((z_min <= z_u <= z_max) or (z_min <= z_v <= z_max)
                          or (z_u < z_min and z_v > z_max) or (z_v < z_min and z_u > z_max))
            if not intersects:
                continue

            # Clip the segment to the z-band
            if z_u < z_min:
                entry_point = pos_u + (z_min - z_u) / (z_v - z_u) * (pos_v - pos_u)
            elif z_u > z_max:
                entry_point = pos_u + (z_max - z_u) / (z_v - z_u) * (pos_v - pos_u)
            else:
                entry_point = pos_u
            if z_v < z_min:
                exit_point = pos_u + (z_min - z_u) / (z_v - z_u) * (pos_v - pos_u)
            elif z_v > z_max:
                exit_point = pos_u + (z_max - z_u) / (z_v - z_u) * (pos_v - pos_u)
            else:
                exit_point = pos_v
            cut_branch_length = np.linalg.norm(exit_point - entry_point)

            # Monte Carlo resolution: coarse far from the target, fine near it
            n_pts = 50000 if CD31_slice_avg < Hist_SA_Per * 0.90 else 400000

            pts = generate_cylinder_points(entry_point, exit_point, D, T, n_pts)
            in_slice = ((pts[:, 2] >= z_min_hist) & (pts[:, 2] <= z_max_hist) &
                        (pts[:, 0] >= 0) & (pts[:, 0] <= cube_length) &
                        (pts[:, 1] >= 0) & (pts[:, 1] <= cube_length))
            vol_frac = np.sum(in_slice) / n_pts
            if vol_frac != 0:
                branches_in_slice += 1
                Histology_Slice_Points.append(pts[in_slice])

            wall_area = (np.pi / 4) * (D**2 - (D - 2 * T)**2)   # annulus area
            total_volume_in_slice += vol_frac * wall_area * cut_branch_length

        # Simulated %CD31+ and volumetric density
        Est_CD31 = total_volume_in_slice / (cube_length * cube_length * slice_thickness) * 100
        Est_Capillary_Den = cur_branch_num / (cube_length / 1000) ** 3   # per mm^3
        CD31_slice_avg = Est_CD31

    if abs(CD31_slice_avg - Hist_SA_Per) / Hist_SA_Per > tolerance:
        converged = False

    return dict(converged=converged, sim_cd31=CD31_slice_avg,
                n_capillaries=cur_branch_num, capillaries_in_slice=branches_in_slice,
                density=Est_Capillary_Den, graph=G,
                diameters=capillary_diameter_list, thicknesses=capillary_thickness_list,
                slice_points=Histology_Slice_Points, cube_length=cube_length,
                slice_z=slice_z)


# =============================================================================
# 4. Repeat for N independent networks (paper: N = 50 per cross-section)
# =============================================================================

def run_simulations(target_cd31, timepoint, n_networks=50, max_attempts=500,
                    seed=None, verbose=True, **kwargs):
    """
    Generate ``n_networks`` converged networks for one target %CD31+ and
    summarise them (mean +/- SD), as reported in the paper.

    Parameters
    ----------
    target_cd31  : experimental %CD31+ (percent). Must be > 0.
    timepoint    : 0 (healthy), 4 or 16 -- selects the morphology distributions
    n_networks   : converged networks to collect (50 in the paper)
    max_attempts : upper limit on attempts (overshooting networks are discarded)
    seed         : integer for a repeatable run, or None
    **kwargs     : passed to generate_network (cube_length, slice_thickness, ...)

    Returns
    -------
    dict with per-network lists, summary statistics and the last network
    (``last_network``) for plotting.
    """
    if target_cd31 <= 0:
        raise ValueError("target_cd31 must be > 0 (a %CD31+ of 0 gives density 0).")
    if seed is not None:
        np.random.seed(seed)

    t0 = time.time()
    cd31, n_in_slice, density, n_caps = [], [], [], []
    last = None
    for attempt in range(max_attempts):
        if len(cd31) == n_networks:
            break
        net = generate_network(target_cd31, timepoint, **kwargs)
        if net['converged']:
            cd31.append(net['sim_cd31'])
            n_in_slice.append(net['capillaries_in_slice'])
            density.append(net['density'])
            n_caps.append(net['n_capillaries'])
            last = net
            if verbose:
                print(f"network {len(cd31):3d}/{n_networks}: %CD31+ = {net['sim_cd31']:.4f}, "
                      f"capillaries = {net['n_capillaries']}, "
                      f"density = {net['density']:.0f} cap/mm^3")

    out = dict(
        target_cd31=target_cd31, timepoint=timepoint,
        sim_cd31=cd31, capillaries_in_slice=n_in_slice,
        n_capillaries=n_caps, density=density,
        mean_sim_cd31=np.mean(cd31),
        mean_capillaries_in_slice=np.mean(n_in_slice),
        sd_capillaries_in_slice=np.std(n_in_slice),
        mean_density=np.mean(density), sd_density=np.std(density),
        last_network=last, attempts=attempt + 1, runtime_s=time.time() - t0)
    if verbose:
        print(f"\nDone: {len(cd31)} networks in {out['runtime_s']:.1f} s")
        print(f"Volumetric capillary density = {out['mean_density']:.1f} "
              f"+/- {out['sd_density']:.1f} capillaries/mm^3")
    return out


# =============================================================================
# 5. microCT validation network (paper Sec. 3.2, Fig. 3)
# =============================================================================
# Same branching rules as generate_network, with three differences:
#   * domain: a cylinder matching the wound geometry of Okonkwo et al. 2020
#     [ref 20] (8 mm diameter, 2.7 mm thick) instead of the 500 um cube
#   * stopping rule: a prescribed number of capillary branches (~11,660, the
#     microCT average) instead of matching %CD31+; no virtual slice is needed
#   * branch lengths: the full length distribution of [ref 20], below
# Original script: original/Capillary Network Validation Code.py

VALIDATION_BRANCH_LENGTH_BINS = [(5, 10), (10, 50), (50, 100), (100, 500), (500, 1000)]
VALIDATION_BRANCH_LENGTH_COUNTS = [3218, 5540, 1701, 1264, 46]


def _validation_segment(base_pos):
    """As _random_segment, but with the full [ref 20] length distribution."""
    theta = np.random.uniform(0, 2 * np.pi)
    phi = np.random.uniform(0, np.pi)
    branch_length = _sample_from_histogram(VALIDATION_BRANCH_LENGTH_BINS,
                                           VALIDATION_BRANCH_LENGTH_COUNTS)
    dx = branch_length * np.sin(phi) * np.cos(theta)
    dy = branch_length * np.sin(phi) * np.sin(theta)
    dz = branch_length * np.cos(phi)
    new_pos = (base_pos[0] + dx, base_pos[1] + dy, base_pos[2] + dz)
    new_dir = np.array([dx, dy, dz])
    new_dir /= np.linalg.norm(new_dir)
    return new_pos, new_dir


def generate_validation_network(n_branches=11660, cylinder_radius=4000.0,
                                cylinder_height=2700.0, seed=None):
    """
    Generate one capillary network in a cylindrical wound domain with a
    prescribed number of capillary branches (paper Sec. 3.2).

    Parameters
    ----------
    n_branches      : target number of capillary branches (segments); growth
                      stops once this is reached (the last branch structure
                      may add a few extra)
    cylinder_radius : um (4000 = 8 mm diameter)
    cylinder_height : um (2700 = 2.7 mm thickness)
    seed            : integer for a repeatable run, or None

    Returns
    -------
    dict with
      graph           : networkx Graph (node attribute 'pos')
      n_branches      : number of capillary branches generated
      n_junctions     : nodes connected to 2 or more branches
      total_length_um : summed length of all branches (um)
    """
    if seed is not None:
        np.random.seed(seed)
    R2, H = cylinder_radius ** 2, cylinder_height

    def inside(p):
        return p[0] ** 2 + p[1] ** 2 <= R2 and 0 <= p[2] <= H

    G = nx.Graph()
    cur_branch_num = 0
    node_id = 0

    def grow_two(base_id, base_pos, parent_dir):
        """Two outward children from base node (skips a child after 100 failed tries)."""
        nonlocal node_id, cur_branch_num
        for _ in range(2):
            for attempts in range(100):
                p, d = _validation_segment(base_pos)
                if _same_octant(parent_dir, d) and inside(p):
                    break
            else:
                continue
            G.add_node(node_id, pos=p)
            G.add_edge(base_id, node_id)
            node_id += 1
            cur_branch_num += 1

    def parent_direction(n):
        _, parent = list(G.edges(n))[0]
        d = np.array(G.nodes[n]['pos']) - np.array(G.nodes[parent]['pos'])
        return d / np.linalg.norm(d)

    while cur_branch_num < n_branches:
        branch_order = random_branch_order()

        # Order 1: random start point inside the cylinder, one segment
        while True:
            x = np.random.uniform(-cylinder_radius, cylinder_radius)
            y = np.random.uniform(-cylinder_radius, cylinder_radius)
            if x ** 2 + y ** 2 <= R2:
                break
        start = (x, y, np.random.uniform(0, H))
        G.add_node(node_id, pos=start)
        start_id = node_id
        node_id += 1
        while True:
            end, _ = _validation_segment(start)
            if inside(end):
                break
        G.add_node(node_id, pos=end)
        end_id = node_id
        node_id += 1
        G.add_edge(start_id, end_id)
        cur_branch_num += 1

        # Order 2: two children from the end of the first segment
        if branch_order >= 2:
            d = np.array(end) - np.array(start)
            grow_two(end_id, end, d / np.linalg.norm(d))

        # Order 3: one or both order-2 tips sprout (50%)
        if branch_order >= 3:
            n1, n2 = list(G.nodes())[-2], list(G.nodes())[-1]
            if np.random.rand() < 0.5:
                selected, prev_tip_count = [n1, n2], 4
            else:
                selected, prev_tip_count = [np.random.choice([n1, n2])], 2
            for n in selected:
                grow_two(n, G.nodes[n]['pos'], parent_direction(n))

        # Orders 4 and 5: >=1 tip must sprout, others with 50%
        for order in (4, 5):
            if branch_order < order:
                break
            tips = list(G.nodes())[-prev_tip_count:]
            forced = np.random.choice(tips)
            sprouting = [forced] + [n for n in tips if n != forced and np.random.rand() < 0.5]
            prev_tip_count = len(sprouting)
            for n in sprouting:
                grow_two(n, np.array(G.nodes[n]['pos']), parent_direction(n))

    lengths = [np.linalg.norm(np.array(G.nodes[u]['pos']) - np.array(G.nodes[v]['pos']))
               for u, v in G.edges()]
    n_junctions = sum(1 for n in G.nodes() if G.degree(n) >= 2)
    return dict(graph=G, n_branches=cur_branch_num, n_junctions=n_junctions,
                total_length_um=float(np.sum(lengths)),
                cylinder_radius=cylinder_radius, cylinder_height=cylinder_height)


def plot_validation_network(net, ax=None):
    """3D view of a validation network inside its cylinder outline (Fig. 3A style)."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    G, R, H = net['graph'], net['cylinder_radius'], net['cylinder_height']
    pos = nx.get_node_attributes(G, 'pos')
    if ax is None:
        fig = plt.figure(figsize=(8, 7))
        ax = fig.add_subplot(111, projection='3d')
    ax.add_collection3d(Line3DCollection([[pos[u], pos[v]] for u, v in G.edges()],
                                         colors='red', linewidths=1.5, alpha=0.5))
    xyz = np.array(list(pos.values()))
    ax.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], c='black', s=0.5)
    t = np.linspace(0, 2 * np.pi, 200)
    for z in (0, H):
        ax.plot(R * np.cos(t), R * np.sin(t), np.full_like(t, z), color='black', linewidth=2)
    for a in (0, np.pi):
        ax.plot([R * np.cos(a)] * 2, [R * np.sin(a)] * 2, [0, H], color='black', linewidth=2)
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_zlim(0, H)
    ax.set_box_aspect((2, 2, H / R))
    ax.set_axis_off()
    ax.view_init(elev=25, azim=90)
    return ax


# =============================================================================
# 6. Plotting (paper Fig. 4 style)
# =============================================================================

def plot_virtual_slice(net, ax=None, title=None):
    """Top-down view of the virtual histology slice (capillary walls in red)."""
    import matplotlib.pyplot as plt
    L = net['cube_length']
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6))
    for pts in net['slice_points']:
        ax.scatter(pts[:, 0], pts[:, 1], color='red', s=1)
    ax.set_xlim(0, L); ax.set_ylim(0, L); ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('X (μm)', fontweight='bold'); ax.set_ylabel('Y (μm)', fontweight='bold')
    ax.set_title(title or f"Simulated histology slice\n%CD31+ = {net['sim_cd31']:.3f}%",
                 fontweight='bold')
    for spine in ax.spines.values():
        spine.set_color('blue'); spine.set_linewidth(3)
    return ax


def plot_network_3d(net, ax=None, title=None):
    """3D view of the capillary network with the virtual slice plane in blue."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
    G, L, z = net['graph'], net['cube_length'], net['slice_z']
    pos = nx.get_node_attributes(G, 'pos')
    if ax is None:
        fig = plt.figure(figsize=(7, 7))
        ax = fig.add_subplot(111, projection='3d')
    segs = [[np.array(pos[u]), np.array(pos[v])] for u, v in G.edges()]
    ax.add_collection3d(Line3DCollection(segs, colors='red', linewidths=2, alpha=0.9))
    xyz = np.array([pos[n] for n in G.nodes()])
    ax.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], c='black', s=6)
    ax.add_collection3d(Poly3DCollection([[(0, 0, z), (L, 0, z), (L, L, z), (0, L, z)]],
                                         facecolor='royalblue', edgecolor='none', alpha=0.18))
    ax.plot([0, L, L, 0, 0], [0, 0, L, L, 0], [z] * 5, color='royalblue', linewidth=3)
    ax.set_xlim(0, L); ax.set_ylim(0, L); ax.set_zlim(0, L)
    ax.set_xlabel('X (μm)'); ax.set_ylabel('Y (μm)'); ax.set_zlabel('Z (μm)')
    ax.set_title(title or f"Simulated capillary network\n{net['n_capillaries']} capillaries",
                 fontweight='bold')
    return ax
