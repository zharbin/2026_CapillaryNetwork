# -*- coding: utf-8 -*-
"""
Created on Fri Dec 20 09:20:04 2024

@author: Zach Harbin
"""

import matplotlib
#matplotlib.use('TkAgg')  # Set backend to enable an interactive window
import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from scipy.spatial import distance_matrix


# Parameters for the Capillary Network
num_branches = 11660 # Number of branches



# Generate random nodes within the cube
# cube_length = 250  # Side length of the arbitrary cube
# positions = {}
# for i in range(num_nodes):
#     # Generate a random coordinates between 0 and cube length
#     x = np.random.uniform(0, cube_length)
#     y = np.random.uniform(0, cube_length)
#     z = np.random.uniform(0, cube_length)
#     positions[i] = (x, y, z)
    


# Generate random nodes within the cylinder
cylinder_radius = 4000  # Radius of the cylinder in um
cylinder_height = 2700  # Height of the cylinder in um


def random_branch_length():
    # Define bins and counts
    # For Cube
    # bin_ranges = [(5, 10), (10, 50), (50, 100), (100, 300)]
    # counts = [3218, 5540, 1701, 1310]
    
    # For DePietro Validation
    bin_ranges = [(5, 10), (10, 50), (50, 100), (100, 500), (500, 1000)]
    counts = [3218, 5540, 1701, 1264, 46]
    
    # Step 1: Normalize the counts to create a PDF
    total_counts = sum(counts)
    pdf = [c / total_counts for c in counts]  # Normalized probabilities

    # Choose a bin based on the PDF
    selected_bin_index = np.random.choice(len(bin_ranges), p=pdf)
    selected_bin = bin_ranges[selected_bin_index]
    
    # Generate a random length within the selected bin
    sampled_length = np.random.uniform(selected_bin[0], selected_bin[1])
    return sampled_length

def random_branch_order():
    # Define bins and counts
    bin_ranges = [1, 2, 3, 4, 5]
    counts = [10, 46, 32, 9, 3]
    
    # Step 1: Normalize the counts to create a PDF
    total_counts = sum(counts)
    pdf = [c / total_counts for c in counts]  # Normalized probabilities

    # Choose a bin based on the PDF
    selected_order_index = np.random.choice(len(bin_ranges), p=pdf)
    selected_order = bin_ranges[selected_order_index]
    
    return selected_order

# Initialize the NetworkX graph
G = nx.Graph()

cur_branch_num = 0
node_id = 0  # Unique identifier for each node
loop_num = 0
num_loops = 11660

# Keep track of all nodes to add branches
all_nodes = []

while cur_branch_num < num_loops:
    branch_order = random_branch_order()
    loop_num += 1
    if branch_order >= 1:
        while True:
            # Generate a random x, y within the circular base
            x = np.random.uniform(-cylinder_radius, cylinder_radius)
            y = np.random.uniform(-cylinder_radius, cylinder_radius)
            if x**2 + y**2 <= cylinder_radius**2:  # Check if point is inside the circle
                break
        z = np.random.uniform(0, cylinder_height)  # z-coordinate within the cylinder height
        starting_node_position = (x, y, z)
        
        # Add the starting node to the graph
        G.add_node(node_id, pos=starting_node_position)
        starting_node_id = node_id
        node_id += 1
        
            # Generate a new position
        while True:
            # Random direction in spherical coordinates
            theta = np.random.uniform(0, 2 * np.pi)  # Azimuthal angle
            phi = np.random.uniform(0, np.pi)        # Polar angle
            branch_length = random_branch_length()
    
            # Convert spherical to Cartesian coordinates
            dx = branch_length * np.sin(phi) * np.cos(theta)
            dy = branch_length * np.sin(phi) * np.sin(theta)
            dz = branch_length * np.cos(phi)
    
            # Calculate new position
            new_position = (starting_node_position[0] + dx, starting_node_position[1] + dy, starting_node_position[2] + dz)
    
            # Check if the new position is within the cylinder
            if new_position[0]**2 + new_position[1]**2 <= cylinder_radius**2 and 0 <= new_position[2] <= cylinder_height:
                break  # Exit the loop when a valid position is found
            
        # Add the new node to the graph
        G.add_node(node_id, pos=new_position)
        new_node_id = node_id
        node_id += 1

        # Add an edge between the starting node and the new node
        G.add_edge(starting_node_id, new_node_id)

        # Increment the branch count
        cur_branch_num += 1
        
    if branch_order >= 2:
        # Direction vector of the previous edge
        prev_edge_dir = np.array([
            new_position[0] - starting_node_position[0],
            new_position[1] - starting_node_position[1],
            new_position[2] - starting_node_position[2]
        ])
        prev_edge_dir /= np.linalg.norm(prev_edge_dir)  # Normalize the vector
    
        for _ in range(2):  # Create two new branches
            max_attempts = 100  # Prevent infinite loops
            attempts = 0
            while attempts < max_attempts:
                # Random direction in spherical coordinates
                theta = np.random.uniform(0, 2 * np.pi)  # Azimuthal angle
                phi = np.random.uniform(0, np.pi)        # Polar angle
                branch_length = random_branch_length()
        
                # Convert spherical to Cartesian coordinates
                dx = branch_length * np.sin(phi) * np.cos(theta)
                dy = branch_length * np.sin(phi) * np.sin(theta)
                dz = branch_length * np.cos(phi)
                
                # Calculate the new position
                # Calculate new position
                sec_order_branch_pos = (new_position[0] + dx, new_position[1] + dy, new_position[2] + dz)
        
                new_edge_dir = np.array([
                    sec_order_branch_pos[0] - new_position[0],
                    sec_order_branch_pos[1] - new_position[1],
                    sec_order_branch_pos[2] - new_position[2]
                ])
                new_edge_dir /= np.linalg.norm(new_edge_dir)  # Normalize the vector
                
                
                # Ensure the new direction is on the opposite side of the plane
                if np.sign(prev_edge_dir[0]) == np.sign(new_edge_dir[0]) and np.sign(prev_edge_dir[1]) == np.sign(new_edge_dir[1]) and np.sign(prev_edge_dir[2]) == np.sign(new_edge_dir[2]) and sec_order_branch_pos[0]**2 + sec_order_branch_pos[1]**2 <= cylinder_radius**2 and 0 <= sec_order_branch_pos[2] <= cylinder_height:  # Valid direction (opposite side of the plane)
                    break  # Valid direction found
        
                attempts += 1
        
            if attempts == max_attempts:
                print("Warning: Could not find a valid branch direction")
                continue  # Skip this branch
        
            # Add the new node and edge
            G.add_node(node_id, pos=sec_order_branch_pos)
            G.add_edge(new_node_id, node_id)  # Connect to the previous node
            node_id += 1
            cur_branch_num += 1
                
            
    if branch_order >= 3:
        # Get the last two nodes that were added
        nodes_in_graph = list(G.nodes())
        node1_id = nodes_in_graph[-2]  # Second last node
        node2_id = nodes_in_graph[-1]  # Last node added
    
        # Get the positions of the last two nodes
        node1_pos = G.nodes[node1_id]['pos']
        node2_pos = G.nodes[node2_id]['pos']
        
        # 50% chance to apply branches to both nodes
        apply_to_both = np.random.rand() < 0.5
        if apply_to_both:
            selected_nodes = [(node1_id, node1_pos), (node2_id, node2_pos)]
            third_order_branches = 4
        else:
            # Randomly select one of the two nodes
            selected_nodes = [np.random.choice([node1_id, node2_id])]
            selected_nodes = [(selected_nodes[0], G.nodes[selected_nodes[0]]['pos'])]
            third_order_branches = 2
            # Apply two branches to the selected node(s)
        for base_node_id, base_pos in selected_nodes:
            connected_edges = list(G.edges(base_node_id))
            _, connected_node_id = connected_edges[0]  # Unpack the single edge

            # Calculate the direction of the existing branch
            connected_node_pos = np.array(G.nodes[connected_node_id]['pos'])
            base_node_pos = np.array(base_pos)
        
            # Direction vector for the existing branch
            existing_branch_dir = base_node_pos - connected_node_pos
            existing_branch_dir /= np.linalg.norm(existing_branch_dir)  # Normalize
            
            for _ in range(2):  # Two branches per node
                max_attempts = 100  # Limit attempts to prevent infinite loops
                attempts = 0
                while attempts < max_attempts:
                    # Random direction in spherical coordinates
                    theta = np.random.uniform(0, 2 * np.pi)  # Azimuthal angle
                    phi = np.random.uniform(0, np.pi)        # Polar angle
                    branch_length = random_branch_length()
    
                    # Convert spherical to Cartesian coordinates
                    dx = branch_length * np.sin(phi) * np.cos(theta)
                    dy = branch_length * np.sin(phi) * np.sin(theta)
                    dz = branch_length * np.cos(phi)
    
                    # Calculate the new branch position
                    new_branch_pos = (base_pos[0] + dx, base_pos[1] + dy, base_pos[2] + dz)
                    
                    new_edge_dir = np.array([
                        new_branch_pos[0] - base_pos[0],
                        new_branch_pos[1] - base_pos[1],
                        new_branch_pos[2] - base_pos[2]
                    ])
                    new_edge_dir /= np.linalg.norm(new_edge_dir)  # Normalize the vector
    
                    # Check if the new position is within the cylinder
                    if np.sign(existing_branch_dir[0]) == np.sign(new_edge_dir[0]) and np.sign(existing_branch_dir[1]) == np.sign(new_edge_dir[1]) and np.sign(existing_branch_dir[2]) == np.sign(new_edge_dir[2]) and new_branch_pos[0]**2 + new_branch_pos[1]**2 <= cylinder_radius**2 and 0 <= new_branch_pos[2] <= cylinder_height:
                        break  # Valid direction found
    
                    attempts += 1
            
                if attempts == max_attempts:
                    print("Warning: Could not find a valid branch direction")
                    continue  # Skip this branch
    
                G.add_node(node_id, pos=new_branch_pos)
                G.add_edge(base_node_id, node_id)  # Connect to the current base node
                node_id += 1
                cur_branch_num += 1

    if branch_order >= 4:
        # Get the nodes created during branch order 3
        nodes_in_graph = list(G.nodes())
        third_order_start = -third_order_branches
        third_order_nodes = nodes_in_graph[third_order_start:]  # Last added nodes
        
        # Ensure at least one node sprouts two branches
        node_with_two_branches = np.random.choice(third_order_nodes)
        sprouting_nodes_4th = [node_with_two_branches]
        for node in third_order_nodes:
            if node != node_with_two_branches and np.random.rand() < 0.5:
                sprouting_nodes_4th.append(node)
                
        num_4th_sprouting_nodes = len(sprouting_nodes_4th)
        # Apply branches
        for base_node_id in sprouting_nodes_4th:
            base_pos = np.array(G.nodes[base_node_id]['pos'])
            
            # Find the connected edge and calculate the existing branch direction
            connected_edges = list(G.edges(base_node_id))
            _, connected_node_id = connected_edges[0]  # Assumes one edge for branch orders
            connected_node_pos = np.array(G.nodes[connected_node_id]['pos'])
            
            # Direction vector for the existing branch
            existing_branch_dir = base_pos - connected_node_pos
            existing_branch_dir /= np.linalg.norm(existing_branch_dir)  # Normalize
            # Add new branches
            for _ in range(2):  # Two branches per sprouting node
                max_attempts = 100
                attempts = 0
                while attempts < max_attempts:
                    # Random direction in spherical coordinates
                    theta = np.random.uniform(0, 2 * np.pi)  # Azimuthal angle
                    phi = np.random.uniform(0, np.pi)        # Polar angle
                    branch_length = random_branch_length()
                    
                    # Convert spherical to Cartesian coordinates
                    dx = branch_length * np.sin(phi) * np.cos(theta)
                    dy = branch_length * np.sin(phi) * np.sin(theta)
                    dz = branch_length * np.cos(phi)
                    
                    # Calculate the new branch position
                    new_branch_pos = (base_pos[0] + dx, base_pos[1] + dy, base_pos[2] + dz)
                    new_edge_dir = np.array([
                        new_branch_pos[0] - base_pos[0],
                        new_branch_pos[1] - base_pos[1],
                        new_branch_pos[2] - base_pos[2]
                    ])
                    new_edge_dir /= np.linalg.norm(new_edge_dir)  # Normalize
                    
                    # Check if the new position is valid
                    if (np.sign(existing_branch_dir[0]) == np.sign(new_edge_dir[0]) and np.sign(existing_branch_dir[1]) == np.sign(new_edge_dir[1]) and np.sign(existing_branch_dir[2]) == np.sign(new_edge_dir[2]) and new_branch_pos[0]**2 + new_branch_pos[1]**2 <= cylinder_radius**2 and 0 <= new_branch_pos[2] <= cylinder_height):
                        # Add the new node and edge
                        break  # Valid direction found
                    
                    attempts += 1
                
                if attempts == max_attempts:
                    print(f"Warning: Could not find a valid branch direction for node {base_node_id}")
                    continue  # Skip this branch
                
                G.add_node(node_id, pos=new_branch_pos)
                G.add_edge(base_node_id, node_id)  # Connect to the current base node
                node_id += 1
                cur_branch_num += 1

    if branch_order >= 5:
        # Get the nodes created during branch order 4
        nodes_in_graph = list(G.nodes())
        fourth_order_start = -num_4th_sprouting_nodes
        fourth_order_nodes = nodes_in_graph[fourth_order_start:]  # Last added nodes
        
        # Ensure at least one node sprouts two branches
        node_with_two_branches = np.random.choice(fourth_order_nodes)
        sprouting_nodes_5th = [node_with_two_branches]
        for node in fourth_order_nodes:
            if node != node_with_two_branches and np.random.rand() < 0.5:
                sprouting_nodes_5th.append(node)
        
        num_sprouting_nodes = len(sprouting_nodes_5th)
        # Apply branches
        for base_node_id in sprouting_nodes_5th:
            base_pos = np.array(G.nodes[base_node_id]['pos'])
            
            # Find the connected edge and calculate the existing branch direction
            connected_edges = list(G.edges(base_node_id))
            _, connected_node_id = connected_edges[0]  # Assumes one edge for branch orders
            connected_node_pos = np.array(G.nodes[connected_node_id]['pos'])
            
            # Direction vector for the existing branch
            existing_branch_dir = base_pos - connected_node_pos
            existing_branch_dir /= np.linalg.norm(existing_branch_dir)  # Normalize
            # Add new branches
            for _ in range(2):  # Two branches per sprouting node
                max_attempts = 100
                attempts = 0
                while attempts < max_attempts:
                    # Random direction in spherical coordinates
                    theta = np.random.uniform(0, 2 * np.pi)  # Azimuthal angle
                    phi = np.random.uniform(0, np.pi)        # Polar angle
                    branch_length = random_branch_length()
                    
                    # Convert spherical to Cartesian coordinates
                    dx = branch_length * np.sin(phi) * np.cos(theta)
                    dy = branch_length * np.sin(phi) * np.sin(theta)
                    dz = branch_length * np.cos(phi)
                    
                    # Calculate the new branch position
                    new_branch_pos = (base_pos[0] + dx, base_pos[1] + dy, base_pos[2] + dz)
                    new_edge_dir = np.array([
                        new_branch_pos[0] - base_pos[0],
                        new_branch_pos[1] - base_pos[1],
                        new_branch_pos[2] - base_pos[2]
                    ])
                    new_edge_dir /= np.linalg.norm(new_edge_dir)  # Normalize
                    
                    # Check if the new position is valid
                    if (np.sign(existing_branch_dir[0]) == np.sign(new_edge_dir[0]) and np.sign(existing_branch_dir[1]) == np.sign(new_edge_dir[1]) and np.sign(existing_branch_dir[2]) == np.sign(new_edge_dir[2]) and new_branch_pos[0]**2 + new_branch_pos[1]**2 <= cylinder_radius**2 and 0 <= new_branch_pos[2] <= cylinder_height):
                        # Add the new node and edge
                        break  # Valid direction found
                    
                    attempts += 1
                
                if attempts == max_attempts:
                    print(f"Warning: Could not find a valid branch direction for node {base_node_id}")
                    continue  # Skip this branch
                
                G.add_node(node_id, pos=new_branch_pos)
                G.add_edge(base_node_id, node_id)  # Connect to the current base node
                node_id += 1
                cur_branch_num += 1
            
            


# Loop through each edge in the graph
branch_lengths = []
for u, v in G.edges():
    # Get the positions of the nodes connected by this edge
    pos_u = np.array(G.nodes[u]['pos'])
    pos_v = np.array(G.nodes[v]['pos'])
    
    # Calculate the Euclidean distance between the two node positions
    distance = np.linalg.norm(pos_v - pos_u)
    
    # Store the distance (length) of the edge
    branch_lengths.append(distance)

sum_branch_lengths = sum(branch_lengths)
# Define bins for the specified ranges
bins = [5, 10, 50, 100, 300]

# Count the branches in each bin range
hist_counts, bin_edges = np.histogram(branch_lengths, bins=bins)


# # Plotting as a bar chart
# plt.figure(figsize=(8, 6))
# plt.bar([f'{bin_edges[i]}-{bin_edges[i+1]}' for i in range(len(bin_edges)-1)], hist_counts, color='blue', edgecolor='black', alpha=0.7)

# # Set title and labels
# plt.title('Distribution of Branch Lengths', fontsize=16)
# plt.xlabel('Branch Length (um)', fontsize=16)
# plt.ylabel('Branch Number', fontsize=16)

# # Adjust tick label font size
# plt.xticks(fontsize=16)  # X-axis tick font size
# plt.yticks(fontsize=16)  # Y-axis tick font size

# Initialize a counter for nodes with 2 or more branches
num_junctions = 0

# Iterate through each node in the graph
for node in G.nodes():
    # Get the number of edges connected to the node
    num_edges = len(list(G.edges(node)))
    
    # If the node has 2 or more edges (branches), increment the counter
    if num_edges >= 2:
        num_junctions += 1

num_single_nodes = len(nodes_in_graph) - num_junctions

slice_rel_volumes = []
branches_slice_vec = []
slice_locations = np.array([250,500,750,1000,1250,1500,1750,2000,2250,2500])
for i in range(len(slice_locations)):
    # Defining the slice
    z_slice = slice_locations[i] #1000  # Center of the slice with respect to the z-axis
    thickness = 10  # Thickness of the slice (From Histology)
    z_min = z_slice - thickness / 2
    z_max = z_slice + thickness / 2
    
    # Count branches in the slice and calculate their lengths within the slice
    branches_in_slice = 0
    total_length_within_slice = 0
    
    for u, v in G.edges:
        pos_u = np.array(G.nodes[u]['pos'])
        pos_v = np.array(G.nodes[v]['pos'])
        z_u = pos_u[2]
        z_v = pos_v[2]
        
        # Check if the branch intersects the slice
        if (z_min <= z_u <= z_max) or (z_min <= z_v <= z_max) or (z_u < z_min and z_v > z_max) or (z_v < z_min and z_u > z_max):
            branches_in_slice += 1
        
            # Calculate the intersection points (entry and exit)
            if z_u < z_min:  # Interpolate at z_min
                t_entry = (z_min - z_u) / (z_v - z_u)
                entry_point = pos_u + t_entry * (pos_v - pos_u)
            elif z_u > z_max:  # Interpolate at z_max
                t_entry = (z_max - z_u) / (z_v - z_u)
                entry_point = pos_u + t_entry * (pos_v - pos_u)
            else:
                entry_point = pos_u
    
            if z_v < z_min:  # Interpolate at z_min
                t_exit = (z_min - z_u) / (z_v - z_u)
                exit_point = pos_u + t_exit * (pos_v - pos_u)
            elif z_v > z_max:  # Interpolate at z_max
                t_exit = (z_max - z_u) / (z_v - z_u)
                exit_point = pos_u + t_exit * (pos_v - pos_u)
            else:
                exit_point = pos_v
            
            # Calculate the length of the branch within the slice
            length_within_slice = np.linalg.norm(exit_point - entry_point)
            
            total_length_within_slice += length_within_slice
    
    # cap_volume_slice = total_length_within_slice*np.pi*(4**2 - 3.75**2) 
    cap_volume_slice = total_length_within_slice*584.92
    rel_slice_vol = (cap_volume_slice/(thickness*np.pi*cylinder_radius**2))*100
    slice_rel_volumes.append(rel_slice_vol)
    branches_slice_vec.append(branches_in_slice)

slice_rel_volumes_avg = np.average(slice_rel_volumes)
slice_rel_volumes_std = np.std(slice_rel_volumes)
branches_slice_avg = np.average(branches_slice_vec)
branches_slice_std = np.std(branches_slice_vec)


# slice_rel_volumes = []
# # Define the center of the slice block and its dimensions
# slice_center = np.array([0, 0, 1000])  # Center of the slice (x, y, z)
# slice_dimensions = np.array([650, 480, 10])  # Dimensions of the slice (x, y, z)

# # Get the min and max coordinates of the slice
# x_min, y_min, z_min = slice_center - slice_dimensions / 2
# x_max, y_max, z_max = slice_center + slice_dimensions / 2

# # For each slice location, define the bounding box for the block
# branches_in_slice = 0
# total_length_within_slice = 0

# for u, v in G.edges:
#     pos_u = np.array(G.nodes[u]['pos'])
#     pos_v = np.array(G.nodes[v]['pos'])
    
#     # Check if either of the branch endpoints is within the slice's bounding box
#     if (x_min <= pos_u[0] <= x_max and y_min <= pos_u[1] <= y_max and z_min <= pos_u[2] <= z_max) or \
#        (x_min <= pos_v[0] <= x_max and y_min <= pos_v[1] <= y_max and z_min <= pos_v[2] <= z_max) or \
#        (pos_u[0] < x_min and pos_v[0] > x_max and pos_u[1] < y_min and pos_v[1] > y_max and pos_u[2] < z_min and pos_v[2] > z_max):
#         branches_in_slice += 1

#         # Calculate the portion of the branch inside the slice
#         # Interpolation for entry and exit points of the branch within the slice
#         t_entry = np.clip((x_min - pos_u[0]) / (pos_v[0] - pos_u[0]), 0, 1)
#         t_exit = np.clip((x_max - pos_u[0]) / (pos_v[0] - pos_u[0]), 0, 1)
#         entry_point = pos_u + t_entry * (pos_v - pos_u)
#         exit_point = pos_u + t_exit * (pos_v - pos_u)
        
#         # Calculate the length of the branch within the slice
#         length_within_slice = np.linalg.norm(exit_point - entry_point)
#         total_length_within_slice += length_within_slice

# # Calculate the capillary volume for the slice
# cap_volume_slice = total_length_within_slice * np.pi * (4**2 - 3.75**2)  # Assuming radius values
# rel_slice_vol = (cap_volume_slice / (650*480*10)) * 100


        
       
# Simplified 3D visualization
fig = plt.figure(figsize=(10, 10))
ax = fig.add_subplot(111, projection='3d')

# Get positions from the graph
positions = nx.get_node_attributes(G, 'pos')

# Loop through edges to plot them
for edge in G.edges():
    start, end = edge
    start_pos = positions[start]
    end_pos = positions[end]
    ax.plot([start_pos[0], end_pos[0]], 
            [start_pos[1], end_pos[1]], 
            [start_pos[2], end_pos[2]], 
            c='red')

# Loop through nodes to plot them
x, y, z = zip(*positions.values())  # Extract all x, y, z coordinates
ax.scatter(x, y, z, c='black')

# Axis labels and titles
ax.set_title("Generated Capillary Network", fontsize=14)
ax.set_xlabel("X (μm)")
ax.set_ylabel("Y (μm)")
ax.set_zlabel("Z (μm)")

# Show the interactive plot
plt.show(block=True)










import matplotlib.patheffects as pe
from mpl_toolkits.mplot3d.art3d import Line3DCollection

# ===============================
# 3D Plot: capillary network + cylinder wireframe
# ===============================
fig = plt.figure(figsize=(8, 7))
ax = fig.add_subplot(111, projection='3d')
ax.set_anchor('W')
ax.set_position([0.0, 0.05, 0.80, 0.9])

# Get positions from graph
positions = nx.get_node_attributes(G, 'pos')

# Convert edges into 3D line segments
segments = [
    [positions[start], positions[end]]
    for start, end in G.edges()
]

# Plot capillary branches
line_collection = Line3DCollection(
    segments,
    colors='red',
    linewidths=3,
    alpha=0.5
)
ax.add_collection3d(line_collection)

# Plot nodes/junctions
xyz = np.array([positions[n] for n in G.nodes()])
ax.scatter(
    xyz[:, 0],
    xyz[:, 1],
    xyz[:, 2],
    c='black',
    s=1,
    depthshade=True
)

# ===============================
# Cylinder wireframe
# ===============================
theta = np.linspace(0, 2*np.pi, 200)

x_cyl = cylinder_radius * np.cos(theta)
y_cyl = cylinder_radius * np.sin(theta)

# Bottom and top circular outlines
ax.plot(
    x_cyl, y_cyl, np.zeros_like(theta),
    color='black',
    linewidth=3
)

ax.plot(
    x_cyl, y_cyl, np.ones_like(theta) * cylinder_height,
    color='black',
    linewidth=3
)

# Vertical cylinder outline lines
for angle in np.linspace(0, 2*np.pi, 2, endpoint=False):
    x_line = cylinder_radius * np.cos(angle)
    y_line = cylinder_radius * np.sin(angle)

    ax.plot(
        [x_line, x_line],
        [y_line, y_line],
        [0, cylinder_height],
        color='black',
        linewidth=3
    )

# ===============================
# Axis limits
# ===============================
ax.set_xlim(-cylinder_radius, cylinder_radius)
ax.set_ylim(-cylinder_radius, cylinder_radius)
ax.set_zlim(0, cylinder_height)

# ===============================
# REMOVE AXES / TITLE
# ===============================
ax.set_xticks([])
ax.set_yticks([])
ax.set_zticks([])

ax.set_xlabel('')
ax.set_ylabel('')
ax.set_zlabel('')

# Fully remove axis box, panes, and ticks
ax.set_axis_off()

# ===============================
# Equal proportions
# ===============================
try:
    ax.set_box_aspect((2, 2, cylinder_height / cylinder_radius))
except:
    pass

# Tight layout for clean look
plt.subplots_adjust(left=0, right=1, top=1, bottom=0)
ax.view_init(elev=25, azim= 90)
#ax.view_init(elev=90, azim= 90)
fig.savefig("Dep_network.png", dpi=600, bbox_inches="tight", pad_inches=0.3)

