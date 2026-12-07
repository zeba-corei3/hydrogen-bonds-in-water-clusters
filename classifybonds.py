import math
import re
from collections import defaultdict

#--------------------------------------------------------------------------------------------------

def calculate_bond_statistics(covalent_distances, hbond_distances, hbond_angles, fmt_range):
    """
    Computes averages, counts, and ranges for covalent distances, 
    short/long hydrogen bonds, and angles.
    """
    avg_covalent_dist = sum(covalent_distances) / len(covalent_distances) if covalent_distances else 0.0
    avg_hbond_dist = sum(hbond_distances) / len(hbond_distances) if hbond_distances else 0.0
    avg_hbond_angle = sum(hbond_angles) / len(hbond_angles) if hbond_angles else 0.0

    short_hbd = [d for d in hbond_distances if d <= avg_hbond_dist]
    long_hbd = [d for d in hbond_distances if d > avg_hbond_dist]
    short_hbd_range = fmt_range(short_hbd, "Å", 4)
    long_hbd_range = fmt_range(long_hbd, "Å", 4)

    short_angles = [a for a in hbond_angles if a <= avg_hbond_angle]
    long_angles = [a for a in hbond_angles if a > avg_hbond_angle]
    short_angle_range = fmt_range(short_angles, "°", 2)
    long_angle_range = fmt_range(long_angles, "°", 2)

    stat = {
        'cov_bonds': covalent_distances,
        'h_bonds': hbond_distances,
        'hbond_angles': hbond_angles,
        'avg_covalent_dist': avg_covalent_dist,
        'avg_hbond_dist': avg_hbond_dist,
        'avg_hbond_angle': avg_hbond_angle,
        'short_hbd': short_hbd,
        'long_hbd': long_hbd,
        'short_hbd_range': short_hbd_range,
        'long_hbd_range': long_hbd_range,
        'short_angle_range': short_angle_range,
        'long_angle_range': long_angle_range
    }
    return stat

#--------------------------------------------------------------------------------------------------

def save_cluster_xyz_files(cluster_data, output_dir="water_xyz_files"):
    """
    Takes the parsed cluster dictionary and writes individual .xyz files 
    for each water cluster using your specified file-writing format.
    """
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    for cluster_name, data in cluster_data.items():
        # Flatten and combine all atoms (O, H1, H2) into a single list format: [symbol, x, y, z]
        atoms = []
        for i in range(len(data['O'])):
            atoms.append(['O', data['O'][i][0], data['O'][i][1], data['O'][i][2]])
            atoms.append(['H', data['H1'][i][0], data['H1'][i][1], data['H1'][i][2]])
            atoms.append(['H', data['H2'][i][0], data['H2'][i][1], data['H2'][i][2]])
            
        # Format filename and write using your requested layout
        safe_name = cluster_name.replace(':', '_')
        filename = os.path.join(output_dir, f"{safe_name}.xyz")
        
        with open(filename, 'w') as f:
            f.write(f"{len(atoms)}\n")
            f.write(f"{cluster_name} cluster coordinates from ESI\n")
            for atom in atoms:
                f.write(f"{atom[0]:<2} {atom[1]:12.6f} {atom[2]:12.6f} {atom[3]:12.6f}\n")
        
        # print(f"Saved {filename} ({len(atoms)} atoms)")

# save_cluster_xyz_files(clusters_data, output_dir="xyz_output")

#--------------------------------------------------------------------------------------------------

def parse_cluster_atoms(filename, pattern_a_regex):
    """
    Parses the file to extract Oxygen, H1, H2 coordinates using a flag-based approach,
    and extracts the stabilizing energy for each cluster.
    """
    pattern_a = re.compile(pattern_a_regex)
    
    with open(filename, 'r', encoding='utf-8') as f:
        lines = [line.strip() for line in f if line.strip()]

    cluster_data = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        
        if pattern_a.match(line):
            cluster_name = line
            
            stabilizing_energy = ""
            # Check the next line for stabilizing energy (e.g., E(MP2/aTZ) = ... )
            if i + 1 < len(lines) and "E(" in lines[i + 1]:
                stabilizing_energy = lines[i + 1]
            
            O = []
            H1 = []
            H2 = []
            
            # Find coordinate line (skipping cluster name and energy line if present)
            coord_line_index = i + 2 if i + 1 < len(lines) and "E(" in lines[i + 1] else i + 1
            if coord_line_index < len(lines):
                coord_words = lines[coord_line_index].split()
            else:
                coord_words = []
            
            flag = 0
            j = 0
            while j < len(coord_words):
                word = coord_words[j]
                
                if word == 'O':
                    if j + 3 < len(coord_words):
                        try:
                            coords = [float(x) for x in coord_words[j+1 : j+4]]
                            O.append(coords)
                            flag = 0
                            j += 3
                        except ValueError:
                            pass # Skip if tokens are non-numeric strings
                elif word == 'H' and flag == 0:
                    if j + 3 < len(coord_words):
                        try:
                            coords = [float(x) for x in coord_words[j+1 : j+4]]
                            H1.append(coords)
                            flag += 1
                            j += 3
                        except ValueError:
                            pass
                elif word == 'H' and flag == 1:
                    if j + 3 < len(coord_words):
                        try:
                            coords = [float(x) for x in coord_words[j+1 : j+4]]
                            H2.append(coords)
                            flag = 0
                            j += 3
                        except ValueError:
                            pass
                j += 1
                
            cluster_data[cluster_name] = {
                "stabilizing_energy": stabilizing_energy,
                "O": O,
                "H1": H1,
                "H2": H2
            }
        i += 1

    return cluster_data

#--------------------------------------------------------------------------------------------------

def euclidean_distance(p1, p2):
    """euclidean distance (P1, P2) = √((x1-x2)^2 + (y1-y2)^2 + (z1-z2)^2) """
    
    return math.sqrt((p1[0] - p2[0])**2 + (p1[1] - p2[1])**2 + (p1[2] - p2[2])**2)

#--------------------------------------------------------------------------------------------------

def calculate_angle_degrees(p1, vertex, p2):
    """Calculates angle formed by p1 -> vertex -> p2 in degrees."""
    # Vectors: v1 = p1 - vertex, v2 = p2 - vertex
    v1 = [p1[0] - vertex[0], p1[1] - vertex[1], p1[2] - vertex[2]]
    v2 = [p2[0] - vertex[0], p2[1] - vertex[1], p2[2] - vertex[2]]
    
    dot_product = sum(a * b for a, b in zip(v1, v2))
    mag1 = math.sqrt(sum(a**2 for a in v1))
    mag2 = math.sqrt(sum(a**2 for a in v2))
    
    if mag1 == 0 or mag2 == 0:
        return 0.0
    
    cos_theta = dot_product / (mag1 * mag2)
    cos_theta = max(-1.0, min(1.0, cos_theta))  # Clamp for safety
    return math.degrees(math.acos(cos_theta))

#--------------------------------------------------------------------------------------------------

def find_lowest_energy_clusters(filename):
    """
    Parses the file, groups clusters by water count (e.g., W10, W11),
    and finds the cluster with the lowest (most negative) stabilization energy for each group.
    """
    with open(filename, 'r', encoding='utf-8') as f:
        text = f.read()

    # Regex to match cluster name and its MP2 energy value
    pattern = re.compile(r'(W(\d+):\d+)\s*\n\s*E\(MP2/aTZ\)\s*=\s*([-\d\.]+)\s*a\.u\.')
    matches = pattern.findall(text)

    # Group by number of molecules
    water_groups = defaultdict(list)
    for full_name, n_str, energy_str in matches:
        n_waters = int(n_str)
        energy = float(energy_str)
        water_groups[n_waters].append((full_name, energy))

    lowest_energy_results = {}

    with open("/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/energy_comparison.txt", "w") as f:
        f.write("=" * 60+"\n")
        f.write(" LOWEST STABILIZATION ENERGY PER WATER CLUSTER SIZE")
        # f.write("=" * 60)
        
        for n_waters in sorted(water_groups.keys()):
            clusters = water_groups[n_waters]
            # Find the cluster with the minimum energy value (most negative)
            best_cluster, lowest_energy = min(clusters, key=lambda x: x[1])
            
            lowest_energy_results[n_waters] = {
                "cluster_name": best_cluster,
                "energy": lowest_energy
            }
            
            f.write(f"Water Count (W{n_waters}):\n")
            f.write(f"  Most Stable Isomer : {best_cluster}\n")
            f.write(f"  Stabilizing Energy : {lowest_energy:.6f} a.u.\n")
            f.write("-" * 60+"\n")

    return lowest_energy_results

#--------------------------------------------------------------------------------------------------

def addEdge(matrix, u, v, weight):
    """Sets the symmetric weights for an undirected graph edge."""
    matrix[u][v] = weight
    matrix[v][u] = weight

#--------------------------------------------------------------------------------------------------

def analyze_bonds_with_adjacency_matrix(cluster_data, detailed_output_filename, concise_summary):
    """
    Computes covalent and intermolecular hydrogen bonds, builds an adjacency matrix 
    (weight 1 for covalent, 2 for hydrogen bonds), calculates ranges, logs to files,
    and returns a dictionary of adjacency matrices for all clusters.
    """
    fmt_range = lambda lst, unit, dec: f"{min(lst):.{dec}f} - {max(lst):.{dec}f} {unit}" if lst else "N/A"
    
    # Dictionary to store adjacency matrices for return to main()
    adjacency_matrices = {}
    cluster_summary_cache = {}
    stats = {}
    
    with open(concise_summary, "w", encoding="utf-8") as cf, \
         open(detailed_output_filename, "w", encoding="utf-8") as f:

        for cluster_name, data in cluster_data.items():
            # Ensure we only loop up to the available atoms to prevent IndexError
            num_waters = min(len(data['O']), len(data['H1']), len(data['H2']))
            total_vertices = num_waters * 3  # (1 Oxygen + 2 Hydrogens per water molecule)
            
            # --- 1. INITIALIZE ADJACENCY MATRIX ---
            adj_matrix = [[0] * total_vertices for _ in range(total_vertices)]
            
            covalent_distances = []
            hbond_distances = []
            hbond_angles = []
            cluster_bond_logs = []
            all_coords_formatted = []
            
            # Format coordinates safely
            atom_number=0
            for i in range(num_waters):
                xo, yo, zo = data['O'][i]
                xh1, yh1, zh1 = data['H1'][i]
                xh2, yh2, zh2 = data['H2'][i]
                all_coords_formatted.extend([
                    f"{atom_number:<3d}  O  {xo:12.6f} {yo:12.6f} {zo:12.6f}",
                    f"{atom_number + 1:<3d}  H  {xh1:12.6f} {yh1:12.6f} {zh1:12.6f}",
                    f"{atom_number + 2:<3d}  H  {xh2:12.6f} {yh2:12.6f} {zh2:12.6f}"
                ])
                atom_number+=3
            
            # --- 2. COVALENT BOND ANALYSIS & GRAPH BUILDING ---
            covalent_count = 0
            for i in range(num_waters):
                o_idx = 3 * i
                h1_idx = 3 * i + 1
                h2_idx = 3 * i + 2
                
                o_coord = data['O'][i]
                h1_coord = data['H1'][i]
                h2_coord = data['H2'][i]
                
                # Check O - H1 covalent bond
                d_oh1 = euclidean_distance(o_coord, h1_coord)
                if 0.950 <= d_oh1 <= 1.005:
                    covalent_count += 1
                    covalent_distances.append(d_oh1)
                    addEdge(adj_matrix, o_idx, h1_idx, 1)
                    cluster_bond_logs.append(f"  [Covalent] Water {i}: O - H1 | Distance: {d_oh1:.4f} Å")
                
                # Check O - H2 covalent bond
                d_oh2 = euclidean_distance(o_coord, h2_coord)
                if 0.950 <= d_oh2 <= 1.005:
                    covalent_count += 1
                    covalent_distances.append(d_oh2)
                    addEdge(adj_matrix, o_idx, h2_idx, 1)
                    cluster_bond_logs.append(f"  [Covalent] Water {i}: O - H2 | Distance: {d_oh2:.4f} Å")

            # --- 3. HYDROGEN BOND ANALYSIS & GRAPH BUILDING ---
            all_hydrogens = []
            for m in range(num_waters):
                all_hydrogens.append((m, 'H1', 3 * m + 1, data['H1'][m]))
                all_hydrogens.append((m, 'H2', 3 * m + 2, data['H2'][m]))
                
            all_oxygens = [(n, 3 * n, data['O'][n]) for n in range(num_waters)]

            for donor_m, h_type, h_vertex_idx, h_coord in all_hydrogens:
                for acceptor_n, o_vertex_idx, o_coord in all_oxygens:
                    if donor_m == acceptor_n:
                        continue  # Skip intramolecular pairs
                    
                    d_ho = euclidean_distance(h_coord, o_coord)
                    if 1.50 <= d_ho <= 1.95:
                        parent_o_coord = data['O'][donor_m]
                        angle = calculate_angle_degrees(parent_o_coord, h_coord, o_coord)
                        
                        if 160.0 <= angle <= 180.0:
                            hbond_distances.append(d_ho)
                            hbond_angles.append(angle)
                            
                            # Add edge using helper function (weight = 2 for hydrogen bond)
                            addEdge(adj_matrix, h_vertex_idx, o_vertex_idx, -1)
                            
                            cluster_bond_logs.append(
                                f"  [H-Bond]   Water {donor_m}({h_type}) ... Water {acceptor_n}(O) "
                                f"| Dist: {d_ho:.4f} Å | Angle: {angle:.2f}°"
                            )

            hbond_count = len(hbond_distances)

            # Store the adjacency matrix in the return dictionary
            adjacency_matrices[cluster_name] = adj_matrix

            stat = calculate_bond_statistics(covalent_distances, hbond_distances, hbond_angles, fmt_range)

            stats[cluster_name] = stat
            
            avg_covalent_dist = stat['avg_covalent_dist']
            avg_hbond_dist = stat['avg_hbond_dist']
            avg_hbond_angle = stat['avg_hbond_angle']
            short_hbd = stat['short_hbd']
            long_hbd = stat['long_hbd']
            short_hbd_range = stat['short_hbd_range']
            long_hbd_range = stat['long_hbd_range']
            short_angle_range = stat['short_angle_range']
            long_angle_range = stat['long_angle_range']

            cluster_summary_cache[cluster_name] = {
                'stabilizing_energy': data['stabilizing_energy'],
                'short_hbd_count': len(short_hbd),
                'long_hbd_count': len(long_hbd),
                'total_hbond_count': len(hbond_distances)
            }
            # plot_cluster_energy_correlations(cluster_summary_cache)
            matrix_str_lines = []
            for row in adj_matrix:
                # f"{val:3d}" allocates a fixed 3-character slot for every number (handles spaces, digits, and minus signs)
                formatted_row = " ".join(f"{val:3d}" for val in row)
                matrix_str_lines.append(" " + formatted_row)
            
            matrix_formatted = "\n".join(matrix_str_lines)

            # --- 5. WRITE RESULTS TO FILES ---
            # Detailed Output
            f.write("=" * 75 + "\n")
            f.write(f"Cluster Name          : {cluster_name}\n")
            f.write(f"Stabilizing Energy    : {data['stabilizing_energy']}\n")
            f.write(f"Total Water Molecules : {num_waters}\n")
            f.write(f"Total Covalent Bonds  : {covalent_count} (Expected: {2*num_waters})\n")
            f.write(f"Total Hydrogen Bonds  : {hbond_count}\n")
            f.write("-" * 75 + "\n")
            f.write("Coordinates:\n")
            f.write("\n".join(all_coords_formatted) + "\n")
            f.write("-" * 75 + "\n")
            f.write(f"  Avg Covalent Bond Length   : {avg_covalent_dist:.4f} Å\n")
            f.write(f"  Avg H-Bond Length          : {avg_hbond_dist:.4f} Å\n")
            f.write(f"    - Short H-Bond Range (<= avg): {short_hbd_range} (Count: {len(short_hbd)})\n")
            f.write(f"    - Long H-Bond Range (> avg)  : {long_hbd_range} (Count: {len(long_hbd)})\n")
            f.write(f"  Avg H-Bond Angle           : {avg_hbond_angle:.2f}°\n")
            f.write(f"    - Lower-Range Angles (<= avg): {short_angle_range}\n")
            f.write(f"    - Higher-Range Angles (> avg): {long_angle_range}\n")
            # f.write("-" * 75 + "\n")
            # f.write(f"Adjacency Matrix ({total_vertices} x {total_vertices}):\n")
            # f.write(matrix_formatted + "\n")
            f.write("-" * 75 + "\n")
            f.write("Detailed Bond Records:\n")
            if cluster_bond_logs:
                f.write("\n".join(cluster_bond_logs) + "\n")
            else:
                f.write("  No valid covalent or hydrogen bonds found matching criteria.\n")
            f.write("=" * 75 + "\n\n")

            # Concise Summary Output
            cf.write("=" * 75 + "\n")
            cf.write(f"Cluster Name          : {cluster_name}\n")
            cf.write(f"Stabilizing Energy    : {data['stabilizing_energy']}\n")
            cf.write(f"Total Water Molecules : {num_waters}\n")
            cf.write(f"Total Covalent Bonds  : {covalent_count} (Expected: {2*num_waters})\n")
            cf.write(f"Total Hydrogen Bonds  : {hbond_count}\n")
            cf.write("-" * 75 + "\n")
            cf.write(f"  Avg Covalent Bond Length   : {avg_covalent_dist:.4f} Å\n")
            cf.write(f"  Avg H-Bond Length          : {avg_hbond_dist:.4f} Å\n")
            cf.write(f"    - Short H-Bond Range (<= avg): {short_hbd_range} (Count: {len(short_hbd)})\n")
            cf.write(f"    - Long H-Bond Range (> avg)  : {long_hbd_range} (Count: {len(long_hbd)})\n")
            cf.write(f"  Avg H-Bond Angle           : {avg_hbond_angle:.2f}°\n")
            cf.write(f"    - Lower-Range Angles (<= avg): {short_angle_range}\n")
            cf.write(f"    - Higher-Range Angles (> avg): {long_angle_range}\n")
            cf.write("-" * 75 + "\n\n")

    print(f"Analysis complete! Detailed file: {detailed_output_filename}, Concise file: {concise_summary}")
    info = {'stats': stats, 'adj': adjacency_matrices}
    return info

#--------------------------------------------------------------------------------------------------

def dfs_find_cycles(v, adj, visited, parent, path, all_cycles):
    """
    Recursive DFS to find and record all cycles in a graph represented by an adjacency list.
    """
    visited[v] = True
    path.append(v)
    
    for neighbor, weight in adj.get(v, []):
        if not visited[neighbor]:
            if dfs_find_cycles(neighbor, adj, visited, v, path, all_cycles):
                return True
        elif neighbor != parent:
            # Cycle detected. Extract the cycle subsequence from the path
            try: 
                cycle_start_idx = path.index(neighbor)
                cycle = path[cycle_start_idx:] + [neighbor]
                
                # Normalize cycle to avoid printing duplicate rotations/reverses if desired,
                # or store directly. Here we store unique cycle paths.
                if cycle not in all_cycles and list(reversed(cycle)) not in all_cycles:
                    all_cycles.append(cycle)
            except ValueError:
                pass
                
    path.pop()
    visited[v] = False  # Backtrack to allow finding overlapping cycles
    return False

#--------------------------------------------------------------------------------------------------

def print_all_cycles(adj):
    """
    Driver function to initiate DFS across all components/nodes and print formatted cycles.
    """
    V = max(adj.keys()) + 1 if adj else 0
    visited = [False] * V
    all_cycles = []
    
    for u in adj:
        if not visited[u]:
            dfs_find_cycles(u, adj, visited, -1, [], all_cycles)
            
    # print("=" * 65)
    # print(f" DETECTED CYCLES IN WATER CLUSTER GRAPH (Total: {len(all_cycles)})")
    # print("=" * 65)
    
    if all_cycles:
        for idx, cycle in enumerate(all_cycles, 1):
            cycle_str = " -> ".join(map(str, cycle))
            # print(f"Cycle {idx:2d} ({len(cycle)-1} vertices) : {cycle_str}")
    # else:
    #     print(" No cycles found in the given graph.")
    # print("=" * 65)
    
    return all_cycles

#--------------------------------------------------------------------------------------------------

def adj_list_from_matrix(mat):
    adj_list = {}
    for u, row in enumerate(mat):
        adj_list[u] = [] 
        for v, weight in enumerate(row):
            if weight != 0:            
                adj_list[u].append((v, weight))

    return adj_list
    # for vertex, neighbors in list(adj_list.items()):
    #     print(f"{vertex} -> {neighbors}")

#--------------------------------------------------------------------------------------------------

# def find_cluster_rings(cluster_name, clusters_data, adj_list, all_cycles):
#     """
#     Filters unique rings by vertex sets.
#     """
#     # ===== FIND RINGS BY DFS =====
#     # --- FILTER UNIQUE RINGS BY VERTEX SETS ---
#     unique_rings_dict = {}
#     four = {}
#     ring_idx= 0
#     for cycle in all_cycles:
#         # Convert cycle list to a frozenset of vertices to ignore direction and start node
#         clean_cycle = cycle[:-1] if cycle and cycle[0] == cycle[-1] else cycle
#         ring_vertices = frozenset(clean_cycle)
        
#         num_atoms = len(ring_vertices)
        
#         # Minimum size for a water ring (e.g., >= 8 atoms: 4 Waters = 4 O + 4 H)
#         if num_atoms >= 8 and num_atoms <= 12:
#             if ring_vertices not in unique_rings_dict:
#                 if num_atoms == 8:
#                     four[cluster_name][ring_idx] = clean_cycle
#                     ring_idx+=1
#                 unique_rings_dict[ring_vertices] = clean_cycle
                
#     print(f"Found {len(unique_rings_dict)} distinct unique rings for {cluster_name}")
#     print(four)
#     return unique_rings_dict

#--------------------------------------------------------------------------------------------------

def find_cluster_rings(cluster_name, clusters_data, adj_list, all_cycles, output_file_path):
    """
    Filters unique rings by vertex sets, categorizes 8-atom (4-membered) rings
    and other qualifying rings, writes 4-membered rings to a file, and returns
    unique_rings_dict, four, and other_cycles.
    """
    unique_rings_dict = {}
    four_and_five = {}
    other_cycles = {}
    four_and_five[cluster_name] = {}
    other_cycles[cluster_name] = {}
    ring_idx = 0
    other_idx = 0

    for cycle in all_cycles:
        # Remove repeated closing vertex if cycle is closed
        clean_cycle = cycle[:-1] if cycle and cycle[0] == cycle[-1] else cycle
        ring_vertices = frozenset(clean_cycle)
        num_atoms = len(ring_vertices)

        # Minimum size for a water ring (e.g., >= 8 atoms: 4 Waters = 4 O + 4 H)[cite: 1]
        if 8 <= num_atoms <= 12:
            if ring_vertices not in unique_rings_dict:
                unique_rings_dict[ring_vertices] = clean_cycle

                if num_atoms == 8 or num_atoms == 10:
                    ring_idx += 1
                    four_and_five[cluster_name][ring_idx] = clean_cycle
                else:
                    other_idx += 1
                    other_cycles[cluster_name][other_idx] = clean_cycle

    # print(f"Found {len(four_and_five)} distinct rings for {cluster_name}")
    # print(four)

    # write_four_to_file(cluster_name, four[cluster_name], clusters_data, adj_list, output_file_path)

    return unique_rings_dict, four_and_five, other_cycles

#--------------------------------------------------------------------------------------------------
def save_rings(four_membered_rings, filepath):
    """
    Formats a dictionary of four-membered rings into a structured text file.
    
    Indexing convention:
      - vertex % 3 == 0 -> Oxygen ('O')
      - vertex % 3 != 0 -> Hydrogen ('H')
    Bond convention:
      - Covalent bond (same water molecule, vertex // 3 matches): '-'
      - Hydrogen bond (different water molecules): '...'
    """
    filename="four_five_membered_rings_summary.txt"
    output_filepath=filepath+filename
    with open(output_filepath, "w", encoding="utf-8") as f:
        for cluster_name, rings_dict in four_membered_rings.items():
            f.write(f"Cluster Name: {cluster_name}\n")
            f.write(f"Rings Found: {len(rings_dict)}\n\n")
            
            for ring_num, vertices in rings_dict.items():
                f.write(f"Ring {ring_num} {cluster_name}: \n ")
                
                # Build formatted path string connecting consecutive vertices (including ring closure)
                path_parts = []
                n = len(vertices)
                
                for i in range(n):
                    u = vertices[i]
                    v = vertices[(i + 1) % n]
                    
                    u_label = f"O_{u}" if u % 3 == 0 else f"H_{u}"
                    if i == 0:
                        path_parts.append(u_label)
                    
                    # Determine bond separator: '-' for covalent (same water), '...' for H-bond
                    separator = "-" if (u // 3) == (v // 3) else "..."
                    
                    if i < n - 1:
                        v_label = f"O_{v}" if v % 3 == 0 else f"H_{v}"
                        path_parts.append(f"{separator}{v_label}")
                    else:
                        # Show the closing bond back to the start of the ring
                        path_parts.append(f"{separator}")
                
                f.write("".join(path_parts) + "\n\n")
            
            f.write("-" * 50 + "\n\n")

    print(f"Successfully saved formatted rings to '{output_filepath}'")
