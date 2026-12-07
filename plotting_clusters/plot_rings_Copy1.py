import os
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D  # Required for 3D projections
from classifybonds import *


def plot_cluster_rings(cluster_name, clusters_data, adj_list, cluster_rings_dict, op):
    """
    Generates 3D matplotlib plots for 8-atom rings over the full water cluster.
    Covalent bonds are rendered as solid lines, and hydrogen bonds as dashed lines.
    """
    all_coords = []
    atom_labels = []

    cluster_key = list(clusters_data.keys())[0] if cluster_name not in clusters_data else cluster_name
    num_waters = len(clusters_data[cluster_key]['O'])

    for i in range(num_waters):
        all_coords.append(clusters_data[cluster_key]['O'][i])
        atom_labels.append('O')
        all_coords.append(clusters_data[cluster_key]['H1'][i])
        atom_labels.append('H')
        all_coords.append(clusters_data[cluster_key]['H2'][i])
        atom_labels.append('H')

    def is_consecutive_in_path(u, v, path):
        for k in range(len(path)):
            n1 = path[k]
            n2 = path[(k + 1) % len(path)]
            if (u == n1 and v == n2) or (u == n2 and v == n1):
                return True
        return False

    def is_covalent(u, v):
        mol_u = u // 3
        mol_v = v // 3
        return (mol_u == mol_v) and ({atom_labels[u], atom_labels[v]} == {'O', 'H'})

    ring_counter = 1
    # Extract {ring_num: ring_path} for this cluster whether a nested dict or flat dict is passed
    if isinstance(cluster_rings_dict, dict) and cluster_name in cluster_rings_dict and isinstance(cluster_rings_dict[cluster_name], dict):
        rings_for_cluster = cluster_rings_dict[cluster_name]
    elif isinstance(cluster_rings_dict, dict):
        rings_for_cluster = cluster_rings_dict
    else:
        rings_for_cluster = {}

    if not rings_for_cluster:
        print(f"No legitimate rings to plot for {cluster_name}")
        return

    for ring_num, ring_path in rings_for_cluster.items():
        if not ring_path:
            continue

        ring_vertices = frozenset(ring_path)
        fig = plt.figure(figsize=(10, 8))
        ax = fig.add_subplot(projection='3d')

        # 1. Plot background & highlighted atoms
        for idx, (x, y, z) in enumerate(all_coords):
            if idx in ring_vertices:
                color = 'red' if atom_labels[idx] == 'O' else 'blue'
                pt_alpha = 0.9
            else:
                color = '#e44f54' if atom_labels[idx] == 'O' else '#022aa7'
                pt_alpha = 0.5

            atom_marker = rf"$\mathrm{{O}}_{{{idx}}}$" if idx % 3 == 0 else rf"$\mathrm{{H}}_{{{idx}}}$"
            ax.scatter(x, y, z, marker=atom_marker, c=color, s=120, alpha=pt_alpha)
            # marker_atom = f'${if idx%3==0: O'}$'
            # ax.scatter(x, y, z, marker=marker_atom, c=color, s=120, alpha=pt_alpha)

        # 2. Plot full cluster bonds faintly and highlight active ring bonds in magenta
        drawn_edges = set()
        for u, neighbors in adj_list.items():
            for neighbor, _ in neighbors:
                edge_key = tuple(sorted((u, neighbor)))
                if edge_key in drawn_edges:
                    continue
                drawn_edges.add(edge_key)

                u_coord = all_coords[u]
                v_coord = all_coords[neighbor]

                is_ring_bond = (
                    u in ring_vertices
                    and neighbor in ring_vertices
                    and is_consecutive_in_path(u, neighbor, ring_path)
                )

                is_cov = is_covalent(u, neighbor)
                line_style = '-' if is_cov else '--'

                if is_ring_bond:
                    ax.plot(
                        [u_coord[0], v_coord[0]],
                        [u_coord[1], v_coord[1]],
                        [u_coord[2], v_coord[2]],
                        color='magenta',
                        linewidth=3.5,
                        alpha=1.0,
                        linestyle=line_style,
                        label='Ring Bond (Covalent)' if is_cov else 'Ring Bond (H-Bond)',
                    )
                else:
                    ax.plot(
                        [u_coord[0], v_coord[0]],
                        [u_coord[1], v_coord[1]],
                        [u_coord[2], v_coord[2]],
                        color='grey',
                        linewidth=3.5,
                        alpha=0.45,
                        linestyle=line_style,
                    )

        ax.set_title(f"Cluster {cluster_name} - Ring {ring_counter} ({len(ring_vertices)} atoms)")
        ax.set_xlabel("X (Å)")
        ax.set_ylabel("Y (Å)")
        ax.set_zlabel("Z (Å)")

    
        atom_label_handle = Line2D(
            [0], [0],
            marker='o',
            color='none',
            markerfacecolor='blue',
            markersize=8,
            label=r'Atom Label $\mathrm{O}_k / \mathrm{H}_k$: element & atom index $k$'
        )
    
        handles, labels = ax.get_legend_handles_labels()
        handles.append(atom_label_handle)
        labels.append(atom_label_handle.get_label())
        
        by_label = dict(zip(labels, handles))
        if by_label:
            ax.legend(by_label.values(), by_label.keys(), loc='upper right')


        os.makedirs(op, exist_ok=True)
        output_filename = f"{cluster_name}_ring_{ring_counter}.png"
        op_filepath = os.path.join(op, output_filename)
        plt.savefig(op_filepath, dpi=300, bbox_inches='tight')
        plt.close(fig)

        print(f"Saved plot: {output_filename}")
        ring_counter += 1