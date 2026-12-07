from pathlib import Path
from classifybonds import (
    adj_list_from_matrix,
    analyze_bonds_with_adjacency_matrix,
    find_cluster_rings,
    parse_cluster_atoms,
    print_all_cycles,
    save_rings
)

from plot_rings_Copy1 import plot_cluster_rings

from cycle_classifier import find_planar_macro_cycles_from_file

def main() -> None:
    file_path = '/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/w10.txt'
    #'/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/Wcluster.txt'
    a_regex = r"^W\d+:\d+$"

    detailed_output = '/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/temp/test.txt'
    concise_output = '/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/temptest.txt'
    four_members_path = Path("/mnt/FE247AEE247AA973/Zeba/ScientificComputing/Project/Rings2/")
    rings_images_path = Path("/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/temp/")
    rings_data_filepath = "/mnt/FE247AEE247AA973/Zeba/reptile/v/work/water/temp/"
    
    four_members_path.mkdir(parents=True, exist_ok=True)

    # 1. Parse cluster coordinates & stabilizing energies
    clusters_data = parse_cluster_atoms(file_path, a_regex)
    if not clusters_data:
        print(f"No clusters matching '{a_regex}' found in '{file_path}'.")
        return

    # 2. Analyze covalent & hydrogen bonds and build adjacency matrices
    analysis_results = analyze_bonds_with_adjacency_matrix(
        clusters_data,
        detailed_output_filename=detailed_output,
        concise_summary=concise_output,
    )
    adjacency_matrices = analysis_results["adj"]

    # 3. Extract cycles and categorize 4 or 5 membered and other rings per cluster
    unique_cycles: dict = {}
    four_membered: dict = {}
    other_supposed_rings: dict = {}

    for cluster_name, data in clusters_data.items():
        adj_mat = adjacency_matrices.get(cluster_name)
        if adj_mat is None:
            continue

        num_waters = min(len(data["O"]), len(data["H1"]), len(data["H2"]))
        print(
            f"Processing {cluster_name}: {num_waters} waters, "
            f"matrix size {len(adj_mat)}x{len(adj_mat)}"
        )

        adj_list = adj_list_from_matrix(adj_mat)
        cycles = print_all_cycles(adj_list)

        
        cluster_unique, cluster_four_five, cluster_other = find_cluster_rings(
            cluster_name,
            clusters_data,
            adj_list,
            cycles,
            str(four_members_path),
        )

        unique_cycles[cluster_name] = cluster_unique
        four_membered.update(cluster_four_five)
        other_supposed_rings.update(cluster_other)
        
        # Optional visualization hook if enabled in your workflow:
        print(f"Plotting rings for {cluster_name}")
        plot_cluster_rings(cluster_name, clusters_data, adj_list, four_membered, rings_images_path)
        print("Done")

        # result = find_planar_macro_cycles_from_file(
        #     large_cycles_by_cluster=cluster_other,
        #     coords_by_cluster=clusters_data,
        #     base_rings_filepath="four_membered_rings_summary.txt",
        #     planarity_tol=0.25,
        # )

        # print("planarity and union results:\n",result)
 
    # 4. Print summary results
    print("-" * 100)
    print("Summary by cluster:")
    for cluster_name in clusters_data:
        n_unique = len(unique_cycles.get(cluster_name, {}))
        n_four = len(four_membered.get(cluster_name, {}))
        n_other = len(other_supposed_rings.get(cluster_name, {}))
        print(
            f"  {cluster_name}: unique_rings={n_unique}, "
            f"4 or 5 membered={n_four}, other_rings={n_other}"
        )
    print("-" * 100)
    print("Unique cycles:", unique_cycles, "\n")
    print("Four-membered rings:", four_membered, "\n")
    print("Other rings:", other_supposed_rings, "\n")

    # Write to file
    save_rings(four_membered, rings_data_filepath)

    
    # with open(rings_data_filepath, "a") as f:
    #     f.write("-" * 100)
    #     f.write("\nSummary by cluster:\n")
    #     for cluster_name in clusters_data:
    #         n_unique = len(unique_cycles.get(cluster_name, {}))
    #         n_four = len(four_membered.get(cluster_name, {}))
    #         n_other = len(other_supposed_rings.get(cluster_name, {}))
    #         f.write(
    #             f"{cluster_name}: unique_rings={n_unique}, 4-membered={n_four}, other_rings={n_other}\n\n"
    #         )
    #     f.write("-" * 100)
    #     f.write("\nUnique cycles:"+ str(unique_cycles) + "\n\n")
    #     f.write("Four-membered rings:"+ str(four_membered)+"\n\n")
    #     f.write("Other rings:" + str(other_supposed_rings)+"\n\n")
    # print(f"rings data saved to {rings_data_filepath}")

if __name__ == "__main__":
    main()
