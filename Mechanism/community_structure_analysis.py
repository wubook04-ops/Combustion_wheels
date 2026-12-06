import pandas as pd
import os
from betweenness_centrality import SpeciesReactionGraph

class AnalysisCommunityNetwork:
    def __init__(self, partition_files_path, time_points, species, reactions, threshold, output_file_path, partition_save_path):
        self.partition_files_path = partition_files_path
        self.time_points = time_points
        self.species = species
        self.reactions = reactions
        self.threshold = threshold
        self.output_file_path = output_file_path
        self.partition_save_path = partition_save_path
        self.partitions = []
        self.communities_species = []
        self.partition_hub_groups = []
        self.state_indice = {}
        self.key_species = None

    def build_community_mappings_from_partitions(self):
        """
        Build community membership mappings from multiple partition files and store them in self.partitions list.

        Each partition file (CSV format) has integer species IDs in the first column and community numbers
        in the second column. This method converts IDs to corresponding species names (based on the insertion
        order of self.species dictionary), producing a dictionary of the form {species_name: community_number},
        one per file.

        Prerequisites:
            - self.species is a dictionary whose keys are species name strings, and its insertion order matches
              the numerical order of IDs in the partition files (IDs start from 0 and increase consecutively).
            - self.partition_files_path list contains paths to all partition files.
            - Partition files are CSV without headers; first column is integer IDs, second column is integer
              community numbers.

        Notes:
            - Raises ValueError if any ID in a partition file falls outside the range of the species list.
            - Uses # type: ignore to suppress PyCharm's false positive warning about pd.read_csv return type.

        Returns: None (results stored in self.partitions)
        """

        species_list = list(self.species.keys())

        for file in self.partition_files_path:
            df = pd.read_csv(file)
            species_ids = df.iloc[:, 0] # type: ignore
            communities = df.iloc[:, 1] # type: ignore

            species_names = []
            for sid in species_ids:
                if 0 <= sid < len(species_list):
                    species_names.append(species_list[sid])
                else:
                    raise ValueError(f"Species ID {sid} out of range")
            partition_dict = dict(zip(species_names, communities))
            self.partitions.append(partition_dict)

    def compute_key_species(self):
        """
        Compute key species based on betweenness centrality and store the result in self.key_species.

        This method instantiates the external module SpeciesReactionGraph, passing the current object's
        species dictionary, reaction list, output file path, threshold, etc., and calls its main() method
        to obtain the set of key species.

        Prerequisites:
            - self.species: dict, mapping species names to their information.
            - self.reactions: list, list of reactions.
            - self.output_file_path: str, path to the output file.
            - self.threshold: float, threshold used to filter key species (exact meaning depends on the
              implementation of SpeciesReactionGraph).

        Notes:
            - The import statement `from betweenness_centrality import SpeciesReactionGraph` should be
              moved to the top of the file to avoid repeated imports on each call.
            - This method assumes that SpeciesReactionGraph.main() returns a data structure directly
              assignable to self.key_species.

        Returns: None (result stored in self.key_species)
        """

        self.key_species = SpeciesReactionGraph(
            species=self.species,
            reactions=self.reactions,
            output_file_path=self.output_file_path,
            threshold=self.threshold,
            mechanism_file_path=None
        ).main()

    def extract_hub_community_mappings(self):
        """
        Extract community memberships of key species (hubs) from each partition.

        Iterates over each partition in self.partitions. For every key species
        in self.key_species (expected as a list of (species_name, value) tuples),
        looks up its assigned community number in the current partition and groups
        species names by community.

        Returns:
            list[dict[int, list[str]]]: A list with the same length as self.partitions.
                Each element is a dictionary mapping community numbers (int) to lists
                of hub species names (str) belonging to that community.
        """

        for partition in self.partitions:
            community_hubs = {}
            for item in self.key_species:
                species_name = item[0]
                if community_hubs.get(partition[species_name]) is None:
                    community_hubs[partition[species_name]] = [species_name]
                else:
                    community_hubs[partition[species_name]].append(species_name)
            self.partition_hub_groups.append(community_hubs)

    def merge_all_species_by_community(self):
        """Merge species from all partitions by community number to obtain global community-species mapping."""

        for partition in self.partitions:
            community_species = {} # {community_number: [species_name, ...]}

            # Step 1: Collect all species into their corresponding communities.
            for species_name, community in partition.items():
                community_species.setdefault(community, []).append(species_name)
            # Step 2: Sort the species list within each community.
            for com in community_species:
                community_species[com].sort()
            # Step 3: Generate an ordered dictionary sorted by keys.
            sorted_dict = {k: community_species[k] for k in sorted(community_species)}
            self.communities_species.append(sorted_dict)

        if self.partition_files_path:
            # Iterate over each time point with its index.
            for idx, time_point in enumerate(self.time_points):
                # Format the time point as a scientific notation string for the filename.
                time_str = f"{time_point:.4e}"
                # Retrieve the community-species mapping for the current time point (one partition per dictionary).
                comm_species = self.communities_species[idx]  # 取当前时间点对应的 partition

                rows = []
                # Iterate over community numbers in sorted order to ensure consistent ordering in the CSV.
                for community in sorted(comm_species.keys()):
                    # Iterate over all species belonging to this community.
                    for species in comm_species[community]:
                        # Record one row per community-species pair.
                        rows.append({
                            'Community': community,
                            'Species': species
                        })

                file_path = os.path.join(self.partition_save_path, f'communities_species_{time_str}.csv')
                dir_path = os.path.dirname(file_path)
                if dir_path:
                    os.makedirs(dir_path, exist_ok=True)

                df = pd.DataFrame(rows)
                df.to_csv(file_path, index=False)
                print(f"Communities-species mapping for time {time_str} saved to {file_path}.")

    def group_timepoints_by_hub_structure(self):
        """
        Group time points according to the community structure of hub species.

        Iterates over self.partition_hub_groups (each element is a dict of
        {community_id: [hub_species_names]}). For each dict, the value lists are
        sorted both internally and externally to build a normalized signature
        (a nested tuple). Indices sharing the same signature are collected into
        the same list and stored in the state_indices dict.

        Example output:
        {
            (('CH3', 'O2'), ('CO',), ('H', 'H2', 'H2O', 'O', 'OH')): [0],
            (('CH3', 'H2O', 'O2', 'OH'), ('CO',), ('H', 'H2', 'O')): [1, 2, 3, 4],
            ...
        }
        """

        for index, partition_hub_group in enumerate(self.partition_hub_groups):
            # Sort species within each community, then sort all communities;
            # community IDs are discarded so only the grouping pattern matters.
            signature = tuple(
                sorted(
                    tuple(sorted(lst))
                    for lst in partition_hub_group.values()
                )
            )
            self.state_indice.setdefault(signature, []).append(index)  # Return the result for downstream use

    def main(self):
        self.build_community_mappings_from_partitions()
        self.compute_key_species()
        self.extract_hub_community_mappings()
        self.merge_all_species_by_community()
        self.group_timepoints_by_hub_structure()
        return self.state_indice, self.time_points

class Main:
    def __init__(self, mechanism_file_path, therm_file_path, output_file_path, partition_save_path,
                 start_time, end_time, threshold, reaction_temperatures, reaction_pressures, n_file):
        self.mechanism_file_path = mechanism_file_path
        self.therm_file_path = therm_file_path
        self.output_file_path = output_file_path
        self.partition_save_path = partition_save_path
        self.start_time = start_time
        self.end_time = end_time
        self.threshold = threshold
        self.reaction_temperatures = reaction_temperatures
        self.reaction_pressures = reaction_pressures
        self.n_file = n_file

    def main(self):
        from community_reaction_network import Main
        states = []
        time_points = None
        for t in self.reaction_temperatures:
            for p in self.reaction_pressures:
                chemkin_output_file_auto = []
                p_str = f"{p:.0e}".replace('+', '').replace('e0', 'e')
                file_key_name = f"{t}/{p_str}"
                for i in range(self.n_file):
                    f = os.path.join('DataFile', file_key_name, f'CKSoln_solution_no_1_{i+1}.csv')
                    chemkin_output_file_auto.append(f)
                a = Main(mechanism_file_path=self.mechanism_file_path, therm_file_path=self.therm_file_path,
                             chemkin_output_file_path=chemkin_output_file_auto,
                             output_file_path=self.output_file_path, partition_save_path=self.partition_save_path,
                             start_time=self.start_time, end_time=self.end_time).main()
                b = AnalysisCommunityNetwork(partition_files_path=a[0], time_points=a[1], species=a[2],
                                                 reactions=a[3], threshold=self.threshold,
                                                 output_file_path=self.output_file_path,
                                                 partition_save_path=self.partition_save_path).main()
                time_points = b[1]
                states.append(b[0])
        return states, time_points

if __name__ == "__main__":
    Mechanism_file_path = "DataFile/grimech30.dat"
    Therm_file_path = "DataFile/thermo30.dat"
    Output_file_path = "mechanism_preprocessing_output"
    Partition_save_path = 'community_output'
    Start_time = 1e-5
    End_time = 9e-5
    Threshold = 0.02
    Reaction_temperatures = [1500,1600]
    Reaction_pressures = [1e5, 2e5, 3e5, 4e5, 5e5, 6e5, 7e5, 8e5, 9e5, 1e6]
    N_file = 6

    main = Main(mechanism_file_path=Mechanism_file_path, therm_file_path=Therm_file_path, output_file_path=Output_file_path,
         partition_save_path=Partition_save_path, start_time=Start_time, end_time=End_time, threshold=Threshold,
         reaction_temperatures=Reaction_temperatures, reaction_pressures=Reaction_pressures, n_file=N_file).main()