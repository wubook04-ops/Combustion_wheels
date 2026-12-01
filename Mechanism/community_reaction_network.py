import networkx
import pandas as pd
import community
import os
from drg_analysis import DRG

class CommunityReactionNetwork:
    def __init__(self, edge_weight, target_time_s, species,random_state=42,resolution=1, save_path='community_output'):
        self.edge_weight = edge_weight
        self.species = species
        self.random_state = random_state
        self.resolution = resolution
        self.save_path = save_path
        self.time = target_time_s

    def build_graph(self):
        """
        Build an undirected graph required by the Louvain algorithm.

        Steps:
        1. Create an empty networkx.Graph object.
        2. Add all species nodes, each with a "name" attribute (the species name).
           - Even isolated species (without any non-zero edges) are included to ensure node completeness.
        3. Iterate over the off-diagonal elements of the edge_weight matrix and add edges for non-zero weights.
           - Edge weight is taken from self.edge_weight[i][j] (float).
           - Since it is an undirected graph, network automatically handles symmetry. Note:
             if the weight matrix is asymmetric, the later added direction will overwrite the previous one.
             Use DiGraph if directionality needs to be preserved.

        Returns:
            networkx.Graph: Undirected graph containing all species nodes and non-zero weighted edges.
        """

        graph = networkx.Graph()
        # Add all species nodes (including isolated ones).
        graph.add_nodes_from(
            (i, {"name": name}) for i, name in enumerate(self.species)
        )
        size = self.edge_weight.shape[0]
        for i in range(size):
            for j in range(size):
                weight = float(self.edge_weight[i, j])
                if i != j and weight != 0:
                    graph.add_edge(i, j, weight=weight)
        return graph

    def community_search(self):
        """
        Perform Louvain community detection.

        Uses instance attributes self.resolution and self.random_state to control algorithm parameters,
        and saves the result as a CSV file if self.save_path is provided.

        Workflow:
            1. Call self.build_graph() to construct the undirected graph.
            2. Run community.best_partition() to execute the Louvain algorithm.
            3. If self.save_path is specified:
               - Automatically create the directory if it does not exist.
               - Convert the partition result (node -> community ID) into a pandas DataFrame
                 and save it in CSV format (without row index).
            4. Print a success message upon saving.

        Returns:
            dict: Partition result, keys are node indices (int), values are community IDs (int).
        """

        graph = self.build_graph()
        # Execute Louvain algorithm.
        partition = community.best_partition(
            graph,
            random_state=self.random_state,
            resolution=self.resolution
        )

        file_path = None
        if self.save_path:
            time_str = f"{self.time:.1e}"
            file_path = os.path.join(self.save_path, f'partition_{time_str}.csv')
            dir_path = os.path.dirname(file_path)
            if dir_path:  # Ensure the directory exists if there is a path component.
                os.makedirs(dir_path, exist_ok=True)

            # Convert to DataFrame and save as CSV.
            df = pd.DataFrame(list(partition.items()), columns=['Node', 'Community'])

            df.to_csv(file_path, index=False)
            print(f"Partition saved to {file_path}")
        return self.time, file_path

class Main:
    def __init__(self, mechanism_file_path, therm_file_path, chemkin_output_file_path,
                 output_file_path, partition_save_path, start_time, end_time):
        self.mechanism_file_path = mechanism_file_path
        self.therm_file_path = therm_file_path
        self.chemkin_output_file_path = chemkin_output_file_path
        self.output_file_path = output_file_path
        self.partition_save_path = partition_save_path
        self.start_time = start_time
        self.end_time = end_time
        self.partition_files_name = []
        self.time_points = []
        self.start_index = None
        self.end_index = None
        self.target_time_s = None

    def main(self):
        from mechanism_workflow import MechanismWorkflow
        a = MechanismWorkflow(mechanism_file_path=self.mechanism_file_path, therm_file_path=self.therm_file_path,
                chemkin_output_file_path=self.chemkin_output_file_path, output_file_path=self.output_file_path).main()
        # Retrieve the list of reactions.
        reactions = a[1]
        # Extract the time series from the first rate_record of the first reaction
        # (all reactions share the same time grid).
        first_reaction = reactions[0]
        rate_net = first_reaction.get("rate_net", [])
        if not rate_net:
            raise ValueError("First reaction has no rate_net data")
        first_rate_record = rate_net[0]
        time_array = first_rate_record["time_s"]  # time points in seconds.

        # Iterate over all reactions and their net rate records to locate the indices
        # corresponding to the start and end times.
        for reaction in a[1]:
            for rate_record in reaction.get("rate_net", []):
                for index, time in enumerate(rate_record["time_s"]):
                    # Match if current time differs from start_time by less than 1e-12 s.
                    if abs(time - self.start_time) < 1e-12:
                        self.start_index = index
                    # Match if current time differs from end_time by less than 1e-12 s
                    # (add 1 so subsequent slicing includes the endpoint).
                    elif abs(time - self.end_time) < 1e-12:
                        self.end_index = index + 1

        for self.target_time_s in time_array[self.start_index: self.end_index]:
            b = DRG(species=a[0], reactions=a[1], target_time_s=self.target_time_s).compute_asymmetric_edge_weights()
            c = CommunityReactionNetwork(edge_weight=b, species=a[0], random_state=42,
                    resolution=1,save_path=self.partition_save_path,target_time_s=self.target_time_s).community_search()
            self.partition_files_name.append(c[1])
            self.time_points.append(c[0])

        return self.partition_files_name, self.time_points, a[0], a[1]

if __name__ == "__main__":
    Mechanism_file_path = "DataFile/grimech30.dat"
    Therm_file_path = "DataFile/thermo30.dat"
    Chemkin_output_file = ['DataFile/CKSoln_solution_no_1_1.csv','DataFile/CKSoln_solution_no_1_2.csv','DataFile/CKSoln_solution_no_1_3.csv',
                           'DataFile/CKSoln_solution_no_1_4.csv','DataFile/CKSoln_solution_no_1_5.csv','DataFile/CKSoln_solution_no_1_6.csv']
    Output_file_path = "mechanism_preprocessing_output"
    Partition_save_path = 'community_output'
    Start_time = 1e-4
    End_time = 2e-4

    Main(mechanism_file_path=Mechanism_file_path, therm_file_path=Therm_file_path,chemkin_output_file_path=Chemkin_output_file,
     output_file_path=Output_file_path, partition_save_path=Partition_save_path, start_time=Start_time, end_time=End_time).main()