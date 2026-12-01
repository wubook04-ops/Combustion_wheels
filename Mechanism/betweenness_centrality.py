import networkx
import pandas as pd

class SpeciesReactionGraph:
    def __init__(self, species, reactions, output_file_path, threshold, mechanism_file_path):
        self.species = species
        self.reactions = reactions
        self.output_file_path = output_file_path
        self.threshold = threshold
        self.mechanism_file_path = mechanism_file_path
        self.species_list = []
        self.reactions_list = []
        self.undirected_edges_list = []
        self.species_betweenness = []
        self.key_species = []
        self.graph = None
        self.species_graph = None

    def species_reaction_processing(self):

        # Add each species name from the dictionary keys into species_list.
        for key, value in self.species.items():
            self.species_list.append(key)

        # Iterate over all reactions.
        for reaction in self.reactions:
            # Remove the third‑body marker (+M) from the equation string.
            reaction = reaction['equation'].replace('(+M)','')
            # Replace bidirectional arrow <=> with =, and unidirectional arrow => also with =.
            if reaction.find('<=>') > 0:
                reaction = reaction.replace('<=>','=')
            elif reaction.find('=>') > 0:
                reaction = reaction.replace('=>', '=')

            # Split the equation at '=' to get the reactant side and product side strings.
            reaction_0 = (str(reaction).split('='))[0]
            reaction_1 = (str(reaction).split('='))[1]
            # Further split by '+' to obtain lists of species names.
            reaction_2 = reaction_0.split('+')
            reaction_3 = reaction_1.split('+')
            temp_reaction = None
            # Iterate over the reactant list (Note: modifying the list while iterating causes bugs – elements may be skipped or incorrectly removed).
            for i in reaction_2:
                if i == 'M':
                    reaction_2.remove('M')
                    reaction_3.remove('M')
                    j = len(reaction_2)
                    temp_reaction = str(reaction_2[0])
                    if j > 1:
                        temp_reaction += '+' + reaction_2[j-1]
                    j = len(reaction_3)
                    temp_reaction += '=' + reaction_3[0]
                    if j > 1:
                        temp_reaction += '+' + reaction_3[j-1]
                    self.reactions_list.append(temp_reaction)
            # If no M was found in the reaction, simply concatenate the original left and right sides.
            if not temp_reaction:
                    temp_reaction = str(reaction_0 + '=' + reaction_1)
                    self.reactions_list.append(temp_reaction)

        # Build the undirected edge list using the net stoichiometry (net_stoic).
        for index, reaction in enumerate(self.reactions):
            # The keys of net_stoic are species names, values are their net stoichiometric coefficients.
            for key, value in reaction['net_stoic'].items():
                # One endpoint is the species key, the other is the corresponding reaction node label (reactions_list[index]).
                undirected_edge = (key, self.reactions_list[index])
                self.undirected_edges_list.append(undirected_edge)

    def build_bipartite_graph(self):
        """Construct a chemical bipartite graph from the loaded mechanism.

        The graph has two disjoint node sets:
            - Species nodes (bipartite=0)
            - Reaction nodes (bipartite=1)
        Edges connect species to the reactions they participate in.
        """

        # Convert to sets for O(1) endpoint validation.
        species_set = set(self.species_list)
        reaction_set = set(self.reactions_list)
        # Validate that each undirected edge connects one species and one reaction.
        for u, v in self.undirected_edges_list:
            if u not in species_set:
                raise ValueError(f"Edge endpoint {u!r} not found in species_list")
            if v not in reaction_set:
                raise ValueError(f"Edge endpoint {u!r} not found in reactions_list")

        # Create an empty undirected NetworkX graph.
        self.graph = networkx.Graph()
        # Add species nodes (bipartite=0 → left partition / species side).
        self.graph.add_nodes_from(self.species_list,bipartite=0)
        # Add reaction nodes (bipartite=1 → right partition / reaction side).
        self.graph.add_nodes_from(self.reactions_list,bipartite=1)
        # Add undirected edges (each edge links one species node to one reaction node).
        self.graph.add_edges_from(self.undirected_edges_list)

    def run_network_analysis(self):
        self.species_graph = networkx.bipartite.projected_graph(self.graph, self.species_list)
        betweenness = networkx.betweenness_centrality(self.species_graph)
        df = pd.DataFrame(
            [(node, betweenness[node]) for node in self.species_graph.nodes()],
            columns=["species", "betweenness"]
        )
        df.to_csv(self.output_file_path + "/betweenness.csv", index=False, encoding="utf-8-sig")

        self.species_betweenness = [
            (node, betweenness[node]) for node in self.species_graph.nodes()
        ]

    def judge_specie(self):
        """
        Filter key species according to self.threshold and store results in self.key_species.

        Iterates through each (species, betweenness) tuple in self.species_betweenness.
        If the betweenness value >= self.threshold, the species is added to the key species list.
        Finally sorts the list in descending order of betweenness.
        """

        for node, bc in self.species_betweenness:
            if bc >= self.threshold:
                self.key_species.append((node, bc))

        # Sort by betweenness in descending order (most important species first)
        self.key_species.sort(key=lambda x: x[1], reverse=True)
        print(f"[INFO] Threshold {self.threshold:.4f}, {len(self.key_species)} key species selected.")

    def main(self):
        self.species_reaction_processing()
        self.build_bipartite_graph()
        self.run_network_analysis()
        self.judge_specie()
        return self.key_species

    def reduce_mech(self):
        """
        后续调用生成简化机理，按照阈值筛选
        """
        from reduce_mechanism import MechanismReducer
        MechanismReducer(mechanism_file_path=self.mechanism_file_path, output_file_path=self.output_file_path,
                        key_species=self.key_species, reactions=self.reactions).generate_reduced_mechanism()


class Main:
    def __init__(self, mechanism_file_path, therm_file_path, chemkin_output_file_path, output_file_path, partition_save_path,
                 start_time, end_time, threshold):
        self.mechanism_file_path = mechanism_file_path
        self.therm_file_path = therm_file_path
        self.chemkin_output_file_path = chemkin_output_file_path
        self.output_file_path = output_file_path
        self.partition_save_path = partition_save_path
        self.start_time = start_time
        self.end_time = end_time
        self.threshold = threshold

    def main(self):
        from community_reaction_network import Main
        main = Main(mechanism_file_path=self.mechanism_file_path, therm_file_path=self.therm_file_path,chemkin_output_file_path=self.chemkin_output_file_path,
     output_file_path=self.output_file_path, partition_save_path=self.partition_save_path, start_time=self.start_time, end_time=self.end_time).main()
        SpeciesReactionGraph(species=main[2], reactions=main[3], output_file_path=self.partition_save_path, threshold=self.threshold,
                             mechanism_file_path=self.mechanism_file_path).main()
        return main[0], main[2]

if __name__ == "__main__":
    Mechanism_file_path = "DataFile/grimech30.dat"
    Therm_file_path = "DataFile/thermo30.dat"
    Chemkin_output_file = ['DataFile/CKSoln_solution_no_1_1.csv','DataFile/CKSoln_solution_no_1_2.csv','DataFile/CKSoln_solution_no_1_3.csv',
                           'DataFile/CKSoln_solution_no_1_4.csv','DataFile/CKSoln_solution_no_1_5.csv','DataFile/CKSoln_solution_no_1_6.csv']
    Output_file_path = "mechanism_preprocessing_output"
    Partition_save_path = 'community_output'
    Start_time = 0
    End_time = 1e-5
    Threshold = 0.001

    Main(mechanism_file_path=Mechanism_file_path, therm_file_path=Therm_file_path,chemkin_output_file_path=Chemkin_output_file,
     output_file_path=Output_file_path, partition_save_path=Partition_save_path, start_time=Start_time, end_time=End_time, threshold=Threshold).main()