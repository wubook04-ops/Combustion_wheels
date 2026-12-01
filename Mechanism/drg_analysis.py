import numpy as np

class DRG:
    def __init__(self, species, reactions, target_time_s, drg_data_file_path=None, edge_weight=None):
        self.species = species
        self.reactions = reactions
        self.drg_data_file_path = drg_data_file_path
        self.edge_weight = edge_weight
        self.target_time_s = target_time_s

    def compute_asymmetric_edge_weights(self):
        """
        This function computes the final DRG edge weight matrix edge_weight by element-wise division
        of the precomputed numerator matrix matrix_up and denominator matrix matrix_down.
        The resulting weight matrix is asymmetric, meaning edge_weight[i][j] is generally not equal
        to edge_weight[j][i], reflecting the directed dependency strength of species i on species j.

        Computation Logic:
        - For off-diagonal elements (i, j): if matrix_down[i][j] != 0, then
          edge_weight[i][j] = matrix_up[i][j] / matrix_down[i][j]; otherwise, it retains its
          initial value (typically 0).
        - Diagonal elements (i == i) are always set to 0, indicating no self-coupling.

        Input Parameters:
        - matrix_up : numpy.ndarray, shape (N, N). Stores the numerator values for each species pair
          (sum of absolute fluxes of the row-side species in shared reactions).
        - matrix_down : numpy.ndarray, shape (N, N). Stores the denominator values for each species pair
          (total flux of row species + total flux of column species - shared flux of row species).

        Return Value:
        - edge_weight : numpy.ndarray, shape (N, N). Asymmetric DRG edge weight matrix.

        Notes:
        - The function does not modify the input matrix_up and matrix_down; it returns a newly created matrix.
        - The asymmetry arises because both numerator and denominator are dominated by the flux of the
          row-side species (species i), consistent with the definition of directed DRG.
        - Suitable for constructing directed DRG networks, not for symmetric undirected networks.
        - If the denominator is zero, the corresponding weight remains 0 to avoid division by zero.
        """

        # Initialize numerator and denominator matrices.
        size = len(self.species)
        matrix_up = np.zeros((size, size), dtype=float)
        matrix_down = np.zeros((size, size), dtype=float)
        edge_weight = np.zeros((size, size), dtype=float)
        species_copy = self.species.copy()

        # 1. Clear flux lists for each species to store reaction fluxes later.
        for species_name in self.species:
            species_copy[species_name]['flux'] = []

        # 2. Extract net fluxes at target time from each reaction and group by species.
        for reaction in self.reactions:
            rate_records = reaction.get("rate_net", [])
            reaction_index = reaction['index']

            for key, value in reaction['net_stoic'].items():
                if not rate_records:
                    continue

                rate_record = rate_records[0]
                time_index = rate_record["time_s"].index(self.target_time_s)
                # Net reaction rate multiplied by stoichiometric coefficient gives species flux.
                rate_at_time = rate_record["values"][time_index] * value
                reaction_flux  = {reaction_index: rate_at_time}
                species_copy[key]['flux'].append(reaction_flux)

        # 3. Compute numerator matrix (matrix_up).
        # Formula (3-2) numerator: sum of absolute fluxes of species X over reactions shared with Y.
        for i, name_row in enumerate(species_copy):
            for j, name_col in enumerate(species_copy):
                flux_value = 0
                if name_row == name_col:  # Skip diagonal (self-coupling).
                    continue
                else:
                    # Iterate over reactions of X (row).
                    for flux_record_row in species_copy[name_row]['flux']:
                        for reaction_id_row, specie_flux_row in flux_record_row.items():
                            # Iterate over reactions of Y (col).
                            for flux_record_col in species_copy[name_col]['flux']:
                                for reaction_id_col, specie_flux_col in flux_record_col.items():
                                    if reaction_id_row == reaction_id_col:
                                        flux_value += abs(specie_flux_row)

                matrix_up[i][j] = flux_value

        # 4. Compute denominator matrix (matrix_down)
        # Formula (3-2) denominator: total flux of X + total flux of Y - shared flux of X (deduplication).
        for i, name_row in enumerate(species_copy):
            # Precompute total absolute flux of X (row).
            row_total_flux = 0
            for flux_record_row in species_copy[name_row]['flux']:
                for reaction_id_row, specie_flux_row in flux_record_row.items():
                    row_total_flux += abs(specie_flux_row)

            for j, name_col in enumerate(species_copy):
                if i == j:
                    continue

                # Initialize denominator with total flux of X.
                denominator = row_total_flux

                # Iterate over reactions of Y (col), add its total flux.
                for flux_record_col in species_copy[name_col]['flux']:
                    for reaction_id_col, specie_flux_col in flux_record_col.items():
                        denominator += abs(specie_flux_col)

                        # Find shared reactions and subtract X's flux to avoid double counting.
                        for flux_record_row in species_copy[name_row]['flux']:
                            for reaction_id_row, specie_flux_row in flux_record_row.items():

                                if reaction_id_col == reaction_id_row:
                                    denominator -= abs(specie_flux_row)

                matrix_down[i][j] = denominator

        for i in range(size):
            for j in range(size):
                if i != j:
                    if matrix_down[i][j] != 0:
                        edge_weight[i][j] = matrix_up[i][j] / matrix_down[i][j]
        print("Successfully computed edge weights.")
        return edge_weight