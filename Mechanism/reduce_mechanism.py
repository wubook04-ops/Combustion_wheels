class MechanismReducer:
    def __init__(self, mechanism_file_path, output_file_path, key_species, reactions):
        self.mechanism_file_path = mechanism_file_path
        self.output_file_path = output_file_path
        self.key_species = key_species
        self.reactions = reactions

    def generate_reduced_mechanism(self):
        """
        Generate a reduced mechanism file (.dat format) based on the key species list
        (self.key_species) and the threshold (self.threshold).

        Extracts the ELEMENTS section from the original detailed mechanism file,
        then writes a new SPECIES section containing only the key species.
        """

        # Open the original detailed mechanism file and read all lines, converting to uppercase
        # (note: this changes case sensitivity; adjust if needed).
        mech_input = open(self.mechanism_file_path, "r")
        all_lines = [line.rstrip('\n').upper() for line in mech_input.readlines()]
        mech_input.close()
        # Open output file for the reduced mechanism.
        reduction_mech = open(self.output_file_path + "/reduction_mech.dat", "w")

        # Locate the starting indices of the three main sections in the mechanism file.
        ip_elements = all_lines.index('ELEMENTS')
        ip_species = all_lines.index('SPECIES')
        ip_reactions = all_lines.index('REACTIONS')

        # Copy the entire ELEMENTS section (including element list and its trailing END).
        for line in all_lines[ip_elements:ip_species]:
            reduction_mech.write(line + '\n')

        # Write the new SPECIES section containing only key species.
        reduction_mech.write('SPECIES\n')
        turn_id = 0     # Counter to control 5 species per line
        width = 17   # Fixed display width for each species name (left-aligned)
        # self.key_species is a list of (species, betweenness) tuples.
        for node, _ in self.key_species:
            turn_id += 1
            reduction_mech.write(f'{node:<{width}}')  # Left-align species name within width
            if turn_id % 5 == 0:  # New line after every 5 species
                reduction_mech.write('\n')
        # If the last line has fewer than 5 species, add a final newline.
        if turn_id % 5 != 0:
            reduction_mech.write('\n')
        reduction_mech.write('END\n')  # End of SPECIES section

        # Write the REACTIONS section header.
        reduction_mech.write('REACTIONS\n')
        # Create an empty list to store the line indices of all reaction equations in the original mechanism.
        reactions_index = []

        # Iterate through all lines starting from the REACTIONS keyword.
        for i in range(len(all_lines[ip_reactions:])):
            line = all_lines[ip_reactions + i] # Get the current line content
            if line.find('=') > 0 and line.find('!') < 1: # If the line contains '=' (characteristic of a reaction equation)
                reactions_index.append(ip_reactions + i) # Record its absolute index in all_lines

        reductional_reactions_count = 0
        key_species_set = {item[0] for item in self.key_species}
        # Iterate over each reaction's starting index.
        for index, current_reaction_index in enumerate(reactions_index):
            # Status 1: flag indicating whether this reaction should be kept (all reactants are key species).
            statu_1 = False
            # Status 2: indicates whether the current reaction is the last one (used to determine the writing range endpoint).
            statu_2 = len(reactions_index) - index # Number of remaining reactions (including current).

            # Iterate through the net stoichiometry dictionary of the current reaction (keys are species names, values are net coefficients).
            for key, _ in self.reactions[index]['net_stoic'].items():
                # Check whether the current reactant is in the key species list.
                statu_1 = True if key in key_species_set else False

            # If all reactants are key species and there are subsequent reactions (not the last one).
            if statu_1 and statu_2>1:
                # Starting index of the next reaction.
                next_reaction_index = reactions_index[index + 1]
                # Write all lines from the current reaction line up to (but not including) the next reaction line.
                for line in all_lines[current_reaction_index:next_reaction_index]:
                    reduction_mech.write(line + '\n')

            # If all reactants are key species and this is the last reaction.
            if statu_1 and statu_2==1:
                # Write all lines from the current reaction line to the end of the file.
                for line in all_lines[current_reaction_index:]:
                    reduction_mech.write(line + '\n')

            if statu_1:
                reductional_reactions_count += 1

        reduction_mech.close()

        original_reactions_num = len(self.reactions)
        reductional_reactions_num = reductional_reactions_count
        reduction_rate = (original_reactions_num - reductional_reactions_num) / original_reactions_num

        print(f'Successfully generated reduced mechanism, reduction rate: {reduction_rate:.4f}.')