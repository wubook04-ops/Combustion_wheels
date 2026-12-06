import numpy as np
import pandas as pd
import os
import matplotlib.pyplot as plt
import time

class MarkovStateModelAnalyzer:
    def __init__(self, state_indices, time_points, probability_save_path, sampling_interval=None):
        self.state_indices = state_indices
        self.time_points = time_points
        self.sampling_interval = sampling_interval
        self.probability_save_path = probability_save_path
        self.total_states = []
        self.count_matrix = []
        self.count_matrices = []
        self.prob_matrices = []
        self.eigenvalues_list = []
        self.real_eigenvalues_list = []
        self.imag_eigenvalues_list = []
        self.state_matrix = None
        self.prob_matrix = None
        self.tau_matrix = None

    def assign_state_ids_to_signatures(self):
        """
        Collect unique community grouping signatures from all trajectories' state_indices,
        and store them in self.total_states (sorted), preparing for subsequent global state ID assignment.

        Iterates over self.state_indices (each element is a dict with signatures as keys
            and lists of time-point indices as values). Adds each key (signature) to
        self.total_states (automatically deduplicated). Finally sorts all unique signatures
        lexicographically.
        """

        # Iterate over each trajectory's state_indices dictionary.
        for state_indice in self.state_indices:    #type: ignore
            # Iterate over each signature (key) and its associated time-point index list (value).
            for key, value in state_indice.items():
                if key not in self.total_states:
                    self.total_states.append(key)
        self.total_states.sort()

    def build_state_matrix(self):
        """
        Build a state matrix where rows correspond to trajectories (or partitions)
        and columns correspond to time points. Each entry is the global state ID
        assigned to that trajectory at that time point.

        Returns:
            numpy.ndarray: An integer matrix of shape (num_trajectories, num_times).
        """

        # Number of trajectories and total time points.
        num_trajectories = len(self.state_indices)
        num_times = len(self.time_points)
        # Initialize a zero matrix with integer dtype.
        self.state_matrix = np.full((num_trajectories, num_times), -1, dtype=int)

        # Iterate over each trajectory's state index dictionary.
        for trajectories_idx, state_indice in enumerate(self.state_indices):    #type: ignore
            # Iterate over each signature and its list of time-point indices.
            for signature, time_indices in state_indice.items():
                # Look up the global state ID for this signature.
                state_id = self.total_states.index(signature)
                # Fill the state ID into the corresponding positions in the matrix.
                for t_idx in time_indices:
                    self.state_matrix[trajectories_idx, t_idx] = state_id

    def compute_transition_count_matrix(self):
        """
        Compute the state transition count matrix based on the sliding window method.

        Iterates over each trajectory's state sequence. For each time point, according to
        the set sampling interval (lag steps), counts the number of transitions from the
        current state to the state after the lag steps, and fills the count matrix.

        The rows and columns of the count matrix are indexed by global state IDs
        (defined by self.total_states). Element C[i][j] represents the number of
        transitions from state i to state j.

        Prerequisites:
            - self.time_points: list of time points (used for length validation)
            - self.sampling_interval: lag steps (positive integer)
            - self.state_matrix: state matrix of shape (num_trajectories, num_time_points),
              entries are global state IDs
            - self.total_states: ordered list of all unique signatures
        """

        # Check if sampling interval exceeds total number of time points; print error if so.
        if len(self.time_points) - self.sampling_interval < 0:
            print(f'Sampling interval cannot exceed the total number of time points ({len(self.time_points)}).'
                  f' Please enter a value smaller than the sample length!')

        else:
            # Initialize count matrix of size (num_states x num_states) with integer dtype.
            self.count_matrix = np.zeros((len(self.total_states), len(self.total_states)), dtype=int)
            # Iterate over each trajectory's state sequence.
            for state_seq in self.state_matrix:    # state_seq is a list of state IDs for one trajectory
                seq_len = len(state_seq)    # Length of current trajectory (number of time points)
                # Sliding window: from first time point to the (last - sampling_interval)th point.
                for i in range(seq_len - self.sampling_interval):
                    from_state = state_seq[i]    # Starting state ID
                    to_state = state_seq[i + self.sampling_interval]    # Target state ID after lag
                    self.count_matrix[from_state, to_state] += 1    # Increment count

    def compute_transition_probability_matrix(self):
        """
        Compute the transition probability matrix from the count matrix.

        For each row of the count matrix, divide every element by the row sum,
        yielding the probability P(i→j) of transitioning from state i to state j.
        If a row sum is zero (the state never appears as a starting state),
        the corresponding row remains all zeros.
        """

        # Initialize probability matrix with float dtype to store decimal probabilities.
        self.prob_matrix = np.zeros((len(self.total_states), len(self.total_states)), dtype=float)
        # Compute row sums (total outgoing transitions from each state).
        row_sums = self.count_matrix.sum(axis=1)
        # Normalize each row.
        for index_row, row_sum in enumerate(row_sums):
            if row_sum != 0:    # Avoid division by zero
                self.prob_matrix[index_row] = self.count_matrix[index_row] / row_sum

    def compute_all_lag_matrices(self):
        """
        Generate transition count matrices and probability matrices for all lag steps
        from 1 to max_lag.

        Function description:
            1. For each lag step, iterate through all trajectory state sequences,
               count the number of transitions from each state to every other state
               after lag steps, producing a count matrix (integer).
            2. Normalize each row of the count matrix to obtain a probability matrix
               (float), where each row either sums to 1 or remains all zeros.
            3. Append the count matrix and probability matrix for each lag to
               self.count_matrices and self.prob_matrices respectively.

        Prerequisites:
            - self.time_points: list of time points (used to determine max_lag)
            - self.state_matrix: ndarray of shape (num_trajectories, num_time_points),
              containing global state IDs
            - self.total_states: ordered list of all unique signatures (determines matrix size)

        Postconditions:
            - self.count_matrices: list of int ndarrays, length = max_lag
            - self.prob_matrices:  list of float ndarrays, length = max_lag

        Notes:
            - max_lag is set to min(total_time_points - 1, 20) to avoid excessive matrices.
            - All-zero rows in the probability matrix remain unchanged (states never visited).
        """

        # Limit maximum lag to prevent generating too many matrices.
        max_lag = min(len(self.time_points) - 1, 20)  # 防止过大

        for lag in range(1, max_lag + 1):
            num_states = len(self.total_states)
            # Initialize count matrix for current lag (integer type).
            count_matrix = np.zeros((num_states, num_states), dtype=int)

            # Traverse each trajectory to count transitions.
            for state_seq in self.state_matrix:
                seq_len = len(state_seq)
                for i in range(seq_len - lag):
                    from_state = state_seq[i]    # Starting state ID
                    to_state = state_seq[i + lag]    # State ID after lag steps
                    # Skipping the -1 value.
                    if from_state < 0 or to_state < 0:
                        continue
                    count_matrix[from_state, to_state] += 1

            # Build probability matrix from count matrix (float type).
            prob_matrix = np.zeros((num_states, num_states), dtype=float)
            row_sums = count_matrix.sum(axis=1)     # Total count per row
            for index_row, row_sum in enumerate(row_sums):
                if row_sum != 0:    # Avoid division by zero
                    prob_matrix[index_row] = count_matrix[index_row] / row_sum
            # Save matrices for this lag.
            self.prob_matrices.append(prob_matrix)
            self.count_matrices.append(count_matrix)

    def save_probability_matrices(self):
        """
        Save probability matrices to CSV files.

        If self.prob_matrices is a list (multiple lags), each matrix is saved to
        a separate file named "probability_matrix_lag_{lag}.csv".
        If it is a single ndarray (backward compatibility), it is saved to
        "probability_matrix.csv".

        All files are written to self.probability_save_path.
        Rows and columns are labeled with state indices (State_0, State_1, ...).
        """

        # Ensure output directory exists
        os.makedirs(self.probability_save_path, exist_ok=True)

        if isinstance(self.prob_matrices, list):
            # Multi-lag case: save one CSV per lag
            for lag_idx, prob_matrix in enumerate(self.prob_matrices, start=1):
                df = pd.DataFrame(
                    prob_matrix,
                    index=[f"State_{i}" for i in range(prob_matrix.shape[0])],
                    columns=[f"State_{j}" for j in range(prob_matrix.shape[1])]
                )
                filename = f"probability_matrix_lag_{lag_idx}.csv"
                filepath = os.path.join(self.probability_save_path, filename)
                df.to_csv(filepath, float_format="%.6f")
                print(f"Saved: {filepath}")

    def compute_eigenvalues(self):
        """
        Compute eigenvalues for all lag probability matrices, sorted by magnitude in descending order.

        Iterates over each probability matrix in self.prob_matrices, computes eigenvalues using
        np.linalg.eigvals, sorts them by absolute value (magnitude) descending, stores the sorted
        arrays in self.eigenvalues_list, and prints a summary for each lag.

        Prerequisites:
            - self.prob_matrices: list of 2D ndarrays (probability matrices for each lag)

        Postconditions:
            - self.eigenvalues_list: list of complex ndarrays (eigenvalues sorted by |λ| descending)
        """

        # Loop over each lag's probability matrix.
        for lag_idx, prob_matrix in enumerate(self.prob_matrices):
            # Compute all eigenvalues of the probability matrix (returns complex array).
            eigenvalues = np.linalg.eigvals(prob_matrix)

            # Get sorting indices by magnitude (absolute value) in descending order.
            idx = np.argsort(-np.abs(eigenvalues))
            # Apply sorting to obtain eigenvalues sorted by magnitude descending.
            eigenvalues_sorted = eigenvalues[idx]
            # Store sorted eigenvalues for later use.
            self.eigenvalues_list.append(eigenvalues_sorted)
            self.real_eigenvalues_list.append(np.real(eigenvalues_sorted))
            self.imag_eigenvalues_list.append(np.imag(eigenvalues_sorted))

            # Print eigenvalue summary for current lag.
            print(f"Lag {lag_idx + 1} eigenvalues:")
            for i, ev in enumerate(eigenvalues_sorted):
                print(f"  λ{i} = {ev.real:+.6f} {ev.imag:+.6f}j   |λ| = {abs(ev):.6f}")

    def calculate_relaxation_times(self):
        """
        Compute the relaxation time matrix for all lag steps.

        Iterates over each lag's eigenvalue array in self.eigenvalues_list,
        calculates the relaxation time for each valid eigenvalue (0 < |λ| < 1)
        using the formula τ = -t_lag / ln(|λ|), and stores the result in
        self.tau_matrix (shape: n_lags × max_cols, invalid entries filled with NaN).
        """

        # Obtain the sampling interval (physical time) from the time points array.
        time_step = self.time_points[1] - self.time_points[0]
        # Number of lag steps.
        n_lags = len(self.eigenvalues_list)

        # Determine the maximum number of eigenvalues across all lags (matrix width).
        max_cols = max(len(ev) for ev in self.eigenvalues_list)
        # Initialize the relaxation time matrix with NaN.
        self.tau_matrix = np.full((n_lags, max_cols), np.nan)

        eigenvalue_tolerance = 1e-10
        # Process each lag (row).
        for row, eigenvalues in enumerate(self.eigenvalues_list):
            # Physical lag time: t_lag = (lag index + 1) × sampling interval.
            t_lag = time_step * (row+1)
            # Compute magnitudes of all eigenvalues.
            mags = np.abs(eigenvalues)
            # Process each eigenvalue (column).
            for col, mag in enumerate(mags):
                # Only consider eigenvalues with 0 < |λ| < 1.
                if 0< mag <1 and not np.isclose(mag, 1.0, rtol=0.0, atol=eigenvalue_tolerance):
                    # Relaxation time formula: τ = -t_lag / ln(|λ|).
                    self.tau_matrix[row, col] = -t_lag / (np.log(mag))

    def plot_relaxation_curves(self):
        """
        Plot relaxation time curves against lag time for each eigenvalue rank.

        Iterates over each column of self.tau_matrix (each column corresponds to the
        k-th eigenvalue sorted by descending magnitude within each lag). Valid
        (non-NaN) data points are plotted as connected markers. Columns entirely
        filled with NaN (e.g., steady-state λ=1 or degenerate λ=0 positions) are
        automatically skipped.

        Note: Column indices only indicate the magnitude rank within a single lag;
        they do **not** guarantee correspondence to the same physical mode across
        different lags. This plot is intended for exploratory observation only and
        should not be used alone to assess plateau formation.
        """

        # Sampling interval (physical time difference between consecutive time points).
        time_step = self.time_points[1] - self.time_points[0]
        # Total number of lag steps.
        n_lags = len(self.eigenvalues_list)
        # Physical lag time for each step: (step index) × sampling interval.
        lag_times = np.array([time_step * (i + 1) for i in range(n_lags)])

        fig, ax = plt.subplots(figsize=(6, 4))

        # Iterate over each column (eigenvalue rank).
        for col in range(self.tau_matrix.shape[1]):
            col_data = self.tau_matrix[:, col]
            # Mask indicating non-NaN entries (valid relaxation times).
            mask = ~np.isnan(col_data)
            # Skip columns with no valid data.
            if not np.any(mask):
                continue  # 该列全为 NaN，跳过
            ax.plot(lag_times[mask], col_data[mask], 'o-',
                    label=f'Rank {col}')

        ax.set_xlabel('Lag time (s)')
        ax.set_ylabel('Relaxation time (s)')
        ax.set_title('Relaxation time vs Lag time')
        ax.legend()
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        plt.show()

    def main(self):
        self.assign_state_ids_to_signatures()
        self.build_state_matrix()
        self.compute_all_lag_matrices()
        self.save_probability_matrices()
        self.compute_eigenvalues()
        self.calculate_relaxation_times()
        self.plot_relaxation_curves()

class Main:
    def __init__(self, mechanism_file_path, therm_file_path, output_file_path, partition_save_path, start_time,
                 end_time, threshold, reaction_pressures, reaction_temperatures, n_file):
        self.mechanism_file_path = mechanism_file_path
        self.therm_file_path = therm_file_path
        self.output_file_path = output_file_path
        self.partition_save_path = partition_save_path
        self.start_time = start_time
        self.end_time = end_time
        self.threshold = threshold
        self.reaction_pressures = reaction_pressures
        self.reaction_temperatures = reaction_temperatures
        self.n_file = n_file

    def main(self):
        from community_structure_analysis import Main
        a = Main(mechanism_file_path=self.mechanism_file_path, therm_file_path=self.therm_file_path, output_file_path=self.output_file_path,
        partition_save_path=self.partition_save_path, start_time=self.start_time, end_time=self.end_time, threshold=self.threshold,
        reaction_pressures=self.reaction_pressures, reaction_temperatures=self.reaction_temperatures, n_file=self.n_file).main()
        MarkovStateModelAnalyzer(state_indices=a[0], time_points=a[1], probability_save_path=self.partition_save_path).main()

if __name__ == "__main__":
    Mechanism_file_path = "DataFile/grimech30.dat"
    Therm_file_path = "DataFile/thermo30.dat"
    Output_file_path = "mechanism_preprocessing_output"
    Partition_save_path = 'community_output'
    Start_time = 1e-5
    End_time = 2e-3
    Threshold = 0.02
    Reaction_temperatures = [1500, 1600, 1700, 1800]
    Reaction_pressures = [1e5, 2e5, 3e5, 4e5, 5e5, 6e5, 7e5, 8e5, 9e5, 1e6]
    N_file = 6

    total_start = time.time()
    Main(mechanism_file_path=Mechanism_file_path, therm_file_path=Therm_file_path, output_file_path=Output_file_path,
         partition_save_path=Partition_save_path, start_time=Start_time, end_time=End_time, threshold=Threshold,
         reaction_temperatures=Reaction_temperatures, reaction_pressures=Reaction_pressures, n_file=N_file).main()

    total_end = time.time()
    print(f"[TOTAL] All conditions processed in {total_end - total_start:.2f}s")