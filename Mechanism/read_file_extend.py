import pandas as pd


class ReadFileExtend:
    """
    File reading and preprocessing class.
    Supports reading a single file (CSV/XLSX) or a list of files,
    automatically detects encoding (CSV), and merges multiple files into one DataFrame.
    """

    def __init__(self, file_path):
        """
        Initialize the reader.

        :param file_path: str or list[str]
            Single file path, or a list of file paths.
        """
        self.file_path = file_path  # File path (string or list)
        self.extend = None  # File extension (lowercase)
        self.df = None  # Unused, kept for compatibility
        self.data = None  # DataFrame after reading (single or merged)

    def load_and_process_file(self):
        """
        Entry method: selects reading mode based on the type of file_path.

        :return: bool indicating success
        """
        # Check if file_path is a list (multiple files)
        if isinstance(self.file_path, list):
            return self._load_multiple_files()
        else:
            return self._load_single_file()

    def _load_single_file(self):
        """
        Read a single file (CSV or XLSX).

        Workflow:
            1. Extract extension and convert to lowercase
            2. Choose reading engine based on extension
            3. Try utf-8/gbk encoding for CSV
            4. Check data non-empty, print basic info

        :return: bool indicating success
        """
        self.extend = self.file_path.split('.')[-1].lower()  # Get extension (lowercase)
        try:
            # ---------- Choose reading method based on extension ----------
            if self.extend == 'csv':
                print(f'Reading CSV format file: {self.file_path}')
                encodings = ['utf-8', 'gbk']
                for encoding in encodings:
                    try:
                        self.data = pd.read_csv(self.file_path, encoding=encoding)
                        print(f'Successfully read the file. Encoding: {encoding}')
                        break
                    except UnicodeDecodeError:
                        continue
                if self.data is None:
                    print('Unable to decode the file. Please check the file encoding.')
                    return False
            elif self.extend == 'xlsx':
                print(f'Reading XLSX format file: {self.file_path}')
                try:
                    self.data = pd.read_excel(self.file_path, engine="openpyxl")
                    print('Successfully read the file.')
                except Exception as e:
                    print(f'Error reading Excel file: {e}')
                    return False
            else:
                print('Please input the rate file in CSV/XLSX format.')
                return False

            # ---------- Check if data is empty ----------
            if self.data is None or self.data.empty:
                print('The file is empty or could not be read.')
                return False

            # ---------- Print data overview ----------
            print(f'\nData shape: {self.data.shape}')
            print(f'Column names: {list(self.data.columns)}')
            print('\nFirst 5 rows preview: ')
            print(self.data.head())
            return True

        except FileNotFoundError:
            print(f'File not found: {self.file_path}')
            return False
        except Exception as e:
            print(f'Error reading file: {e}')
            return False

    def _load_multiple_files(self):
        """
        Batch read multiple files and concatenate horizontally (axis=1).

        Note:
            - Each file must have the same number of rows, otherwise NaN will appear.
            - After concatenation, duplicate column names may occur (e.g., multiple Time_(sec) columns),
              so subsequent processing should handle deduplication or take the first column.
            - The original comment said "vertical concatenation" but actually uses axis=1 (horizontal);
              here we keep the original logic and only add explanatory comments.

        :return: bool whether at least one file was successfully read
        """
        dfs = []  # List to store DataFrames from each file
        for fp in self.file_path:
            # Create a temporary reader for each file, reuse single-file reading logic
            single_reader = ReadFileExtend(fp)
            success = single_reader._load_single_file()
            if not success:
                print(f'Skipping failed file: {fp}')
                continue
            dfs.append(single_reader.data)

        if not dfs:
            print('No valid files were read.')
            return False

        # Horizontal concatenation (axis=1): increases columns, keeps rows unchanged
        self.data = pd.concat(dfs, axis=1)
        print(f'\nMerged data shape: {self.data.shape}')
        print(f'Total files merged: {len(dfs)}')
        print(f'Columns: {list(self.data.columns)}')
        print('\nFirst 5 rows of merged data:')
        print(self.data.head())
        return True