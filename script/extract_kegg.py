import pandas as pd
import sys

def extract_kegg_table(input_file, output_file):
    try:
        # 1. Identify where the header starts
        header_line = 0
        with open(input_file, 'r') as f:
            for i, line in enumerate(f):
                if line.startswith('#query'):
                    header_line = i
                    break
        
        # 2. Read the file
        print(f"Reading {input_file}...")
        df = pd.read_csv(input_file, sep='\t', skiprows=header_line)

        # 3. Rename the query column
        df.rename(columns={'#query': 'GeneID'}, inplace=True)

        # 4. Select only the columns you requested
        # These match the headers in your eggNOG-mapper output
        target_columns = [
            'GeneID', 
            'KEGG_ko', 
            'KEGG_Pathway', 
            'KEGG_Module', 
            'KEGG_Reaction'
        ]
        
        # Filter the dataframe for these columns
        kegg_df = df[target_columns].copy()

        # 5. Clean the data (Optional: remove 'ko:' or 'map:' prefixes for cleaner visualization)
        # We replace the '-' (empty results) with empty strings for a cleaner look
        kegg_df.replace('-', '', inplace=True)

        # 6. Save to CSV (comma-separated) or TSV (tab-separated)
        kegg_df.to_csv(output_file, index=False, sep='\t')
        
        print(f"Success! Filtered KEGG data saved to: {output_file}")
        print("\nPreview of extracted data:")
        print(kegg_df.head())

    except KeyError as e:
        print(f"Error: Could not find column {e}. Check if your input file format matches.")
    except Exception as e:
        print(f"Error: {e}")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python extract_kegg_full.py <input_annotations> <output_tsv>")
    else:
        extract_kegg_table(sys.argv[1], sys.argv[2])