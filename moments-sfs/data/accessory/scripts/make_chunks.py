import os
import sys

import pandas as pd
import pybedtools


def main():
    # Get the number of chunks and destination directory from command-line arguments
    if len(sys.argv) != 4:
        print(
            "Usage: python script_name.py <number_of_chunks> <input_file> <destination_dir>"
        )
        sys.exit(1)

    chunks = int(sys.argv[1])
    file_path = sys.argv[2]
    destination_dir = sys.argv[3]

    # Ensure the destination directory exists
    if not os.path.exists(destination_dir):
        os.makedirs(destination_dir)

    # Load the data
    data = pd.read_csv(
        file_path, sep="\t", header=None, names=["chrom", "start", "end"]
    )

    # Calculate the number of rows per file
    total_rows = len(data)
    rows_per_file = total_rows // chunks

    # Create a list to hold each piece of the DataFrame and its corresponding pybedtools object
    split_data = []

    # Split the data into 'chunks' parts and store in the list
    for i in range(chunks):
        start_index = i * rows_per_file
        # For the last chunk, take all remaining rows
        if i == chunks - 1:
            end_index = total_rows
        else:
            end_index = (i + 1) * rows_per_file
        subset = data.iloc[start_index:end_index]
        split_data.append(subset)

        # Convert the subset DataFrame to a pybedtools object
        bedtools_obj = pybedtools.BedTool.from_dataframe(subset)
        bedtools_object = bedtools_obj.merge()

        # Save the merged BedTool object to a BED file in the destination directory
        output_file = os.path.join(destination_dir, f"chunk_{i+1}.bed")
        bedtools_object.saveas(output_file)

    # Test if putting back split_data together gives the original data
    reconstructed_data = pd.concat(split_data, ignore_index=True)

    # Check if the reconstructed data is the same as the original
    if reconstructed_data.equals(data):
        print("Success: The reconstructed data is identical to the original data.")
    else:
        print("Error: The reconstructed data is not identical to the original data.")


if __name__ == "__main__":
    main()
