import sys
import pickle
import gzip
import moments
from functools import reduce

def load_spectrum(spec_file):
    """
    Load moments.Spectrum object from a pickled file.
    The file can be either gzipped or not.
    
    Args:
        spec_file (str): Path to the gzipped or regular spectrum file.
        
    Returns:
        moments.Spectrum: Loaded spectrum object.
    """
    try:
        # Try opening the file as gzipped
        with gzip.open(spec_file, 'rb') as f:
            return pickle.load(f)
    except gzip.BadGzipFile:
        # If not gzipped, open as a regular pickle file
        with open(spec_file, 'rb') as f:
            return pickle.load(f)


def combine_spectrums(spec1, spec2):
    """
    Combine two Spectrum objects by adding their variants.
    
    Args:
        spec1 (moments.Spectrum): First spectrum object.
        spec2 (moments.Spectrum): Second spectrum object.
        
    Returns:
        moments.Spectrum: Combined spectrum object.
        
    Raises:
        ValueError: If the spectrums have different shapes or population IDs.
    """
    if spec1.shape != spec2.shape:
        raise ValueError(f'Spectrum shapes do not match: {spec1.shape} vs {spec2.shape}')
    
    if spec1.pop_ids != spec2.pop_ids:
        raise ValueError(f'Population IDs do not match: {spec1.pop_ids} vs {spec2.pop_ids}')
    
    return spec1 + spec2


def main(output_file, spectrum_files):
    """
    Main function to load, combine, and save spectrums.
    
    Args:
        output_file (str): Path to the output pickle file.
        spectrum_files (list of str): List of gzipped or regular spectrum file paths.
    """
    spectrums = [load_spectrum(file) for file in spectrum_files]
    combined_spectrum = reduce(combine_spectrums, spectrums)

    # Save the combined spectrum
    with open(output_file, 'wb') as outfile:
        pickle.dump(combined_spectrum, outfile)
    print(f"Combined spectrum saved to {output_file}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python <output-file.pkl> <sp1> <sp2> <sp3> ... <spN>")
        sys.exit(1)
    
    out_spectrum, *spec_files = sys.argv[1:]
    
    # Check if there are at least two input spectra
    if len(spec_files) < 2:
        print("Error: At least two spectrum files are required to combine.")
        sys.exit(1)

    main(out_spectrum, spec_files)

