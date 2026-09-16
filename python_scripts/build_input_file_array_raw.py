import sys
import csv

def extract_file_names(experiment_design) -> list[str]:

    with open(experiment_design, "r") as f:
        lines = list(f)

    separator = next(i for i, line in enumerate(lines)if not line.strip())

    filenames = set()
    column_name = "Spectra_Filepath"

    reader = csv.DictReader(lines[:separator], delimiter="\t")
    filenames = list(dict.fromkeys(row[column_name] for row in reader))

    return filenames
    

def main():

    experiment_design_file = sys.argv[1]

    files = extract_file_names(experiment_design_file)

    for filename in files:
        print(filename)

if __name__ == "__main__":
    main()
