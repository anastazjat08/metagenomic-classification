from sketching import *
import argparse as ap
import csv

from time import perf_counter
import tracemalloc

# Parameters
# TODO: searching of the best
k = 21
s = 1000 # now it is set for Fraq minhash

def main():
    parser = ap.ArgumentParser(description="Classifier for metagenomic data based on sketches")
    parser.add_argument("train", help="TSV file with training data")
    parser.add_argument("test", help="TSV file with testing data")
    parser.add_argument("output", help="TSV file with result of classifier")

    args = parser.parse_args()

    # Read training files
    training = {} # fasta:country
    with open(args.train, "r") as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)

        for row in reader:
            training[row[0]] = row[1]

    # Read testing files
    testing = [] # fasta
    with open(args.test, "r") as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)

        for row in reader:
            testing.append(row[0])

    # Building training sketches
    training_sketches = {} # fasta:sketch
    for fasta, _ in training.items():
        hashes = get_hash(fasta, k)
        sketch = fraq_minhash_sketch(hashes, s)
        #sketch = bottom_minhash_sketch(hashes, s)
        training_sketches[fasta] = sketch

    # Building testing sketches
    testing_sketches = {} # fasta:sketch
    for fasta in testing:
        hashes = get_hash(fasta, k)
        sketch = fraq_minhash_sketch(hashes, s)
        testing_sketches[fasta] = sketch


# if __name__ == "__main__":

#     # Runtime
#     start = perf_counter()
#     main()
#     runtime = perf_counter() - start

#     # Memory
#     tracemalloc.start()
#     main()
#     _, peak = tracemalloc.get_traced_memory()
#     tracemalloc.stop()

#     print("\n--- Benchmark results ---")
#     print(f"Runtime: {runtime:.3f} s")
#     print(f"Runtime: {runtime / 60:.3f} min")
#     print(f"Peak memory: {peak / 1024**2:.3f} MiB")

    