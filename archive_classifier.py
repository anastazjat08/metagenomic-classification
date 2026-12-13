from sketching import get_hash, fraq_minhash_sketch
import argparse as ap
import csv
import numpy as np

from time import perf_counter
import tracemalloc

# Parameters
# TODO: searching of the best
k = 21
s = 1000 # set for Fraq minhash

def jaccard_similarity(sketch1, sketch2):
    intersection = np.intersect1d(sketch1, sketch2, assume_unique=True).size
    union = sketch1.size + sketch2.size - intersection
    return intersection / union if union != 0 else 0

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
        next(reader)

        for row in reader:
            training[row[0]] = row[1]

    # Read testing files
    testing = [] # fasta
    with open(args.test, "r") as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader)

        for row in reader:
            testing.append(row[0])


    # Build one sketch per city
    city_sketches = {} # city:sketch
    for fasta, city in training.items():
        hashes = get_hash(fasta, k)
        sketch = fraq_minhash_sketch(hashes, s)
        #sketch = bottom_minhash_sketch(hashes, s)

        if city not in city_sketches:
            city_sketches[city] = sketch
        else:
            city_sketches[city] = np.union1d(city_sketches[city], sketch) # merge sketches for the same city

    # Building testing sketches and classifying one by one
    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["fasta_file"] + list(city_sketches.keys()))

        for fasta in testing:
            hashes = get_hash(fasta, k)
            test_sketch = fraq_minhash_sketch(hashes, s)

            values = [jaccard_similarity(test_sketch, city_sketches[city])
                      for city in city_sketches.keys()]

            # Normalization
            total = sum(values)
            if total > 0:
                values = [v/total for v in values]

            writer.writerow([fasta] + values)

if __name__ == "__main__":
    main()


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

    