from sketching import get_hash, fraq_minhash_sketch, bottom_minhash_sketch
import argparse as ap
import csv

from time import perf_counter
import tracemalloc

# Parameters
# TODO: searching of the best
k = 30
s = 1000 # now it is set for Fraq minhash

def jaccard_similarity(sketch1, sketch2):
    intersection = len(sketch1.intersection(sketch2))
    union = len(sketch1.union(sketch2))
    return intersection / union if union != 0 else 0

def cointainment_coefficient(sketch1, sketch2):
    intersection = len(sketch1.intersection(sketch2))
    return intersection / len(sketch1) if len(sketch1) != 0 else 0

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

    # Building training sketches
    training_sketches = {} # fasta:sketch
    for fasta, _ in training.items():
        hashes = get_hash(fasta, k)
        #sketch = fraq_minhash_sketch(hashes, s)
        sketch = bottom_minhash_sketch(hashes, s)
        training_sketches[fasta] = sketch

    # Building testing sketches
    testing_sketches = {} # fasta:sketch
    for fasta in testing:
        hashes = get_hash(fasta, k)
        #sketch = fraq_minhash_sketch(hashes, s)
        sketch = bottom_minhash_sketch(hashes, s)
        testing_sketches[fasta] = sketch

    # Similarity calculation and classification
    results = [] # (fasta, {city: similarity})

    for test_fasta, test_sketch in testing_sketches.items():

        cities_similarity = {}

        for train_fasta, train_sketch in training_sketches.items():
            similarity = jaccard_similarity(test_sketch, train_sketch)
            #similarity = cointainment_coefficient(test_sketch, train_sketch)

            city = training[train_fasta]
            if city not in cities_similarity:
                cities_similarity[city] = similarity
            else:
                cities_similarity[city] = max(cities_similarity[city], similarity) # keep the best similarity for each city

        results.append((test_fasta, cities_similarity))

    # Write results to output file
    cities = sorted(set(training.values()))
    with open(args.output, "w", newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(["fasta_file"] + cities)

        for fasta, cities_sim in results:
            row = [fasta] + [cities_sim[city] for city in cities]
            writer.writerow(row)
            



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

    