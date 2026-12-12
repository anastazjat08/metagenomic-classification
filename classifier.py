from sketching import get_hash, fraq_minhash_sketch, bottom_minhash_sketch
import argparse as ap
import csv
import os

from time import perf_counter
import tracemalloc

# Parameters
# TODO: searching of the best
k = 21
s = 10 # set for Fraq minhash

def read_data(train_file, test_file):

    train_dir = os.path.dirname(train_file)
    test_dir = os.path.dirname(test_file)

    # Read training files
    training = {} # fasta path:country
    with open(train_file, "r") as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader)

        for row in reader:
            training[os.path.join(train_dir, row[0])] = row[1]

    # Read testing files
    testing = {} # fasta name (as in the TSV file, used in the output):fasta path
    with open(test_file, "r") as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader)

        for row in reader:
            testing[row[0]] = os.path.join(test_dir, row[0])

    return training, testing


def sketches(training, testing):
    
    # Build one sketch per city
    city_sketches = {} # city:sketch
    for fasta, city in training.items():
        hashes = get_hash(fasta, k)
        sketch = fraq_minhash_sketch(hashes, s)
        #sketch = bottom_minhash_sketch(hashes, s)

        if city not in city_sketches:
            city_sketches[city] = sketch
        else:
            city_sketches[city].update(sketch) # merge sketches for the same city

    # Building testing sketches
    testing_sketches = {} # fasta:sketch
    for fasta, path in testing.items():
        hashes = get_hash(path, k)
        sketch = fraq_minhash_sketch(hashes, s)
        #sketch = bottom_minhash_sketch(hashes, s)
        testing_sketches[fasta] = sketch

    return city_sketches, testing_sketches


def jaccard_similarity(sketch1, sketch2):
    intersection = len(sketch1.intersection(sketch2))
    union = len(sketch1.union(sketch2))
    return intersection / union if union != 0 else 0


def sim_and_claassify(testing_sketches, city_sketches):
    # Similarity calculation and classification
    results = [] # (fasta, {city: similarity})

    for test_fasta, test_sketch in testing_sketches.items():

        cities_similarity = {}

        # Variant A: compare to the merged city sketch
        for city, city_sketch in city_sketches.items():
            similarity = jaccard_similarity(test_sketch, city_sketch)
            cities_similarity[city] = similarity

        results.append((test_fasta, cities_similarity))

    return results

def save_results(results, cities, output_file):
    # Write results to output file
    with open(output_file, "w", newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(["fasta_file"] + cities)

        for fasta, cities_sim in results:
            values = [cities_sim[city] for city in cities]
            total = sum(values)
            if total > 0:
                values = [v / total for v in values]
            writer.writerow([fasta] + values)

def main():
    parser = ap.ArgumentParser(description="Classifier for metagenomic data based on sketches")
    parser.add_argument("train", help="TSV file with training data")
    parser.add_argument("test", help="TSV file with testing data")
    parser.add_argument("output", help="TSV file with result of classifier")

    args = parser.parse_args()

    # Read training and testing data
    training, testing = read_data(args.train, args.test)

    # Build sketches
    city_sketches, testing_sketches = sketches(training, testing)

    # Similarity calculation and classification
    results = sim_and_claassify(testing_sketches, city_sketches)

    # Save results
    cities = sorted(set(training.values()))
    save_results(results, cities, args.output)
            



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

    