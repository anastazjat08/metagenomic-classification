from sketching import get_hash, fraq_minhash_sketch
import argparse as ap
import csv
import numpy as np

"""
    Module for classifying test data using sketching
"""

# Sketching parameters
k = 21
s = 1000

def read_data(train_file, test_file):
    '''
    Read training and testing data from TSV files
    '''
    training = {}

    with open(train_file, "r") as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader) #header

        for row in reader:
            training[row[0]] = row[1]

    testing = []

    with open(test_file, "r") as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader) # header

        for row in reader:
            testing.append(row[0])

    return training, testing

def build_city_sketch(city_sketches, city, sketch):
    '''
    Add sample's sketch to the corresponding city in the dictionary
    '''
    if city not in city_sketches:
        city_sketches[city] = sketch
    else:
        city_sketches[city] = np.union1d(city_sketches[city], sketch)

def jaccard_similarity(sketch1, sketch2):
    '''
    Calculate Jaccard similarity between two sketches
    '''
    intersection = np.intersect1d(sketch1, sketch2, assume_unique=True).size
    union = sketch1.size + sketch2.size - intersection

    return intersection / union if union != 0 else 0

def classify(test_sketch, city_sketches):
    '''
    Compare a testing sketch to city sketches
    and normalize similarity scores
    '''
    values = [jaccard_similarity(test_sketch, city_sketch)
              for city_sketch in city_sketches.values()]

    total = sum(values)
    if total > 0:
        values = [v / total for v in values]

    return values

def main():
    parser = ap.ArgumentParser(description="Classifier for metagenomic data based on sketches")
    parser.add_argument("train", help="TSV file with training data")
    parser.add_argument("test", help="TSV file with testing data")
    parser.add_argument("output", help="TSV file with result of classifier")
    args = parser.parse_args()

    training, testing = read_data(args.train, args.test)

    # Build one sketch per city
    city_sketches = {}

    for fasta, city in training.items():
        hashes = get_hash(fasta, k)
        sketch = fraq_minhash_sketch(hashes, s)

        build_city_sketch(city_sketches, city, sketch)

    # Sketch an classify testing samples one by one
    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["fasta_file"] + list(city_sketches.keys()))

        for fasta in testing:
            hashes = get_hash(fasta, k)
            test_sketch = fraq_minhash_sketch(hashes, s)
            values = classify(test_sketch, city_sketches)
            
            writer.writerow([fasta] + values)


if __name__ == "__main__":
    main()