from sketching import read_fasta, extract_canonical_kmer, kmer2hash
from classifier import k, s, read_data, sim_and_claassify, save_results
import argparse as ap
import csv

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
import matplotlib.pyplot as plt

"""
    Performance of the classifier on downsampled data:
    - training data downsampled, testing data in full
    - testing data downsampled, training data in full

    Every FASTA file is hashed only once. For each read we store the hashes
    below the FracMinHash threshold, so a sketch of a random subset of reads
    is built from the stored hashes instead of re-hashing the whole file.

    Output:
    <out>_output.tsv: classifier output of the last run
    <out>_results.tsv: one line per experiment / ratio / repetition
    <out>_train.png: mean +- s.d. of the average AUC-ROC, training data downsampled
    <out>_test.png: mean +- s.d. of the average AUC-ROC, testing data downsampled
"""

# Parameters (k and s are taken from classifier.py)
ratios = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
reps = 5 # repetitions per ratio

def fraq_minhash_read_hashes(fasta, k, s):
    '''
    Like fraq_minhash_sketch, but remembers from which read each hash comes.
    Returns (number of reads, read index of each hash, hashes).
    '''
    threshold = (2**64)//s # maximum H is 2**64 because we use mmh3.hash64
    read_ids = []
    hashes = []
    n_reads = 0

    for i, read in enumerate(read_fasta(fasta)):
        n_reads += 1
        for kmer in extract_canonical_kmer(read, k):
            h = kmer2hash(kmer)
            if h <= threshold:
                read_ids.append(i)
                hashes.append(h)

    return n_reads, np.array(read_ids, dtype=np.int64), np.array(hashes, dtype=np.uint64)

def downsampled_sketch(sample, ratio, rng):
    '''
    FracMinHash sketch of a random subset of ratio * n_reads reads
    (drawn without replacement)
    '''
    n_reads, read_ids, hashes = sample

    chosen = np.zeros(n_reads, dtype=bool)
    chosen[rng.choice(n_reads, size=round(ratio * n_reads), replace=False)] = True

    return np.unique(hashes[chosen[read_ids]]) # sketch as a sorted array of unique hashes

def merge_city_sketches(training, training_sketches):
    '''
    One sketch per city, the same as in sketches() in classifier.py,
    but from already computed sketches of the training files
    '''
    city_sketches = {} # city:sketch
    for fasta, city in training.items():
        sketch = training_sketches[fasta]

        if city not in city_sketches:
            city_sketches[city] = sketch
        else:
            city_sketches[city] = np.union1d(city_sketches[city], sketch) # merge sketches for the same city

    return city_sketches


def calculate_auc_roc(output_file, ground_truth_file):
    '''
    The same calculation as in evaluate.py
    '''
    output = pd.read_csv(output_file, sep='\t')
    ground_truth = pd.read_csv(ground_truth_file, sep='\t')

    # Ensure that FASTA files match
    if not all(output.iloc[:, 0] == ground_truth.iloc[:, 0]):
        raise ValueError("FASTA files in output and ground truth files do not match.")

    # Get the list of classes from the output file (excluding the column with FASTA file names)
    classes = output.columns[1:]

    # Calculate AUC-ROC for each class
    auc_scores = []
    for this_class in classes:
        # Ground truth binary labels for the current class
        true_labels = (ground_truth.iloc[:, 1] == this_class).astype(int)

        # Predicted values for the current class
        predicted_scores = output[this_class]

        # Calculate AUC-ROC if there is at least one positive and one negative label
        if true_labels.nunique() > 1:
            auc = roc_auc_score(true_labels, predicted_scores)
            auc_scores.append(auc)

    # Compute the average AUC-ROC
    average_auc = sum(auc_scores) / len(auc_scores) if auc_scores else 0
    return average_auc


def plot(results, experiment, path):

    titles = {"train": "Training data downsampled (testing data in full)",
              "test": "Testing data downsampled (training data in full)"}

    means = []
    sds = []
    for ratio in ratios:
        aucs = [auc for e, r, _, auc in results if e == experiment and r == ratio]
        means.append(np.mean(aucs))
        sds.append(np.std(aucs))

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.errorbar([100 * r for r in ratios], means, yerr=sds, marker="o", capsize=4)

    ax.set_xlabel("Reads kept in each dataset [%]")
    ax.set_ylabel("Average AUC-ROC (mean ± s.d.)")
    ax.set_title(titles[experiment])
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)

def main():
    parser = ap.ArgumentParser(description="Classifier performance on downsampled data")
    parser.add_argument("train", help="TSV file with training data")
    parser.add_argument("test", help="TSV file with testing data")
    parser.add_argument("ground_truth", help="TSV file with ground truth for testing data")
    parser.add_argument("--seed", type=int, default=42, help="random seed")
    parser.add_argument("--out", default="downsampling", help="prefix of output files")

    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)

    # Read training and testing data
    training, testing = read_data(args.train, args.test)
    cities = sorted(set(training.values()))
    output_file = f"{args.out}_output.tsv" # classifier output of the current run

    # Hashing every file once
    training_hashes = {} # fasta:(n_reads, read_ids, hashes)
    for fasta in training:
        training_hashes[fasta] = fraq_minhash_read_hashes(fasta, k, s)

    testing_hashes = {} # fasta:(n_reads, read_ids, hashes)
    for fasta, path in testing.items():
        testing_hashes[fasta] = fraq_minhash_read_hashes(path, k, s)

    # Full sketches (all reads)
    training_sketches = {fasta: np.unique(h) for fasta, (_, _, h) in training_hashes.items()}
    testing_sketches = {fasta: np.unique(h) for fasta, (_, _, h) in testing_hashes.items()}

    # Experiments
    results = [] # (experiment, ratio, rep, auc)
    for experiment in ["train", "test"]:
        for ratio in ratios:
            for rep in range(reps):

                if experiment == "train":
                    train_sketches = {fasta: downsampled_sketch(sample, ratio, rng)
                                      for fasta, sample in training_hashes.items()}
                    test_sketches = testing_sketches
                else:
                    train_sketches = training_sketches
                    test_sketches = {fasta: downsampled_sketch(sample, ratio, rng)
                                     for fasta, sample in testing_hashes.items()}

                # The same steps as in classifier.py
                city_sketches = merge_city_sketches(training, train_sketches)
                test_sketches = {fasta: test_sketches[fasta] for fasta in testing} # keep the order of the test file
                results_run = sim_and_claassify(test_sketches, city_sketches)
                save_results(results_run, cities, output_file)

                # The same evaluation as in evaluate.py
                auc = calculate_auc_roc(output_file, args.ground_truth)
                results.append((experiment, ratio, rep, auc))

            aucs = [a for e, r, _, a in results if e == experiment and r == ratio]
            
    # Write results to output file
    with open(f"{args.out}_results.tsv", "w", newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(["experiment", "ratio", "rep", "average_auc_roc"])

        for experiment, ratio, rep, auc in results:
            writer.writerow([experiment, ratio, rep, auc])

    plot(results, "train", f"{args.out}_train.png")
    plot(results, "test", f"{args.out}_test.png")


if __name__ == "__main__":
    main()
