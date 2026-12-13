from sketching import read_fasta, extract_canonical_kmer, kmer2hash
from classifier import k, s, read_data, build_city_sketch, classify
import argparse as ap
import csv
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
import matplotlib.pyplot as plt


"""
    Module for testing what is happening when:
        - we downsample training data
        - we downsample testing data
"""

ratios = np.arange(0.1, 1.1, 0.1) # from 10% to 100%, step 10%
reps = 5
seed = 123

def fraq_minhash_read_hashes(fasta, k, s):
    '''
    Like fraq_minhash_sketch, but remembers from which read each hash comes
    Returns (number of reads, read index of each hash, hashes)
    '''
    threshold = (2**64) // s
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

    read_ids = np.array(read_ids, dtype=np.uint64)
    hashes = np.array(hashes, dtype=np.uint64)

    return n_reads, read_ids, hashes

def downsampled_sketch(n_reads, read_ids, hashes, ratio, rng):
    '''
    Sketch of a random subset of ratio * n_reads reads (drawn without replacement)
    '''
    chosen = np.zeros(n_reads, dtype=bool)

    indices = rng.choice(n_reads, size=int(ratio * n_reads), replace=False)
    chosen[indices] = True

    return np.unique(hashes[chosen[read_ids]])

def build_city_sketches_dsamp(training, training_sketches):
    '''
    Build merged city sketches from downsampled training data
    '''
    city_sketches = {} # city:sketch

    for fasta, city in training.items():
        sketch = training_sketches[fasta]
        build_city_sketch(city_sketches, city, sketch)

    return city_sketches

def calculate_auc_roc(output_file, ground_truth_file):
    '''
    From evaluate.py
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

def plot_results(results, experiment):
    '''
    Plot mean AUC-ROC with standard deviation
    '''
    df = pd.DataFrame(results, columns=["experiment", "ratio", "rep", "auc"])
    df = df[df["experiment"] == experiment]

    mean = df.groupby("ratio")["auc"].mean()
    sd = df.groupby("ratio")["auc"].std()

    plt.figure(figsize=(8, 5))
    plt.plot(mean.index, mean, marker="o")
    plt.fill_between(mean.index, mean - sd, mean + sd, alpha=0.2)

    plt.xlabel("Fraction of reads retained")
    plt.ylabel("AUC-ROC (mean +- SD)")
    plt.title(f"{experiment} data downsampling")
    plt.xticks(ratios)
    plt.grid(alpha=0.2)

    plt.tight_layout()
    plt.savefig(f"dsamp_{experiment}.png", dpi=300)
    plt.close()

def main():
    parser = ap.ArgumentParser(description="Classifier performance on downsampled data")
    parser.add_argument("train", help="TSV file with training data")
    parser.add_argument("test", help="TSV file with testing data")
    parser.add_argument("ground_truth", help="TSV file with ground truth for testing data")
    args = parser.parse_args()

    rng = np.random.default_rng(seed)

    # Read training and testing data
    training, testing = read_data(args.train, args.test)

    # Hashing every file only once
    training_hashes = {} # fasta:(n_reads, read_ids, hashes)
    for fasta in training:
        training_hashes[fasta] = fraq_minhash_read_hashes(fasta, k, s)

    testing_hashes = {} # fasta:(n_reads, read_ids, hashes)
    for fasta in testing:
        testing_hashes[fasta] = fraq_minhash_read_hashes(fasta, k, s)

    # Full sketches
    training_sketches = {}
    for fasta, (n_reads, read_id, hashes) in training_hashes.items():
        training_sketches[fasta] = np.unique(hashes)

    testing_sketches = {}
    for fasta, (n_reads, read_id, hashes) in testing_hashes.items():
        testing_sketches[fasta] = np.unique(hashes)

    
    # Experiments
    results = [] # (experiment, ratio, rep, auc)
    for experiment in ['train', 'test']:
        for ratio in ratios:
            for rep in range(reps):
                                
                if experiment == 'train':
                    train_sketches = {fasta: downsampled_sketch(n_reads, read_id, hashes, ratio, rng)
                                      for fasta, (n_reads, read_id, hashes) in training_hashes.items()}
                    test_sketches = testing_sketches
                else:
                    train_sketches = training_sketches
                    test_sketches = {fasta: downsampled_sketch(n_reads, read_id, hashes, ratio, rng)
                                     for fasta, (n_reads, read_id, hashes) in testing_hashes.items()}

                city_sketches = build_city_sketches_dsamp(training, train_sketches)
                test_sketches = {fasta: test_sketches[fasta] for fasta in testing}

                # In one file save current experiment's classification results; overwriting
                with open("dsamp_preds.tsv", "w", newline='') as f:
                        writer = csv.writer(f, delimiter="\t")
                        writer.writerow(["fasta_file"] + list(city_sketches.keys()))

                        for fasta, sketch in test_sketches.items():
                            values = classify(sketch, city_sketches)
                            writer.writerow([fasta] + values)

                auc = calculate_auc_roc("dsamp_preds.tsv", args.ground_truth)

                results.append((experiment, ratio, rep + 1, auc))
    
    # Plot results
    plot_results(results, "train")
    plot_results(results, "test")


if __name__ == "__main__":
    main()            