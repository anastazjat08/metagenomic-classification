# Metagenomic Classification

Sketch-based classification of metagenomic samples.

The aim of the project is to classify metagenomic samples according to their geographical origin based on k-mer similarity.

## Project structure

| File | Description |
|---|---|
| `classifier.py` | Main pipeline for processing training and testing datasets. |
| `sketching.py` | FASTA parsing, canonical k-mer extraction, hashing and sketch generation. |
| `test_sketching.py` | Correctness tests for sketching functions. |
| `benchmark_sketching.py` | Runtime and memory usage benchmarks. |
| `requirements.txt` | Required Python libraries. |
| `downsample.py` | Evaluation of classifier performance on downsampled training and testing data. |

## Installation

Install the required Python libraries:

```bash
pip install -r requirements.txt
```

Alternatively:

```bash
pip install mmh3 pandas numpy scikit-learn matplotlib
```

## Usage

```bash
python classifier.py training_data.tsv testing_data.tsv output.tsv
```

### Input files

- `training_data.tsv` – FASTA file paths and corresponding class labels (cities).
- `testing_data.tsv` – FASTA file paths of samples to be classified.
- Sequencing reads should be provided as gzipped FASTA files (`.fasta.gz`).

Input data are not included in the repository. Make sure that the FASTA paths specified in the TSV files are accessible.

## Sketching

Each sample is processed independently using the following steps:

1. Stream sequencing reads from a gzipped FASTA file.
2. Extract canonical k-mers to ensure strand-independent representation.
3. Generate unsigned 64-bit hashes using MurmurHash3.
4. Select hash values using one of two sketching approaches:
   - **Bottom MinHash** – retain the `s` smallest unique hashes using a max-heap.
   - **FracMinHash** – retain approximately `1/s` of the distinct hashes using a fixed threshold.

The current FASTA parser assumes that each sequencing read is stored on a single line.

### Parameters

The sketching parameters can currently be modified in `classifier.py`:

| Parameter | Default | Description |
|---|---:|---|
| `k` | 21 | K-mer length. |
| `s` | 1000 | FracMinHash scaling factor. |

FracMinHash retains approximately 1/s of the distinct hash values.

## Classification

For each city, sketches of all corresponding training samples are merged
into a single reference sketch using the union of hash values.

Each testing sample is processed independently and compared against
all city sketches using Jaccard similarity.

The similarity scores are normalized so that they sum to 1
if at least one similarity score is non-zero.

Classification performance is evaluated using macro-averaged AUC-ROC.

Sketches are stored as NumPy arrays of unique unsigned 64-bit integers.

## Correctness testing

Run the tests using:

```bash
python test_sketching.py
```

The tests cover:

- Canonical k-mer extraction.
- Reverse complement invariance.
- Hashing determinism and range.
- FracMinHash correctness.
- Input order invariance.
- Edge cases.

## Benchmarking

To benchmark sketch generation for an individual sample:

```bash
python benchmark_sketching.py
```

The FASTA file path and sketching parameters can be modified directly in the benchmark script.

The benchmark reports runtime, peak traced memory usage and resulting sketch size. Runtime and memory are measured separately to avoid the performance overhead of `tracemalloc`.

To measure the runtime and peak memory usage of the entire pipeline on Linux:

```bash
/usr/bin/time -v python3 classifier.py training_data.tsv testing_data.tsv output.tsv
```
## Additional experiments – Downsampling

Two additional experiments were implemented to investigate the impact
of sequencing depth on classification performance:

- **Training data downsampling** - reduce the number of reads used
  to build city sketches while keeping the testing data unchanged.
- **Testing data downsampling** - reduce the number of reads used
  to build individual testing sketches while keeping the training
  data unchanged.

### Usage

```bash
python downsample.py training_data.tsv testing_data.tsv ground_truth.tsv
```

### Experiment parameters

Parameters can be modified directly in `downsample.py`.

| Parameter | Default | Description |
|---|---:|---|
| `ratios` | 0.1–1.0 | Fraction of reads retained, with a step of 0.1. |
| `reps` | 5 | Number of repetitions per ratio. |
| `seed` | 123 | Random seed for reproducibility. |

The sketching parameters `k` and `s` are imported from `classifier.py`
to ensure consistency between the classifier and downsampling experiments.

### Output files

| File | Description |
|---|---|
| `dsamp_preds.tsv` | Classification scores from the last repetition. |
| `dsamp_train.png` | Classification performance on downsampled training data. |
| `dsamp_test.png` | Classification performance on downsampled testing data. |

The plots show mean AUC-ROC across repetitions, with a shaded area
representing one standard deviation above and below the mean.