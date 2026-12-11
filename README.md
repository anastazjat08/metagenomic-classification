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

## Installation

Install the required Python libraries:

```bash
pip install -r requirements.txt
```

Alternatively:

```bash
pip install mmh3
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
| `s` | 1000 | Sketch size for Bottom MinHash or scaling factor for FracMinHash. |

FracMinHash is currently used as the default sketching method.

## Data structures for classification

The main pipeline generates the following structures:

- `training` – dictionary mapping FASTA file paths to class labels.
- `testing` – list of testing FASTA file paths.
- `training_sketches` – dictionary mapping training FASTA file paths to sketches.
- `testing_sketches` – dictionary mapping testing FASTA file paths to sketches.

Sketches are generated using Python sets to eliminate duplicate hashes. For memory-efficient storage, they can be converted into sorted NumPy arrays of type `uint64`.

These structures will be used in the subsequent similarity-based classification step.

## Correctness testing

Run the tests using:

```bash
python test_sketching.py
```

The tests cover:

- Canonical k-mer extraction.
- Reverse complement invariance.
- Hashing determinism and range.
- Bottom MinHash correctness.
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

## Current implementation status

- [x] FASTA parsing
- [x] Canonical k-mer extraction
- [x] 64-bit hashing
- [x] Bottom MinHash
- [x] FracMinHash
- [x] Training and testing sketch generation
- [x] Correctness testing
- [x] Runtime and memory benchmarking
- [ ] Sketch similarity calculation
- [ ] Sample classification
- [ ] Output TSV generation
- [ ] AUC-ROC evaluation
- [ ] Parameter optimization

**The project is currently under development. The sketching pipeline is implemented, while the classification and output generation steps are not yet available.**
