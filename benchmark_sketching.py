from sketching import *
from time import perf_counter
import tracemalloc


def benchmark(fasta, k, s, method):

    # Measure runtime
    start = perf_counter()

    hashes = get_hash(fasta, k)

    if method == "frac":
        sketch = fraq_minhash_sketch(hashes, s)
    elif method == "bottom":
        sketch = bottom_minhash_sketch(hashes, s)
    else:
        raise ValueError("Unknown sketching method")

    runtime = perf_counter() - start
    sketch_size = len(sketch)

    del sketch

    # Measure memory usage
    tracemalloc.start()

    hashes = get_hash(fasta, k)

    if method == "frac":
        sketch = fraq_minhash_sketch(hashes, s)
    else:
        sketch = bottom_minhash_sketch(hashes, s)

    current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    # Print results
    print(f"Sample: {fasta}")
    print(f"Method: {method}")
    print(f"k: {k}")
    print(f"s: {s}")
    print(f"Sketch size: {sketch_size}")
    print(f"Runtime: {runtime:.3f} s")
    print(f"Current memory: {current / 1024**2:.3f} MiB")
    print(f"Peak memory: {peak / 1024**2:.3f} MiB")
    print("-" * 40)


if __name__ == "__main__":

    fasta = "./assignment_metagenomics/train0/SRR27257341_1.fasta.gz"

    benchmark(fasta, k=21, s=1000, method="frac")
    benchmark(fasta, k=21, s=1000, method="bottom")