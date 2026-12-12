import gzip
import mmh3
import numpy as np
import heapq

"""
    Module for reading FASTA.GZ files and generating sketches for each sample
"""

complement = bytes.maketrans(b"ACGT", b"TGCA")

# Reading and preparing reads for sketching

def read_fasta(fasta_path: str):
    '''
    Yield FASTA sequences, at bites level. To save space.
    '''
    with gzip.open(fasta_path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                continue
            yield line.strip()


def extract_canonical_kmer(read: bytes, k:int):
    '''
    Yield lexicographically smaller of the two kmers:
    from the forward and reverse complement strand
    So the sketch is independent of the orientation of the read
    '''
    rc_read = read.translate(complement)[::-1]

    for i in range(len(read)-k+1):
        forwd_kmer = read[i:i+k]
        rev_kmer = rc_read[len(read)-i-k:len(read)-i]
        yield min(forwd_kmer, rev_kmer)

def kmer2hash(kmer: bytes):
    '''
    Assign non-negative hashes for extracted kmers
    '''
    return mmh3.hash64(kmer, seed=123, signed=False)[0]

def get_hash(fasta:str, k:int):
    '''
    Combines functions to get hash for kmer
    '''
    for read in read_fasta(fasta):
        for kmer in extract_canonical_kmer(read, k):
            yield kmer2hash(kmer)

# Sketching sample (2 approaches: Fraq and bottom)

def fraq_minhash_sketch(hashes, s):
    '''
    Generate a FracMinHash sketch by retaining approximately
    1/s of the distinct hash values using a fixed hash threshold.
    The sketch size depends on the number of unique k-mers
    in the sample.
    '''
    threshold = (2**64)//s # maximum H is 2**64 because we use mmh3.hash64
    sketch = set()

    for h in hashes:
        if h <= threshold:
            sketch.add(h)
    return np.fromiter(sketch, dtype=np.uint64)

# def bottom_minhash_sketch(hashes, s):
#     '''
#     Get a minhash sketch by retaining the s samllest hashes
#     using max heap data structure
#     '''
#     heap = []
#     sketch = set()

#     for h in hashes:
#         if len(heap) < s:
#             if h not in sketch:
#                 heapq.heappush(heap, -h)
#                 sketch.add(h)
#         elif h < -heap[0] and h not in sketch:
#             removed = -heapq.heapreplace(heap, -h)
#             sketch.remove(removed)
#             sketch.add(h)
#     return sketch
