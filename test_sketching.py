from sketching import *
import mmh3

def test_canonical_kmers():
    read = b"ATGCC"
    k = 3

    result = list(extract_canonical_kmer(read, k))
    expected = [b"ATG", b"GCA", b"GCC"]

    assert result == expected

    print("Canonical k-mers: PASSED")

def test_reverse_complement():
    read = b"ATGCCATGTA"
    rc_read = read.translate(complement)[::-1]

    k = 5

    kmers = set(extract_canonical_kmer(read, k))
    rc_kmers = set(extract_canonical_kmer(rc_read, k))

    assert kmers == rc_kmers

    print("Reverse complement invariance: PASSED")

def test_hashing():
    kmer = b"ATGCC"

    h1 = kmer2hash(kmer)
    h2 = kmer2hash(kmer)

    assert h1 == h2
    assert 0 <= h1 < 2**64

    print("Hashing: PASSED")

def test_bottom_minhash():
    hashes = [15, 3, 8, 2, 19, 3, 7, 1, 25]
    s = 4

    result = bottom_minhash_sketch(iter(hashes), s)
    expected = set(sorted(set(hashes))[:s])

    assert result == expected
    assert len(result) == s

    print("Bottom MinHash: PASSED")

def test_frac_minhash():
    s = 1000
    threshold = (2**64) // s

    hashes = [
        1,
        15,
        15,
        threshold - 1,
        threshold,
        threshold + 1,
        2**64
    ]

    result = fraq_minhash_sketch(iter(hashes), s)
    expected = {1, 15, threshold - 1, threshold}

    assert result == expected

    print("FracMinHash: PASSED")

def test_order_invariance():
    hashes = [15, 3, 8, 2, 19, 3, 7, 1, 25]

    assert bottom_minhash_sketch(iter(hashes), 4) == \
           bottom_minhash_sketch(iter(hashes[::-1]), 4)

    assert fraq_minhash_sketch(iter(hashes), 1000) == \
           fraq_minhash_sketch(iter(hashes[::-1]), 1000)

    print("Order invariance: PASSED")

def test_edge_cases():
    # Empty input
    assert bottom_minhash_sketch(iter([]), 10) == set()
    assert fraq_minhash_sketch(iter([]), 1000) == set()

    # Fewer distinct hashes than sketch size
    assert bottom_minhash_sketch(iter([1, 2, 2]), 10) == {1, 2}

    # Read shorter than k
    assert list(extract_canonical_kmer(b"ATG", 5)) == []

    print("Edge cases: PASSED")

if __name__ == "__main__":
    test_canonical_kmers()
    test_reverse_complement()
    test_hashing()
    test_bottom_minhash()
    test_frac_minhash()
    test_order_invariance()
    test_edge_cases()

    print("\nAll tests passed!")