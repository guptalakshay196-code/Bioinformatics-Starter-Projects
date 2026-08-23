"""
Program: Profile Matrix Construction with Pseudocounts

Description:
This program constructs a profile matrix from a collection of DNA motifs
using pseudocounts (Laplace smoothing). Each nucleotide (A, C, G, and T)
is initialized with a count of 1 before counting motif occurrences,
preventing zero probabilities in the resulting profile matrix.

The CountWithPseudocounts() function generates a count matrix with
pseudocounts, while the ProfileWithPseudocounts() function converts
these counts into nucleotide probabilities by dividing each count by
(t + 4), where t is the number of motifs.

Algorithm:
- Count Matrix Construction with Pseudocounts
- Profile Matrix Construction using Laplace Smoothing

Applications:
- DNA motif discovery
- Greedy Motif Search with Pseudocounts
- Randomized Motif Search
- Gibbs Sampling
- Transcription factor binding site prediction
- Regulatory sequence analysis

Input:
A collection of DNA motifs with equal lengths.

Output:
A profile matrix containing nucleotide probabilities for each position.

Time Complexity:
O(t × k), where:
t = number of motifs
k = length of each motif

Space Complexity:
O(4 × k), for storing the count and profile matrices.

Author: Lakshay Gupta
Language: Python
"""
def CountWithPseudocounts(Motifs):
    k = len(Motifs[0])
    count = {}

    for symbol in "ACGT":
        count[symbol] = [1] * k   # pseudocounts

    t = len(Motifs)

    for i in range(t):
        for j in range(k):
            symbol = Motifs[i][j]
            count[symbol][j] += 1

    return count


def ProfileWithPseudocounts(Motifs):
    count = CountWithPseudocounts(Motifs)
    t = len(Motifs)
    k = len(Motifs[0])

    profile = {}

    for symbol in "ACGT":
        profile[symbol] = []
        for j in range(k):
            profile[symbol].append(count[symbol][j] / (t + 4))  # +4 Laplace correction

    return profile