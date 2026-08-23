"""
Program: DNA Motif Profile Matrix Construction

Description:
This program constructs a Count Matrix and Profile Matrix from a collection
of DNA motifs.

The Count() function calculates the number of occurrences of each nucleotide
(A, C, G, and T) at every position in aligned DNA sequences.

The Profile() function converts the count matrix into a probability-based
profile matrix by calculating the frequency of each nucleotide at each
position.

Algorithm:
- Motif Counting
- Profile Matrix Construction

Applications:
- DNA motif discovery
- Transcription factor binding site prediction
- Consensus sequence generation
- Regulatory region analysis
- Sequence alignment analysis

Input:
A list of DNA motifs with equal lengths.

Output:
A dictionary containing nucleotide probabilities at each position.

Time Complexity:
O(t × k), where:
t = number of motifs
k = length of each motif

Space Complexity:
O(4 × k), for storing count and profile matrices.

Author: Lakshay Gupta
Language: Python
"""

def Count(Motifs):
    k = len(Motifs[0])
    count = {}

    for symbol in "ACGT":
        count[symbol] = [0] * k

    t = len(Motifs)

    for i in range(t):
        for j in range(k):
            symbol = Motifs[i][j]
            count[symbol][j] += 1

    return count

def Profile(Motifs):
    count = Count(Motifs)
    t = len(Motifs)
    k = len(Motifs[0])

    profile = {}

    for symbol in "ACGT":
        profile[symbol] = []
        for j in range(k):
            profile[symbol].append(count[symbol][j] / t)

    return profile