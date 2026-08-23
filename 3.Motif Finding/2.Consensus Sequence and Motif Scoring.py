"""
Program: Consensus Sequence and Motif Scoring

Description:
This program analyzes a collection of DNA motifs by constructing a count
matrix, generating a consensus sequence, and calculating the motif score.

The Count() function determines the frequency of each nucleotide (A, C, G,
and T) at every position in the aligned motifs.

The Consensus() function identifies the most frequent nucleotide at each
position to produce the consensus sequence.

The Score() function computes the total number of mismatches between the
motifs and the consensus sequence. A lower score indicates that the motifs
are more highly conserved.

Algorithm:
- Count Matrix Construction
- Consensus Sequence Generation
- Motif Scoring

Applications:
- DNA motif discovery
- Conserved sequence identification
- Transcription factor binding site analysis
- Regulatory sequence analysis
- Sequence alignment evaluation

Input:
A collection of DNA motifs of equal length.

Output:
- Count matrix
- Consensus sequence
- Motif score

Time Complexity:
O(t × k), where:
t = number of motifs
k = length of each motif

Space Complexity:
O(4 × k), for storing the count matrix.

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

def Consensus(Motifs):
    k = len(Motifs[0])
    count = Count(Motifs)

    consensus = ""

    for j in range(k):
        m = 0
        frequentSymbol = ""

        for symbol in "ACGT":
            if count[symbol][j] > m:
                m = count[symbol][j]
                frequentSymbol = symbol

        consensus += frequentSymbol

    return consensus

def Score(Motifs):
    consensus = Consensus(Motifs)
    t = len(Motifs)
    k = len(Motifs[0])

    score = 0

    for i in range(t):
        for j in range(k):
            if Motifs[i][j] != consensus[j]:
                score += 1

    return score