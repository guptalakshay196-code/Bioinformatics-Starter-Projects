"""
Program: Greedy Motif Search with Pseudocounts

Description:
This program implements the Greedy Motif Search algorithm using
pseudocounts (Laplace smoothing) to discover conserved DNA motifs
across multiple DNA sequences.

Unlike the standard Greedy Motif Search algorithm, this implementation
adds pseudocounts when constructing the profile matrix, preventing
zero probabilities and improving motif prediction accuracy.

Functions Included:
- CountWithPseudocounts(): Builds a count matrix using add-one smoothing.
- ProfileWithPseudocounts(): Generates a profile matrix with nucleotide probabilities.
- Pr(): Computes the probability of a k-mer using the profile matrix.
- ProfileMostProbableKmer(): Finds the highest-probability k-mer in a DNA sequence.
- Consensus(): Determines the consensus sequence of the motifs.
- Score(): Measures the total number of mismatches between motifs and the consensus.
- GreedyMotifSearchWithPseudocounts(): Identifies the most conserved motifs using
  a greedy search strategy and profile matrices with pseudocounts.

Algorithm:
- Greedy Motif Search
- Profile Matrix Construction with Pseudocounts
- Laplace (Add-One) Smoothing

Applications:
- DNA motif discovery
- Transcription factor binding site prediction
- Promoter region analysis
- Regulatory sequence identification
- Comparative genomics
- Computational biology research

Input:
- A collection of DNA sequences
- Motif length (k)
- Number of DNA sequences (t)

Output:
The best set of conserved DNA motifs identified from the input sequences.

Time Complexity:
O(t × n × k), where:
t = number of DNA sequences
n = length of each DNA sequence
k = motif length

Space Complexity:
O(t × k), for storing candidate motifs and profile matrices.

Author: Lakshay Gupta
Language: Python
"""
def CountWithPseudocounts(Motifs):
    k = len(Motifs[0])
    count = {}

    for symbol in "ACGT":
        count[symbol] = [1] * k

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
            profile[symbol].append(count[symbol][j] / (t + 4))

    return profile


def Pr(Text, Profile):
    p = 1.0
    for i in range(len(Text)):
        p *= Profile[Text[i]][i]
    return p


def ProfileMostProbableKmer(Text, k, Profile):
    best_pattern = Text[0:k]
    best_prob = Pr(best_pattern, Profile)

    for i in range(len(Text) - k + 1):
        pattern = Text[i:i + k]
        prob = Pr(pattern, Profile)

        if prob > best_prob:
            best_prob = prob
            best_pattern = pattern

    return best_pattern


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


def Consensus(Motifs):
    k = len(Motifs[0])
    count = CountWithPseudocounts(Motifs)  # not strictly needed, but safe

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


def GreedyMotifSearchWithPseudocounts(Dna, k, t):
    BestMotifs = []

    for i in range(t):
        BestMotifs.append(Dna[i][0:k])

    n = len(Dna[0])

    for i in range(n - k + 1):
        Motifs = []
        Motifs.append(Dna[0][i:i + k])

        for j in range(1, t):
            P = ProfileWithPseudocounts(Motifs)
            Motifs.append(ProfileMostProbableKmer(Dna[j], k, P))

        if Score(Motifs) < Score(BestMotifs):
            BestMotifs = Motifs

    return BestMotifs