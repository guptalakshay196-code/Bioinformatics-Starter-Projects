"""
Program: Greedy Motif Search for DNA Motif Discovery

Description:
This program implements the Greedy Motif Search algorithm to identify
conserved DNA motifs from multiple DNA sequences.

The algorithm builds a profile matrix from selected motifs and uses this
profile to find the most probable k-mer in the next DNA sequence. It
iteratively constructs candidate motif sets and selects the one with the
lowest score, representing the most conserved motif pattern.

Functions Included:
- Count(): Creates a nucleotide count matrix from motifs.
- Profile(): Converts the count matrix into a probability profile matrix.
- Pr(): Calculates the probability of a k-mer using the profile matrix.
- ProfileMostProbableKmer(): Finds the highest probability k-mer in a sequence.
- Consensus(): Generates the consensus sequence of motifs.
- Score(): Calculates motif variation from the consensus sequence.
- GreedyMotifSearch(): Performs greedy motif discovery.

Algorithm:
- Greedy Motif Search
- Profile Matrix Based Pattern Matching

Applications:
- DNA motif discovery
- Transcription factor binding site prediction
- Promoter region analysis
- Regulatory element identification
- Comparative genomics

Input:
- A collection of DNA sequences
- Motif length (k)
- Number of DNA sequences (t)

Output:
A collection of the best conserved motifs identified from the DNA sequences.

Time Complexity:
O(t × n × k), where:
t = number of DNA sequences
n = length of each DNA sequence
k = motif length

Space Complexity:
O(t × k), for storing candidate and best motifs.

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


def GreedyMotifSearch(Dna, k, t):
    BestMotifs = []

    for i in range(t):
        BestMotifs.append(Dna[i][0:k])

    n = len(Dna[0])

    for i in range(n - k + 1):
        Motifs = []
        Motifs.append(Dna[0][i:i + k])

        for j in range(1, t):
            P = Profile(Motifs[0:j])
            Motifs.append(ProfileMostProbableKmer(Dna[j], k, P))

        if Score(Motifs) < Score(BestMotifs):
            BestMotifs = Motifs

    return BestMotifs