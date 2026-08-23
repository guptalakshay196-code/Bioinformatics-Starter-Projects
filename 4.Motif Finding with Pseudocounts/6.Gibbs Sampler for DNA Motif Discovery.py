"""
Program: Gibbs Sampler for DNA Motif Discovery

Description:
This program implements the Gibbs Sampler algorithm to identify conserved
DNA motifs across multiple DNA sequences. Unlike deterministic approaches,
Gibbs Sampling is a probabilistic optimization algorithm that iteratively
improves a set of motifs by randomly updating one motif at a time based on
a profile matrix constructed from the remaining motifs.

The implementation uses pseudocounts (Laplace smoothing) to prevent zero
probabilities during profile matrix construction and weighted random
sampling to select new motif candidates.

Functions Included:
- CountWithPseudocounts(): Constructs a count matrix using pseudocounts.
- ProfileWithPseudocounts(): Generates a profile matrix with Laplace smoothing.
- Pr(): Calculates the probability of a k-mer using the profile matrix.
- Normalize(): Converts raw probabilities into a valid probability distribution.
- WeightedDie(): Randomly selects a k-mer based on weighted probabilities.
- ProfileGeneratedString(): Generates a profile-based random k-mer.
- RandomMotifs(): Randomly initializes motifs from DNA sequences.
- Consensus(): Determines the consensus sequence of the motifs.
- Score(): Calculates the motif score based on mismatches from the consensus.
- GibbsSampler(): Performs iterative probabilistic motif discovery.

Algorithm:
- Gibbs Sampling
- Profile Matrix Construction with Pseudocounts
- Weighted Random Sampling
- Iterative Stochastic Optimization

Applications:
- DNA motif discovery
- Transcription factor binding site prediction
- Regulatory sequence analysis
- Comparative genomics
- Computational biology and bioinformatics research

Input:
- A collection of DNA sequences
- Motif length (k)
- Number of DNA sequences (t)
- Number of iterations (N)

Output:
The best set of conserved DNA motifs identified during the sampling process.

Time Complexity:
O(N × t × n × k), where:
N = number of Gibbs sampling iterations
t = number of DNA sequences
n = length of each DNA sequence
k = motif length

Space Complexity:
O(t × k), for storing motifs, count matrices, and profile matrices.

Author: Lakshay Gupta
Language: Python
"""
import random

def CountWithPseudocounts(Motifs):
    k = len(Motifs[0])
    count = {}

    for symbol in "ACGT":
        count[symbol] = [1] * k

    for motif in Motifs:
        for j in range(k):
            count[motif[j]][j] += 1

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

def Normalize(Probabilities):
    total = sum(Probabilities.values())
    normalized = {}

    for key in Probabilities:
        normalized[key] = Probabilities[key] / total

    return normalized

def WeightedDie(Probabilities):
    r = random.uniform(0, 1)
    cumulative = 0.0

    for pattern in Probabilities:
        cumulative += Probabilities[pattern]
        if r <= cumulative:
            return pattern

    return pattern

def ProfileGeneratedString(Text, profile, k):
    n = len(Text)
    probabilities = {}

    for i in range(n - k + 1):
        kmer = Text[i:i + k]
        probabilities[kmer] = Pr(kmer, profile)

    probabilities = Normalize(probabilities)

    return WeightedDie(probabilities)

def RandomMotifs(Dna, k, t):
    motifs = []
    for i in range(t):
        start = random.randint(0, len(Dna[i]) - k)
        motifs.append(Dna[i][start:start + k])
    return motifs

def Score(Motifs):
    consensus = Consensus(Motifs)
    score = 0

    for i in range(len(Motifs)):
        for j in range(len(Motifs[0])):
            if Motifs[i][j] != consensus[j]:
                score += 1

    return score

def Consensus(Motifs):
    k = len(Motifs[0])
    count = CountWithPseudocounts(Motifs)

    consensus = ""

    for j in range(k):
        max_count = -1
        symbol_max = ""

        for symbol in "ACGT":
            if count[symbol][j] > max_count:
                max_count = count[symbol][j]
                symbol_max = symbol

        consensus += symbol_max

    return consensus

def GibbsSampler(Dna, k, t, N):
    Motifs = RandomMotifs(Dna, k, t)
    BestMotifs = list(Motifs)

    for j in range(N):
        i = random.randint(0, t - 1)

        profile = ProfileWithPseudocounts([Motifs[x] for x in range(t) if x != i])

        Motifs[i] = ProfileGeneratedString(Dna[i], profile, k)

        if Score(Motifs) < Score(BestMotifs):
            BestMotifs = list(Motifs)

    return BestMotifs