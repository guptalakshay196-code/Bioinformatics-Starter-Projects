"""
Program: Randomized Motif Search for DNA Motif Discovery

Description:
This program implements the Randomized Motif Search algorithm to identify
conserved DNA motifs across multiple DNA sequences.

The algorithm begins by randomly selecting k-mers from each DNA sequence.
It then repeatedly constructs a profile matrix using pseudocounts,
identifies the most probable motifs according to the profile, and updates
the motif set until no further improvement in the motif score is achieved.

Functions Included:
- RandomizedMotifSearch(): Performs iterative motif discovery using random initialization.
- RandomMotifs(): Randomly selects initial motifs from DNA sequences.
- Motifs(): Finds the profile-most probable motif from each DNA sequence.
- ProfileMostProbablePattern(): Identifies the highest probability k-mer.
- Pr(): Calculates the probability of a k-mer using the profile matrix.
- CountWithPseudocounts(): Builds a count matrix with Laplace smoothing.
- ProfileWithPseudocounts(): Constructs a profile matrix using pseudocounts.
- Consensus(): Determines the consensus sequence of the motifs.
- Score(): Calculates the total motif score based on the consensus sequence.

Algorithm:
- Randomized Motif Search
- Profile Matrix Construction with Pseudocounts
- Laplace (Add-One) Smoothing
- Iterative Local Optimization

Applications:
- DNA motif discovery
- Transcription factor binding site prediction
- Regulatory sequence analysis
- Comparative genomics
- Computational biology research

Input:
- A collection of DNA sequences
- Motif length (k)
- Number of DNA sequences (t)

Output:
A set of conserved DNA motifs with an optimized motif score.

Time Complexity:
Approximately O(I × t × n × k), where:
I = number of iterations until convergence
t = number of DNA sequences
n = length of each DNA sequence
k = motif length

Space Complexity:
O(t × k), for storing motifs, count matrices, and profile matrices.

Author: Lakshay Gupta
Language: Python
"""
import random

def RandomizedMotifSearch(Dna, k, t): #k = 8, t= 5

    M = RandomMotifs(Dna, k, t)
    BestMotifs = M

    while True:
        Profile = ProfileWithPseudocounts(M)
        M = Motifs(Profile, Dna)
        if Score(M) < Score(BestMotifs):
            BestMotifs = M
        else:
            return BestMotifs

def RandomMotifs(Dna, k, t):
    # place your code here.
    Motifs = []
    for i in range(t):
        elem = random.randint(0, len(Dna[i])-k)
        Motifs.append(Dna[i][elem:elem + k])
    return Motifs

def Motifs(Profile, Dna):
    # insert your code here
    k = len(Profile['A'])
    t = len(Dna)
    M = []
    for j in range(t):
        M.append(ProfileMostProbablePattern(Dna[j], k, Profile))
    return M
def Consensus(Motifs):
    k = len(Motifs[0])
    count = CountWithPseudocounts(Motifs)

    consensus = ''
    for j in range(k):
        m = 0
        Frequentsymbol = ''
        for symbol in 'ACGT':
            if count[symbol][j] > m:
                m = count[symbol][j]
                Frequentsymbol = symbol
        consensus += Frequentsymbol

    return consensus
def ProfileMostProbablePattern(text, k, profile): 
    n = len(text)
    m = -1
    mostk = ''
    for i in range(n - k + 1):
        pattern = text[i:i + k]
        result = Pr(pattern, profile)
        if result > m:
            m = result
            mostk = pattern

    return mostk
def Pr(Text, Profile):
    # insert your code here
    k = len(Text)
    n = 1
    for i in range(k):
        n *= Profile[Text[i]][i]
    return n
def ProfileWithPseudocounts(Motifs):
    t = len(Motifs)
    k = len(Motifs[0])
    profile = {}  # output variable
    
    count = CountWithPseudocounts(Motifs)
    for symbol in 'ACGT':
        profile[symbol] = []
        for i in range(k):
            profile[symbol].append((count[symbol][i]) / (t + 4))

    return profile

def CountWithPseudocounts(Motifs):
    t = len(Motifs)
    k = len(Motifs[0])
    count = {}  # output variable
    for symbol in 'ACGT':
        count[symbol] = []
        for i in range(k):
            count[symbol].append(1)

    for i in range(t):
        for j in range(k):
            symbol = Motifs[i][j]
            count[symbol][j] += 1

    return count


def Score(Motifs):
    k = len(Motifs[0])
    t = len(Motifs)
    count = CountWithPseudocounts(Motifs)
    score = 0
    consense = Consensus(Motifs)

    for i in range(k):
        n = count[consense[i]][i] - 1 
        m = t - n
        score += m
    return score