"""
Program: Profile-Generated String Using Weighted Random Sampling

Description:
This program generates a DNA k-mer from a sequence based on a profile
matrix using probability-weighted random selection.

The algorithm computes the probability of every possible k-mer in the
DNA sequence according to the given profile matrix, normalizes these
probabilities, and randomly selects one k-mer based on the resulting
probability distribution.

Functions Included:
- Pr(): Calculates the probability of a k-mer using the profile matrix.
- Normalize(): Converts raw probabilities into a valid probability distribution.
- WeightedDie(): Randomly selects a k-mer according to its normalized probability.
- ProfileGeneratedString(): Generates a profile-based random k-mer from a DNA sequence.

Algorithm:
- Profile Probability Calculation
- Probability Normalization
- Weighted Random Sampling

Applications:
- Gibbs Sampling
- Randomized motif discovery
- DNA motif prediction
- Transcription factor binding site identification
- Probabilistic sequence analysis

Input:
- A DNA sequence
- A profile matrix
- Motif length (k)

Output:
A randomly selected k-mer whose selection probability is proportional
to its profile probability.

Time Complexity:
O(n × k), where:
n = length of the DNA sequence
k = motif length

Space Complexity:
O(n - k + 1), for storing k-mer probabilities.

Author: Lakshay Gupta
Language: Python
"""
import random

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