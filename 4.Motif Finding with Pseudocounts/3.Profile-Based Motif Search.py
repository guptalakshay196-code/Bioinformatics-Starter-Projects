"""
Program: Profile-Based Motif Search

Description:
This program identifies the most probable DNA motifs in a collection of
DNA sequences using a given profile matrix.

The Pr() function calculates the probability of a k-mer based on the
nucleotide probabilities stored in the profile matrix.

The ProfileMostProbableKmer() function scans a DNA sequence and returns
the k-mer with the highest probability according to the profile.

The Motifs() function applies this process to every DNA sequence in the
dataset, producing a collection of profile-based motifs.

Algorithm:
- Profile Probability Calculation
- Profile-Based k-mer Selection
- Motif Extraction

Applications:
- DNA motif discovery
- Profile-guided motif search
- Randomized Motif Search
- Gibbs Sampling
- Transcription factor binding site prediction
- Regulatory sequence analysis

Input:
- A profile matrix
- A collection of DNA sequences

Output:
A list of the most probable motifs, one from each DNA sequence.

Time Complexity:
O(t × n × k), where:
t = number of DNA sequences
n = length of each DNA sequence
k = motif length

Space Complexity:
O(t × k), for storing the selected motifs.

Author: Lakshay Gupta
Language: Python
"""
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

def Motifs(Profile, Dna):
    k = len(Profile['A'])
    motifs = []

    for string in Dna:
        motifs.append(ProfileMostProbableKmer(string, k, Profile))

    return motifs