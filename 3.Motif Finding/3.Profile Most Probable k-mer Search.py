"""
Program: Profile Most Probable k-mer Search

Description:
This program identifies the most probable k-mer (substring of length k)
in a DNA sequence using a given Profile Matrix.

The Pr() function calculates the probability of a DNA sequence based on
the nucleotide probabilities stored in the profile matrix.

The ProfileMostProbableKmer() function scans all possible k-mers in a
DNA sequence and returns the k-mer with the highest probability according
to the profile.

Algorithm:
- Profile Probability Calculation
- Sliding Window k-mer Search

Applications:
- DNA motif discovery
- Transcription factor binding site prediction
- Greedy Motif Search
- Regulatory sequence analysis

Input:
- DNA sequence (Text)
- k-mer length (k)
- Profile Matrix containing nucleotide probabilities

Output:
The k-mer with the highest probability based on the given profile.

Time Complexity:
O(n × k), where:
n = length of the DNA sequence
k = length of the k-mer

Space Complexity:
O(1), excluding the input profile matrix.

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