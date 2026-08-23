"""
Program: Approximate Pattern Matching in a DNA Sequence

Description:
This program identifies all starting positions where a DNA pattern
appears in a genome with at most d mismatches. The Hamming Distance
is used to measure the number of differing nucleotides between the
pattern and each substring of the genome.

Algorithm: Approximate Pattern Matching using Hamming Distance
Time Complexity: O((n - m + 1) × m)
Space Complexity: O(k)
# where k is the number of matching positions

Author: Lakshay Gupta
Language: Python
"""

def ApproximatePatternMatching(Text, Pattern, d):
    positions = []
    pattern_len = len(Pattern)
    text_len = len(Text)

    for i in range(text_len - pattern_len + 1):
        substring = Text[i:i + pattern_len]
        if HammingDistance(Pattern, substring) <= d:
            positions.append(i)
    return positions

def HammingDistance(p, q):
    distance = 0
    for i in range(len(p)):
        if p[i] != q[i]:
            distance += 1
    return distance