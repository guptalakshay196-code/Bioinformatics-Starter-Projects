"""
Program: Pattern Matching in a DNA Sequence

Description:
This program searches for all occurrences of a given DNA pattern
within a genome sequence. It returns the starting positions (indices)
where the pattern is found.

Author: Lakshay Gupta
Language: Python
"""

def PatternMatching(Pattern, Genome):
    positions = []

    for i in range(len(Genome) - len(Pattern) + 1):
        if Genome[i:i + len(Pattern)] == Pattern:
            positions.append(i)

    return positions