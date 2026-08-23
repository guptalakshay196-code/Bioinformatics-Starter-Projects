"""
Program: Symbol Array Construction for a Circular Genome

Description:
This program calculates the Symbol Array of a circular DNA genome.
It first counts the occurrences of a specific nucleotide (A, T, C, or G)
within a sliding window of length half the genome size.

The PatternCount() function is used to count the number of times a given
symbol appears in each window. The genome is extended by adding the first
half of the sequence to its end to handle the circular nature of DNA.

Algorithm:
- Pattern Counting
- Sliding Window Approach
Applications:
- Genome sequence analysis
- Nucleotide distribution analysis
- Identification of genomic regions with unusual nucleotide composition
Time Complexity:
O(n²), where n is the length of the genome.
Space Complexity:
O(n), for storing the symbol array.

Author: Lakshay Gupta
Language: Python
"""

def PatternCount(Pattern, Text):
    count = 0
    for i in range(len(Text) - len(Pattern) + 1):
        if Text[i:i + len(Pattern)] == Pattern:
            count += 1
    return count

def SymbolArray(Genome, symbol):
    array = {}
    n = len(Genome)
    ExtendedGenome = Genome + Genome[0:n//2]

    for i in range(n):
        array[i] = PatternCount(symbol, ExtendedGenome[i:i + (n//2)])

    return array