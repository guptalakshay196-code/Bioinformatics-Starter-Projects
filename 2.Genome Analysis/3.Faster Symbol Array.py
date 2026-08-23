"""
Program: Faster Symbol Array Using Sliding Window Technique

Description:
This program efficiently calculates the Symbol Array of a circular DNA genome.
Instead of counting the occurrences of a nucleotide in every window from
scratch, it updates the previous count by removing the nucleotide that leaves
the window and adding the nucleotide that enters the window.

The genome is extended by adding the first half of the sequence to the end
to handle the circular nature of DNA sequences.

Algorithm:
- Sliding Window Algorithm
- Incremental Frequency Update
Applications:
- Genome sequence analysis
- Nucleotide distribution analysis
- Origin of replication (oriC) prediction in bacterial genomes
Optimization:
This approach improves the original SymbolArray algorithm by reducing the
time complexity from O(n²) to O(n).
Time Complexity:
O(n), where n is the length of the genome.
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
def FasterSymbolArray(Genome, symbol):
    array = {}
    n = len(Genome)
    ExtendedGenome = Genome + Genome[0:n//2]

    array[0] = PatternCount(symbol, Genome[0:n//2])

    for i in range(1, n):
        array[i] = array[i-1]

        if ExtendedGenome[i-1] == symbol:
            array[i] = array[i]-1
        if ExtendedGenome[i+(n//2)-1] == symbol:
            array[i] 