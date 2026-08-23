"""
Program: Minimum Skew Analysis of a Genome Sequence

Description:
This program calculates the skew array of a DNA genome and identifies
positions where the minimum skew occurs.

The skew value represents the difference between the number of guanine (G)
and cytosine (C) nucleotides encountered while scanning the genome:
    
    Skew = Number of G nucleotides - Number of C nucleotides

The SkewArray() function generates the cumulative skew values for every
position in the genome. The MinimumSkew() function finds all positions
where the skew value reaches its minimum.

Algorithm:
- Prefix Sum Approach
- Genome Skew Analysis

Applications:
- Identification of bacterial origin of replication (oriC)
- Genome structure analysis
- Nucleotide composition analysis
Time Complexity:
O(n), where n is the length of the genome.
Space Complexity:
O(n), for storing the skew array and minimum positions.

Author: Lakshay Gupta
Language: Python
"""

def SkewArray(Genome):
    skew = [0]
    
    for nucleotide in Genome:
        if nucleotide == "G":
            skew.append(skew[-1] + 1)
        elif nucleotide == "C":
            skew.append(skew[-1] - 1)
        else:
            skew.append(skew[-1])
    
    return skew


def MinimumSkew(Genome):
    skew = SkewArray(Genome)
    min_value = min(skew)

    positions = []
    for i in range(len(skew)):
        if skew[i] == min_value:
            positions.append(i)

    return positions