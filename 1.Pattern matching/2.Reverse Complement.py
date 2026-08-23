"""
Program: Reverse Complement of a DNA Sequence

Description:
This program computes the reverse complement of a DNA sequence.
It first replaces each nucleotide with its complementary base
(A ↔ T and C ↔ G) and then reverses the resulting sequence.

Author: Lakshay Gupta
Language: Python
"""
def Reverse(Pattern):
    rev = ""
    for char in Pattern:
        rev = char + rev
    return rev

def Complement(Pattern):
    complement = ""
    
    for char in Pattern:
        if char == "A":
            complement += "T"
        elif char == "T":
            complement += "A"
        elif char == "C":
            complement += "G"
        elif char == "G":
            complement += "C"
    
    return complement

def ReverseComplement(Pattern):
    return Reverse(Complement(Pattern))

Pattern = input()
print(ReverseComplement(Pattern))