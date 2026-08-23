"""
Program: Finding the Most Frequent k-mers in a DNA Sequence

Description:
This program identifies the most frequently occurring k-mers
(substrings of length k) in a given DNA sequence. It first
calculates the frequency of every k-mer using a dictionary
and then returns all k-mers with the highest frequency.

Author: Lakshay Gupta
Language: Python
"""

k="4"
Text="ACGTTGCATGTCGCATGATGCATGAGAGCT"

def FrequentWords(Text, k):
    words = []
    freq = FrequencyMap(Text, k)
    m = max(freq.values())
    for key, value in freq.items():
        if value == m:
            words.append(key)
    return words

def FrequencyMap(Text, k):
    freq = {}
    n = len(Text)
    for i in range(n-k+1):
        Pattern = Text[i:i+k]
        freq[Pattern] = 0
    for i in range(n-k+1):
        Pattern = Text[i:i+k]
        freq[Pattern] += 1
    return freq