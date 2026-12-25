"""
Program: Finding the Most Frequent k-mers

Identifies the most frequent k-mers in a DNA sequence
using dictionary-based frequency counting.

Time Complexity: O(n * k)
Author: Lakshay Gupta
"""

def FrequencyMap(Text, k):
    """Count how often each substring of length k appears."""
    if not isinstance(k, int) or isinstance(k, bool):
        raise TypeError("k must be an integer.")
    if k < 1:
        raise ValueError("k must be positive.")

    counts = {}
    for i in range(len(Text) - k + 1):
        word = Text[i:i + k]
        counts[word] = counts.get(word, 0) + 1

    return counts


def FrequentWords(Text, k):
    """Return all tied winners in order of first appearance."""
    counts = FrequencyMap(Text, k)
    if not counts:
        return []

    highest = max(counts.values())
    return [word for word in counts if counts[word] == highest]


if __name__ == "__main__":
    Text = "ACGTTGCATGTCGCATGATGCATGAGAGCT"
    k = 4
    print(FrequentWords(Text, k))
    print(FrequentWords("ATATA", 2))
