"""
Program: Faster Symbol Array

Calculates symbol frequencies in circular sequence
windows using an optimized sliding window technique.

Time Complexity: O(n)
Author: Lakshay Gupta
"""


def PatternCount(Pattern, Text):
    """Count matches, including overlaps."""
    count = 0
    for i in range(len(Text) - len(Pattern) + 1):
        if Text.startswith(Pattern, i):
            count += 1
    return count


def FasterSymbolArray(Genome, symbol):
    """Return the count at each starting position."""
    if len(symbol) != 1:
        raise ValueError("Enter exactly one symbol.")
    if not Genome:
        return {}

    n = len(Genome)
    width = n // 2
    extended = Genome + Genome[:width]
    array = {0: PatternCount(symbol, Genome[:width])}

    for i in range(1, n):
        array[i] = array[i - 1]

        # Remove the outgoing symbol.
        if extended[i - 1] == symbol:
            array[i] -= 1

        # Count the incoming symbol.
        if extended[i + width - 1] == symbol:
            array[i] += 1

    return array


if __name__ == "__main__":
    print(FasterSymbolArray("ATTA", "A"))
