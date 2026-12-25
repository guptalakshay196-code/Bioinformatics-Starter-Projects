# Examples and expected outputs

[Back to the project index](../README.md)

These 17 examples use short, invented strings. Click a script name to see its source. The values below are reference results, not an automated test report.

## How to read the examples

Each row belongs to a separate Python file. To see a return value, open a local copy of that file and put the expression inside `print(...)` after the function definitions. For example, in the pattern matching file, add this line.

```python
print(PatternMatching("ATA", "ATATA"))
```

Expected output

```text
[0, 2]
```

Positions start at zero. The two matches overlap at the middle A.

## 1. Pattern matching

| # | Source | Python expression | Expected value |
|---|---|---|---|
| 1 | [Frequent words](../1.Pattern%20matching/1.Finding%20the%20Most%20Frequent%20k-mers.py) | `FrequentWords("ATATA", 2)` | `['AT', 'TA']` |
| 2 | [Reverse complement](../1.Pattern%20matching/2.Reverse%20Complement.py) | `ReverseComplement("AAGC")` | `'GCTT'` |
| 3 | [Pattern matching](../1.Pattern%20matching/3.Pattern%20Matching.py) | `PatternMatching("ATA", "ATATA")` | `[0, 2]` |

For example 1, pass the number `2` without quotation marks. Both pairs occur twice. For example 2, the script already reads keyboard input. Type `AAGC` and press Enter to see `GCTT`.

## 2. Genome analysis

| # | Source | Python expression | Expected value |
|---|---|---|---|
| 4 | [Approximate matches](../2.Genome%20Analysis/1.Approximate%20Pattern%20Matching.py) | `ApproximatePatternMatching("ATACA", "ATA", 1)` | `[0, 2]` |
| 5 | [Symbol array](../2.Genome%20Analysis/2.Symbol%20Array%20Construction.py) | `SymbolArray("ATTA", "A")` | `{0: 1, 1: 0, 2: 1, 3: 2}` |
| 6 | [Faster symbol array](../2.Genome%20Analysis/3.Faster%20Symbol%20Array.py) | `FasterSymbolArray("ATTA", "A")` | `{0: 1, 1: 0, 2: 1, 3: 2}` |
| 7 | [Minimum skew](../2.Genome%20Analysis/4.Minimum%20Skew%20Analysis.py) | `MinimumSkew("CAG")` | `[1, 2]` |

Examples 5 and 6 should agree. The four two-letter windows are `AT`, `TT`, `TA` and `AA`. The last one wraps back to the beginning. If the faster version returns `None`, check that it returns the dictionary after the loop.

## 3. Motif finding

For any row that uses `D` or `P`, place these definitions before the example call in that script.

```python
D = ["TAC", "ACG", "GAC"]
P = {
    "A": [0.7, 0.1],
    "C": [0.1, 0.7],
    "G": [0.1, 0.1],
    "T": [0.1, 0.1],
}
```

| # | Source | Python expression | Expected value |
|---|---|---|---|
| 8 | [Profile matrix](../3.Motif%20Finding/1.DNA%20Motif%20Profile%20Matrix%20Construction.py) | `Profile(["AC", "AT"])["C"]` | `[0.0, 0.5]` |
| 9 | [Consensus and score](../3.Motif%20Finding/2.Consensus%20Sequence%20and%20Motif%20Scoring.py) | `(Consensus(["AC", "AT", "AC"]), Score(["AC", "AT", "AC"]))` | `('AC', 1)` |
| 10 | [Most probable pair](../3.Motif%20Finding/3.Profile%20Most%20Probable%20k-mer%20Search.py) | `ProfileMostProbableKmer("TAC", 2, P)` | `'AC'` |
| 11 | [Greedy search](../3.Motif%20Finding/4.Greedy%20Motif%20Search.py) | `GreedyMotifSearch(D, 2, 3)` | `['AC', 'AC', 'AC']` |

Example 8 shows just the C row of the returned matrix. In example 9, only one character differs from the consensus.

## 4. Pseudocounts and randomized exercises

Use the same `D` and `P` definitions from section 3.

| # | Source | Python expression | Expected value |
|---|---|---|---|
| 12 | [Profile with pseudocounts](../4.Motif%20Finding%20with%20Pseudocounts/1.Profile%20Matrix%20Construction%20with%20Pseudocounts.py) | `ProfileWithPseudocounts(["AC", "AT", "AC", "AT"])["C"]` | `[0.125, 0.375]` |
| 13 | [Greedy search with pseudocounts](../4.Motif%20Finding%20with%20Pseudocounts/2.Greedy%20Motif%20Search%20with%20Pseudocounts.py) | `GreedyMotifSearchWithPseudocounts(D, 2, 3)` | `['AC', 'AC', 'AC']` |
| 14 | [Profile-based search](../4.Motif%20Finding%20with%20Pseudocounts/3.Profile-Based%20Motif%20Search.py) | `Motifs(P, D)` | `['AC', 'AC', 'AC']` |

### Results that can vary

| # | Source | Python expression | What to check |
|---|---|---|---|
| 15 | [Randomized search](../4.Motif%20Finding%20with%20Pseudocounts/4.Randomized%20Motif%20Search.py) | `RandomizedMotifSearch(D, 2, 3)` | `list` of three valid pairs, one per input string |
| 16 | [Weighted sampling](../4.Motif%20Finding%20with%20Pseudocounts/5.Profile-Generated%20String%20Using%20Weighted%20Random%20Sampling.py) | `ProfileGeneratedString("TAC", P, 2)` | `'TA'` or `'AC'` |
| 17 | [Gibbs sampler](../4.Motif%20Finding%20with%20Pseudocounts/6.Gibbs%20Sampler%20for%20DNA%20Motif%20Discovery.py) | `GibbsSampler(D, 2, 3, 10)` | `list` of three valid pairs, one per input string |

For examples 15 and 17, the first pair must be `TA` or `AC`, the second `AC` or `CG`, and the third `GA` or `AC`. A repeated result is possible. The exact list can change between runs.
