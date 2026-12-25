# Bioinformatics Algorithms in Python

I wrote these 17 Python exercises to explore how algorithms find patterns in DNA strings. The collection starts with counting repeated substrings and progresses to comparing different ways to search for motifs.

[Examples and expected outputs](examples/EXAMPLES.md) · [Automated tests](tests/test_algorithms.py) · [Academic references](REFERENCES.md)

## Try an example

Where does `ATA` occur in `ATATA`? The [pattern matching script](1.Pattern%20matching/3.Pattern%20Matching.py) returns both starting positions, including the overlapping match.

```python
>>> PatternMatching("ATA", "ATATA")
[0, 2]
```

Python counts from zero. The first match starts at position 0, and the second starts at position 2. They share the middle A.

## Explore the 17 scripts

### 1. [Pattern matching](1.Pattern%20matching/)

- [Finding the most frequent k-mers](1.Pattern%20matching/1.Finding%20the%20Most%20Frequent%20k-mers.py)
- [Reverse complement](1.Pattern%20matching/2.Reverse%20Complement.py)
- [Exact pattern matching](1.Pattern%20matching/3.Pattern%20Matching.py)

### 2. [Genome analysis](2.Genome%20Analysis/)

- [Approximate pattern matching](2.Genome%20Analysis/1.Approximate%20Pattern%20Matching.py)
- [Symbol array construction](2.Genome%20Analysis/2.Symbol%20Array%20Construction.py)
- [Faster symbol array](2.Genome%20Analysis/3.Faster%20Symbol%20Array.py)
- [Minimum skew analysis](2.Genome%20Analysis/4.Minimum%20Skew%20Analysis.py)

Compare the two symbol array scripts. One counts each window from scratch. The other updates the previous count as the window moves.

### 3. [Motif finding](3.Motif%20Finding/)

- [Profile matrix construction](3.Motif%20Finding/1.DNA%20Motif%20Profile%20Matrix%20Construction.py)
- [Consensus sequence and motif scoring](3.Motif%20Finding/2.Consensus%20Sequence%20and%20Motif%20Scoring.py)
- [Most probable k-mer](3.Motif%20Finding/3.Profile%20Most%20Probable%20k-mer%20Search.py)
- [Greedy motif search](3.Motif%20Finding/4.Greedy%20Motif%20Search.py)

### 4. [Pseudocounts and randomized methods](4.Motif%20Finding%20with%20Pseudocounts/)

- [Profile matrix with pseudocounts](4.Motif%20Finding%20with%20Pseudocounts/1.Profile%20Matrix%20Construction%20with%20Pseudocounts.py)
- [Greedy search with pseudocounts](4.Motif%20Finding%20with%20Pseudocounts/2.Greedy%20Motif%20Search%20with%20Pseudocounts.py)
- [Profile-based motif search](4.Motif%20Finding%20with%20Pseudocounts/3.Profile-Based%20Motif%20Search.py)
- [Randomized motif search](4.Motif%20Finding%20with%20Pseudocounts/4.Randomized%20Motif%20Search.py)
- [Weighted random sampling](4.Motif%20Finding%20with%20Pseudocounts/5.Profile-Generated%20String%20Using%20Weighted%20Random%20Sampling.py)
- [Gibbs sampler](4.Motif%20Finding%20with%20Pseudocounts/6.Gibbs%20Sampler%20for%20DNA%20Motif%20Discovery.py)

## Run the tests

The scripts and tests use Python 3 and its standard library. No extra packages are required.

Download and extract the ZIP from **Code → Download ZIP**, or clone the repository with Git.

```bash
git clone https://github.com/guptalakshay196-code/Bioinformatics-Starter-Projects.git
cd Bioinformatics-Starter-Projects
```

Open a terminal in the folder containing this README and the `tests` folder. Choose the command for your system.

| System | Command |
| --- | --- |
| Windows PowerShell | `py tests/test_algorithms.py` |
| macOS or Linux | `python3 tests/test_algorithms.py` |

The suite runs 17 tests, one per script. A successful run ends with `OK`. For the three randomized exercises, the tests check that the results are valid for the input. The exact output can vary between runs.

Some scripts only define functions. See the [examples](examples/EXAMPLES.md) for calls you can try in each file.

## Learning resource

I studied these topics through UC San Diego’s [Biology Meets Programming: Bioinformatics for Beginners](https://www.coursera.org/learn/bioinformatics) on Coursera. See [REFERENCES.md](REFERENCES.md) for course credits.

## Related projects

- [DNA Sequence Analyzer](https://github.com/guptalakshay196-code/dna-sequence-analyzer)
- [Python Practice Projects](https://github.com/guptalakshay196-code/python-practice-projects)

## Author

**Lakshay Gupta** · B.Tech Bioinformatics, IILM University, Greater Noida  
[GitHub](https://github.com/guptalakshay196-code) · [LinkedIn](https://www.linkedin.com/in/lakshay-gupta-1b5562400/)
