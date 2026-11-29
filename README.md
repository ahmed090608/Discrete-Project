# Network Motifs in an Email Network

CS1005 Discrete Structures - Fall 2026 Course Project

Finding network motifs (triad isomorphism classes that occur significantly
more or less often than in degree-preserving random graphs) in the SNAP
email-Eu-core dataset, following Milo et al., "Network Motifs: Simple
Building Blocks of Complex Networks".

## Group Members

| Name               | Roll Number |
|--------------------|-------------|
| Ahmed Bin Akhtar   | 25i-0764    |
| Syed Harun Pirzada | 25i-0600    |
| Awkash             | 25i-3205    |
| Hammad Haider      | 25p-3021    |

Section: B

## Parameters (derived from R)

- Roll suffixes: 764 + 600 + 3205 + 3021
- **R = 7590**
- Pair index = R mod 190 = 180 -> top-20 indices (15, 16)
- Department A = top-20[15] = department 9 (32 nodes, 146 internal edges)
- Department B = top-20[16] = department 8 (19 nodes, 134 internal edges)
- Number of random networks = 20 + (R mod 31) = 46
- Swap attempts per random network = (5 + (R mod 6)) x edges = 5 x edges
- Random seed = R = 7590

The top-20 departments are ranked by internal edge count (edges with both
endpoints in the department), descending, ties broken by smaller
department ID.

## Dataset

SNAP email-Eu-core: 1,005 people, 25,571 directed edges, 42 departments.
Self-loops removed, duplicate edges removed (simple directed graph).
Source: https://snap.stanford.edu/data/email-Eu-core.html

## How to Run

Requires Python 3 with matplotlib.

```
pip install matplotlib
python motif.py
```

The script prints the parameter list, the top-20 departments, observed
triad counts, Z-scores, motifs and anti-motifs for both departments,
and writes `motif_chart.png` (titled with R) in the current directory.
The dataset files are located relative to `motif.py`, so the script can
be launched from another working directory.

Run the unit tests with:

```
python -m unittest
```

## Method

- Each 3-node subset is encoded as a 6-bit integer over the six possible
  directed edges; the canonical code is the minimum over all 6 node
  orderings. The 13 connected canonical codes map to classes 1-13.
- Triads are counted by enumerating pairs of neighbours around each node
  (every connected triad has a node adjacent to the other two) and
  removing duplicates - no C(|V|, 3) enumeration.
- Null model: double-edge swaps. Two edges (a,b) and (c,d) are replaced
  by (a,d) and (c,b); the swap is rejected if it would create a
  self-loop or a duplicate edge. This preserves every node's in- and
  out-degree exactly (verified by assert).
- Z = (N(G) - mean) / population_std over the 46 random graphs;
  Z = 0 when std = 0. Z > 2 => motif, Z < -2 => anti-motif.

## Results Summary

Department 9 (Department A) has 32 members and 146 internal emails,
while department 8 (Department B) is smaller but much denser: 19
members with 134 internal emails. Despite the density difference,
both departments share the same two significant motifs: class 8 and
class 13 (canonical codes 23 and 63). Class 13 is the fully mutual
triad - all three members email each other in both directions - and
class 8 is a dense reciprocal pattern built around mutual edges.
Their strong positive Z-scores (dept 9: Z = 13.1 and 9.7; dept 8:
Z = 2.8 and 3.3) mean tight reciprocal clusters occur far more often
than degree-preserving random graphs predict. In practice, members of
both departments tend to reply to each other, forming close-knit
discussion groups rather than broadcasting one-way announcements.
Meanwhile most sparse one-directional classes are anti-motifs, so
email in these departments flows in reciprocal exchanges, not
one-way chains. See the console output and `motif_chart.png` for the
full tables and the grouped bar chart.

## Contributions

- **Ahmed Bin Akhtar (25i-0764):** project setup, GitHub repository,
  data loading and cleaning, induced subgraph construction, top-20
  department ranking, parameter derivation, main pipeline
  (`motif.py`), README.
- **Syed Harun Pirzada (25i-0600):**triad encoding, triad class, and 
  canonical classification (`triad_code`, `triad_class`), connected-triad 
  counting (`count_triads`), Z-score calculation, and the hand-worked 
  triad example for T3 (`triad_example`).
- **Awkash (25i-3205):** corrected the seeded double-edge
  randomization function (`randomize`), ensuring both edges are
  correctly updated after each accepted swap; updated the main
  pipeline and unit tests to use integer seeds; tested degree
  preservation and simple-graph constraints.
- **Hammad Haider (25p-3021):** added unit tests and fixed relative
  dataset lookup; results analysis, chart generation, video
  presentation, interpretation of department differences.
