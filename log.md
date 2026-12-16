# Research and review record · 16 December 2026, UTC

This project started as a solution attempt on [PC-90101](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186).
During the work its proposer released an interval and then a complete
five-block calculation. We are contributing a review with a separate
four-source proof. The clock times below record our actions, not
priority claims.

* 17:29–17:33. Checked the Commons snapshot, GitHub and #1186, read
  Qian's work on entries 5 and 6 and the pinned Julia sources and
  compared the paper tables. Tested all three permutations as a
  parameter check. Built two orientations of both sectors and surveyed
  shortening on four, five and six sources. Four have only zero-tag
  kernels. Five already admit logicals; using five without carrying
  kernel tags would be incorrect. We kept four and chose X0, Z1.
* 17:35–17:42. Tried shortening the five- and seven-source results by
  adding local stabilizers, including temporary increases. This gave
  weight 38 even in X, where seven alone had found 40. This heuristic
  is not part of the lower bound. Used a forward row construction as
  a check. Confirmed the order-three translations. A degree cutoff
  of 36 is sufficient by evenness. Worked out the pair-of-pairs rule
  at size eight and the half-set rule at nine. Wrote the high-set
  schedule and reverse coverage audit.
* 17:37:55–17:57:10. Compiled the four primary programs (GNU C++20,
  -O3 -march=native -fopenmp). Initial low runs used four threads
  per orientation, no command-line arguments, through 39. Sectors
  not used in the proof were exploratory. Seven, middle and high
  used 12, 14 and 10 threads per sector with arguments 0 40.
  All required outputs reached DONE. A seven-source Z minimum
  appeared at free mask 53. Middle recovered an X support of weight
  38 at mask 57 independently of heuristic shortening.
* 17:53–17:56. Found [#1743](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743),
  then an interval 34 to 38. Checked its conventions. Generated
  alternate programs. The ungrouped version was slow in middle and
  high; retired those four incomplete pilot jobs. Grouping equal
  tags within a residual reproduced the primary rows on X mask 15.
  Started both larger programs afresh at 17:56:28. Retained the
  ungrouped lookup in low and seven. The final generator reconstructs
  all four alternate sources byte for byte.
* 17:57–18:01. Compared the full matrices, all 3,060 four-sets per
  side, direct parity identities and all positions of the actual
  schedule. Verified local word counts, both input digests, and
  the plan digest. Rejected ten bad witnesses, ten incorrect edge
  tables, three incomplete schedules and forty damaged transcripts.
  Checked three positive cases under UBSan; see control.txt.
  Direct shortening without tags over all 2,856 five-set orbits
  per sector, with our orientations, gives restricted minima 44 and 60.
* 18:03–18:07. Found #1743 revised to the two exact distances. We
  checked the new proof and its source separately. Our alternate
  jobs all exited normally. All 16,320 numerical records agree with
  the primary (comparison-runs.txt). The two orders printed 707 and
  703 successive minima respectively; all were verified individually.
  The computational proof is the coverage argument and complete
  search, not a claim of a short formal certificate.

## Specific review checks of ce9891d

Downloaded the [author's release](https://github.com/QingyunQian/OpenProblemHunter/tree/ce9891d2f43defabe7329c03f4ccc63f6882bbee/problems/PC-090101-lifted-distance/exact).
From that directory, with the two pinned Julia files alongside it,
ran the following (full X and Z concurrently):

```sh
sha256sum -c SHA256SUMS
python3 -IS check_source.py ../test.jl ../construction.jl
python3 -IS verify.py --mode positive
OMP_NUM_THREADS=12 python3 -IS verify.py --sector X
OMP_NUM_THREADS=12 python3 -IS verify.py --sector Z
```

All 21 archived hashes passed. Positive indices 1069 and 2659 gave
weight 38, rank 429. The unmodified full driver compared 2,856 rows
per sector byte for byte and printed:

```text
X full PASS, no logical through 36, odd weights excluded, distance 38
Z full PASS, no logical through 36, odd weights excluded, distance 38
```

The reported search times here were 92.2983 and 87.034 seconds.
We did not use the author's alternate search as a substitute for
our four-source computation. Our own tie check gave:

```text
10 9189180 cases passed
11 7383168 cases passed
12 18564 cases passed
```

At ten it checks all placements of the six highs when an exterior
four is present, plus every four-set for the triple rule. At eleven
it checks all placements of zero through three exceptions; at twelve
all occupied sets. It maximizes the mask over rotations and ties.
Direct tag-free shortening on the author's right sides gives minima
70 and 60. The first comparison incorrectly expected 76 in X from
the **first** improving trial; the complete list decreased through
74, 72 to 70. The separate row-kernel computation reached 70 too.
See comparison.txt for the mask and syndrome checks.

The trace combines timestamped research actions and outputs from the
two sessions. It omits private details, other projects, administration
and portions of third-party text. The live programs continued between
sessions. Input, program and transcript comparisons were performed
on the outputs of those programs; no completion is inferred from a
poll or a timeout.
