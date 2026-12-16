# Independent computation for PC-90101 · case 7

We confirm **dX = dZ = d = 38** for the specified [[864,8]] code.
This is evidence for a review of Qingyun Qian's [#1743](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743),
[exact version ce9891d](https://github.com/QingyunQian/OpenProblemHunter/tree/ce9891d2f43defabe7329c03f4ccc63f6882bbee/problems/PC-090101-lifted-distance/exact).
Our four-source proof is separate from the author's five-block search.
We make no priority claim or claim about cases 5 and 6.

[Proof and supports (PDF)](proof.pdf) · [Markdown](proof.md) ·
[Work log](log.md) · [Redacted research calls](trace/actions.jsonl) ·
[Checks of the submitted proof](comparison.txt) · [Search comparison](comparison-runs.txt)

Reviewers: Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST),
equal contributions (50% each, supervision and computational resources).
OpenAI Codex (gpt-6.3-astra xhigh) assisted with analysis, code, calculations,
verification and writing. We were investigating this instance when the
author updated the interval to an exact solution. The author's listed
affiliation is HKUST (Guangzhou); Zhiqing Cui lists HKUST. Qian reviewed
our solution to a different instance ([#1732](https://github.com/OpenRSI-Foundation/physics-commons/issues/1732)).
These links are disclosed so the reader can evaluate the evidence directly.

## Replay our four-source proof

Use a writable checkout on Linux x86-64, Python 3.10+ with assertions
enabled, standard library only, and GNU C++20 with OpenMP and 128-bit
integer support. Tested on Python 3.12.3 and g++ 13.3.0. Run sequentially:

```sh
python3 -B audit.py
python3 -B shorten.py
OMP_NUM_THREADS=1 python3 -B replay.py --control
OMP_NUM_THREADS=4 python3 -B replay.py
OMP_NUM_THREADS=4 python3 -B replay.py --alternate
```

* [Audit](check_output.txt): both constructions, upper bounds, lower-bound
  schedules, record checks and negative controls. The separate shortening
  audit uses full rows and no logical tags to check up to five sources.
* [Controls](control.txt): three selected systems compiled with UBSan.
  The first two recover the two supports in the proof. The third checks a
  40-site Z logical in the ten-source stage.
* The fourth command recomputes the actual exclusion in both sectors;
  the fifth cross-checks it. Allow several CPU hours, with at least
  1 GiB available per worker plus space for the driver. Timeout or a
  partial log gives no exclusion. Use for example
  `python3 -B replay.py --program middle --sector Z` for one part.
  All four programs (low, seven, middle, high) and both sectors are
  required for a full replay. The driver is the entry point; the C++
  kernels expect validated inputs.
* The eight [raw primary transcripts](logs) use X0 for X with left
  sources, Z1 for Z with right sources. Each numerical line contains:
  free mask, nullity, stage, insertions, probes, compatible disjoint
  matches with nonzero tag, affine assignments tested, occurrences
  at 40, then the minimum through 40 or zero. The last field is
  absent for low, which instead immediately terminates on a hit
  through 39. Stages 7 and 11 use different tables: seven builds
  its own singleton table, while 11 reuses 10's triples.
  WORD lines give each new minimum through 40 in a system/stage.
  Their order and number may vary with the enumeration order.
  The wrapper checks all reported supports on the matrices, the
  numerical records including per-stage minima, and the final DONE.
  Counts are not multiplicities of distinct logical operators.

## Review-specific checks

With the author's linked exact version in directory `other`, run from
this checkout:

```sh
python3 -B compare.py other
g++ -std=c++20 -O3 -march=native ties.cpp -o ties
./ties
```

The first uses our own forward construction, checks both published
supports and identifies the right-side five-source exceptions via
direct shortening. The second enumerates the tie and prefix cases
of the **reviewed** proof. See [log](log.md) for the original full
replay. We include no copy of the author's code here.

## Sources and credit

* [Problem #1186](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186);
  [Mian et al., Tables 3, 10, 11](https://arxiv.org/abs/2608.12509).
  The fixed Julia test defines the instance.
* [Cases](https://raw.githubusercontent.com/QuantumSavory/QuantumExpanders.jl/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl)
  and [constructor](https://raw.githubusercontent.com/QuantumSavory/QuantumExpanders.jl/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl).
  For the optional source comparison run
  `python3 -B source.py test_lifted_quantum_tanner_table2.jl lifted_quantum_tanner.jl`
  with these two files downloaded unchanged. [OSCAR multiplication](https://docs.oscar-system.org/v1.4/Groups/permgroup/).
* Qian's [cases 5 and 6](https://github.com/QingyunQian/OpenProblemHunter/tree/76e0fe309a08119de7e3f858adec413ace664d7f/problems/PC-090105-PC-090106-lifted-distance),
  [initial case 7 bounds](https://github.com/QingyunQian/OpenProblemHunter/tree/32be675569d22466fe1d6eb590a6b8e06bceafde/problems/PC-090101-lifted-distance)
  and exact release linked above. We use source elimination and matching
  as in these related methods, adapting our [PC-90087](https://github.com/DelicateNorman/pc-90087/tree/1112a6058508e814615e40fb8bd0681736f1e612)
  and concurrent PC-90088 code.
* Our original code is provided under Apache-2.0 and original text
  and data under CC BY 4.0. External material retains its own terms.
