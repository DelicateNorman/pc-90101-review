# Exact X and Z distances of the 864-qubit lifted Tanner code, case 7

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Independent verification of [#1743](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743).** For the fixed code in [PC-90101](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186),
in physical Hamming weight and with ideal measurements, we obtain
$$
d_X=d_Z=d=38.
$$
This is a finite computer-assisted proof. We give supports in **both**
sectors, an explicit row sum ruling out all odd weights, and a search
covering every logical through 36. No lower bound from another search
is assumed.

The estimates for this case in Mian et al., Table 3, are 42 and 40.
Qingyun Qian's [#1743](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743)
initially reported $34\le d\le38$ and evenness. Its
[updated proof](https://github.com/QingyunQian/OpenProblemHunter/blob/ce9891d2f43defabe7329c03f4ccc63f6882bbee/problems/PC-090101-lifted-distance/exact/proof.md)
now gives both exact distances, using five free blocks on the right.
Our four-source computation reached the same result before we saw
that update. We supply it as a cross-check, using the same group
ordering. We credit Qian's work on cases 5 and 6
([#1629](https://github.com/OpenRSI-Foundation/physics-commons/issues/1629),
[#1630](https://github.com/OpenRSI-Foundation/physics-commons/issues/1630))
and on Tanner-code search by source elimination. We adapt our
[PC-90087 method](https://github.com/OpenRSI-Foundation/physics-commons/issues/1717)
and our concurrent work on PC-90088 to the larger local checks, eight
logical tests and smaller translation group here. We use different
source sides for X and Z, and distinguish the number of degrees above
three to make a complete cut at 36 feasible.

## 1. Identifying the code

Use [entry 7](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L247-L276)
(one-based) in the frozen test, with the [constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl).
We use its matrix entries, not an inference from the name of the code.
All indices below start at zero except points of permutations. Group
elements are the 18 six-tuples of images for $C_3\times S_3$, in
lexicographic order: any cyclic shift of $(1,2,3)$, followed by any
permutation of $(4,5,6)$. The product $xy$ applies $x$ first, as in
[OSCAR](https://docs.oscar-system.org/v1.4/Groups/permgroup/).
The generators are in this group and generate it: $(5\,6)$ and
$(4\,5\,6)$ generate the second factor and cancelling that factor from
$(1\,3\,2)(4\,5\,6)$ generates the first. Repetitions in the two lists
count separately. Denote their elements by $A_i,B_j$ in the order given.

Use physical site $q=18(6i+j)+\operatorname{idx}(g)$ for
$0\le i<8,\ 0\le j<6$ and group element $g$. To obtain the support for
a different order of the group, replace the last index by the zero-based
index of the same tuple in that order. This replaces every group index
in the row blocks by the same permutation and relabels all physical
columns identically in X and Z. It preserves Hamming weight, zero
syndrome and row-space membership.

In column notation let $H_A,G_A,H_B,G_B$ be H844, G844, H633, G633
from the test. Encode bit zero at the top of a column. The lists are

$$
\begin{aligned}
 H_A&=(1,2,4,8,14,13,11,7),&
 G_A&=(14,13,11,7,1,2,4,8),\\
 H_B&=(1,2,4,6,5,3),&
 G_B&=(6,5,3,1,2,4).
\end{aligned}
$$

The first column permutation is the identity and the second is
$P=(0,1,5,4,3,2)$ as a list of images. In each matrix split the
432 rows into two halves, left and right. In one half, a vertex $u$
has rows $18t+\operatorname{idx}(u)$ for $0\le t<12$, relative to
that half. Bit $3a+b$ of $h\otimes v$ is $h_a v_b$.
Each site touches a single vertex on each side. Put $\ell=A_i^{-1}g$.
The nonzero blocks in the column of $q$ are:

| Matrix | Left vertex | Left column | Right vertex | Right column |
|---|---|---|---|---|
| $H_X$ | $g$ | $H_A[i]\otimes G_B[j]$ | $\ell B_j$ | $H_A[i]\otimes G_B[P(j)]$ |
| $H_Z$ | $gB_j$ | $G_A[i]\otimes H_B[P(j)]$ | $\ell$ | $G_A[i]\otimes H_B[j]$ |

Indeed, in row $h$ the Julia blocks for left and right action put
their ones at **columns** $A_i h$ and $h B_j^{-1}$. The top X half
uses neither action, the bottom X half both, the top Z half the
right action and the bottom Z half the left. Solving for the row
gives this table. A second calculation instead loops over all
rows and applies the forward rules; the entire matrices agree.
The optional source comparison reads the arrays directly from
the digest-checked Julia files. This is a transcription and two
binary calculations, not a native Julia run.

The matrices commute in the CSS sense $H_X H_Z^T=0$ and both
have binary rank 428, leaving $864-2\cdot428=8$ encoded qubits.
For **either** matrix, sum every third local row on the left (bit
indices $2,5,8,11$), and all local rows on the right, at all
vertices. The result is the all-ones row. To see this, every column
of $H_A$ and $G_A$ has odd parity. Writing $\tau$ for bit 2 and
$\pi$ for parity, one checks from the six-column lists that for
each $j$,
$$
\tau(G_B[j])+\pi(G_B[P(j)])=1,\qquad
\tau(H_B[P(j)])+\pi(H_B[j])=1
\quad\text{in }\mathbb F_2.
$$
Every zero-syndrome word thus has even weight, in both sectors.

## 2. Witnesses

Here are the two zero-based supports in the above order. First X:

```text
3 39 61 62 72 97 98 288 290 295 297 304 305 396 398 403 405 412 413
544 580 612 626 629 652 688 722 727 729 734 736 760 796 830 835 837 842 844
```

Then Z:

```text
340 343 345 354 388 389 415 424 425 444 445 449 460 461 463 466 467
480 481 484 485 487 489 525 556 568 569 570 595 597 633 664 676 677
678 703 705 741
```

Each has 38 distinct positions. In either sector let $H$ be the
opposite check matrix and $S$ the same-sector stabilizer matrix.
For the listed vector $v$, $Hv^T=0$ and adjoining $v$ to $S$
raises its rank from 428 to 429. These are separate logical tests;
we need no anticommutation relation between the two witnesses.

## 3. Linear reduction

Choose eight independent extensions $T$ of the rows of $H$ in
$\ker S$. Elimination constructs such rows by solving the pivot
equations with one free coordinate set to one at a time and keeping
rank increases. The audit verifies $ST^T=0$ and rank 436 of the
stack of $H,T$. Its kernel therefore contains $\operatorname{row} S$
and has dimension 428, proving equality. Among words satisfying
the $H$ equations the logical ones are exactly those with nonzero
eight-bit tag $Tv^T$.

For X let the sources be the **left** vertices of $H_Z$. For Z
use the **right** vertices of $H_X$. Call the other side the
targets. Each source has 48 distinct sites, and these source
groups partition the 864 sites. At a source the 48 labels are
nonzero and distinct. Hence a nonempty selection with zero label
sum has degree at least three. There are at most twelve occupied
sources through weight 36. The numbers of local zero sums by degree
are the following, in both cases:

| Degree | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|:--|--:|--:|--:|--:|--:|--:|--:|
| Count | 0 | 0 | 32 | 108 | 672 | 3,808 | 17,472 |

The programs enumerate increasing indices, continuing also after
any zero sum. The labels agree in order at every source for a
fixed orientation. The audit counts subsets independently, starting
at one empty subset and for each label $a$ adding the previous
degree-$j$ count at sum $b$ to degree $j+1$ at sum $b\oplus a$
in descending degree order.

Adding six modulo 18 to the group index multiplies by a fixed central
element of order three. The column table shows that it translates
all endpoints the same way and leaves local vectors unchanged.
The audit also checks this on every check row. This preserves weights
and the logical predicate, without requiring invariance of individual
tag bits. No such translation exchanges the two sectors in our proof.

Choose a four-set $F$ of free sources. Use bit $u$ for source $u$ in
an integer mask. Translate the entire problem to make $F$ the least
mask among its three rotations by $0,6,12$. The action is free on
four-sets since any invariant set has size divisible by three. This
leaves $\binom{18}{4}/3=1020$ systems per sector. Number the 14
outside sources in increasing order after translation. Some other
sizes have fixed sets; we enumerate actual orbits for those sizes.

Let $B$ be the free part of $H$, using the 192 free columns,
48 free-source checks and 216 target checks. All deleted checks
vanish on these columns. For **every** four-set, the audit finds
that adjoining the restricted $T_F$ does not increase the rank
(using all 432 check rows). Thus $T_F$ kills $\ker B$ and a logical
supported on four or fewer sources is impossible by padding. For
$k=\dim\ker B$ the largest values are 22 in X and 18 in Z. A
five-source version of the rank property would be false: an
independent calculation on all five-source orbits gives minimum
logical weights 44 in X and 60 in Z under this restriction.

For disjoint exterior words with vanishing source sums let
$(b,\tau)$ be their syndrome on the retained rows and their tag.
With a fixed pivot basis for columns of $B$, reduce $b$, keeping
the vector $p$ of coefficients used. Form
$$
R=b+Bp,\qquad \sigma=\tau+T_Fp.
$$
The reduction, including $p$, is linear. We may therefore add
quantities computed on individual sites by XOR. Each dependent
column produces a kernel vector containing that column and earlier
columns only; these form a basis by triangularity and rank-nullity.
The residual vanishes iff $b$ is in the image. In that case the
free choices are $p+\ker B$, all with corrected tag $\sigma$.
The remaining source equations already hold by construction.

Store the $264-(192-k)=72+k$ residual bits in nonpivot rows
followed by the eight tag bits, in 128 bits. A logical completion
exists iff the combined key belongs to $[1,255]$. Equivalently
two halves need equal residuals and unequal corrected tags.
For every such match on distinct exterior sources, the algorithm
examines the $2^k$ free completions and adds the outside weight
to each free population count. Starting with $p$, at step $j>0$
it toggles kernel vector $\nu_2(j)$. This traverses the reflected
Gray code $j\oplus\lfloor j/2\rfloor$, a bijection on the coefficient
strings. No free source is required to end nonempty.

## 4. Cover for the cutoff 36

Let $s$ be the number of occupied sources and
$w_1\ge\cdots\ge w_s\ge3$ the degrees. For each $j$,
$$
j w_j+3(s-j)\le36.
$$
Normally choose the four largest degrees free, breaking ties
arbitrarily. Normalize $F$ and all designated outside positions
together. The search can and does include redundant choices.
It suffices to cover at least one split for each word.

### Five through nine

* **Five.** $w_5\le7$. Test all singletons through degree seven
  on each outside source. Here and below a singleton means one
  nonempty local word.
* **Six.** $w_5,w_6\le6$. Query singletons through six against
  all singletons through seven.
* **Seven.** $w_5\le6$ and $w_6\le5$. Query pairs of degrees at
  most five each against singletons through six. Extra queries
  of degrees six and three in both orders are harmless.
* **Eight.** The remaining four degrees $a\ge b\ge c\ge d$ can
  be paired as $(a,d),(b,c)$ with both sums at most eight. Indeed
  $a\le5$; if $a=5$ then $b+c+d\le11$ implies $d=3$ and $b+c\le8$.
  Store and query all pairs of total degree at most eight. Each
  disjoint match can be oriented so the queried pair has smaller
  first position; this is the only ordering restriction between pairs.
* **Nine.** $w_5\le4$, since five fives and four threes already
  cost 37. Split the 14 positions into two halves of seven.
  Some three of the five positions are in one half. Query all
  such triples against all pairs, using every degree-three and
  degree-four choice.

### Ten

Let $h$ count the high vertices (degrees at least four), and call
degree at least five exceptional. The six available units beyond
the baseline 30 imply $h\le6$ and at most $6-h$ exceptions. Store all
triples of degree-three words on distinct outside sources. We specify
a queried triple so that the other three outside words belong to
this table.

1. If $h\le4$, all six outside degrees can be made three. Some
   three outside sources are among positions 0 through 10, as
   there are just three later positions. Query all triples in
   that prefix.
2. If $h=5$, first normalize the high set. Try as $F$ the
   complement within it of its first or second vertex, separately.
   At most one vertex is exceptional, so we can leave out a
   degree-four vertex. Split the 13 vertices outside the high
   set, in order, into parts of sizes $4,3,3,3$. The five lows
   include two in one part. Query those two together with the
   omitted high. All three remaining lows are covered by the table.
3. If $h=6$, normalize the high set; all highs have degree four.
   Take a prescribed four of the six free. At least one of the
   four lows lies among the first nine of the twelve vertices
   outside the high set. Query such a low together with the
   two remaining highs. Again the table covers the other lows.

For the last two cases normalize the selected four-set after
choosing the query. The deterministic choice among four-sets
at $h=6$ balances work; the proof needs only that it is a subset
of the highs. A high set with a nontrivial stabilizer causes
no problem: use any translation to its representative and the
argument covers every placement of the lows there.

### Eleven and twelve

At eleven there are at most three high vertices, so choosing
the four largest free leaves seven threes. Four are in one of the
two halves of seven. Query those quadruples against the low triples.

At twelve, $12\cdot3=36$ already. For each occupied set up to
translation by multiples of six, select just one four-subset, then
rotate it to its canonical orientation along with the other eight
vertices. Match the first four of those eight against the other four,
with all choices of degree-three words. Both the size-six and
size-twelve sets have 6198 orbits: there are $\binom{18}6$ sets
of each size and 15 fixed by each nonidentity translation, giving
$(\binom{18}6+30)/3$. This is **not** division by three of the
number of sets.

### Coverage audit

The audit enumerates the sorted degree profiles of total at most 36
for sizes 5 through 12. The counts in size order are
$1346,996,564,258,97,30,7,1$. It verifies the prefix and half-set
claims on actual position combinations. For the data-dependent
schedules the program exports the exact lists used by its search.
After the free mask each row contains kind 1 or 2 and three query
positions, the first one or two being high; or kind 12 and the eight
positions of the matching problem. The three counts are respectively
85,680, 55,782 and 6,198.

Independently of how these lists are generated, the audit maps
positions back into group indices. At size ten it recombines $F$
with the high part of each query and rotates that union to the
least high mask, carrying the free and required low masks along.
For each canonical high set, each possible choice of $6-h$ designated
exceptions and each choice of $10-h$ lows it finds a record freeing
all exceptions and requiring only available lows. Fewer exceptions
can be padded. This checks 18,378,360 cases for $h=5$ and 3,068,010
for $h=6$. At size twelve it recombines $F$ and the eight outside
positions and checks equality with the orbits of **all** twelve-sets.

## 5. Implementation and numerical evidence

Each program retains every inserted tuple. The primary singleton
tables use linked buckets. Larger tables use linked buckets of
distinct full keys and a list of tuples for each key. The bucket
and any preliminary presence bit depend on the residual only;
a query tests exactly the bit set by insertion. Every candidate
key in a selected bucket is compared, with XOR in $[1,255]$ required.
No hash collision or equal-key multiplicity can remove a match.
After unpacking, a repeated source discards that combination and
a disjoint match is checked again for its full key.

For the packed indices, the size-six table uses 15 bits for a
local index below 22,092; the size-seven table uses 13 for one below
4,620. Each also needs four bits for the position. At eight and
nine the stored pair uses two fields of 14 and two fields of 12 bits,
respectively (local index below 812 or 140, plus four position bits).
A stored triple of threes takes three 9-bit fields, each consisting of
four position and five local bits. A fixed-position quadruple needs
four 5-bit fields. The largest table has $\binom{14}3 32^3=11{,}927{,}552$
entries. This fits even the 24-bit node field of the alternate
implementation, including a sentinel. The counts use unsigned
64-bit integers and do not decide whether to accept a word.

The alternate version reverses the 48 sites at every source,
enumerates the next integer of each fixed popcount, row-reduces
the $264\times456$ matrix $[B\mid I]$ starting at the last free
coordinate, and explicitly builds all kernel sums by doubling a
list. Its lookup uses linear probing of the complete residual
(72 to 94 bits), with space for more slots than insertions.
Probing stops only on the correct residual or an empty slot; no
deletions occur. For the two larger programs it groups the tuples
under a residual by tag, skipping an equal tag as a whole. It
shares the input, position schedules, tuple packing, score criterion
and reporting with the primary code. Thus it checks key computational
steps but does not replace the coverage proof.

### Primary totals

For sizes five and six, the program stops with a hit on the first
logical through 39. None was found. For sizes seven through twelve
the program records successive improvements through weight 40,
retaining the minimum seen in each system and stage (zero denotes
no occurrence through 40). These settings permit positive checks;
**the cover is only for weights through 36**. No system returned
a nontrivial word at or below 36. These are the primary counts
of affine assignments, including repeated visits:

| Stage | X | Z |
|:--|--:|--:|
| 5 | 150 | 0 |
| 6 | 461,304 | 6,849,280 |
| 7 | 1,321,532,105 | 1,134,505,346 |
| 8 | 1,728,531,226 | 2,130,097,101 |
| 9 | 16,927,217,295 | 9,750,488,250 |
| 10 | 378,839,676 | 5,677,407,445 |
| 11 | 92,970,175 | 6,008,093,320 |
| 12 | 3,160,270 | 1,232,182 |
| Total | 20,452,712,201 | 24,708,672,924 |

An empty free source can make final occupancy smaller than the
stage label. Recorded supports at 38 and 40 cannot be used to
count minimum words. To reproduce the exclusion run the full
search, not just the transcript audit. Together with evenness and
the two supports this proves the stated distances.
