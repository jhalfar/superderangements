# Superderangements

A superderangement on $`n`$ symbols is a string over $`1, \dots, n`$ that contains every derangement of
$`1, \dots, n`$ (a permutation with no fixed point) exactly once as $`n`$ consecutive letters.
[OEIS A324145](https://oeis.org/A324145) is the length $`a(n)`$ of the shortest one: 0, 2, 4, 22, 102, 662, 4678 for
$`n = 1`$ to 7 (Rob Pratt, 2019, with a TSP solver). This repository has the next four values:

| $`n`$ | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|
| $`a(n)`$ | 38,360 | 347,145 | 3,508,942 | 38,772,388 |

For each there is a string of that length and a certificate that no shorter string exists.

If a derangement may occur more than once (every derangement at least once), the shortest strings are the same for
$`n \le 8`$ and shorter from $`n = 9`$ on:

| $`n`$ | 9 | 10 | 11 |
|---|---:|---:|---:|
| every derangement exactly once (A324145) | 347,145 | 3,508,942 | 38,772,388 |
| every derangement at least once | 347,131 | 3,508,922 | 38,772,236 |

These values have strings and certificates too, in [`at-least-once/`](at-least-once/).

## Files

| file | what |
|---|---|
| `words/superderangement-N-L.txt` | a string of L letters for $`n = N`$, one line ($`n = 3`$ to 9; for $`n \le 7`$ of the known optimal length); for $`n = 10`$ and 11 `.txt.xz` |
| `certificates/assignment-dual-N.txt` | the lower-bound certificate for $`n = 8`$ and 9 (for $`n = 10`$ and 11 `.txt.xz`): one line `u v` per derangement in lexicographic order, then one for node 0 |
| `at-least-once/words/at-least-once-N-L.txt.xz` | the same for the variant with repeats, $`n = 9, 10, 11`$ |
| `at-least-once/certificates/overlap-dual-N.txt.xz` | its certificates |
| `check/sdcheck.py` | checks a string: every derangement exactly once, or at least once with `--repeats` (Python, standard library only) |
| `check/check_cert.c` | checks a string and a certificate, with the gap cost computed from its definition for every pair (C, $`n \le 10`$) |
| `check/certcheck.c` | the same for $`n \le 11`$ and for both variants; it computes the gap cost only where the certificate needs it (C with OpenMP) |

The letters are 1 to 9, then 0 for 10 and A for 11.

```sh
python3 check/sdcheck.py 8 words/superderangement-8-38360.txt
gcc -O2 -pthread -o check_cert check/check_cert.c
./check_cert 8 words/superderangement-8-38360.txt certificates/assignment-dual-8.txt
./check_cert 9 words/superderangement-9-347145.txt certificates/assignment-dual-9.txt

gcc -O2 -fopenmp -o certcheck check/certcheck.c
xz -dk words/superderangement-11-38772388.txt.xz certificates/assignment-dual-11.txt.xz
OMP_NUM_THREADS=8 ./certcheck 11 certificates/assignment-dual-11.txt words/superderangement-11-38772388.txt range
xz -dk at-least-once/words/at-least-once-11-38772236.txt.xz at-least-once/certificates/overlap-dual-11.txt.xz
OMP_NUM_THREADS=8 ./certcheck 11 at-least-once/certificates/overlap-dual-11.txt at-least-once/words/at-least-once-11-38772236.txt range overlap
```

`check_cert` prints `string length ... OK` and `violations 0, sum u + v = S, lower bound n + sum = L`. It goes through
every ordered pair of derangements: 220,032,722 pairs for $`n = 8`$ (about 20 seconds on one thread),
17,821,315,512 for $`n = 9`$ (about 22 minutes on one thread) and 1,782,122,206,482 for $`n = 10`$ (about 7.5 hours on
8 threads). `certcheck` prints `0 violations`, the lower bound and `CERTIFIED` when the string has exactly that
length. In `range` mode it checks every pair too, but it computes the gap cost only for the pairs where the
certificate asks for more than the plain overlap allows, which takes seconds even for $`n = 11`$. Its `full` mode is
the pair-by-pair check of `check_cert`.

## Why these are the minima

**The model.** For derangements $`d`$ and $`e`$, let $`c(d,e)`$ be the least $`k \ge 1`$ such that some string of
length $`n + k`$ starts with $`d`$, ends with $`e`$ and has no derangement among its windows strictly inside. Then

```math
a(n) = n + \min_{d_1, \dots, d_D} \sum_{i=1}^{D-1} c(d_i, d_{i+1}),
```

the minimum over all orders $`d_1, \dots, d_D`$ of the $`D`$ derangements. In a valid string, cut away what comes
before the first derangement window and after the last one; that removes no derangement. Let
$`p_1 < \dots < p_D`$ be the starts of the derangement windows. The part from $`p_i`$ to $`p_{i+1} + n`$ starts with
$`d_i`$, ends with $`d_{i+1}`$ and has no derangement window inside (it would be a second occurrence of some
derangement), so $`p_{i+1} - p_i \ge c(d_i, d_{i+1})`$. The length is $`n`$ plus the sum of these gaps. Conversely,
joining optimal connectors along any order gives a valid string of exactly that length: every window lies at some
$`p_i`$ or inside one connector. Neighbouring connectors share only the $`n`$ letters of one derangement, so the
gaps do not interact.

The cost $`c`$ is not always the plain overlap: an overlap is not allowed when it creates a derangement window
across the join, and then the next shorter overlap (or one extra letter between $`d`$ and $`e`$) is needed. No pair
is forbidden: $`c(d,e) \le n + 2`$ always.

**The lower bound.** Add a node 0 with cost 0 to and from every derangement; an order of the derangements is then a
tour through node 0. The certificate gives numbers $`u_i`$ and $`v_j`$ for every node with
$`u_i + v_j \le c(i,j)`$ for all $`i \ne j`$. Every tour visits each node once as a start and once as an end of an
arc, so its cost is at least $`\sum u + \sum v`$ (weak duality of the assignment problem). That sum is 38,352 for
$`n = 8`$, 347,136 for $`n = 9`$, 3,508,932 for $`n = 10`$ and 38,772,377 for $`n = 11`$, so the strings have at
least 38,360, 347,145, 3,508,942 and 38,772,388 letters.

**The strings.** The optimal assignment splits the derangements into cycles (160 for $`n = 8`$, 656 for $`n = 9`$,
7,584 for $`n = 10`$). Merging them into one path costs nothing here, which gives paths of cost equal to the bound
and the strings above. For $`n = 4`$ to 11 the assignment bound equals the minimum every time.

**At least once.** If derangements may repeat, the occurrences of derangement windows still give gaps between
consecutive occurrences, but now a gap only needs the plain overlap: $`k_0(d,e)`$ is the least $`k`$ with
$`d[k..n) = e[0..n-k)`$, and $`n`$ if there is none. The occurrences form a walk that may visit a derangement twice.
$`k_0`$ satisfies the triangle inequality, so a walk can be shortened to a path through every derangement once
without getting longer, and the same assignment bound with $`k_0`$ in place of $`c`$ applies ($`k_0`$ is also the
shortest-path closure of $`c`$). For $`n \le 8`$ the two bounds agree; from $`n = 9`$ on the cheapest strings repeat
some derangements (761, 7,217 and 59,172 repeated occurrences in the strings for $`n = 9, 10, 11`$).

## Credits

The sequence is José Eduardo Castrejón González's (2019). Rob Pratt computed and proved $`a(4)`$ to $`a(7)`$; Sigurd
Kittilsen and Lars Tveito found strings for $`n = 4`$ to 7 before that. I work on this with Claude (Opus 5.5) in
Claude Code.

Apache License 2.0 (`LICENSE`).
