# Verification guide

## Three starting points by hand

1. **The weighted matrix** on [page 5](paper.pdf#page=5). The two rows for an edge $ij$ add to $2(e_i e_i^t+e_j e_j^t)$. Each matching therefore has row sum $2I$. Swapping the weight lists for the first two matchings adds $2I$ and subtracts $2I$. The complete records differ and the encoded matrix stays the same. This is why the proof compares costs of prefixes rather than assuming the records agree.
2. **A change of sign** on [page 5](moving.pdf#page=5). Set $a=1/100$, $e=1/100000$, $t=2e/a=1/500$. The error in the first off-diagonal entry is $2t-e/2=0.003995$. The longer pair and the competing triple in the rival both give $2.4-e$. In the reference their difference is $(4-2a)t=0.00796$. Compare this difference with $e$ when the extra pair is heard.
3. **A long fourth basis vector** on [page 15](long.pdf#page=15). The smaller example has 477 horizontal sign pairs and nine outside pairs. Thus $2(477+9)-1=971$. In the larger example replace 477 by 12,177 to obtain 24,371. A wrong reference column survives until the last of these entries.
4. **The parameter at its limit** on [page 12](moving.pdf#page=12). At $a=.01$ and $e=.001$ put $b=7e-a/25=.0066$. Then $P_*=\min\{b,b/3,e\}=.001$ and the maximum is $1/50+P_*/2=.0205$. At $e=a/200=.00005$ the first case gives $(4/a-1/2)e=399.5\cdot.00005=.019975$, and so does the second, since there $b=-e$.

## Run the checks

Open a terminal in the extracted directory. Python 3.10 or later suffices. On systems where the executable is called `python3`, use that name. Keep assertions enabled.

```text
python -I -B verify.py
```

The first line confirms 19 file digests. `verify.py` then runs `check.py`, which runs `local.py`, `witnesses.py` and `long.py` in turn. A failed assertion, altered payload or incomplete manifest ends with a nonzero exit status. The checksum list protects against accidental changes. Obtain the outer archive hash from a trusted source for an independent byte comparison.

| Command | What is checked |
| --- | --- |
| `python -I -B check.py` | All examples below, with the displayed dimension bounds, the tied records, a 12-pair rectangle and fixed-volume examples |
| `python -I -B local.py` | Tangent linear programs for individual centers. Reports branches visited, automorphisms, the fixed-basis result and the result after basis changes |
| `python -I -B witnesses.py` | Rational affine regions for extremizing matrices in two and three dimensions, including the appendix of the second article |
| `python -I -B long.py` | Four-dimensional alignment, the alternative column, sharp certificate sums and the leading-term calculation |
| `python -I -B long.py --json` | The same four-dimensional calculation with detailed tables and exact fractions |

The tangent computation can detect a local continuum. The line `square_missing 0 8 None None` is expected because observing two sign pairs leaves a free entry. That program works one center at a time. It does not establish that every answer has been found. The papers contain the global proofs.

The witness calculation uses affine functions on convex parameter regions. Sorting at the average of the vertices proposes a common order. The checker verifies that order at every vertex, bounds all unlisted vectors by a uniform eigenvalue estimate and tests all bases that could improve the entry error. For each excluded basis it finds a single signed entry giving the lower bound throughout the region. A common basis gives the upper bound. The counts of vertices and bases include repetitions across regions. A closed region can include an endpoint with extra exact classes. The one-sided tests at such endpoints retain only the reference from the approaching side, as specified in the script.

The three regions named `nine pairs at the parameter limit` check the extremizing matrices of the appendix on [page 12](moving.pdf#page=12), at $t=1/100$. They are triangles in the plane of $(e,a)$ with corners $(0,0)$, $(.001,\ell/1000)$ and $(.001,h/1000)$ for $(\ell,h)=(175,200),(100,175),(0,100)$, so that $a/e$ lies between $\ell$ and $h$. The corner $(0,0)$ belongs only to the closure and serves the affine interpolation. There the program keeps the limit of the positive reference. It makes no claim about exact answers at $a=0$, which is not a parameter of the theorem.

The four-dimensional program also reads the four numerical tables of [long.tex](long.tex). It checks the printed triples against both offset lists, including both copies of the offset 32, then compares the horizontal and outside options and the stated sharp constants. For instance the second unit vector in the minus column gives $24-8=16$. The third gives $42-22=20$.

## Expected output of verify.py

With `check.py` alone, omit the first line.

```text
File digests match: 19
n=2: A=6 B=54925 M=9216
n=3: A=95042520 B=932002803855413 M=544195584
n=4: A=760916406454600956487200 B=245635453442282018133875231690991 M=13359066277478400
n=5: A=74157067578559726459909298605704315214798019179872000 B=8993939143034621394968893762441177205935051490890804742539 M=328050000000000000000000000
Two different greedy records of rank 10 share S: (14, 2, 2, 8, 33, 1, 2, 33, 2, 30)
Rectangle: 12 pairs, residual 1/18432 and optimal ratio 201/200
Fixed volume: square, hexagon and last-tie witnesses passed
rank_one 1 2 1/25 1/25
square_missing 0 8 None None
square_partial 2 8 3/2 3/2
square_complete 1 8 1 1
rectangle 2 4 201/200 201/200
hexagonal 1 12 3/2 1
cubic_first_of_six 6 48 3/2 3/2
ternary_plus 1 12 1 1
ternary_minus 4 12 3/2 3/2
continuous_endpoint 2 2 3/2 3/2
continuous_regular 1 2 1 1
Local multipliers passed: 11
 3 pairs   2 vertices   24 bases   square continuous piece 1
 3 pairs   2 vertices   24 bases   square continuous piece 2
 3 pairs   2 vertices    8 bases   square jump
 3 pairs   1 vertices    8 bases   square escape begins
 3 pairs   2 vertices   24 bases   hexagonal rebase
 9 pairs   2 vertices   96 bases   two exact endpoint classes
 9 pairs   3 vertices   48 bases   plus reference before jump
 9 pairs   3 vertices   48 bases   minus one-sided regime -1
 9 pairs   3 vertices   48 bases   minus one-sided regime 1
 9 pairs   4 vertices   48 bases   moving ratio for all 0<a<=1
 9 pairs   2 vertices   48 bases   moving family fixed endpoint
10 pairs   3 vertices   48 bases   ten ordered observations in pairs 1
10 pairs   3 vertices   48 bases   ten ordered observations in pairs 2
10 pairs   3 vertices   48 bases   ten ordered observations in pairs 3
10 pairs   4 vertices   48 bases   continuous plus only at ten
 9 pairs   3 vertices   48 bases   nine pairs at the parameter limit 1
 9 pairs   3 vertices   48 bases   nine pairs at the parameter limit 2
 9 pairs   3 vertices   48 bases   nine pairs at the parameter limit 3
Witnesses passed: 18 regions, 48 vertices, 760 bases
Five horizontal choices, two columns up to sign
d = 898, (10, -20, 26), 971 observations, 4 pairs in last shell, C = 33/32
d = 898, (-14, -8, -22), 971 observations, 4 pairs in last shell, C = 33/32
d = 8026, (10, -20, 26), 24371 observations, 12 pairs in last shell, C = 10785819/10758136
d = 8026, (-14, -8, -22), 24371 observations, 12 pairs in last shell, C = 20341821/20289446
References, one-short failure and asymptotic certificate passed
All examples passed.
```

## Typesetting

The PDF files are included. To typeset copies, run the following in a working copy of the extracted directory.

```text
tectonic paper.tex
tectonic moving.tex
tectonic long.tex
```

The reference build uses Tectonic 0.17.0 and source date epoch 1798243200. A new TeX installation may need a package download. A changed engine, date or font cache can change the output bytes. Numerical checks work offline and do not use TeX.
