# Counting and stability for finite spectra of flat tori

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25666947.svg)](https://doi.org/10.5281/zenodo.25666947)

**bigjokker · Version 1.0.0 · 26 December 2026**

How many flat tori can have the same first eigenvalues? What changes if those measurements are slightly wrong? These three articles give mathematical bounds and examples whose answers can be checked by hand. Each article can be read on its own.

| Article | Question | Length |
| --- | --- | --- |
| [Counting and stability for finite spectra of flat tori](paper.pdf) | How many isolated answers are possible, and how stable is a finite set of answers? | 26 pages |
| [What one more eigenvalue can tell us](moving.pdf) | How can the nineteenth entry reduce a worst error factor from 399.5 to 3? | 12 pages |
| [Two flat four-tori with a sharp error bound](long.pdf) | How precisely do 971 or 24,371 measurements recover one of two isospectral tori? | 15 pages |

## A five-entry example

In the frequency basis of the square torus the frequency Gram matrix is the identity. Its first five positive eigenvalues, divided by $4\pi^2$, are $1,1,1,1,2$. If the ordered measurements of another real flat two-torus, in the same units, differ from these by at most 0.01 each, a basis exists in which every entry of its frequency Gram matrix differs from the identity by at most 0.015. Equality can occur. [Page 16](paper.pdf#page=16) gives the entire error curve, including a jump to 1.6 at tolerance 0.6 and the loss of any finite bound at 0.7.

## Two calculations by hand

- **Entries and sign pairs.** The vectors $v$ and $-v$ give the same eigenvalue, so $N$ positive entries consist of $\lceil N/2\rceil$ sign pairs. The first 18 entries are nine pairs and the first 19 are ten pairs, which is why the nineteenth entry can change the answer while the twentieth adds nothing new. In the smaller four-dimensional example there are 477 horizontal sign pairs and nine outside pairs, so the observed list has $2(477+9)-1=971$ entries ([long.pdf, page 15](long.pdf#page=15)).
- **A change of sign.** Take $a=1/100$, spectral error $e=1/100000$ and the parameter $t=2e/a=1/500$ of [moving.pdf, page 5](moving.pdf#page=5). The error in the first off-diagonal entry is $2t-e/2=0.003995$, which is $399.5e$. With a nineteenth entry the worst error at the same $e$ is $3e=0.00003$.

[The verification guide](VERIFY.md) gives these and two more hand checks in detail.

## Read by topic

- **Counting.** [Pages 4–7](paper.pdf#page=4) give an explicit upper bound depending only on dimension $n$, of size $n^{O(n^2)}$. It counts isolated answers even if the same data also admit continuously varying solutions. It also bounds the size of a family of mutually isospectral, pairwise nonisometric flat tori. The bound is deliberately coarse.
- **Noisy data.** [Pages 8–15](paper.pdf#page=8) give the optimal local factor, an explicit interval on which it works, and the largest open radius for any finite linear factor. They are different questions.
- **Known volume.** [Pages 18–24](paper.pdf#page=18) show when the error has linear or square-root scale. A second formula describes the opposite limit, near loss of a finite estimate.
- **Changing the target.** [Pages 2–7](moving.pdf#page=2) give the exact improvement from the nineteenth observation. [Pages 8–11](moving.pdf#page=8) show why access to arbitrarily accurate decimal approximations need not suffice to compute a safe error bound. [The appendix on page 12](moving.pdf#page=12) gives the exact worst error for eighteen observations once the parameter reaches its limit.
- **A long direction.** [Page 4](long.pdf#page=4) states the sharp theorem for every even parameter $d\ge546$. Its exact constants are computed for the two examples $d=898$ and $d=8026$. [Page 15](long.pdf#page=15) explains the counts and the competing answer one observation before the cutoff.

We use positive eigenvalues with all repetitions in units of $4\pi^2$. A sign pair groups $v$ and $-v$, so the first 19 and 20 positive entries give the same comparison. The rivals have real positive definite Gram matrices. Numerical matrix errors use the reference bases specified in the papers and allow every integral unimodular change of basis of the rival. We assume that the observed initial list has no gaps or extra entries. Its final tie can be partial.

## Check the examples

Download and extract the whole directory. In a terminal in that directory, with Python 3.10 or later, run

```text
python -I -B verify.py
```

It checks the digests of the 19 listed files, then runs `check.py`, which runs `local.py`, `witnesses.py` and `long.py` in turn, offline and with integer and rational arithmetic. No third-party package or external solver is needed. The run takes a few seconds and ends with these lines:

```text
Witnesses passed: 18 regions, 48 vertices, 760 bases
Five horizontal choices, two columns up to sign
d = 898, (10, -20, 26), 971 observations, 4 pairs in last shell, C = 33/32
d = 898, (-14, -8, -22), 971 observations, 4 pairs in last shell, C = 33/32
d = 8026, (10, -20, 26), 24371 observations, 12 pairs in last shell, C = 10785819/10758136
d = 8026, (-14, -8, -22), 24371 observations, 12 pairs in last shell, C = 20341821/20289446
References, one-short failure and asymptotic certificate passed
All examples passed.
```

Each program can also be run alone, for example `python -I -B long.py`. [The verification guide](VERIFY.md) lists every command, the full expected output and the TeX rebuild. [Sources](SOURCES.md) describes the scope and earlier work.

## Status and reuse

Version 1.0.0 of 26 December 2026. The proofs are in the articles; the programs check finite examples. The author used AI assistance in research, proof development, programming, writing and testing. Review was internal and AI-assisted. There is no independent human referee report. The articles, TeX sources and documentation use CC BY 4.0, and the programs use MIT. See [licenses](LICENSE.md), [citation](CITATION.cff) and [checksums](SHA256SUMS).
