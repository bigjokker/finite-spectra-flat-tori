# Sources, conventions and scope

## Counting and stability

[Nilsson, Rowlett and Rydell](https://doi.org/10.1090/bull/1770) survey isospectral flat tori. The history of finiteness is discussed in [Gustav Mårdby’s 2025 thesis](https://research.chalmers.se/publication/549283/file/549283_Fulltext.pdf#page=33) and in [Mårdby, Rowlett and Rydell](https://doi.org/10.1090/proc/17579). The historical references in the paper include [Wolpert](https://doi.org/10.1090/S0002-9947-1978-0514879-9) and the [catalogue entry for Suwa-Bier’s Göttingen dissertation](https://d-nb.info/850973775). For the latter we have relied on later accounts. [Pesce](https://doi.org/10.1007/BF02567081) treats explicit estimates, including one involving geometric data of the given torus.

Our proof of the uniform bound is self-contained. It uses a weighted sum of the independent quadratic measurements in the order in which they become available. It gives a bound for all isolated answers of a finite list and, separately, for all answers of an entire spectrum. We have not determined the best bound. No claim of bibliographic priority is intended.

For error estimates on linear inequalities see [Hoffman](https://nvlpubs.nist.gov/nistpubs/jres/049/4/V49.N04.A05.pdf) and for polyhedral maps see [Robinson](https://doi.org/10.1007/BFb0120929). [Oishi-Tomiyasu](https://doi.org/10.1107/S2053273324004418) discusses related questions about measurement errors and lattice reduction in crystallography.

## Examples

The two three-dimensional examples are specified by their entries in [the second article](moving.pdf). The four-dimensional example is a section of the construction of [Conway and Sloane](https://doi.org/10.1155/S1073792892000102). The parameter $d=8026$ corresponds to component 4482 in [the earlier rank-four register](https://doi.org/10.5281/zenodo.25095734). The third article gives a basis and a direct proof of the spectral identity. No register download is required.

The eigenvalues are for the Laplace operator on functions with nonnegative sign convention. For a torus $\mathbb R^n/\Lambda$, the matrix belongs to the frequency lattice $\Lambda^*$ under integer pairings. Volume therefore fixes the determinant of that matrix to the reciprocal square of the volume. Entrywise comparison is meaningful only after specifying the reference bases. The local ratios and worked examples use these same conventions throughout.

## Computation and authorship

The calculations were developed for this project. The verification programs are included as source and require only Python's standard library. They exercise finite examples. The statements about all real competitors, all dimensions, or whole error intervals are proved in the text. Internal AI-assisted research and review included independent proof attempts, explicit counterexamples to stronger statements, and checks of arithmetic. No external author is represented as endorsing the results.
