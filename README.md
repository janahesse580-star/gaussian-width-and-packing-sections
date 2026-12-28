# Gaussian width, inverse Matérn thinning and sections in sphere packing

**janahesse580 · v1.0.0 · 2026-12-28 · Research preprint collection · Not peer reviewed**

[中文说明](README.zh-CN.md) · [Versioned release](https://github.com/janahesse580-star/gaussian-width-and-packing-sections/releases/tag/v1.0.0) · [Citation](CITATION.cff)

Version DOI [10.5281/zenodo.25709106](https://doi.org/10.5281/zenodo.25709106)

What information survives when some coordinates of a packing are discarded? The first paper uses local counts and a Gaussian vector to control near neighbors, then compares dimensions with a shared vertical sampling law. The second asks which vertical intensities can actually be realized, and shows what is lost if one keeps only variance inequalities or separate colorings at different thresholds. Each paper gives its own normalizations, hypotheses and proofs.

* [Gaussian width, local distance spectra and comparisons between packing dimensions](paper/width.pdf)
* [Sections, weighted windows and compatible heights in sphere packing](paper/sections.pdf)

## Papers

### Gaussian width, local distance spectra and comparisons between packing dimensions

**[Read the paper](paper/width.pdf)** (24 pages) · [LaTeX](paper/width.tex) · [Literature comparison](docs/width-comparison.md)

#### Results

Take mutual distance at least one. Use natural logarithms. For the unrestricted packing density $\Delta_n$, the rate here is $\gamma_n=\log(2^n\Delta_n)/n$. The conditional hypotheses in the tables are **not known to hold on any infinite subsequence**.

* **Theorem 1.1 and Lemma 2.1.** Let $h$ be the log cardinality divided by $n$, and $v_S(a)$ the least squared ball radius needed for at least $e^{na}$ of the points. With $G$ standard Gaussian, the square of the expected maximum of $G\cdot x/\sqrt n$ is at least $2\int_0^h v_S(a)\thinspace da-O_L(n^{-1/4})$ for sets in a ball of fixed radius $L\ge1$. The coefficient two is optimal even at radius one. The finite-temperature estimate in Theorem 3.1 uses the profile together with a classical spherical code bound.
* **Theorem 4.1 and Proposition 5.2.** Couple a point in a truncated Voronoi cell with the Gaussian in the Gibbs law on an entire row of neighbors. The remaining within-row variance and the imbalance of the two sides both affect the bound on the largest singular value of a closed-distance matrix.
* **Theorems 7.1, 8.2 and 9.1.** A fixed horizontal threshold and a common vertical sampling window yield a comparison across dimensions if the cross cost is strictly below the available self-interaction saving. Uniform vertical balls simultaneously attain the two optimal exponential rates for the stated tests with conditionally independent identically distributed draws. This optimality concerns a specific integrated upper bound and a small-ball probability. It does not optimize actual self-energies. The density comparison applies to unrestricted packings.
* **Conditional estimates.** For example, if $\gamma_n\to0$ and $N\ge n$ with $\liminf n/N\ge0.9$, then $\limsup\gamma_N<0.06874694$. In the original dimensions, if also $p_n\ge4$ is finite and $\log p_n=o(n)$, the entropy of the energy-weighted terminal label and period translate given the initial label, divided by $n$, has upper limit strictly below $0.21956$ at cubic pressure maximizers. The period limit comes first. The truncated count comparison allows even faster growth of the powers and a separately defined open hard endpoint.

#### Reproducible checks

* [certify.py](code/certify.py) verifies 15 parameter choices with rational enclosures, including all endpoint and tangent tests for an interval of dimension proportions. Section 10 explains how to reproduce the rounding. The smallest displayed margin is at least $54$ times $10^{-12}$.
* [ranks.py](code/ranks.py) checks 2,555 Gibbs laws on 511 planar point sets, including 623 laws with ties. It verifies the clock moments for 2,198 rate assignments on all 1,099 labeled graphs of orders one through five.
* [balls.py](code/balls.py) integrates the polynomial lens formula in eight odd dimensions. Its assertions are exact. Printed logarithms illustrate the trend.
* [mixtures.py](code/mixtures.py) verifies the clipping and small-ball comparisons for 1,218 mixture specifications of interval densities and 29,232 radius tests, by integrating the triangular distribution on a line with fractions.

All four programs use the Python standard library. The limiting arguments are analytic.

### Sections, weighted windows and compatible heights in sphere packing

**[Read the paper](paper/sections.pdf)** (20 pages) · [LaTeX](paper/sections.tex) · [Literature comparison](docs/sections-comparison.md)

#### Results

Minimum distance is one. All logarithms are natural. The output of a packing bound, the intensity of a random set and the best density of a packing are different quantities.

* **Theorem 2.1.** Retain precisely the candidates whose independent uniform marks are smallest in their open unit neighborhoods. A prescribed locally finite measure $\mu$ on Euclidean space or a flat cylindrical quotient is the intensity after this single Matérn II thinning of a Poisson process with uniformly bounded local mass if and only if the open unit-ball integral operator on $L^2(\mu)$ has norm below one. The candidate measure in that class is unique. The iterates for its density relative to the output converge uniformly, including for infinite target mass. The examples distinguish this test from a row-sum bound and from general hard-core representability.
* **Theorem 3.1, Lemma 3.2 and Corollary 4.1.** Sharp Young convolution and a strict Gamma remainder give an explicit closed ball of realizable vertical profiles. One law realizes all window integrals in expectation. A single deterministic periodic set can approximate a prescribed finite family of bounded tests on a compact set, with sufficiently large horizontal period.
* **Theorem 5.2 and Sections 6–7.** Project to at most half the total dimension and retain every penalized variance constraint on every finite list. Even after optimizing the window, the resulting upper estimate for $\log(2^N\Delta_N)/N$ has lower limit at least $\log(40/13)/4$. This is a limitation of a specific relaxation.
* **Theorems 9.1 and 10.1, Proposition 11.1.** The integral of the separate coloring costs can stay bounded when the best common period grows as $\sqrt{\log n}$. Short height strips also control arbitrary real height sets, with empty and repeated columns allowed. The periodic construction is close in normalized log intensity only. The multilevel example satisfies scalar restrictions at all thresholds, without attaining the prescribed relative density. A concrete 99-point example has integral $9/10$ and minimum period $11/10$.

#### Reproducible checks

* [inverse.py](code/inverse.py) compares two exact tests on 3,297 profiles on 1,099 labeled graphs and encloses the three-interval solution by rational lower and upper solutions.
* [check_sections.py](code/check_sections.py) verifies 301 rational exponential bounds, the unequal-weight witness and the empirical identity on small examples. Its 72 decimal volume checks are diagnostics.
* [prefix.py](code/prefix.py) tests 142 affinely independent supports in the three-dimensional binary cube, giving 6,804 sorted tests and 20,412 checks of weighted inequalities.
* [check_height.py](code/check_height.py) enumerates weighted graph colorings on integer circles and tests strip capacities for three small arrays. The circle tests omit the extra minimum period one of the Euclidean packing.
* [residues.py](code/residues.py) independently enumerates the three threshold maxima and a strip on 297 states for Proposition 11.1. Rounding down preserves the integral gap constraints after scaling by 30. The paper also gives a proof without enumeration.

All five programs use only the Python standard library.

## Reproduce

Use Python 3.12 in a clean virtual environment. The reference logs use CPython 3.12.16. From the top of the extracted release run

```sh
python -m venv .venv
# Activate the environment, for example "source .venv/bin/activate" on Unix
# or ".venv\Scripts\Activate.ps1" in PowerShell.
python -m pip install -r requirements.txt
python verify.py
```

The [manifest](SHA256SUMS.txt) lists the SHA-256 digest of every distributed file except itself. Keep the original bytes, including LF line endings. The verifier checks those digests, runs each script under `code/` with assertions enabled and compares standard output to the corresponding log under `results/`. For a digest check alone use `python verify.py --skip-examples`. On systems with different numerical libraries, inspect any last-digit changes. The optional `--allow-output-differences` prints changes while still requiring every script to succeed. The recorded checks used strict comparison. Finite tests help detect errors and do not prove asymptotic assertions.

For a clean typesetting check install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python verify.py --skip-examples --pdf
```

The build uses Tectonic 0.17.0 (build 20260731). The first run may need Internet access for TeX packages. Each standalone source includes its bibliography. The verifier uses a temporary directory, checks the compilation log and leaves the published PDFs unchanged. PDF metadata and font subsets can differ between builds. The manifest identifies the distributed PDFs.

## Research process and status

janahesse580 set the objectives, directed the research and authorized public release. OpenAI Codex performed substantial mathematical development, proof revision, literature searches, programming, verification and writing. The checks were internal. There has been no external peer review. The literature comparison is limited to the sources examined and makes no priority guarantee. The question whether $-\log_2(\Delta_n)/n$ converges for the optimal density of unrestricted Euclidean sphere packings remains open.

## Reuse

The original paper material, TeX sources, documentation and result logs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original programs are under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for scope and [CITATION.cff](CITATION.cff) for citation metadata.

## Suggested citation

janahesse580 (2026). *Gaussian width, inverse Matérn thinning and sections in sphere packing*. Version 1.0.0. Zenodo. [10.5281/zenodo.25709106](https://doi.org/10.5281/zenodo.25709106). For a specific paper, give its title and page or theorem number as well.
