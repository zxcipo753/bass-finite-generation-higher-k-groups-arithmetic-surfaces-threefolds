# Integral descent and the higher K-groups of arithmetic models of surfaces

**Peiwei Wu** ([ORCID](https://orcid.org/0009-0008-3096-1669)) and **Qian Peng** ([ORCID](https://orcid.org/0009-0009-2486-2485))  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 28, 2026 · `v1.0.0`

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py)

Repository slug — `bass-finite-generation-higher-k-groups-arithmetic-surfaces-threefolds`

## Arithmetic models

Let $X$ be a regular proper flat model over a number ring of a smooth projective geometrically integral surface $V$. Over an algebraic closure of the number field, suppose that the class of the generic point of $V$ is rationally equivalent, with rational coefficients, to a constant zero-cycle. This is a condition over the geometric function field.

Theorem A proves finite generation of $K_n(X)$ for all $n\ge 0$. For every closed fibre $X_v$, including reducible, singular and multiple fibres, coherent $G_n(X_v)$ is finite for $n>0$. The positive ranks follow from the Galois action on geometric divisor classes and the archimedean places. Equations (19) and (20) give the positive ranks and the separate degree-zero correction.

- Section 8 computes a correction of four after two blowups create a component of multiplicity two.
- Section 9 treats a general-type quotient of two Fermat quintics by $\mu_5^2$ over $\mathbf Q$. On every regular proper flat model over $\mathbf Z$, the rank is four in degrees $5,9,13,\ldots$. All other positive groups are finite. The calculation allows bad reduction at five.

## Further results

| Result | Scope | Location |
| --- | --- | --- |
| B | Descent of finite generation along dominant generically finite rational maps between regular proper schemes of equal absolute dimension at most three over a finite field or a number ring | Sections 2–3 |
| C | Finite generation in degree zero and finiteness in positive degrees for smooth projective geometrically integral threefolds over finite fields whose generic point class is supported on a curve after extension of constants. This includes geometrically rationally chain connected threefolds. | Section 10 |
| D and E | Degree-shifted reductions for surfaces via affine hypersurface complements, with ambient rank and torsion terms | Sections 11–12 |
| F | For smooth projective geometrically integral varieties of dimension $d\ge 2$ over a finite field, finite torsion for positive $n\ge d-2$ and a splitting into finite and rational summands for $n\ge d-1$ | Section 13 |

The general Bass conjecture remains open. For an arbitrary smooth projective surface over a finite field, the positive-degree obstruction left by Theorem F is rational vanishing.

## Reproduce the checks

Run the following commands from the directory containing this file. The verifier requires Python 3.8 or later and uses only the standard library.

```sh
python3 -I -B verify.py
```

A successful run exits with status 0 and prints eight lines beginning with `PASS`.

| Calculation | Finite checks |
| --- | --- |
| Transfer | 256 polynomial identities with Jordan block examples and 19,008 finite abelian group bounds |
| Fermat action | 625 matrices over the field of five elements, 24 free twists, invariant characters and fixed loci at 11, 31 and 61 |
| Correspondences | Intersection and Euler pairings with the inverse Todd class in the four-dimensional example |
| Positive ranks | 51 trace comparisons, the nonsplit quadric and the split Fermat example |
| Multiple fibre | Gluing and boundary matrix ranks of four and three, with degree-zero correction four |
| Finite-field complement | 128 hypersurface matrices and 7,486 cyclic group comparisons |
| Arithmetic plane | 2,048 modular Smith image counts and 99 rank substitutions |
| Coefficients | 1,408 index checks and 2,670 finite matrix lifts |

The script assumes the intersection, gluing and residue classes established in the paper. It tests finite arithmetic consequences. It does not compute the groups of an arithmetic model, prove the geometric or cohomological inputs, or certify the general theorems. The proofs are in the manuscript.

## Check the files and rebuild the paper

Check the supplied files before rebuilding. The manifest covers all six other files, including the hidden `.zenodo.json`.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

A standard TeX Live installation with pdfLaTeX, AMS packages, Latin Modern, geometry, microtype and hyperref suffices. The bibliography is embedded in the source. Build in a separate directory to preserve the supplied PDF.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1798416000
export FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build main.tex || exit 1
done
```

The result is `build/main.pdf`. Different TeX distributions can produce different PDF bytes. [Citation metadata](CITATION.cff) records the preferred paper citation and [.zenodo.json](.zenodo.json) contains the deposit metadata.
