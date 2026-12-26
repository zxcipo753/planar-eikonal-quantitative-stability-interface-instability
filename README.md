# Quantitative stability of planar eikonal gradients and instability of their walls

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485) · December 27, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Lean 4 companion](planar-eikonal-stability-lean4-l110.tar.xz) · [Python checks](verify.py) · [Citation](CITATION.cff)

**Version 1.1.0** adds a Lean 4 companion for selected steps of the proofs. The mathematical statements and proofs are unchanged. The [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25668463) covers all versions.

We study the sharp-interface energy associated with [the planar Aviles–Giga limit for free and clamped data](https://doi.org/10.5281/zenodo.25666959). The paper defines the relaxed energy and proves the stability results directly for unit gradients.

## Matched scalar traces

Let $u,v$ be unit-gradient potentials on a bounded planar Lipschitz domain $\Omega$ with the same scalar trace. Suppose the two Jin–Kohn productions are finite for $Du$ and vanish for $Dv$. Let $e$ be the variation of the production pair of $Du$ plus one third of the integral of the cubed gradient mismatch on the boundary. Theorem B gives

$$
\|u-v\|_\infty\le Ce,\qquad
\int_\Omega |Du-Dv|^2\le C\,\operatorname{diam}(\Omega)e,\qquad
\int_\Omega |Du-Dv|^4\le Ce^2.
$$

The constants are independent of the domain. All three powers are sharp on the disk. The proof compares with a cone on the whole plane and localizes this estimate to the regions visible from each cone center.

## Other results

| Setting | Conclusion | Sections |
| --- | --- | --- |
| Zero states | The integral of the Hessian norm is bounded by the perimeter, with sharp constant one. | 2 |
| Free data | Small energy need not imply closeness to any zero state along a smoothly convergent family of smooth domains. On each fixed Lipschitz domain there is a modulus in every finite gradient norm. | 3 |
| Comparison with a disk | For zero trace on a convex domain of unit diameter, center the disk of equal perimeter at any maximum point. Theorem B′ gives sharp powers $2/3$ for the Hausdorff distance of the boundaries and $5/3$ for the fourth moment of the gradient error, in terms of production plus cubic clamped mismatch. | 4, 5.3 |
| Size of the minimum | On every convex domain the clamped infimum is comparable to perimeter minus $2\pi$ times inradius. The upper factor four is sharp. Within the polynomial equality class the lower factor $4/3$ is attained precisely by stadiums, including the disk. | 5.4, 9.3 |
| Straight fold and stadium | Both minimizers are unique. For a fold with nonzero tangential slope the squared gradient error in $L^2$ is bounded linearly by the excess, sharply. The powers proved for the antipodal fold and the stadium are $1/9$ and $1/12$. | 6–7, 9.4 |
| Stadium walls | Near-minimizers can have mutually singular wall measures relative to the minimizer. The measures converge weakly, while the limiting normal turns through a right angle. The same construction rules out bulk powers above $1/2$ on the stadium and for an antipodal fold on a square. | 8 |
| Clamped convex domains | Equality in the polynomial boundary bound holds precisely for unions of open disks centered on a line. The distance is then the unique minimizer, with a uniform squared-error power $1/16$ at unit diameter. | 9.1–9.4 |
| Wall limits | Theorem F and Proposition 9.1 classify joint limits of position, unoriented normal and half jump size for minimizing sequences with $BV$ gradients on convex equality domains. Mixing is possible only on the segment of centers of largest disks. | 9.5–9.6 |
| Small jumps | For half jumps at most $\tau$, the limiting cubic costs have sharp powers $\tau^2$ for convex folds and $\tau^3$ for concave folds. At finite excess $d$, both bounds include an error of order $d/\tau^2$. | 9.7 |
| Saddle trace on a disk | Monotone paths of chord intercepts parametrize all minimizers. | 10 |

The extension of the wall classification and the small-jump estimates beyond $BV$ in Section 9.7 uses [Tan, Wang and Wu, Theorem A](https://arxiv.org/abs/2612.40268). Theorems A–F as stated do not require this input. The sharp rates in the antipodal, stadium and uniform convex bulk estimates are undetermined here. The equality criterion leaves the clamped problem above the polynomial bound unresolved.

## What the Lean 4 companion proves

Section 11 of the paper gives the scope. For two prescribed unit slopes with the same tangential component, Lean proves the ordered jump formula (6). It also proves the sharp determinant bound (7) and its integral form on finite measure spaces, the finite-measure calculations behind (25) and (26), and selected radial and wall cost formulas. For the kernel in (52), `kernel_moments` proves the transformed identity for every monomial $g(z)=z^{2j}$ with integer $j\ge 0$. The Python script checks the seven cases $j=0,\ldots,6$.

The formalization is partial. None of Theorems A, B, B′, C, D, E or F is proved in full in Lean. Identifying the costs with geometric wall measures, proving trace and compactness results, localizing the PDE estimates, and classifying and realizing limiting laws still require the arguments in the paper.

The archive preserves the audited `LEAN_BUNDLE/` unchanged. Its 18 modules comprise 17 proof modules and one root module that imports them. The project contains 91 named theorems and lemmas and 48 definitions and abbreviations. See `SCOPE.md` for the guide, `logs/statements.log` for hypotheses and conclusions, and `PlanarAG/` for proofs.

The original verification used Lean 4.35.0. The archived `nanoda_bin` log records 45,197 declarations checked with zero errors, including dependencies. The source digest in `origins.json` identifies the original manuscript (1.0.0), before the addition of the scope paragraph.

### Two section references in the archive

The independent fidelity audit identified two incomplete section references in the archived documentation. The following corrections apply to the section numbers alone.

1. **Notches, §§3.1–3.2.** The entries in `SCOPE.md`, `coverage.json` and the copy of the coverage map in `verification.json` list only §3.1. This covers the vertical section heights, squared joining equations and height cut. The segments from the two starting boxes in `sight_segment` belong to §3.2, as do the fractions $19/41$ and $29/39$ in `smooth_clearance` for the smooth example.
2. **Cell, §8.1, and Splice, §§8.1–8.2.** The joint heading in `SCOPE.md` lists only §8.1. The central bisector calculation in `Cell` and the third equality of `tilt_extents` in `Splice` (the splice line at $11/16$) belong to the row of cones in §8.1. The first two equalities give the maximum height $1/32$ and depth $2h^2$ of the separate tilted perturbation in §8.2. The two constructions have different wall networks. The entry for `Splice` in `coverage.json` already spans both sections.

## Checking the files

Check the supplied files before rebuilding the PDF. The second checksum list covers the contents of the Lean archive.

```sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf planar-eikonal-stability-lean4-l110.tar.xz
(cd LEAN_BUNDLE && shasum -a 256 -c SHA256SUMS)
```

These commands check file integrity. The original proof checks are recorded in `LEAN_BUNDLE/verification.json` and `LEAN_BUNDLE/logs/`. The archive's README describes the Linux environment used for replay.

## Building the paper and running the Python checks

Run these commands in this directory with Tectonic and Python 3 with SymPy installed. The source includes all figures and references.

```sh
tectonic main.tex
python3 verify.py
```

Run Python with assertions enabled. The nine groups check algebraic identities for fluxes, radial comparison, rank-one transport, entropy tests and wall joins, as well as exponent balances, selected rational examples, seven polynomial moments of the joint law and the inner polygon cost ratio. The proofs of compactness, traces, localization, the estimates on function classes and the necessity and realization of the limiting laws are analytic.
