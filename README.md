# Quantitative stability of planar eikonal gradients and instability of their walls

Peiwei Wu and Qian Peng · December 27, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Companion calculations](verify.py)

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

## Building and checking

Run these commands in this directory with Tectonic and Python 3 with SymPy installed. The source includes all figures and references.

```sh
tectonic -X compile main.tex
python3 verify.py
```

Run Python with assertions enabled. The nine groups check algebraic identities for fluxes, radial comparison, rank-one transport, entropy tests and wall joins, as well as exponent balances, selected rational examples, seven polynomial moments of the joint law and the inner polygon cost ratio. The proofs of compactness, traces, localization, the estimates on function classes and the necessity and realization of the limiting laws are analytic.
