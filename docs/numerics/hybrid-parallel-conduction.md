---
title: "Hybrid Parallel Heat Conduction"
nav_order: 4
parent: "Numerics and Tools"
layout: default
render_with_liquid: false
---

# Hybrid parallel heat conduction (`hybrid_par`)

Optional discretisation of the parallel heat conduction term after
Günter, Lackner and Tichmann, [J. Comput. Phys. 226 (2007) 2306](https://doi.org/10.1016/j.jcp.2007.07.016), Sec. 2.1.
It is available in model 199 and is switched on with the input parameter `hybrid_par = .t.` (default `.f.`).

## Why

The heat flux is

$$
\mathbf{q} = -\kappa_\perp \nabla T - (\kappa_\parallel - \kappa_\perp)\, \mathbf{b}\, (\mathbf{b}\cdot\nabla T),
\qquad \mathbf{b} = \mathbf{B}/|\mathbf{B}|,
$$

with $\kappa_\parallel/\kappa_\perp$ up to $10^{10}$. The standard (conforming) weak form of the parallel part is

$$
\int (\kappa_\parallel - \kappa_\perp)\, (\mathbf{b}\cdot\nabla v)\, (\mathbf{b}\cdot\nabla T)\, dV .
\tag{1}
$$

If the grid is not aligned with the magnetic field (islands, stochastic regions, X-points, scrape-off layer),
the discrete $\mathbf{b}\cdot\nabla T$ of a temperature that is constant along field lines is not zero but of the
size of the interpolation error. This error is multiplied by $\kappa_\parallel$ and acts like an additional
perpendicular diffusion. Seen the other way round: for large $\kappa_\parallel$ the scheme demands
$\mathbf{b}\cdot\nabla T = 0$ at every integration point, which are more conditions than the element has degrees
of freedom, so the temperature is flattened across the field as well ("locking").

## Idea

The parallel gradient is not used point-wise. It is replaced by its projection $\tilde q$ onto a smaller
polynomial space, element by element:

$$
\int_{\text{element}} c_k \left( \tilde q - \mathbf{b}\cdot\nabla T \right) dV = 0
\quad \text{for all } c_k .
\tag{2}
$$

The functions $c_k$ are of lower order than the basis of $T$ and are not continuous across element borders.
The scheme then only demands that the *projected* parallel gradient vanishes for
$\kappa_\parallel \to \infty$. These are fewer conditions, which the finite elements can fulfil without
flattening $T$ across the field. The perpendicular term $\int \kappa_\perp \nabla v\cdot\nabla T\, dV$ is unchanged.

## What is implemented in model 199

**Spaces.** $T$ uses the usual basis: bicubic Bezier elements in the poloidal plane times toroidal harmonics.
$\tilde q$ is bilinear in the local element coordinates $(s,t)$ times the same toroidal harmonics,

$$
\tilde q = \sum_{k=1}^{4} \sum_{m=1}^{n_\text{tor}} \tilde q_{km}\; c_k(s,t)\, Z_m(\phi),
\qquad c = (1,\; s,\; t,\; st),
$$

which gives $4\, n_\text{tor}$ unknowns per element. A bicubic element has four degrees of freedom per node
and (on a regular grid) one node per element, so the number of conditions on $T$ equals the number of
temperature unknowns per element. The paper states the rule as "one order lower" for bilinear and biquadratic
elements, where it gives the same balance.

**Element algebra.** With the element vector $\mathbf{T}$ of temperature coefficients, Eq. (2) reads
$M \tilde{\mathbf{q}} = G\, \mathbf{T}$ with

$$
M_{kl} = \int c_k c_l\, dV, \qquad
G_{kp} = \int c_k\; \mathbf{b}\cdot\nabla \varphi_p\, dV, \qquad
(M_\kappa)_{kl} = \int (\kappa_\parallel - \kappa_\perp)\, c_k c_l\, dV ,
$$

where $\varphi_p$ are the temperature basis functions and the integrals are the usual Gauss sums over the
element and the toroidal planes. Because $\tilde q$ is local to the element, it is eliminated at once
($\tilde{\mathbf{q}} = W \mathbf{T}$, $W = M^{-1} G$) and never appears as a global unknown. Eq. (1) is replaced by

$$
\int (\kappa_\parallel - \kappa_\perp)\, \tilde q[v]\; \tilde q[T]\, dV
= \mathbf{v}^{T} K_\parallel \mathbf{T},
\qquad K_\parallel = W^{T} M_\kappa W .
\tag{3}
$$

$K_\parallel$ is symmetric and positive semi-definite, like the conforming term. The size and sparsity pattern of the
global matrix do not change; the extra work per element is one dense solve of size $4\, n_\text{tor}$.

**Difference to the paper.** The paper (its Eq. 4) projects only the gradient of $T$ and keeps the point-wise
$\mathbf{b}\cdot\nabla v$ of the test function. Eq. (3) projects both. The two are identical if
$\kappa_\parallel - \kappa_\perp$ is constant within an element, which is the setting of the paper;
otherwise Eq. (3) keeps the matrix symmetric.

**Time stepping.** In the notation of [Time Integration](time-integration.md), the term contributes

$$
+\,\theta\, \Delta t\; K_\parallel \quad \text{to the } T\text{–}T \text{ block of the matrix},
\qquad
-\,\Delta t\; K_\parallel \mathbf{T}^n \quad \text{to the right-hand side},
$$

so the temperature is treated implicitly, exactly as in the conforming scheme. $K_\parallel$ is built from the
magnetic field of the current time level $n$. Its dependence on $\psi$ is *not* linearised: the hybrid term has
no $\psi$ column in the matrix (the conforming term has one). The field direction in the parallel conduction
therefore lags by one time step.

In other words, within a time step heat is conducted along the field lines at the start of the step, not
along the field lines the step ends with. This only matters where the field changes in time, and gives an
error proportional to $\Delta t$. In tests with a tearing mode (`tear_circ_199`) and a ballooning mode at
$\beta \approx 3\%$ (`inxflow_303_fft`) it caused no instability and no time step limit, but the ballooning
growth rate changed by 7 % between $\Delta t = 10$ and $40$ (conforming scheme: less than 0.1 %).
When the field evolves (growing or rotating modes), check that the result does not change when $\Delta t$ is halved.

**Code.** `models/model199/mod_elt_matrix_fft.f90` (any `n_tor`) and `models/model199/mod_elt_matrix.f90`
(`n_tor = 1` only). $M$, $M_\kappa$ and $G$ are accumulated in the Gauss loop; $K_\parallel$ is added to `ELM` and
`RHS` after the toroidal FFT of the other terms. With `hybrid_par = .t.` the conforming parallel terms are
multiplied by zero; with `hybrid_par = .f.` the code path is the previous one.

## Limitations

- Model 199 only. For `n_tor > 1` the FFT element matrix is required (`n_tor >= n_tor_fft_thresh`, no direct
  construction of the harmonic matrices); otherwise the code stops with a message.
- Written for bicubic elements (`n_order = 3`).
- The toroidal expansion of $\tilde q$ uses the same `n_tor` harmonics as $T$: toroidal harmonics of
  $\mathbf{b}\cdot\nabla T$ beyond these are dropped by the projection.
- Post-processing diagnostics of the parallel heat flux still use the point-wise
  $\kappa_\parallel\, \mathbf{b}\cdot\nabla T$, not $\tilde q$.

## When to use it

Both schemes converge to the same solution under grid refinement, with errors of opposite sign: the conforming
scheme transports too much heat across the field where the poloidal grid does not resolve thin structures
(island edges, separatrix, resonant surfaces), the hybrid too little. The hybrid is much more accurate when the
poloidal grid is coarse or not aligned with the field (islands, X-point), and it needs fewer toroidal harmonics;
on a fine, aligned poloidal grid the conforming scheme converges faster. In either case, check the result under grid
refinement.

## Test

Regression test `tear_circ_199_hybrid`: the case `tear_circ_199` with `hybrid_par = .t.`.
