# EFT-Ramses

**A unified N-body implementation of the Effective Field Theory of Dark Energy**, built on [ECOSMOG](https://arxiv.org/abs/1110.1379) and the public [RAMSES](https://www.ics.uzh.ch/~teyssier/ramses/RAMSES.html) adaptive-mesh-refinement code (Teyssier 2002).

Developed at the [Institute for Computational Cosmology](https://icc.dur.ac.uk/), Durham University, by N. O. Woodcock, S. Bose, B. Li, and Y. Gao.

> 📄 Accompanies: *"EFT-Ramses: Effective Field Theory of Dark Energy"*, MNRAS (2026)
>
> 📄 Finite-volume solver: *"A finite-volume discretisation scheme for Vainshtein modified gravity simulations"*, Woodcock, Bose & Li (2026) — see [below](#finite-volume-vainshtein-solver-fv7)

---

## Table of contents

- [Overview](#overview)
- [Why this code exists](#why-this-code-exists)
- [Theoretical background](#theoretical-background)
  - [Horndeski gravity and the GCG subclass](#horndeski-gravity-and-the-gcg-subclass)
  - [The Effective Field Theory of Dark Energy](#the-effective-field-theory-of-dark-energy)
  - [The α-basis](#the-α-basis)
  - [Structure formation under the quasi-static approximation](#structure-formation-under-the-quasi-static-approximation)
  - [The N-body equation](#the-n-body-equation)
- [The master Vainshtein equation](#the-master-vainshtein-equation)
- [Models implemented](#models-implemented)
  - [Self-accelerating DGP (sDGP)](#self-accelerating-dgp-sdgp)
  - [Normal-branch DGP (nDGP)](#normal-branch-dgp-ndgp)
  - [Cubic vector/scalar Galileon (cvG / csG)](#cubic-vectorscalar-galileon-cvg--csg)
  - [Generic EFT parameterisation](#generic-eft-parameterisation)
  - [Generalised covariant cubic Galileon (GCCG)](#generalised-covariant-cubic-galileon-gccg)
- [Code architecture](#code-architecture)
- [Finite-volume Vainshtein solver (FV7)](#finite-volume-vainshtein-solver-fv7)
- [Repository layout](#repository-layout)
- [Building](#building)
- [Running](#running)
- [Validation results](#validation-results)
- [Known limitations](#known-limitations)
- [Changelog](#changelog)
- [Citation](#citation)

---

## Overview

EFT-Ramses simulates the **non-linear** growth of cosmic structure in modified gravity (MG) and dynamical dark energy (DE) scenarios that exhibit **Vainshtein screening**. Rather than hard-coding a bespoke field-equation solver for every gravity theory, it reduces a wide family of Horndeski-type theories to a single **master Vainshtein equation**, whose model-dependence is isolated entirely into three time-dependent background functions: $\alpha(t)$, $\beta(t)$, $R_c^2(t)$. Swapping models is then just a matter of swapping these three functions — no changes to the underlying non-linear multigrid solver are required.

The code natively covers:

- Self-accelerating and normal-branch DGP braneworld gravity (sDGP, nDGP)
- Cubic scalar and vector Galileons (csG, cvG)
- The generalised covariant cubic Galileon (GCCG)
- A fully generic phenomenological EFT parameterisation (the $\alpha$-basis, with a CPL dark-energy background)

## Why this code exists

Late-time cosmic acceleration is well fit by $\Lambda$CDM, but $\Lambda$ remains theoretically uncomfortable, and recent DESI results show a mild ($2.5\sigma-3.9\sigma$) preference for dynamical dark energy over a true constant. This has motivated a wide range of alternative MG and DE models.

The trouble is that **DE and MG are degenerate at the level of background expansion** — both can reproduce an identical $H(a)$. The only way to break this degeneracy is to probe the **non-linear growth of structure**, where MG models leave a distinct fingerprint (a scale-dependent fifth force) that pure background-altering DE does not. Linear Einstein-Boltzmann solvers (`eft-camb`, `hi-class`) handle the EFT of Dark Energy (EFTofDE) well on linear scales, but Stage-IV surveys (DESI, Euclid, LSST) demand precise non-linear predictions, which requires N-body simulation.

Implementing the required non-linear scalar field dynamics is hard: the equation of motion for the extra scalar degree of freedom involves **products of second derivatives** of the field, which defeats standard Fourier and tree-based N-body methods. EFT-Ramses solves this with a grid-based, adaptive-mesh-refinement (AMR) non-linear multigrid relaxation solver, inherited from ECOSMOG.

## Theoretical background

### Horndeski gravity and the GCG subclass

The starting point is the most general scalar-tensor theory with second-order equations of motion, the Horndeski action:

$$
S_{\rm H} = \int d^4x \sqrt{-g}\,\left[L_2 + L_3 + L_4 + L_5 + L_m\right],
$$

with

$$
L_2 = K(\phi, X), \qquad L_3 = G_3(\phi, X)\,\Box\phi,
$$

$$
L_4 = \frac{M_{\rm Pl}^2}{2}G_4(\phi, X) R - M_{\rm Pl}^2 G_{4X}(\phi, X)\left[(\Box\phi)^2 - \phi_{;\mu\nu}\phi^{;\mu\nu}\right],
$$

$$
L_5 = G_5(\phi, X)\,G_{\mu\nu}\phi^{;\mu\nu} + \tfrac{1}{3}G_{5X}(\phi, X)\left[(\Box\phi)^3 - 3\Box\phi\,\phi_{;\mu\nu}\phi^{;\mu\nu} + 2\phi_{;\mu\nu}\phi^{;\mu\sigma}\phi^{;\nu}_{\ ;\sigma}\right],
$$

where $X \equiv g^{\mu\nu}\nabla_\mu\phi\nabla_\nu\phi$ is the scalar kinetic term and $K, G_3, G_4, G_5$ are free functions of $\phi$ and $X$.

The gravitational-wave event **GW170817**, observed simultaneously with its electromagnetic counterpart, constrains the tensor propagation speed to equal the speed of light, $c_T = c$, to extremely high precision. Enforcing this requires $G_5 = 0$ and $G_{4X} = 0$ (i.e. $G_4 = G_4(\phi)$ only). What survives is the **generalised cubic Galileon (GCG)** subclass — defined purely by $K(\phi,X)$, $G_3(\phi,X)$, and $G_4(\phi)$ — which is the most general cosmologically viable theory at cubic order. This is the class of theories EFT-Ramses is built to simulate.

The GCG's defining feature is a cubic derivative self-interaction (the $G_3 \Box\phi$ term) that drives a **Vainshtein screening mechanism**: the scalar fifth force is dynamically suppressed in high-density environments (satisfying stringent Solar-System tests) while remaining active on cosmological scales (enhancing structure growth).

### The Effective Field Theory of Dark Energy

Directly testing the GCG against data means testing arbitrary functions $K(\phi,X)$ and $G_3(\phi,X)$ — intractable in general. The EFTofDE solves this by re-expressing the theory in **unitary gauge**, where the scalar field perturbation is absorbed into the time slicing, and writing the most general action consistent with the residual time-dependent spatial diffeomorphism symmetry:

$$
S_{\rm EFT} = \int d^4x \sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}f(t) R - \Lambda(t) - c(t)\,g^{00} + \frac{M_2^4(t)}{2}(\delta g^{00})^2 - \frac{\bar{M}_1^3(t)}{2}\,\delta g^{00}\,\delta K - \frac{\bar{M}_2^2(t)}{2}(\delta K)^2 + \dots\right],
$$

where $\delta g^{00}$ is the perturbed time-time metric component and $\delta K$ is the trace of the perturbed extrinsic curvature. All model-dependence is now carried by the free **EFT functions** $\{f(t), \Lambda(t), c(t), M_2^4(t), \bar{M}_1^3(t), \bar{M}_2^2(t), \dots\}$, related to the Horndeski functions by

$$
f(t) = G_4(\phi), \qquad \Lambda(t) = \dot\phi^2 G_{3X}(3H\dot\phi + \ddot\phi) - K_X \dot\phi^2 - K,
$$

$$
c(t) = \dot\phi^2 G_{3X}(3H\dot\phi - \ddot\phi) + \dot\phi^2 G_{3\phi} - K_X\dot\phi^2, \qquad \bar{M}_1^3(t) = -2\dot\phi^3 G_{3X}.
$$

A key strength of this framework is that it **decouples the background expansion history from the evolution of perturbations** — the background can mimic $\Lambda$CDM or any dynamical DE model, while deviations from GR enter only through the time-dependent perturbation coefficients.

### The α-basis

Rather than working directly with the EFT functions, it's conventional to define four dimensionless, time-dependent functions (Bellini & Sawicki 2014):

$$
\alpha_{\rm K} \equiv \frac{2c + 4M_2^4}{M^2 H^2}, \qquad \alpha_{\rm B} \equiv \frac{M_{\rm Pl}^2\dot{f} - \bar{M}_1^3}{2M^2 H}, \qquad \alpha_{\rm M} \equiv \frac{M_{\rm Pl}^2\dot{f} + 2\,\frac{d}{dt}(\bar{M}_2^2)}{M^2 H}, \qquad \alpha_{\rm T} \equiv -\frac{2\bar{M}_2^2}{M^2},
$$

where $M$ is the (time-dependent) effective Planck mass. Physically:

| Symbol | Name | Meaning |
|---|---|---|
| $\alpha_{\rm M}$ | Running Planck mass | Time evolution of the effective gravitational coupling |
| $\alpha_{\rm B}$ | Braiding | Kinetic mixing between the scalar field and the metric |
| $\alpha_{\rm K}$ | Kinetic term | Propagation speed of the scalar field, governed by $M_2^4$ |
| $\alpha_{\rm T}$ | Tensor speed excess | Deviation of GW speed from $c$ |

EFT-Ramses sets $\alpha_{\rm T} = 0$, justified directly by the GW170817 bound $|\alpha_{\rm T}| \lesssim 10^{-15}$. The parameter $\alpha_{\rm K}$ is proportional to $M_2^4$, which governs **dark energy clustering** (the sound speed $c_s$ of the scalar field) — under the quasi-static approximation used here, this parameter drops out of the field equations entirely (see [Known limitations](#known-limitations)). The implementation therefore only needs $\alpha_{\rm M}$ and $\alpha_{\rm B}$.

### Structure formation under the quasi-static approximation

Using the perturbed FLRW metric in Newtonian gauge,

$$
ds^2 = -(1+2\Phi)\,dt^2 + a^2(t)(1-2\Psi)\,\delta_{ij}\,dx^i dx^j,
$$

and splitting the scalar field as $\phi(t,\vec x) = \bar\phi(t) + \delta\phi(t,\vec x)$, the **quasi-static approximation (QSA)** assumes spatial derivatives of perturbed quantities dominate over their time derivatives — i.e. $|\partial_i \delta Q| \gg |\dot{\delta Q}|$ — so that time derivatives of perturbations can be dropped while only the highest-order spatial-gradient terms are kept. Paired with the **weak-field approximation (WFA)**, which neglects products of first-order gradients relative to second-order ones, this reduces the field equations to:

$$
\nabla^2\Phi = \frac{a^2}{2M_{\rm Pl}^2 G_4}\,\delta\rho_m + \frac{1}{M_{\rm Pl}^2 G_4}\left(-\frac{M_{\rm Pl}^2}{2}G_4' - \dot\phi^2 G_{3X}\right)\nabla^2\delta\phi,
$$

$$
\nabla^2\Psi = \frac{a^2}{2M_{\rm Pl}^2 G_4}\,\delta\rho_m + \frac{1}{M_{\rm Pl}^2 G_4}\left(+\frac{M_{\rm Pl}^2}{2}G_4' - \dot\phi^2 G_{3X}\right)\nabla^2\delta\phi,
$$

$$
\left[-K_X + G_{3\phi} + 2G_{3X}(\ddot\phi + 2H\dot\phi) + \dot\phi\dot G_{3X}\right]\nabla^2\delta\phi - \frac{G_{3X}}{a^2}\left[(\nabla^2\delta\phi)^2 - (\partial_i\partial_j\delta\phi)^2\right] = -\frac{M_{\rm Pl}^2}{2}G_{4\phi}\nabla^2(2\Psi - \Phi) - G_{3X}\dot\phi^2\nabla^2\Phi.
$$

This is exactly the kind of equation that makes the problem numerically hard: the scalar field equation of motion is **quadratic in second spatial derivatives** of $\delta\phi$, which is precisely the term responsible for Vainshtein screening, and precisely what defeats standard linear PDE solvers.

### The N-body equation

Eliminating the potentials $\Phi$ and $\Psi$ between the equations above yields a single closed equation for $\delta\phi$ sourced by the matter density contrast $\delta\rho_m$ — the **N-body equation**. In EFT/α-basis form (setting $\alpha_{\rm T}=0$):

$$
\frac{1}{\dot\phi^2}\left[\frac{1}{2}(\rho_{\rm DE}+P_{\rm DE}) + M^2\left(H^2(1+\alpha_{\rm B})(\alpha_{\rm M}-\alpha_{\rm B}) - H\dot\alpha_{\rm B} - \dot H\alpha_{\rm B}\right)\right]\nabla^2\delta\phi
$$

$$
-\, \frac{M^2 H(\alpha_{\rm M}-2\alpha_{\rm B})}{2a^2\dot\phi^3}\left[(\nabla^2\delta\phi)^2 - (\partial_i\partial_j\delta\phi)^2\right] = -\frac{a^2 H}{2\dot\phi}(\alpha_{\rm M}-\alpha_{\rm B})\,\delta\rho_m.
$$

Every model EFT-Ramses supports is, at its core, a different way of computing the coefficients in front of $\nabla^2\delta\phi$, the non-linear term, and $\delta\rho_m$ in an equation of this form.

## The master Vainshtein equation

Converting to dimensionless **code units** (RAMSES' supercomoving coordinates) and defining a dimensionless field perturbation $\varphi \equiv \delta\phi / M_{\rm Pl}$, every model above collapses onto the same equation:

$$
\boxed{\nabla^2\varphi + \frac{R_c^2}{3\beta a^4}\left[(\nabla^2\varphi)^2 - \nabla_i\nabla_j\varphi\,\nabla^i\nabla^j\varphi\right] = \frac{1}{\beta}\,\Omega_m a \delta}
$$

paired with the modified Poisson equation

$$
\boxed{\nabla^2\Phi = \frac{3}{2}\Omega_m a \delta + \alpha\,\nabla^2\varphi.}
$$

This is the **master Vainshtein equation** — note its form is identical to that of the DGP model, which is what made it the natural template. Every physical model is encoded *purely* through the three dimensionless, time-dependent background functions $\alpha(t)$, $\beta(t)$, $R_c^2(t)$:

- $\alpha$ and $\beta$ enter the **linear** regime, where structure growth is governed by an effective Newton's constant

$$
\frac{G_{\rm eff}}{G} = 1 + \frac{2\alpha}{3\beta},
$$

- $R_c^2$ appears only in front of the **non-linear** term and therefore only matters once Vainshtein screening becomes active.

Because the model-specific physics is entirely isolated into three scalar functions of time, EFT-Ramses needs only **one** non-linear solver, used identically regardless of which theory is being run.

## Models implemented

### Self-accelerating DGP (sDGP)

The Dvali–Gabadadze–Porrati (DGP) braneworld model embeds a 4D brane in an infinite 5D Minkowski bulk. Gravity behaves as standard GR on small scales but "leaks" into the bulk beyond a crossover scale $r_c \simeq M_{\rm Pl}^2/2M_5^3$. In the decoupling limit, the brane-bending mode is an effective Galileon scalar field. The self-accelerating branch (negative sign in the effective Lagrangian) drives late-time acceleration *without* a cosmological constant, at the cost of ghost instabilities:

$$
\beta = 1 - \sqrt{\Omega_{\rm rc}}\,E\left(1 + \frac{E'}{3E}\right), \qquad \alpha = \frac{1}{2}, \qquad R_c^2 = \frac{1}{4\Omega_{\rm rc}},
$$

with background expansion history $E = \sqrt{\Omega_m a^{-3} + \Omega_{\rm rc}} + \sqrt{\Omega_{\rm rc}}$, where $E \equiv H/H_0$, $' \equiv d/d\ln a$, and $\Omega_{\rm rc} \equiv 1/(4H_0^2 r_c^2)$.

### Normal-branch DGP (nDGP)

The positive-sign branch of the same theory. It does **not** self-accelerate, so late-time acceleration must be sourced separately — either by a smooth dark energy component (`ΛCDM-Q`, matching $\Lambda$CDM's background exactly) or by an explicit cosmological constant alongside the scalar field (parameterised by a *scalar fraction* $f_\phi \equiv \Omega_\phi / (\Omega_\Lambda + \Omega_\phi)$). Same $\alpha = 1/2$, $R_c^2 = 1/4\Omega_{\rm rc}$ as sDGP, but with $\beta$ and $E(a)$ adjusted for the chosen background.

### Cubic vector/scalar Galileon (cvG / csG)

The cvG model promotes the Galileon to a massive vector field $A_\mu$ via the generalised Proca action; its longitudinal mode behaves like a scalar Galileon and maps onto the same master equation. The model has two free parameters: a scalar-fraction-like quantity $f_\phi$ (background) and $\tilde\beta_3$ (perturbations):

$$
\beta = -\frac{2}{3}\left(\frac{\tilde\beta_3}{2\Omega_\phi}\right)^{1/3}\left(2\frac{E'}{E}-1\right)\left(E^2 + \Omega_\phi E^{-2}\right) + \frac{2}{3}\tilde\beta_3, \qquad \alpha = \Omega_\phi\left(\frac{\tilde\beta_3}{2\Omega_\phi}\right)^{1/3}E^{-2}, \qquad R_c^2 = 2\left(\frac{\tilde\beta_3}{2\Omega_\phi}\right)^{2/3}E^2.
$$

The **csG** (cubic scalar Galileon) model is recovered exactly in the limit $\tilde\beta_3 \to 0$ — EFT-Ramses implements cvG only, and reaches csG by setting $\tilde\beta_3$ to a small numerical value (e.g. $10^{-6}$). Both share the same background expansion history,

$$
E^2 = \frac{1}{2}\left(\Omega_m a^{-3}+\Omega_\Lambda\right) + \frac{1}{2}\sqrt{\left(\Omega_m a^{-3}+\Omega_\Lambda\right)^2 + 4\Omega_\phi}.
$$

### Generic EFT parameterisation

Instead of starting from a Lagrangian, this branch parameterises the theory **directly through the α-basis**, making it a fully model-agnostic test of deviations from GR. The master equation parameters become:

$$
\beta = -\frac{2}{3(\alpha_{\rm M}-\alpha_{\rm B})}\left[\frac{3}{2}\Omega_{\rm DE}(a)\bigl(1+w_{\rm DE}(a)\bigr) + (1+\alpha_{\rm B})(\alpha_{\rm M}-\alpha_{\rm B}) - \frac{E'}{E}\alpha_{\rm B} - \alpha_{\rm B}'\right],
$$

$$
\alpha = \alpha_{\rm B} - \alpha_{\rm M}, \qquad R_c^2 = \frac{\alpha_{\rm M}-2\alpha_{\rm B}}{E^2(\alpha_{\rm M}-\alpha_{\rm B})}.
$$

The background uses a **CPL** dark-energy equation of state, $w_{\rm DE}(a) = w_0 + w_a(1-a)$, integrated via the continuity equation to give $\rho_{\rm DE}(a)$ and $\Omega_{\rm DE}(a)$. As a concrete worked example, the paper fixes $\alpha_{\rm M} = 0$ and ties the braiding term directly to the dark energy density, $\alpha_{\rm B} = c_{\rm B}\,\Omega_{\rm DE}(a)$, with $c_{\rm B}$ a single free constant.

### Generalised covariant cubic Galileon (GCCG)

The GCCG model generalises the covariant Galileon's k-essence and braiding Lagrangians to arbitrary power laws of the kinetic energy, which decouples the background expansion from the scalar field dynamics and avoids the ISW tensions that plague the standard cubic Galileon. It's treated as a **special case of the generic EFT branch** above (this is the model used for validation against an independent baseline code). Its background expansion history on the tracker solution solves the algebraic equation

$$
E^{s+2} - \Omega_m a^{-3} E^s - \Omega_{\rm DE} = 0,
$$

with braiding given by $\alpha_{\rm B} = -sq\,\Omega_{\rm DE}\,E^{-(s+2)} = \alpha$, where $s, q$ are the two free dimensionless model parameters ($s=2, q=1/2$ recovers the standard cubic Galileon on tracker). $\beta$ and $R_c^2$ then follow directly from the generic EFT expressions above.

## Code architecture

EFT-Ramses is a fork of [ECOSMOG](https://arxiv.org/abs/1110.1379) (Li, Zhao, Teyssier & Koyama 2012) — itself a parallel, AMR extension of the public [RAMSES](https://www.ics.uzh.ch/~teyssier/ramses/RAMSES.html) N-body/hydro code (Teyssier 2002). ECOSMOG was originally built to simulate $f(R)$ gravity (chameleon screening) before being extended (**ECOSMOG-V**) to handle Vainshtein-screened theories like DGP — which required re-deriving the field equations for every new theory by hand.

EFT-Ramses removes that bottleneck: instead of hard-coding a new scalar-field solver per theory, the EFTofDE/α-basis machinery is embedded directly into the existing ECOSMOG infrastructure, so any single-field Vainshtein-screening theory can be added by specifying its $\alpha(t)$, $\beta(t)$, $R_c^2(t)$ — without touching the multigrid solver itself.

The non-linear scalar field equation is solved on the AMR mesh via **Newton-Gauss-Seidel relaxation**, accelerated with a **multigrid V-cycle** across all refinement levels to avoid the slow convergence of single-grid relaxation. An operator-splitting technique (extending Chan & Scoccimarro 2009) keeps the relaxation numerically stable and prevents it from converging to imaginary roots of the quadratic non-linear term. On the most refined, highest-density grid levels — where the fifth force is most efficiently screened to begin with — the multigrid iteration is truncated and the solution simply interpolated from coarser levels, recovering up to a $\sim10\times$ speed-up at $<1\%$ cost to the power spectrum.

## Finite-volume Vainshtein solver (FV7)

> 📄 Described in: *"A finite-volume discretisation scheme for Vainshtein modified gravity simulations"*, N. O. Woodcock, S. Bose & B. Li (2026)

**The problem.** The non-linear Vainshtein operator in the master equation,

$$
O_{\rm NL} \equiv (\nabla^2\varphi)^2 - \nabla_i\nabla_j\varphi\,\nabla_i\nabla_j\varphi ,
$$

is a total divergence in the continuum. Its integral over a periodic box vanishes, and its Fourier transform is suppressed as $O(k^2)$ when $k \to 0$. The standard cell-centred finite-difference (**FD**) discretisation (7-point Laplacian plus point-wise second differences) does not keep this property: the sum of the discrete $O_{\rm NL}$ over the box is not zero. This leaks small-scale non-linear power into the $k\to0$ mode and renormalises $G_{\rm eff}$ on large scales. The result is a $k$-independent deficit of the matter power spectrum below linear theory on the largest scales ($k \lesssim 0.05$–$0.15\,h\,{\rm Mpc}^{-1}$). The deficit grows with time and with resolution (in nDGP: $\sim0.2\%$ at $z=2$, growing to $z=0$).

**The fix.** In the flux-conserving finite-volume (**FV**) scheme, the gradient of $\varphi$ is evaluated at cell vertices. Both the discrete Laplacian $S_c$ and the discrete non-linear operator $O_c$ are then sums of bilinear face fluxes, which telescope across shared faces, so $\sum_c S_c = \sum_c O_c = 0$ exactly on a periodic mesh. The discrete equation keeps the operator-splitting form used by ECOSMOG:

$$
S_c + \gamma\,O_c = s_c, \qquad O_c = \tfrac{2}{3}S_c^2 - \Pi_c, \qquad \Pi_c = {\rm tr}(\bar H^2) - \frac{h^2}{6}\left(X_1+X_2+X_3-3U^2\right),
$$

with $\gamma = r_c^2/(3\beta a^4)$, $s = \Omega_m a\,\delta/\beta$, and all differences taken on the 27-point ($3^3$) stencil with $[1,2,1]/4$ transverse averages. The cell update is

$$
\varphi_c \leftarrow \varphi_c + \omega\,\frac{2h^2}{3}\left[(\nabla_h\!\cdot\!\nabla_h\varphi)_c - S_c^*\right],
$$

where $S_c^*$ is the physical root of the quadratic and $\omega$ is an under-relaxation parameter. The 27-point central weight is $-3/(2h^2)$, four times smaller than the 7-point $-6/h^2$, so plain Gauss–Seidel can overshoot; the pure FV scheme therefore uses $\omega = 0.5$.

Implementation details:

- The fifth force uses the average of the 8 vertex gradients of each cell, $(\nabla\varphi)_{c,a} = D_aA_bA_c\,\varphi$, rather than a cell-centred difference. This avoids the hourglass modes (patterns such as $(-1)^{i+j+k}$ that the 27-point Laplacian cannot see).
- **AMR:** the two outer boundary layers of a refined patch keep their interpolated values, as in the FD scheme, and the force there uses the interpolated 5-point gradient. Telescoping is exact within each level but not across refinement boundaries.
- The same changes apply on all multigrid levels.

### Schemes and how to select them (`&EXTRADOF_PARAMS`)

The paper compares four schemes. **All FV switches are off by default, so a namelist without them runs FD.**

| Scheme (paper) | Description | Namelist |
|---|---|---|
| **FD** | Standard 7-point FD on all levels | *(default)* |
| **FV** | 27-point FV on all levels, $\omega = 0.5$ | `fv_vainshtein=.true.` |
| **Hybrid** | 27-point FV ($\omega = 0.5$) on the domain grid only, FD on refinements | `fv_vainshtein=.true.`, `fv_hybrid=.true.` |
| **FV7** ⭐ | 7-point Laplacian for the linear term, 27-point FV $O_c$ for the non-linear term: $(\nabla_h^2\varphi)_c + \gamma O_c = s_c$ (both telescope); $\omega = 1$, new convergence criterion on all levels | `fv_vainshtein=.true.`, `fv_lin7=.true.`, `fv_omega=1.0d0`, `mg_stop_all_levels=.true.` |

**FV7 is the recommended scheme.** In the paper's $1024^3$-particle nDGP tests ($L_{\rm box} = 1024\,h^{-1}{\rm Mpc}$, $\Omega_{\rm rc}=0.25$), FV, Hybrid and FV7 all remove the FD large-scale deficit at every redshift. Hybrid still deviates from FV/FV7 at $k \gtrsim 0.1\,h\,{\rm Mpc}^{-1}$, so the FV discretisation is needed on refinements too. FV7 was also the fastest: $z = 1 \to 0$ took 57.9 h, against 86.9 h for FD with the old convergence criterion (560 CPUs; $\sim$50% faster).

Recommended FV7 namelist block:

```fortran
&EXTRADOF_PARAMS
...
fv_vainshtein=.true.
fv_lin7=.true.
fv_omega=1.0d0           ! NB: the code default is 0.5 (for FV/Hybrid); FV7 uses full relaxation
mg_stop_all_levels=.true.
/
```

All switches:

| Switch | Default | Effect |
|---|---|---|
| `fv_vainshtein` | `.false.` | Use the FV discretisation for the Vainshtein equation |
| `fv_omega` | `0.5d0` | Under-relaxation $\omega$ of the FV Gauss–Seidel update (`1.0` = none) |
| `fv_hybrid` | `.false.` | FV only on the domain grid (`levelmin` and its coarse multigrid levels); FD on refinements |
| `fv_lin7` | `.false.` | FV7: 7-point Laplacian for the linear term, 27-point FV $O_c$ (both telescope); Gauss–Seidel divisor back to $-6$ |
| `mg_stop_all_levels` | `.false.` | Use the new convergence criterion (below) on refinement levels as well |
| `fv_stop_filter` | `.false.` | *Test option, not used in the paper:* domain-level convergence test on the $[1,2,1]^3$-filtered residual and truncation error (removes hourglass modes from the test) |
| `fv_min_vcycles` | `0` | *Test option, not used in the paper:* minimum number of domain-level V-cycles before the convergence test can exit |

### Convergence criterion (applies to every model)

The paper replaces the multigrid convergence criterion. The run is converged when the RMS residual is $\epsilon_r < 0.02\,\tau$ ($\tau$ = truncation error), or when $\epsilon_r$ changes by less than 2% from the previous V-cycle (`MAXITER = 50` cap kept). The old criterion was $\epsilon_r < 10^{-9}$ on the domain grid and $\epsilon_r < 10^{-8}$ on refinements, and it was unnecessarily stringent.

In this version of the code:

- On the **domain grid (`levelmin`)** the new criterion is **always used, for every model** (FD included, whatever the FV switches).
- On **refinement levels** the new criterion is used only with `mg_stop_all_levels=.true.`; otherwise the old one is kept.
- The old domain-grid criterion is no longer available. Earlier runs, including the paper's "old criterion" runs (Table 1), are therefore not reproduced bit-for-bit, even with all FV switches off.

### Files

| File | Role |
|---|---|
| `poisson/fv_ma_extradof.f90` | New module: `fv_ma_cell` (27-point $S_c$ and $\Pi_c$), `fv_vertex_avg_grad` (vertex-averaged fifth force), `fv7_target` (closed-form root for FV7) |
| `poisson/multigrid_fine_{fine,coarse}_extradof.f90` | FV residual and Gauss–Seidel update on the fine and coarse multigrid levels |
| `poisson/multigrid_fine_commons_extradof.f90` | Convergence criteria |
| `poisson/sf_grad_fine_extradof.f90` | Vertex-averaged gradient for the fifth force |
| `poisson/extradof_parameters.f90`, `amr/read_params.f90` | New switches, read from `&EXTRADOF_PARAMS` |
| `bin_fv/Makefile` | Copy of `bin/Makefile` for a separate FV build directory (its build products are git-ignored) |
| `tests_fv/` | Unit test of `fv_vertex_avg_grad` against the average of the 8 vertex gradients (`drv_grad.f90` driver, `stub.f90`, `check_grad.py`) |

## Repository layout

```
amr/        — AMR core, including the model-dispatch and background solvers
poisson/    — scalar field (extra DoF) solver, parameters, and multigrid relaxation
pm/         — particle-mesh: applies the fifth force to particles
hydro/ mhd/ rt/ aton/ pario/ patch/  — standard RAMSES physics modules (unmodified)
namelist/   — example run configurations (.nml)
bin/        — Makefile and build output (ramses3d)
bin_fv/     — Makefile for a separate build of the FV solver (same as bin/Makefile)
tests_fv/   — unit test for the FV gradient
ramses_to_gadget/ — output format converter
utils/      — post-processing tools (maps, profiles, halo-finding, plotting)
```

Files specific to the EFT/Galileon extension:

| File | Role |
|---|---|
| `amr/adaptive_loop.f90` | Computes `func_alpha`, `func_beta`, `func_Rc2`, `func_Geff` once per coarse step, branching on whichever model flag is active |
| `amr/mg_background.f90` | Background root-finding functions (e.g. `f_gccg`/`df_gccg` solving the GCCG expansion-history equation above) |
| `amr/newton_solver.f90` | Generic Newton–Raphson solver used for implicit background equations |
| `poisson/extradof_parameters.f90` | User-facing model parameters `param_bg_1..5`, `param_pt_1..5` (meaning depends on active model — see table below) |
| `poisson/extradof_commons.f90` | Shared scalar-field arrays (`sf`, `sf_grad`, `sf_lp`) and the background-function mailboxes |
| `poisson/multigrid_fine_*_extradof.f90`, `poisson/force_fine.f90` | Non-linear multigrid relaxation and fifth-force assembly (inherited from ECOSMOG-V) |
| `poisson/fv_ma_extradof.f90` | Optional finite-volume operators — see [Finite-volume Vainshtein solver (FV7)](#finite-volume-vainshtein-solver-fv7) |
| `pm/move_fine.f90`, `pm/synchro_fine.f90` | Apply the fifth force to particles via `func_alpha * sf_grad` (screened) or `func_Geff` (linearised/QCDM) |

Model selection is controlled by logical flags in `amr/amr_parameters.f90`:

```fortran
logical :: extradof  = .false.  ! enable non-linear (screened) extra-DoF solver
logical :: extradof2 = .false.  ! enable modified background
logical :: extradof3 = .false.  ! enable linearised (unscreened) fifth force
logical :: extradof4 = .false.  ! enable transverse (vector) mode, cvG only
logical :: nDGP = .false.,  sDGP = .false.,  cvG = .false.,  EFT = .false.,  GCCG = .false.
```

Exactly one of `sDGP`, `nDGP`, `cvG`, `EFT` should be `.true.` at a time (or none, for $\Lambda$CDM); `GCCG` is a sub-switch inside `EFT`.

| Flag | Model | `param_bg_*` | `param_pt_*` |
|---|---|---|---|
| *(none)* | $\Lambda$CDM | — | — |
| `sDGP=.true.` | Self-accelerating DGP | — | $\Omega_{\rm rc}$ |
| `nDGP=.true.` | Normal-branch DGP | $f_\phi$ | $\Omega_{\rm rc}$ |
| `cvG=.true.` | cvG (csG as $\tilde\beta_3\to0$) | $f_\phi$ | $\tilde\beta_3$ |
| `EFT=.true.` | Generic EFT (CPL background) | $w_0$, $w_a$ | $c_{\rm B}$ |
| `EFT=.true.`, `GCCG=.true.` | GCCG | $s$, $q$ | (derived) |

| `extradof` | `extradof2` | `extradof3` | `extradof4` | Behaviour |
|---|---|---|---|---|
| F | F | F | F | $\Lambda$CDM (no scalar field) |
| F | T | F | F | QCDM — modified background only, no fifth force |
| F | T | T | F | Linearised (unscreened) fifth force |
| T | T | F | F | Full non-linear solve with Vainshtein screening |
| T | T | F | T | Full solve including cvG vector (transverse) mode |

(`extradof` and `extradof3` are mutually exclusive — screened and unscreened forces can't both be active.) See the root [`README`](README) for ECOSMOG's original maintainer notes on these flags and the TSC/interpolation options below.

## Building

```bash
cd bin
make
```

This builds `bin/ramses3d` using `bin/Makefile`, which by default targets an MPI + ifort environment suitable for the COSMA/DiRAC clusters (`F90 = mpif90`, `-mcmodel=large`). Edit the compiler block at the top of the Makefile to switch toolchains (templates for gfortran, pgf90, and xlf are present but commented out).

Two preprocessor flags matter for MG runs, and should normally both be **on**:

- `-DTSC` — Triangular-Shaped-Cloud (rather than Cloud-In-Cell) density/force assignment
- `-DOLDINTERP` — legacy coarse-to-fine interpolation scheme (required alongside `-DTSC`)

`NDIM`, `NVAR`, `SOLVER` are the standard RAMSES compile-time dimensionality/hydro-solver options.

## Running

```bash
mpirun -np <N> ./bin/ramses3d ./namelist/cosmo.nml
```

Example SLURM batch scripts for COSMA7/COSMA8 are provided as `run_cosma7.bash` and `run_cosma8.bash`.

`namelist/cosmo.nml` ships configured for the paper's GCCG validation run (1024 $h^{-1}\mathrm{Mpc}$ box): `EFT=.true.`, `GCCG=.true.`, `param_bg_1 = 0.6492409` ($s$), `param_bg_2 = 1.060894` ($q$). Point `&INIT_PARAMS → initfile` at your own Gadget-format initial conditions, and adjust `&RUN_PARAMS` per the model tables above to switch theories.

Each model writes a per-step diagnostic line (background functions vs. scale factor) to `background.txt` in the run directory — useful for sanity-checking the expansion history and screening functions without a full simulation.

### Post-processing

- `ramses_to_gadget/` — converts RAMSES particle outputs into Gadget format (configured via `r2g.config`)
- `utils/f90/` — standard RAMSES analysis tools: `amr2map`, `amr2cube`, `part2map`, `part2prof`, `amr2tipsy`, etc.
- `utils/py/` — lightweight plotting helpers for multigrid diagnostics
- `utils/scripts/` — shell wrappers for mapping, profiling, halo-finding (HOP), and movie generation

## Validation results

The code was validated by mapping the EFT/α-basis parameterisation onto the **GCCG** model and comparing the resulting non-linear matter power spectrum $P(k)$ at $z=0$ against an independent, established GCG baseline code, using identical initial conditions ($z_{\rm ini}=49$, $L_{\rm box}=1024\,h^{-1}\mathrm{Mpc}$) to eliminate cosmic-variance noise.

Results:

- **Sub-percent agreement** between EFT-Ramses and the baseline on linear/quasi-linear scales ($k \le 1\,h\,\mathrm{Mpc}^{-1}$)
- **1–2% agreement** deep into the non-linear regime, across multiple redshifts
- Both codes capture the same physical signature of Vainshtein screening: a steady $\sim5.5\%$ enhancement of $P(k)$ on large linear scales, rising to a peak enhancement of $\sim7\%$ around $k\sim0.3$–$0.5\,h\,\mathrm{Mpc}^{-1}$ as the unsuppressed fifth force accelerates structure growth, before turning over and decaying back toward unity at $k > 1\,h\,\mathrm{Mpc}^{-1}$ as screening efficiently restores GR in dense regions

Simulation parameters used for this test (matching `namelist/cosmo.nml`):

| Parameter | Symbol | Value |
|---|---|---|
| Hubble constant | $H_0$ | 73.81 km/s/Mpc |
| Matter density | $\Omega_m$ | 0.256 |
| Dark energy density | $\Omega_\Lambda$ | 0.744 |
| Initial redshift | $z_{\rm ini}$ | 49 |
| Box size | $L_{\rm box}$ | $1024\,h^{-1}\mathrm{Mpc}$ |
| CPL parameters | $w_0,\ w_a$ | $-1,\ -0.2$ |
| GCCG parameters | $s,\ q$ | 0.649, 1.061 |
| EFT braiding | $c_{\rm B}$ | 0.5 |

## Known limitations

- **No dark energy clustering.** The entire framework operates under the quasi-static approximation, which drops all time derivatives of the scalar field perturbation. This implicitly assumes the EFT parameter $M_2^4(t) \approx 0$, i.e. the scalar field sound speed $c_s \sim c$. Models where $c_s \ll c$ — allowing the dark energy fluid itself to cluster inside dark matter halos — cannot currently be simulated; the QSA breaks down entirely in that regime. Supporting this would require implementing the full time-dependent field equations, including $\alpha_{\rm K}$/$M_2^4$.
- **Background functions assumed weakly non-linear.** The derivation assumes $K$, $G_3$, $G_4$ can be evaluated at their background values (e.g. $G_{3\phi}(\phi) \approx G_{3\phi}(\bar\phi)$), valid when $|\delta\phi| \ll |\bar\phi|$. Highly non-linear forms of $G_3(\phi)$ can violate this.
- Repository housekeeping: a stray empty `test_gccg.f90` sits at the repo root (the real logic is in `amr/mg_background.f90`/`amr/newton_solver.f90` — check whether `amr/test_gccg.f90` is the current version before relying on either); `background.txt`, `background1.txt`, `BackgroundQCDM.txt` checked into the root are diagnostic *outputs* from previous runs, not inputs.

## Changelog

**December 2026 — finite-volume Vainshtein solver (Woodcock, Bose & Li 2026)**

- Flux-conserving FV discretisation of the master Vainshtein equation (`fv_vainshtein`) with vertex-averaged fifth force and AMR support; variants Hybrid (`fv_hybrid`) and **FV7** (`fv_lin7`, recommended)
- Under-relaxation `fv_omega` (default 0.5), `mg_stop_all_levels`, test options `fv_stop_filter`, `fv_min_vcycles`; all FV switches off by default
- **New multigrid convergence criterion** ($\epsilon_r < 0.02\,\tau$ or < 2% change per V-cycle), always on for the domain grid, for all models
- See [Finite-volume Vainshtein solver (FV7)](#finite-volume-vainshtein-solver-fv7)

## Citation

```bibtex
@article{woodcock2026eftramses,
  title   = {EFT-Ramses: Effective Field Theory of Dark Energy},
  author  = {Woodcock, N. O. and Bose, S. and Li, B. and Gao, Y.},
  journal = {Monthly Notices of the Royal Astronomical Society},
  year    = {2026}
}
```

If you use the finite-volume solver (FV, Hybrid or FV7), please also cite:

```bibtex
@article{woodcock2026fv,
  title   = {A finite-volume discretisation scheme for Vainshtein modified gravity simulations},
  author  = {Woodcock, N. O. and Bose, S. and Li, B.},
  year    = {2026}
}
```

Please also cite ECOSMOG (Li, Zhao, Teyssier & Koyama 2012, JCAP) and RAMSES (Teyssier 2002, A&A), per the terms in the root [`README`](README).
