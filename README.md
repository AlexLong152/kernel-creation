# kernel-creation

Few-nucleon kernels in chiral effective field theory, derived by computer algebra.

You name a reaction (a photon or a pion scattering from two, three or four nucleons) and a chiral order. The code
derives the Feynman rules from the Lagrangian, enumerates the tree diagrams with static nucleons and works out i·M
of each one. The result is written as a PDF with every diagram drawn next to its amplitude, as plain text, as a
Mathematica expression and as a Fortran module.

Mathematica writes the Fortran from the symbolic result, so no amplitude is typed in by hand, and the module
compiles and runs without Mathematica. The kernels are meant for
[DensityScattering](https://github.com/AlexLong152/DensityScattering), which folds them with nuclear densities.
The normalisation of M is that of Liebig et al., [arXiv:1003.3826](https://arxiv.org/abs/1003.3826).

    python generate.py --check
    python generate.py --n=2 --order=3 --in=pion --out=pion --kin=threshold
    python generate.py --n=2 --order=4 --in=photon --out=photon --nucleon-poles

The first line tests the installation, the other two take about 15 seconds and 6 minutes. Output goes to
`out/<name>/`. The reports of these two runs are in `examples/`.

## Requirements

- Mathematica 13 or later, or the free [Wolfram Engine](https://www.wolfram.com/engine/), with `wolframscript`.
- [FeynCalc](https://feyncalc.github.io) 10 or later, installed in that kernel:

      Import["https://raw.githubusercontent.com/FeynCalc/feyncalc/master/install.m"]; InstallFeynCalc[]

  This fetches the current stable release. The code was tested with 10.2.0. If a later release breaks it, download
  the tag `Release-10_2_0` from the [FeynCalc releases](https://github.com/FeynCalc/feyncalc/releases) and copy its
  `FeynCalc` folder to `FileNameJoin[{$UserBaseDirectory, "Applications"}]`.
- Python 3, standard library only.
- Optional: `pdflatex` with tikz, amsmath, mathtools, amssymb, bm, hyperref, cleveref, lmodern, microtype and
  geometry for the PDF (without it you get the `.tex`), and a Fortran compiler for the self-test of the kernel.

Tested on Linux with Wolfram Language 14.2, FeynCalc 10.2.0, TeX Live 2023, gfortran 13 and Python 3.12. macOS
should behave the same. Windows has not been tried.

The programs are looked up on the `PATH`. To use others, set

| variable | meaning | default |
|---|---|---|
| `KC_WOLFRAMSCRIPT` | wolframscript | `wolframscript` |
| `KC_FC`, else `FC` | Fortran compiler | `gfortran` |
| `KC_FFLAGS` | flags for the self-test of a kernel | `-O0` |
| `KC_FFLAGS_RSPACE` | flags for the coordinate-space test | `-O2 -fopenmp` |
| `KC_PDFLATEX` | pdflatex | `pdflatex` |

The self-test is compiled without optimisation on purpose: the larger kernels are several MB of source and
gfortran needs minutes for them even so.

`nb/LoadNotebookRules.wl` reads relativistic Feynman rules from a Mathematica notebook for cross-checks. The
notebook is not in this repository; put it at `nb/FeynmanRulesSU2.nb` or point `KC_NB_FILE` to it. The generator
does not need it.

## Usage

    python generate.py --n=<nucleons> --order=<ν> --in=<probe> --out=<probe> [options]

Probes are `photon`, `pion` (Cartesian isospin indices a, b left open), `pion+`, `pion-` and `pion0`. `--order` is
the highest Weinberg order that is kept, ν = 2A − 1 + (number of vertices from L_πN^(2)). For two nucleons the
leading order is 3.

| option | effect |
|---|---|
| `--kin=threshold` | pion probes at rest, ω = m_π |
| `--photon-gauge=coulomb` | default. Real photons with transverse polarisation: ε₀ = 0, ε·k = 0, k² = ω² are used in all output, so the Fortran kernel must be called with transverse ε |
| `--photon-gauge=general` | keeps ε₀ and ε·k. The general form is always stored in `<reaction>-diagrams.m` as `ampGeneral` |
| `--nucleon-poles` | several vertices on one nucleon, joined by static nucleon propagators. These are the 1/ω terms, see below |
| `--drop-reducible` | with `--nucleon-poles`: remove the time orders with an intermediate state of nucleons only |
| `--topology=chain` | only chains: nucleons joined in a line by pion exchange, the probes at the two ends |
| `--no-fortran` | no Fortran output |
| `--name`, `--outdir` | output folder; the default is `out/n<n>_o<order>_<in>_<out>[_thr][_chain][_poles]` |
| `--verbose` | prints every topology tried, with its timing |
| `--check` | tests the installation and exits |

`make check`, `make test` and `make examples` wrap the common calls.

## Output

Everything is in `out/<name>/`. The file names start with the reaction: `pion`, `Compton`, `photoproduction` or
`radiativecapture`.

- `<reaction>-diagrams.pdf` and `.tex`: the report. It gives the conventions and every Feynman rule that occurs,
  then one section per order with each diagram drawn in TikZ next to its i·M, and at the end the checks made in
  the run. The amplitudes are written with the momenta of the internal pion lines.
- `<reaction>-diagrams.txt`: the amplitudes as plain text.
- `<reaction>-diagrams.m`: the amplitudes as a Mathematica list of associations.
- `kernel_<name>.f90`, `kc_support.f90`, `test_kernel.f90`: the Fortran kernel, its support module and its
  self-test.

## The Fortran kernel

A kernel is a function of the momenta; evaluating it involves no integration.

    call amplitude(idiag, Q, p, k, kp, w, epsin, eps0in, epsout, eps0out, ein, eout, C)

- `Q(:, i)` is the momentum transferred to nucleon i and `p(:, i)` its momentum before the reaction. `k`, `kp` and
  `w` are the momenta and the energy of the probes.
- `epsin`, `epsout` are the photon polarisation vectors and `eps0in`, `eps0out` their time components. `ein`,
  `eout` are the Cartesian isospin vectors of pion probes.
- `C(ia, ib)` is the coefficient of the spin operator S_ia times the isospin operator T_ib, where
  S_ia = Π_i σ_i^(α_i) with ia = Σ_i α_i 4^(i−1); α_i = 0 is the unit matrix and 1, 2, 3 are x, y, z. T_ib is the
  same with τ.
- Units are MeV. Masses and couplings are module variables of `kc_support` and can be changed before the call.

`kernel_<name>.f90` has one subroutine per diagram and is rewritten in every run. `kc_support.f90` is written by
hand and copied into each output folder. It holds the constants, the Pauli matrices, the routines that turn `C`
into a matrix between spin and isospin states (`kc_operator`), and the coupling of two nucleons to total S and T
(`kc_couple2`).

`test_kernel.f90` is also written in every run. Mathematica evaluates each diagram at one random point and writes
the numbers into the test, which compares them with the compiled kernel. It catches errors of the translation to
Fortran (syntax, continuation lines, the indexing of `C`, the order of the arguments). It cannot tell whether a
Feynman rule is wrong, because both numbers come from the same expression. For that see Checks.

## Nucleon-pole terms (1/ω)

By default every nucleon carries one vertex, as in Liebig et al. That leaves out the diagrams in which a nucleon
has two vertices with a nucleon propagator between them. With static nucleons the propagator is ±1/ω for the two
time orders, so in Compton scattering these are the terms with 1/ω: one photon couples to the nucleon through a
1/m vertex (convection current or magnetic moment) and the nucleon then emits or absorbs the exchanged pion, or
the other way round. They are the O(Q⁴) two-nucleon terms of Beane et al., Nucl. Phys. A 747 (2005) 311
([nucl-th/0403088](https://arxiv.org/abs/nucl-th/0403088)), Eqs. (38) and (39), and the Odelta4 terms of
`Compton.2n` in DensityScattering.

`--nucleon-poles` generates them:

    python generate.py --n=2 --order=4 --in=photon --out=photon --nucleon-poles

gives 41 diagrams: 9 of order 3, 8 of order 4 with one vertex per nucleon, and 24 pole diagrams of order 4.

1. Both time orders are kept, and they have to be. The two orders of a pair of vertices have opposite signs, and
   only their sum is a Feynman amplitude. In it the convection current appears as ε·(p + p′)/2m times the
   commutator of the isospin operators, which is the form of Beane et al. Removing every time order with an
   intermediate state of nucleons only, on the grounds that it is reducible, keeps one half of each pair, and
   the result agrees with nothing. An intermediate state of
   nucleons only has the energy ω of the photon here, not zero, and for ω of the order of m_π it is counted as
   part of the kernel. `--drop-reducible` removes those time orders all the same, for a calculation that treats
   the nucleons in that state itself; what it leaves is not a Feynman amplitude.
2. A time order whose propagator has zero energy is always dropped. That is the iteration of the potential, which
   the wave function already contains.
3. The pole terms depend on the nucleon momenta through p_i + p_i′ = 2p_i + Q_i, so `p` matters in the call of the
   kernel. The coordinate-space routines below do not handle such terms.

This is checked for Compton scattering on two nucleons (see Checks). It is not checked for three nucleons or
for pion probes. There the flag adds diagrams that Liebig et al. do not have, for example πN Born terms on the
middle nucleon of a chain, and nothing has been compared.

## Coordinate-space kernels

Some density codes work in coordinate space, for example the one for the three-nucleon density of ⁶Li in
DensityScattering. For them

    wolframscript -file run/rspace.wls out/<name> [test=0|quick|medium|full]

reads `out/<name>/<reaction>-diagrams.m` and writes `rspace_<name>.f90` and `test_rspace.f90`. The routine

    call operator_r(idiag, r, k, kp, w, epsin, epsout, C)

returns the Fourier transform of i·M over the momenta transferred to the nucleons other than nucleon 2,

    F(r) = ∫ Π_{i≠2} d³Q_i/(2π)³ exp(i Σ_i Q_i·r_i) i·M(Q),

with `r(:, 1)` = r₁ − r₂ and, for three nucleons, `r(:, 2)` = r₃ − r₂, in MeV⁻¹. `C` is laid out as in
`amplitude`. The full operator is exp(i(k − k′)·r₂) F(r). Call `rs_init(n)` once before any threaded region; n is
the order of the Gauss–Legendre rule for the Feynman parameters (default 12; 8 already agrees with 64 to 10⁻¹²).

In each diagram one nucleon is joined to each of the others by its own set of pion lines. The propagators of one
set are combined with Feynman parameters, the Fourier transform of the combined denominator is known in closed
form, powers of the momentum in the numerator become derivatives, and the integral over the Feynman parameters is
done numerically (`src/RSpace.wl`, `src/rspace_template.f90`).

It works for two or three nucleons, ω < m_π, amplitudes that do not depend on the nucleon momenta, and diagrams
without a meson vertex that joins all three nucleons. Terms proportional to δ³(r) are detected and returned by
`contact_r`; none occur in the Compton kernels, so that routine has never been exercised.

`test_rspace.f90` integrates the coordinate-space and the momentum-space kernel against the same Gaussians (widths
1 to 2 fm) and compares. Unlike the self-test of the kernel it involves numerical routines written by hand, and it
has found an error in them (a Jacobian in the Feynman-parameter integral for three propagators). Largest relative
deviation at ω = 60 MeV, θ = 125°:

| kernel | deviation |
|---|---|
| Compton, two nucleons, ν ≤ 4, one vertex per nucleon (17 diagrams) | 2·10⁻¹¹ |
| Compton, three nucleons, ν = 5, diagrams 1–6 | 5·10⁻⁶ |
| Compton, three nucleons, ν = 5, diagrams 7–24 | 2·10⁻⁴ |

The three-nucleon numbers are limited by the six-dimensional quadrature of the test and fall as its grid is
refined. That test takes 2 to 3 minutes per diagram and pair of test functions on 32 cores, so for three nucleons
it runs only when asked for (`test=full`).

## Method

Feynman rules (`src/ChiralRules.wl`). The Lagrangian is expanded with one parameter per external leg,
π^a = Σ ε_j E_j^a e^{−iq_j·x} and likewise A_μ; ∂_μ acts as Σ_j (−i q_jμ) ε_j ∂/∂ε_j, and the vertex is i times the
coefficient of ε₁⋯ε_n. The terms are L_ππ^(2), L_πN^(1) and L_πN^(2) of Bernard, Kaiser and Meißner (Int. J. Mod.
Phys. E 4 (1995) 193, App. A), with c₁…c₄, the 1/m terms, κ_s and κ_v, and the photon as r_μ = l_μ = eQA_μ. The
pion field is u = exp(iτ·π g(π²/F²)/2F) with g = 1 + (α + 1/6)x + α₂x². α = −1/6 is the exponential
parametrisation and α = 0 the σ gauge; α is kept symbolic.

Diagrams (`src/Diagrams.wl`). Tree level, all A nucleons take part, internal lines are pions, pure-meson vertices
come from L_ππ^(2). The trees on the nucleons, the meson vertices and the two probes are enumerated through their
Prüfer sequences. The nucleons are labelled, so every assignment of the nucleons to a topology is its own diagram
and there are no symmetry factors.

Kinematics. The nucleons are static and absorb no energy. Both probes have energy w and momenta k (in) and kp
(out). Q_i is the momentum transferred to nucleon i, with Σ Q_i = k − kp, so Q_A is eliminated. p_i is the momentum
of nucleon i before the reaction; it enters through the 1/m terms.

Spin and isospin. Products of σ on one nucleon are reduced with σ^jσ^l = δ^jl + iε^jlm σ^m, and the same for τ.
Each σ_i and τ_i then appears at most linearly and can be treated as a commuting vector.

## Checks

These test the physics. `make test` runs the first two; each script exits with status 1 if a comparison fails.

**Pion scattering at threshold** against Liebig et al., in exact rational arithmetic at random vectors
(`checks/check_piA_paper.wls`, log next to it):

| | result |
|---|---|
| 2N: sum of the diagrams against Eq. (6) + Eq. (7) | identical; the part without g_A alone is Eq. (6) |
| 3N: sum of 27 diagrams against Eq. (12) + App. B Eqs. (54)–(60), summed over the special nucleon | identical, with q₁, q₂, q₃ all flowing into the nucleons |
| 3N: diagrams without g_A against Eq. (12) | identical |
| 4N: chain diagrams against Eq. (14) | identical |
| dependence of the 2N and 3N sums on α | none, although single diagrams depend on it |
| meson vertices with one or three pions | zero in the expansion, as the symmetry π → −π of L_ππ^(2) demands; for five pions the code uses the symmetry |

**Compton scattering on two nucleons** against Beane et al., also exact (`checks/check_compton_poles.wls`). T
stands for τ₁·τ₂ − τ₁ᶻτ₂ᶻ.

| | result |
|---|---|
| ν = 3: sum of the 9 diagrams against Eqs. (34), (35) | identical; nothing but T occurs |
| ν = 4 with `--nucleon-poles`: part of the 32 diagrams that multiplies T, against Eqs. (38), (39) | identical |
| ν = 4: terms without τ, or with τ₁ᶻ or τ₂ᶻ alone | none |
| ν = 4: part of the pole diagrams that multiplies (τ₁×τ₂)_z, against the formula in the header of the script | identical |
| crossing symmetry of the ν = 3 and ν = 4 sums | holds |
| ν = 4 with one time order of each pair removed | differs from Eqs. (38), (39) and is not crossing symmetric |

The formulas are taken in the form in which `Compton.2n` implements them: written for one nucleon at a time,
without the retardation correction of Eq. (36). What is left of ν = 4 multiplies (τ₁×τ₂)_z. It comes from the
isoscalar charge and magnetic moment in the pole terms and from the 1/m correction of the γπNN vertex. It
vanishes in the deuteron, so the paper does not have it.

**Compton scattering on two nucleons** against the Fortran of `Compton.2n` in DensityScattering
(`checks/compton2n/run.sh /path/to/DensityScattering`, or `make compton2n DS=...`). Both kernels are evaluated at
random momenta for all pair spins, the pair isospins with M_T = 0 and the four linear polarisations:

| | result |
|---|---|
| ν = 3 against Odelta2, T′ = T | agree to rounding error (10⁻¹⁵) |
| ν = 3 + 4 with `--nucleon-poles` against Odelta4, T′ = T | agree to rounding error, for S′ = S and S′ ≠ S and for A = 2 to 6 in the pair momentum |
| ν = 4 against Odelta4, T′ ≠ T | do not agree |

i·M = i e² K, where K is the kernel of the density code, which leaves out e². Its elements between S′ ≠ S have
the opposite sign. The log of a run is `checks/compton2n/cmp_compton2n.log`.

The elements with T′ ≠ T are those of (τ₁×τ₂)_z. They vanish for nuclei with isospin zero (d, ⁴He, ⁶Li) and matter
for ³He and ³H. The generated pole terms satisfy the formula in the header of `check_compton_poles.wls`, which
follows from Eqs. (38), (39) when the isovector charge and magnetic moment are replaced by the isoscalar ones.
The routines of the density code for these elements (names ending in `ni`, kernel revision 2026-12) contain the
same pieces, but with different relative signs between them.

Two further comparisons were made inside DensityScattering and cannot be repeated from this repository. The ν = 3
two-nucleon kernel folded with the two-nucleon density of ⁶Li at 60 MeV and 125° reproduces the 36 amplitudes of
`Compton.2n` to rounding error. The same kernel in coordinate space, used as a pair operator in the three-nucleon
density of ⁶Li, gives the two-nucleon result to 0.7 %; the three-nucleon integration used a coarse grid there,
and the two-nucleon density holds only pair states with j₁₂ ≤ 2.

Single vertices were compared by hand: NN3π, NN4π and 4π agree with Liebig App. A Eqs. (44)–(46), including α;
γππ and 4π agree with BKM (A.6), (A.10); the magnetic coupling (1+κ_p) e/2m σ·(q×ε), the convection current and
the 1/m correction of πNN have the standard forms.

## Run times

One Wolfram kernel on a desktop PC:

| process | diagrams | algebra | Fortran: write, compile, self-test | kernel source |
|---|---|---|---|---|
| γ 2N → γ 2N, ν ≤ 4 | 17 | 6 s | 6 s | 0.3 MB |
| γ 2N → π⁰ 2N, ν ≤ 4 | 12 | 12 s | 6 s | 0.2 MB |
| γ 3N → γ 3N, ν = 5 | 24 | 25 s | 30 s | 0.8 MB |
| γ 2N → γ 2N, ν ≤ 4, `--nucleon-poles` | 41 | 57 s | 261 s | 5.4 MB |
| π 3N → π 3N at threshold, ν = 5 | 27 | 38 s | 886 s | 4.7 MB |

For the large kernels most of the time goes into gfortran. This is why each diagram is its own subroutine: as a
single subroutine the 5.4 MB kernel took more than 20 minutes and 14 GB of memory to compile. The Fortran time of
the last line was measured before that change. `--no-fortran` skips the Fortran altogether.

## What is missing

- Loops: the triple-scattering diagram of Liebig Fig. 2, one-nucleon amplitudes beyond tree level.
- Recoil: kinetic energies in the nucleon propagators, and the energy dependence of pion propagators beyond the
  static limit (Lenkewitz B.4.2). With `--nucleon-poles` this is the next correction to the 1/ω terms.
- The Δ(1232), axial and scalar sources, L_πN^(3) and L_ππ^(4).
- Pole terms for three nucleons and for pion probes are generated but unchecked.

Possible next steps, roughly in order of effort: take the vertices from the relativistic rules of the notebook and
reduce them to the non-relativistic form automatically, which would also give the Δ vertices; add the static Δ
propagator and the N→Δ transition operators; put the nucleon kinetic energies into the propagators, which needs a
decision on how the energy dependence is split between kernel and wave function; one-loop diagrams with the
heavy-baryon loop functions of BKM App. B.

## Licence

BSD 2-Clause, see `LICENSE`. FeynCalc is a separate package under the GPL; it is loaded, not distributed here.
