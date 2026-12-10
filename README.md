# kernel-creation

Few-nucleon kernels in chiral effective field theory, derived by computer algebra.

You name a reaction (a photon or a pion scattering from one to four nucleons) and a chiral order. The code derives
the Feynman rules from the Lagrangian and works out **every contribution to the kernel at each order**: the tree
diagrams with one vertex per nucleon, the nucleon-pole terms, the terms with a Δ(1232), the recoil corrections, and
from the order of the first loops on the one-loop diagrams with the integral over the loop momentum written out.
The run prints what each class of terms is and how many there are at each order, and names the sets of diagrams
that have to be taken together. The result is written as a PDF with one section per order O(q^ν), as plain text,
as Mathematica expressions and as a Fortran module.

Mathematica writes the Fortran from the symbolic result, so no amplitude is typed in by hand, and the module
compiles and runs without Mathematica. The kernels are meant for
[DensityScattering](https://github.com/AlexLong152/DensityScattering), which folds them with nuclear densities.
The normalisation of M is that of Liebig et al., [arXiv:1003.3826](https://arxiv.org/abs/1003.3826).

    python generate.py --check
    python generate.py --n=2 --order=3 --in=pion --out=pion --kin=threshold
    python generate.py --n=2 --order=4 --in=photon --out=pion0 --kin=threshold
    python generate.py --n=1 --order=3 --in=pion --out=pion

The first line tests the installation; the others take about 15 seconds, 45 seconds and one minute. Output goes to
`out/<name>/`. Reports of such runs are in `examples/`.

## Requirements

- Mathematica 13 or later, or the free [Wolfram Engine](https://www.wolfram.com/engine/), with `wolframscript`.
- [FeynCalc](https://feyncalc.github.io) 10 or later, installed in that kernel:

      Import["https://raw.githubusercontent.com/FeynCalc/feyncalc/master/install.m"]; InstallFeynCalc[]

  This fetches the current stable release. The code was tested with 10.2.0. If a later release breaks it, download
  the tag `Release-10_2_0` from the [FeynCalc releases](https://github.com/FeynCalc/feyncalc/releases) and copy its
  `FeynCalc` folder to `FileNameJoin[{$UserBaseDirectory, "Applications"}]`.
- Python 3, standard library only. Where there is no `python` command, call `python3 generate.py`.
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
the highest Weinberg order ν that is kept; a term of order ν is O(q^ν). The lowest order is 2A − 1 (3 for two
nucleons); each vertex of L_πN^(2) adds one, each loop and each ρ line two, and a recoil correction is one order
above its diagram.

Without further options a run generates, at each order up to `--order`:

| class | what it is | from order | switch |
|---|---|---|---|
| `tree` | Feynman diagrams with one vertex on every nucleon | 2A − 1 | always |
| `pole` | several vertices on a nucleon, static propagators ±1/ω, every order of the vertices | 2A − 1 | `--no-poles` |
| `delta` | the same with a Δ(1232) between two vertices | 2A − 1 | `--no-delta` |
| `recoil` | 1/m corrections of the energy denominators of the diagrams one order below (not a Feynman rule) | 2A | `--no-recoil` |
| `loop` | one-loop diagrams with leading-order vertices, as integrands | 2A + 1 | `--no-loops` |
| `rho` | ρ(770) exchange in place of a pion line | 2A + 1 | `--rho` (off by default) |

The run prints this list with a sentence on each class, then the number of terms of each class at each order. The
report repeats it as a table, including what is *not* generated at each order (for example the counter terms of
the loops), so the user does not have to remember which contributions a reaction has.

| option | effect |
|---|---|
| `--kin=threshold` | pion probes at rest, ω = m_π |
| `--photon-gauge=coulomb` | default. Real photons with transverse polarisation: ε₀ = 0, ε·k = 0, k² = ω² are used in all output, so the Fortran kernel must be called with transverse ε |
| `--photon-gauge=general` | keeps ε₀ and ε·k. The general form is always stored in `<reaction>-diagrams.m` as `ampG` |
| `--no-poles`, `--no-delta`, `--no-recoil`, `--no-loops`, `--rho` | switch classes off or on (table above) |
| `--recoil-reference=x` | reference energy (1 − x)·T_initial + x·T_final of the recoil corrections; default 1/2 |
| `--no-sets` | do not search for the sets of diagrams that belong together |
| `--drop-reducible` | remove the time orders with an intermediate state of nucleons only (see Nucleon-pole terms) |
| `--topology=chain` | only chains: nucleons joined in a line by pion exchange, the probes at the two ends |
| `--no-fortran` | no Fortran output |
| `--name`, `--outdir` | output folder; the default is `out/n<n>_o<order>_<in>_<out>[_thr][_chain][_nopoles][_nodelta][_rho][_norecoil]` |
| `--verbose` | prints every topology tried, with its timing |
| `--check` | tests the installation and exits |

`make check`, `make test` and `make examples` wrap the common calls.

### Sets of diagrams that belong together

A single diagram is in general not gauge invariant, depends on the parametrisation of the pion field, and, if a
nucleon has several vertices, is one of several orders of these vertices. The run finds the sets from the
amplitudes (`src/Groups.wl`) and prints them, and the report lists them at the beginning of each order:

- *Gauge invariance.* The change of every diagram under ε^μ → k^μ is evaluated in exact arithmetic at random
  momenta and couplings. Diagrams whose changes are linearly dependent are put into one set (the connected
  components of the linear relations, found modulo a large prime); changes in different sets cannot cancel. For
  each set the run says whether its sum is gauge invariant. With two photons one is varied and the other kept
  transverse, and the sets that are invariant for both are the unions. Examples: for γ 2N → π⁰ 2N at threshold,
  order 3, the two sets are the two assignments of the nucleons; for γ 2N → γ 2N, order 3, each photon alone
  splits the nine diagrams into three invariant sets, and only all nine together are invariant for both. A set
  whose sum is not invariant (the pole terms of order 4) is completed by terms that are not Feynman diagrams of
  that order: recoil corrections of the pole terms of the order below, and the diagrams in which the nucleons
  are on their energy shell between two interactions, which are part of the wave functions. The sets of Δ
  diagrams are incomplete because the coupling of a photon to the charge of the Δ, which vanishes for
  transverse photons, is not in the program.
- *Parametrisation of the pion field.* The same with a change of α.
- *Orders of the vertices.* The pole diagrams that are the time orders of one Feynman diagram.

## Output

Everything is in `out/<name>/`. The file names start with the reaction: `pion`, `Compton`, `photoproduction` or
`radiativecapture`.

- `<reaction>-diagrams.pdf` and `.tex`: the report.
  1. *What this document contains*: a table of every class of contribution at each order, where it comes from,
     how many terms it has, where it is listed, and what is not generated.
  2. *Conventions* and kinematics.
  3. One section per order, *Order O(q^ν)*: the sets of diagrams that belong together, then a subsection per class
     (one vertex per nucleon, nucleon-pole terms, Δ terms, ρ exchange), each opened by an explanation of what its
     terms are, with every diagram drawn in TikZ next to its i·M.
  4. *Recoil corrections*: where they come from, the formula, and for each term the intermediate states with
     their energy denominators and kinetic terms, the vertex products and the time orders.
  5. *Boost corrections*: what they are and where they have to be added.
  6. *One-loop diagrams*: each as ∫d⁴ℓ/(2π)⁴ of numerator over propagators, the nucleon-pole part as
     ∫d³ℓ/(2π)³, and what has to be done to use loops with nuclear densities.
  7. *Checks* made in the run.
  Appendix: the constants (with their Fortran names and default values), then the Lagrangians including Δ and ρ,
  then every Feynman rule that occurs.
- `<reaction>-diagrams.txt`: the classes of terms and the amplitudes as plain text.
- `<reaction>-diagrams.m`, `-recoil.m`, `-loops.m`: the terms as Mathematica lists of associations.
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

The terms are numbered as in the report: first the Feynman diagrams, then the recoil corrections. The arrays
`diagorder(ndiag)` and `diagkind(ndiag)` (`tree`, `pole`, `delta`, `rho`, `recoil`) give the order and the class
of each, so a calling program can select what it wants, for example leave out the Δ terms when it uses the c_i
of the theory without Δ. Loop diagrams are not in the module.

`kernel_<name>.f90` has one subroutine per term and is rewritten in every run. `kc_support.f90` is written by
hand and copied into each output folder. It holds the constants, the Pauli matrices, the routines that turn `C`
into a matrix between spin and isospin states (`kc_operator`), and the coupling of two nucleons to total S and T
(`kc_couple2`).

`test_kernel.f90` is also written in every run. Mathematica evaluates each diagram at one random point and writes
the numbers into the test, which compares them with the compiled kernel. It catches errors of the translation to
Fortran (syntax, continuation lines, the indexing of `C`, the order of the arguments). It cannot tell whether a
Feynman rule is wrong, because both numbers come from the same expression. For that see Checks.

## Nucleon-pole terms (1/ω)

Liebig et al. give the diagrams in which every nucleon carries one vertex. A nucleon can also have two vertices
with a nucleon propagator between them. With static nucleons the propagator is ±1/ω for the two time orders, so
in Compton scattering these are the terms with 1/ω: one photon couples to the nucleon through a 1/m vertex
(convection current or magnetic moment) and the nucleon then emits or absorbs the exchanged pion, or the other way
round. They are the O(Q⁴) two-nucleon terms of Beane et al., Nucl. Phys. A 747 (2005) 311
([nucl-th/0403088](https://arxiv.org/abs/nucl-th/0403088)), Eqs. (38) and (39), and the Odelta4 terms of
`Compton.2n` in DensityScattering. They are generated by default (class `pole`; `--no-poles` leaves them out).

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

## What a kernel contains besides the trees

A kernel of the density code has more in it than the tree diagrams with one vertex per nucleon. What else there
is, where it comes from, and what this code does about it:

| contribution | origin | here | checked against |
|---|---|---|---|
| tree diagrams, one vertex per nucleon | Feynman rules, static nucleons | class `tree` | Liebig et al.; Beane et al. O(Q³); Lenkewitz et al. O(q³) |
| 1/ω terms | a nucleon with two vertices, both time orders, static propagator ±i/ω | class `pole` | Beane et al. Eqs. (38), (39); `Compton.2n` |
| "static" 1/m terms of pion production | one vertex of L_πN^(2), pole terms included | classes `tree`, `pole`, order 4 | Lenkewitz et al. a1–a4, b1, up to an overall factor (below) |
| Δ(1232) | a Δ between two vertices of a nucleon, static propagator i/(±ω − Δ) | class `delta` | c₃ = −2c₄ = −h_A²/9Δ; β_M1 of `Compton.1n` |
| ρ(770) exchange | a ρ line in place of a pion line | class `rho`, `--rho` | ρππ vertex on shell; vanishing in the forward direction |
| recoil (retardation) | 1/m expansion of the energy denominators of time-ordered perturbation theory | class `recoil` (`src/Recoil.wl`) | Beane et al. Eq. (36); Lenkewitz et al. a1′, b2′, b3′, b5′, b6′ |
| boost of the one-nucleon amplitude | the probe–nucleon c.m. frame moves in the nucleus; P waves feed the S wave | section of the report; `src/Boost.wl` | Lenkewitz et al., thesis (5.42)–(5.43); Galilean covariance of the generated γN → πN amplitude |
| one-loop diagrams | all graphs with one loop, leading-order vertices | class `loop`, integrands (`src/Loops.wl`) | triple scattering: Liebig et al. Eq. (8), Eqs. (31)–(33); diagram D of `varsub-Pion.2n` |
| loop integrals, counter terms, L_πN^(3), L_ππ^(4), contact terms | | not done | |
| phase space and normalisation of the multipoles | kinematical factors K of each paper | not part of the kernel | |

**Δ(1232) and ρ(770)** (`src/ChiralRules.wl`). Both are in the Lagrangian, and their vertices are derived like
all others: the static Δ of BKM Eq. (3.71) with the πNΔ coupling `gpiND` = h_A/2 and the γNΔ coupling `b1`
(normalised as in `Compton.1n` of DensityScattering), and a vector field ρ with the couplings `grpp`, `grNN`,
`krho`, `Frho`. The Δ terms are generated by default but are a separate class for a reason: in the theory without
Δ its effect is in c₂, c₃, c₄, so the Δ terms must only be added together with c_i from which the Δ contribution
has been removed. The ρ terms are a model for the constants of the higher-order Lagrangians and are off by
default. No coupling of two Δs is included, and no recoil correction of Δ or ρ terms.

**Recoil** (`src/Recoil.wl`). With static nucleons the energy of a pion line follows from the energies of the
probes. With kinetic energies it follows from energy conservation at either end of the line, and between nuclear
wave functions the two values differ. Time-ordered perturbation theory resolves this: `KCtimeOrders` writes a
tree diagram as the sum over the time orders of its vertices, each with its energy denominators (the sum is the
Feynman amplitude, which is tested), and `KCrecoil` expands the denominators to first order in the kinetic
energies. Two choices have to be made and are options. The reference energy: (E_i + E_f)/2 is the default and
what both papers use; other choices differ by terms proportional to E_f − E_i, which belong to the reducible part.
The states that are expanded: a state with one pion in flight between the absorption of the incoming and the
emission of the outgoing probe is a real NNπ state above threshold and is kept static (`KCexpandClosed`).

**Boost** (`src/Boost.wl`). `KCboost` rewrites an amplitude given in the probe–nucleon c.m. frame for a nucleon of
momentum p, to first order in 1/m: momenta, energies and photon polarisation of the c.m. frame in terms of those
of the nucleus. For tree diagrams this is not needed: the one-nucleon diagrams with their pole terms
depend on p through the 1/m vertices, and that dependence is the boost of the leading order (tested for
γN → πN, all charge channels). It is needed for the part of the one-nucleon amplitude that comes from loops and
counter terms, in practice the empirical multipoles.

**Loops** (`src/Loops.wl`). `KCloopGraphs` enumerates the connected graphs with one loop (a tree plus one line,
including two lines between the same vertices and a line that returns to its vertex), `KCloopArrangements` puts
the lines on the nucleons in every time order with the symmetry factor 1/2 where two equivalent lines can be
exchanged, `KCloopFlows` routes the loop momentum, and `KCloopGenerate` evaluates the integrands from the same
Feynman rules. The report writes each as

    i M = S ∫ d⁴ℓ/(2π)⁴  N(ℓ) / [ (q₁² − m_π²) ... (E₁ + i0) ... ]

with the momenta q_j of the pion lines and the energies E of the static nucleon propagators. A diagram in which
two nucleon propagators pinch the ℓ₀ contour is an iteration of the potential and is left out. So are a loop on
an external pion line and an arrangement with a nucleon on its energy shell outside the loop: these are the
renormalisation of the fields and masses, or iterations. The run gives the numbers. `KCloopNucleonPole`
does the energy integral at the pole of a nucleon that has absorbed the probe and not yet emitted it. For two
nucleons that part is a term of the multiple-scattering series and is as large as a tree: the triple-scattering
term 1/(8|q|) of pion–nucleus scattering comes out of the automatic enumeration with its isospin structure.
The integrals are not evaluated. Vertices with more than four lines are skipped (the expansion of the Lagrangian
to five and six fields takes minutes to hours); the run says how many graphs that concerns. The header of the
file records what FeynCalc 10.2 does with heavy-baryon integrals: `FCLoopFindTopologies`,
`FCLoopFindIntegralMappings` and `FCFeynmanParametrize` work with static propagators,
`FCLoopFindTopologyMappings` and `FCLoopIntegralToGraph` do not (the latter does once the static propagator is
replaced by a massive one), and `TID` does not reduce such tensor integrals.

**Loops and densities.** A density limits the momenta of the nucleons that enter and leave the kernel. It does not
limit a momentum that runs around a loop inside the kernel, so the density does not renormalise such a loop: its
divergences have to be removed in the kernel, with dimensional regularisation and the counter terms of the
Lagrangian, before the kernel is folded. After that the loop is a function of the external momenta like a tree, in
closed form or tabulated on a grid of its scalar arguments and interpolated. A nucleon-pole part that converges
(the triple-scattering integral does) is a three-dimensional integral that can be done numerically at every point
of the kernel. Loops of two-nucleon intermediate states are not in the kernel at all: they are the iterations
contained in the wave functions, where the regulator of the nuclear interaction acts. Two cautions: the constants
that absorb the divergences must be fitted with the same scheme, and at higher orders a kernel renormalised
dimensionally and wave functions regularised with a cut-off are not consistent with each other (Epelbaum, Krebs,
Reinert, Front. Phys. 8 (2020) 98).

Labels of the nucleons: every assignment of the vertices to the nucleons is its own diagram, so the "+ (1 ↔ 2)" of
the two-nucleon formulas, and the sum over all permutations for three nucleons, is in the list of diagrams. A
formula of a paper that is written for one assignment is compared with the diagrams of that assignment.

## Coordinate-space kernels

Some density codes work in coordinate space, for example the one for the three-nucleon density of ⁶Li in
DensityScattering. For them

    wolframscript -file run/rspace.wls out/<name> [test=0|quick|medium|full]

reads `out/<name>/<reaction>-diagrams.m` and writes `rspace_<name>.f90` and `test_rspace.f90`. The kernel has to
be generated with `--no-poles --no-recoil`, because the transform exists only for amplitudes that do not depend on
the nucleon momenta. The routine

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
The static Δ(1232) with its πNΔ and γNΔ couplings and a ρ(770) vector field are
added (constants `gpiND`, `b1`, `DeltaM`; `mrho`, `grpp`, `grNN`, `krho`, `Frho`). The report lists the constants
with their values first, then the Lagrangians, in an appendix.

Diagrams (`src/Diagrams.wl`). Tree level, all A nucleons take part, internal lines are pions (or a ρ), pure-meson
vertices come from L_ππ^(2). A nucleon can carry several vertices, in every order, with a static nucleon or Δ
propagator between them. The trees on the nucleons, the meson vertices and the two probes are enumerated through their
Prüfer sequences. The nucleons are labelled, so every assignment of the nucleons to a topology is its own diagram
and there are no symmetry factors.

The other classes: `src/Recoil.wl` (time orders and the expansion of their energy denominators), `src/Loops.wl`
(one-loop graphs and integrands), `src/Groups.wl` (the sets that belong together), `src/Boost.wl`. They are
described under "What a kernel contains besides the trees".

Kinematics. The nucleons are static and absorb no energy. Both probes have energy w and momenta k (in) and kp
(out). Q_i is the momentum transferred to nucleon i, with Σ Q_i = k − kp, so Q_A is eliminated. p_i is the momentum
of nucleon i before the reaction; it enters through the 1/m terms.

Spin and isospin. Products of σ on one nucleon are reduced with σ^jσ^l = δ^jl + iε^jlm σ^m, and the same for τ.
Each σ_i and τ_i then appears at most linearly and can be treated as a commuting vector.

## Checks

These test the physics. `make test` runs the first two, `make beyond` the checks of the other classes of terms;
each script exits with status 1 if a comparison fails. In addition every run of `generate.py` tests the sum of each
order for independence of the pion-field parametrisation and for gauge invariance, each recoil correction for
"sum of the time orders = Feynman amplitude", and the Fortran against Mathematica.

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
| ν = 4 with the pole terms: part of the 32 diagrams that multiplies T, against Eqs. (38), (39) | identical |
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
| ν = 3 + 4, classes `tree` and `pole`, against Odelta4, T′ = T | agree to rounding error, for S′ = S and S′ ≠ S and for A = 2 to 6 in the pair momentum |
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

**Neutral-pion photoproduction on two nucleons at threshold** against Lenkewitz et al., Eur. Phys. J. A 49 (2013)
20, exact (`checks/check_piphoto_static.wls`, `checks/check_recoil.wls`; `make beyond`):

| | result |
|---|---|
| ν = 3: sum of the diagrams against diagrams (a), (b) | identical |
| ν = 4 with pole terms, part with T, pair at rest after the reaction, against a1 + a2 + a3 + a4 + b1 | −1/2 times the printed sum |
| recoil of diagram (a): a1′ | −1/2 times the printed term |
| recoil of diagram (b): b6′ | −1/2 times the printed term |
| b2′, b5′ | the same, with q′·q′ + 2 q′·p₁₂′ in place of the printed q′·q′ + q′·p₁₂′ |
| b3′ | the same, with that replacement and the denominator ω′ω″(ω′+ω″+M)²(ω′+M)² |
| b1′, b4′ | not reproduced |

The factor −1/2 is the same for all order-q⁴ terms, static and recoil, relative to the order-q³ terms. One half
is what results if the σ of the order-q⁴ expressions are spin operators σ/2 as in the order-q³ ones. The sign is
open: the generated sign follows from the same rules that reproduce Compton scattering at this order, and for a1′
from the expansion of one energy denominator. The two replacements in b2′, b3′, b5′ are needed for the printed
expressions to be consistent among themselves (kinetic energies of one frame, the same dimension for every term).
b1′ and b4′ are the two time orders that end with the static NNπ state; the printed expressions have a second
term there, which comes from the Q-box calculation of H. Krebs (PhD thesis, Bonn 2003) and is not in the paper.
There is also a part with (τ₁×τ₂)_z at order 4, as in Compton scattering.

The same kernel against the Fortran of `varsub-PiPhotoThresh.2n` in DensityScattering
(`checks/piphoto2n/run.sh /path/to/DensityScattering`, or `make piphoto2n DS=...`; log in
`checks/piphoto2n/cmp_piphoto2n.log`), at random momenta, D = r·c·iM with one constant c:

| | S′ = S | S′ = 1, S = 0 | S′ = 0, S = 1 |
|---|---|---|---|
| q³ | r = 1 | r = 1 | not proportional |
| a1, b1 | r = −1 | r = −1 | a1: r = 1; b1: not proportional |
| a3, a4 | r = −1 | r = 1 | not proportional |
| a2 | not proportional | r = −1 to 2 % | not proportional |

So the density code has the sign of the paper for the static terms. Three things in it look like errors, none of
them in this repository: the elements between S′ = 0 and S = 1 (`singlesigmaasy` of
`varsub-2n-core/varsub-spinstructures.f` still has the signs that were corrected in `Compton.2n/spinstructures.f`);
the sign of the antisymmetric part of a3 and a4; and a2, where the term ε·(q′×k)(1+κ_v) carries a spin operator
that the paper does not have.

**Recoil in Compton scattering** against Beane et al. Eq. (36) (`checks/check_recoil.wls`): identical for equal
kinetic energies before and after, which the paper assumes, for any reference energy; for unequal ones the
one-pion-exchange diagrams agree for the reference (E_i + E_f)/2 and the diagrams with two or three pions differ
by terms proportional to E_f − E_i.

**Boost** (`checks/check_boost.wls`): the generated tree amplitude of γN → πN to order 1/m for a moving nucleon
equals the amplitude of the c.m. frame at boosted momenta, energies and polarisation, for all isospin
components; the leading order alone does not. `KCboost` of the P-wave amplitude gives the operators of the boost
correction of Lenkewitz et al.

**Loops** (`checks/check_loops.wls`): the one-loop graphs of π 2N → π 2N with two pion lines between the nucleons
are enumerated automatically (34 diagrams, 6 of them iterations); the nucleon poles of those with three
Weinberg–Tomozawa vertices sum to Liebig et al. Eq. (8), both assignments of the nucleons included; the energy
integral by residues reproduces I₀ = 1/(8|q|) + δI₀ of their Eqs. (31)–(33) numerically (δI₀ to 10⁻⁷).

**Δ and ρ** (`checks/check_resonances.wls`): the Δ poles of πN scattering at ω = 0 equal the c₃, c₄ vertex with
c₃ = −2c₄ = −h_A²/9Δ (Machleidt, Entem, Eq. (6.2)); the Δ poles of Compton scattering give
β_M1 = 2α b₁²/(9Δm²), the value of `Compton.1n`, next to the Thomson term −ie²/m; the ρππ vertex on the mass
shell is g_ρππ ε^abc ε·(q_c − q_b); ρ exchange in πN scattering vanishes in the forward direction.

Single vertices were compared by hand: NN3π, NN4π and 4π agree with Liebig App. A Eqs. (44)–(46), including α;
γππ and 4π agree with BKM (A.6), (A.10); the magnetic coupling (1+κ_p) e/2m σ·(q×ε), the convection current and
the 1/m correction of πNN have the standard forms.

## Run times

One Wolfram kernel on a desktop PC:

| process | terms | algebra | Fortran: write, compile, self-test | kernel source |
|---|---|---|---|---|
| π 2N → π 2N at threshold, ν = 3 | 5 | 10 s | 2 s | 0.1 MB |
| π N → π N, ν ≤ 3 | 12 diagrams, 6 recoil, 32 loops | 47 s, of which loops 45 s | 3 s | 0.1 MB |
| π 2N → π 2N at threshold, ν ≤ 5 | 65 diagrams, 21 recoil, 216 loops | 4 minutes, of which loops 2.5 | not measured | |
| γ 2N → π⁰ 2N at threshold, ν ≤ 4 | 36 diagrams, 4 recoil | 28 s | 5 s | 0.3 MB |
| γ 2N → γ 2N, ν ≤ 4 | 65 diagrams, 9 recoil | 127 s, of which sets 40 s | 284 s | 6.7 MB |
| γ 2N → γ 2N, ν ≤ 4, `--no-poles --no-recoil` | 17 | 5 s | 6 s | 0.3 MB |
| π 3N → π 3N at threshold, ν = 5 | 123 | 115 s | not measured | |
| π 3N → π 3N at threshold, ν = 5, `--no-poles` | 27 | 38 s | 886 s | 4.7 MB |
| γ 3N → γ 3N, ν = 5, `--no-poles` | 24 | 25 s | 30 s | 0.8 MB |

For the large kernels most of the time goes into gfortran. This is why each term is its own subroutine: as a
single subroutine a 5 MB kernel took more than 20 minutes and 14 GB of memory to compile. The Fortran time of the
π 3N line was measured before that change. `--no-fortran` skips the Fortran altogether, `--no-sets` the search for
the sets.

## What is missing

- Loops: the integrals. The tensor reduction and loop functions of the heavy-baryon integrals (BKM App. B), the
  three-dimensional integrals of the nucleon-pole parts beyond 1/(8|q|), counter terms; vertices of L_πN^(2) in
  a loop; graphs with a vertex of more than four lines. Loop diagrams are not in the Fortran module.
- Recoil: the second term of the two time orders that end with a real NNπ state (b1′, b4′ above); recoil of Δ and
  ρ terms; the terms that restore the orthonormality of the nuclear states for an energy-dependent kernel. The
  recoil corrections of nucleons with several vertices (kinetic energies in the nucleon propagators) are
  generated but have been compared with no publication.
- Diagrams with time orders in which the nucleons are on their energy shell although no single propagator has
  zero energy (the two nucleons carry +ω and −ω): the static Feynman amplitude is listed, the run names these
  diagrams and gives no recoil correction for them.
- Recoil corrections for one nucleon are generated with the kinematics of the static diagrams (ω′ = ω). Whether
  they agree with the 1/m terms of the covariant one-nucleon amplitude, where ω′ ≠ ω (`checks/check_boost.wls`),
  has not been examined.
- Gauge invariance of the recoil corrections is not analysed; the sets are found for the Feynman diagrams only.
  With both photons of Compton scattering in a general gauge nothing cancels, because the time orders with the
  nucleons on their energy shell between the two photon couplings are left out of the kernel.
- Couplings of two Δs, axial and scalar sources, L_πN^(3) and L_ππ^(4), contact terms between nucleons.
- Pole terms for three nucleons are generated but unchecked; for pion photoproduction they are checked up to the
  overall factor discussed under Checks.

Possible next steps, roughly in order of effort: resolve the factor −1/2 of the order-q⁴ terms of pion
photoproduction with a third source (Krebs' thesis, or Beane et al., Nucl. Phys. A 618 (1997) 381, App. C); the
loop functions for the nucleon-pole parts; the heavy-baryon tensor reduction and the counter terms; take the
vertices from the relativistic rules of the notebook and reduce them to the non-relativistic form automatically.

## Licence

BSD 2-Clause, see `LICENSE`. FeynCalc is a separate package under the GPL; it is loaded, not distributed here.
