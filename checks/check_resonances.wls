#!/usr/bin/env wolframscript
(* Check of the Delta(1232) and rho(770) parts of src/ChiralRules.wl and of their use in src/Diagrams.wl.

   1. pi N -> pi N with a Delta between the two vertices (two time orders).  For static pions (w = 0) the sum equals
      the vertex of c3 and c4 of L_piN^(2) with c3 = -2 c4 = -h_A^2/(9 Delta), h_A = 2 gpiND (Machleidt, Entem,
      Phys. Rep. 503 (2011) 1, Eq. (6.2)): spin and isospin transition operators, propagator and normalisation.
   2. Compton scattering on a proton.  The vertex with two photons of L_piN^(2) gives the Thomson amplitude
      i M = -i e^2/m eps.eps'*.  The Delta poles with the coupling b1 give, for w -> 0, the spin-independent
      amplitude 4 pi beta_M1 (eps'* x k').(eps x k) with beta_M1 = 2 alpha_em b1^2/(9 Delta m^2), the value of
      Compton.1n of DensityScattering: relative to Thomson the coefficient is -2 b1^2/(9 Delta m).
   3. The rho pi pi vertex of L_rhopipi on the mass shell is grpp eps^abc eps.(q_c - q_b) (the coupling of
      grpp eps^abc rho^a_mu pi^b d^mu pi^c), independent of F and mrho.
   4. rho exchange in pi N -> pi N: non-zero, and zero in the forward direction (it is proportional to the momentum
      transfer t; Bernard, Kaiser, Meissner, Int. J. Mod. Phys. E 4 (1995) 193, Sec. 3.4). *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Numeric.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Export.wl"}]];
ok = True;
test[text_, cond_] := (Print[If[TrueQ[cond], "  ok      ", "  FAILED  "], text]; ok = ok && TrueQ[cond]);
g = <|"w" -> w, "k" -> k, "kp" -> kp, "elimQ" -> True|>;
SeedRandom[5];
vals = KCrandomVals[{p1, k, kp, sigma1, tau1, ein, eout, epsIn, epsOut}, {M, F, gA, mN, e, kv, ks, w, gpiND, b1, DeltaM, grpp, grNN, krho, mrho, Frho}];
vals[e3] = {0, 0, 1}; vals[alpha2] = 0; vals[alpha] = 1/7; vals[eps0In] = 0; vals[eps0Out] = 0;

Print["Delta in pi N -> pi N"];
d = KCgenerate[1, {"pi", "pi"}, 2, g, True &, "OneVertexPerNucleon" -> False, "Delta" -> True];
Print["  diagrams {kind, order}: ", Tally[{#["kind"], #["order"]} & /@ d]];
test["two Delta diagrams (the two time orders), of order 1", Count[d, _?(#["kind"] === "delta" && #["order"] == 1 &)] == 2];
dD = Total[#["amp"] & /@ Select[d, #["kind"] === "delta" &]] /. w -> 0;
dC = Total[#["amp"] & /@ Select[d, #["kind"] === "tree" && #["order"] == 2 &]];
dC = Expand[dC /. w -> 0] /. {c1 -> 0, c2 -> 0} /. mN -> Infinity /. {c3 -> -4 gpiND^2/(9 DeltaM), c4 -> 2 gpiND^2/(9 DeltaM)};
test["Delta poles at w = 0 = the c3, c4 vertex with c3 = -2 c4 = -h_A^2/(9 Delta), h_A = 2 gpiND", KCnum[dD - dC, vals] === 0 && KCnum[dD, vals] =!= 0];

Print["Delta in Compton scattering on a proton"];
d2 = KCgenerate[1, {"A", "A"}, 3, g, True &, "OneVertexPerNucleon" -> False, "Delta" -> True];
Print["  diagrams {kind, order}: ", Tally[{#["kind"], #["order"]} & /@ d2]];
v2 = vals; v2[sigma1] = {0, 0, 0}; v2[tau1] = {0, 0, 1};
th = KCnum[Total[#["amp"] & /@ Select[d2, #["kind"] === "tree" && #["order"] == 2 &]], v2];
dl = KCnum[Total[#["amp"] & /@ Select[d2, #["kind"] === "delta" &]] /. w -> 0, v2];
With[{ee = v2[epsIn] . v2[epsOut], bb = Cross[v2[epsOut], v2[kp]] . Cross[v2[epsIn], v2[k]]},
 test["Thomson term: i M = -i e^2/m eps.eps'*", Simplify[th/ee + I v2[e]^2/v2[mN]] === 0];
 If[Simplify[th/ee + I v2[e]^2/v2[mN]] =!= 0, Print["   generated ", th/ee, "   expected ", -I v2[e]^2/v2[mN]]];
 test["Delta poles at w -> 0: beta_M1 = 2 alpha_em b1^2/(9 Delta m^2)", (dl/bb)/(th/ee) === -2 v2[b1]^2/(9 v2[DeltaM] v2[mN])];
 If[(dl/bb)/(th/ee) =!= -2 v2[b1]^2/(9 v2[DeltaM] v2[mN]), Print["   generated / expected: ", (dl/bb)/(th/ee)/(-2 v2[b1]^2/(9 v2[DeltaM] v2[mN]))]]];

Print["rho pi pi vertex"];
vr = VertexPi[{"rho", "pi", "pi"}];
on = Expand[vr /. Momentum[q1] -> -Momentum[q2] - Momentum[q3] // ExpandScalarProduct] /. {Pair[Momentum[q2], Momentum[q2]] -> M^2, Pair[Momentum[q3], Momentum[q3]] -> M^2};
on = Expand[on /. Pair[Momentum[q2], Momentum[q3]] -> mrho^2/2 - M^2 /. Pair[Momentum[pol1], Momentum[q2]] -> -Pair[Momentum[pol1], Momentum[q3]]];
Print["  on the mass shell, eps.q_rho = 0: ", Simplify[on]];
rat = Simplify[on/(grpp Eps[CartesianIndex[b1], CartesianIndex[b2], CartesianIndex[b3]] Pair[Momentum[pol1], Momentum[q3]])];
test["= +-2 grpp eps^{b1 b2 b3} eps.q_3 = grpp eps^abc eps.(q_c - q_b), free of F and mrho", MemberQ[{2, -2}, rat]];

Print["rho exchange in pi N -> pi N"];
d4 = KCgenerate[1, {"pi", "pi"}, 3, g, True &, "Rho" -> True, "MaxNLO" -> 0];
Print["  diagrams {kind, order}: ", Tally[{#["kind"], #["order"]} & /@ d4]];
ar = Total[#["amp"] & /@ Select[d4, #["kind"] === "rho" &]];
test["one diagram with a rho line, of order 3 (two orders above the leading one)", Count[d4, _?(#["kind"] === "rho" && #["order"] == 3 &)] == 1];
test["non-zero in general, zero in the forward direction", KCnum[ar, vals] =!= 0 && Simplify[KCnum[ar, Join[vals, <|kp -> vals[k]|>]]] === 0];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
