#!/usr/bin/env wolframscript
(* Check of src/Loops.wl.

   1. Triple scattering of a pion at threshold on two nucleons (Liebig et al., Eur. Phys. J. A 47 (2011) 69,
      Fig. 2): three Weinberg-Tomozawa vertices, two of them on the same nucleon.  The diagrams come from the
      automatic enumeration of the one-loop graphs (KCloopGraphs, KCloopGenerate), with their symmetry factors and
      the routing of the loop momentum; the residue of the nucleon pole and the integral 1/(8|q|) give Eq. (8),
          i M = -2i (M/2F^2)^3 1/(8|q|) { tau1^b tau2^a + tau1^a tau2^b + (i/2) eps^{abe} (tau1^e + tau2^e) },
      as the sum over all generated diagrams, which contains the two assignments of the nucleons (the
      "+ (1 <-> 2)").  The time order with the two vertices of the nucleon exchanged has no pole of a nucleon that
      has absorbed the probe.  The coefficient -(1/4)(M/2F^2)^3/|q| is the one of diagram D in varsub-Pion.2n of
      DensityScattering.
   2. The loop integral of that diagram, Liebig Eq. (31), I_0 = 1/(8|q|) + delta I_0: the energy integral by
      residues leaves a three-dimensional integral; minus the pole term 1/(8|q|) it is delta I_0 of Eq. (33).
      Numerical.
   3. What FeynCalc does with integrals that have a static propagator (see the header of Loops.wl). *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Loops.wl"}]];

num[x_, vals_] := (ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]}) /.
   Normal[KeySelect[vals, ! ListQ[vals[#]] &]];
ok = True;
test[text_, cond_] := (Print[If[cond, "  ok      ", "  FAILED  "], text]; ok = ok && cond);
randVec[] := RandomInteger[{-9, 9}, 3]/RandomInteger[{1, 5}];

Print["triple scattering, pi 2N -> pi 2N at threshold, from the automatic enumeration"];
kin = <|"w" -> M, "k" -> 0, "kp" -> 0, "elimQ" -> True|>;
(* the graphs with two pion lines between the nucleons and both probes on the same nucleon; KCloopGenerate puts the
   lines on the vertices of each nucleon in every time order and routes the loop momentum (l0, lv) *)
graphs = Select[KCloopGraphs[2], #[[1]] == 0 && MemberQ[#[[2]], {1, 2, "a"}] && Length[Union[First /@ Select[#[[2]], Max[#[[1 ;; 2]]] > 2 &]]] == 1 &];
test["two graphs: both probes on nucleon 1, or on nucleon 2", Length[graphs] == 2];
loops = KCloopGenerate[2, {"pi", "pi"}, kin, "Graphs" -> graphs];
Print["  ", Length[loops], " diagrams, ", Count[loops, _?(#["pinch"] &)], " of them iterations (pinched nucleon poles)"];
loops = Select[loops, ! #["pinch"] &];
(* Weinberg-Tomozawa vertices only (gA -> 0): three vertices, two of them on the same nucleon *)
wt = Select[Map[Append[#, "wt" -> (#["integrand"] /. gA -> 0)] &, loops], #["wt"] =!= 0 &];
poles = Map[#["factor"] KCloopNucleonPole[#["wt"], l0] &, wt];
test["no diagram with poles on both sides", FreeQ[poles, $Failed]];
Print["  ", Length[wt], " diagrams with Weinberg-Tomozawa vertices only, ", Count[poles, x_ /; x =!= 0], " with a nucleon pole (probe absorbed, not yet emitted)"];
(* nucleon pole, then the integral over lv: c / (lv^2 (lv + Q1)^2) with c free of lv.  The two pion propagators
   at the pole are (i/(-lv^2)) (i/(-(lv + Q1)^2)) *)
cs = Map[Together[Simplify[# KCcp[lv, lv] KCcp[lv + Q1, lv + Q1]]] &, DeleteCases[poles, 0]];
test["nucleon pole: numerators independent of the loop momentum", FreeQ[cs, lv]];
gen = Total[cs]/(8 qabs);
SeedRandom[21];
res = Table[Module[{v = Association[Table[s -> randVec[], {s, {tau1, tau2, ea, eb, Q1}}]], g, lit, close},
    v = Join[v, <|F -> 92, M -> 139, qabs -> 7, e3 -> {0, 0, 1}, alpha -> 1/3|>];
    close[x_] := Expand[ExpandScalarProduct[Contract[Expand[x CartesianPair[CartesianIndex[ain], CartesianMomentum[ea]] CartesianPair[CartesianIndex[aout], CartesianMomentum[eb]]]]]];
    g = num[close[gen], v];
    lit = -2 I (v[M]/(2 v[F]^2))^3/(8 v[qabs]) ((v[tau1] . v[eb]) (v[tau2] . v[ea]) + (v[tau1] . v[ea]) (v[tau2] . v[eb]) +
        I/2 Det[{v[ea], v[eb], v[tau1] + v[tau2]}]);
    {Simplify[g - lit] === 0, g/lit}], {3}];
test["sum over all generated diagrams (both assignments of the nucleons) = Liebig et al. Eq. (8)", AllTrue[res, First]];
If[! AllTrue[res, First], Print["   generated / Eq. (8): ", N[res[[All, 2]]]]];

Print["loop integral I_0(M, 0, -q^2) of Liebig Eq. (31)"];
(* (1/i) Int d^4l/(2 pi)^4 1/((l0 - M - i0)(wa^2 - l0^2 - i0)(wb^2 - l0^2 - i0)); closing the contour below gives
   Int d^3l/(2 pi)^3 f, f = (wa + wb - M)/(2 wa wb (wa - M)(wb - M)(wa + wb)); the nucleon pole gives 1/(l^2 (l - q)^2) *)
Module[{m = 1, q = 7/10, wa, wb, f, stat, dnum, dlit},
  wa = Sqrt[m^2 + l^2]; wb = Sqrt[m^2 + l^2 + q^2 - 2 l q c];
  f = (wa + wb - m)/(2 wa wb (wa - m) (wb - m) (wa + wb)); stat = 1/(l^2 (l^2 + q^2 - 2 l q c));
  dnum = NIntegrate[(f - stat) l^2/(4 Pi^2), {l, 0, q, Infinity}, {c, -1, 1}, PrecisionGoal -> 5, MaxRecursion -> 30, Method -> "GlobalAdaptive"];
  dlit = 1/(8 Pi^2 q) NIntegrate[ArcTan[2 m/(Sin[x] q)] - Pi/2, {x, 0, Pi}];
  Print["  delta I_0: residues ", dnum, "   Eq. (33) ", dlit, "   pole term 1/(8|q|) = ", N[1/(8 q)]];
  test["I_0 - 1/(8|q|) = delta I_0 of Eq. (33), M = 1, |q| = 0.7", Abs[dnum/dlit - 1] < 10^-3]];

Print["FeynCalc ", $FeynCalcVersion, " and static propagators"];
Module[{i1, i2, i3, rel, tops, maps, imaps, g1, g2, tid, guard},
  SetAttributes[guard, HoldAll]; guard[x_] := TimeConstrained[Quiet[Check[x, $Failed]], 300, $Failed];
  FCClearScalarProducts[]; SPD[vv, vv] = 1; SPD[qq, vv] = 0;
  i1 = SFAD[{lm, M^2}] SFAD[{{0, vv . lm}, -w}];
  i2 = SFAD[{lm, M^2}] SFAD[{lm - qq, M^2}] SFAD[{{0, vv . lm}, -w}];
  i3 = SFAD[{lm + qq, M^2}] SFAD[{lm, M^2}] SFAD[{{0, vv . lm}, -w}];
  tops = guard[FCLoopFindTopologies[c1 i1 + c2 i2 + c3 i3, {lm}, FCVerbose -> -1]];
  test["FCLoopFindTopologies: 2 topologies for 3 integrals, the two-point integral a subtopology", ListQ[tops] && Length[tops[[2]]] == 2 && ! FreeQ[tops[[1]], GLI[_, {1, 1, 0}]]];
  maps = guard[FCLoopFindTopologyMappings[tops[[2]], FCVerbose -> -1]];
  test["FCLoopFindTopologyMappings: does not map the two onto each other (no momentum shifts for static propagators)", maps === $Failed || (ListQ[maps] && Length[maps[[2]]] == 2)];
  imaps = guard[FCLoopFindIntegralMappings[{i2, i3}, {lm}, FCVerbose -> -1]];
  test["FCLoopFindIntegralMappings: recognises the two integrals as equal (Pak form, v.q = 0)", ListQ[imaps] && Length[imaps[[2]]] == 1];
  g1 = guard[FCLoopIntegralToGraph[i2, {lm}]];
  rel = SFAD[{lm, M^2}] SFAD[{lm - qq, M^2}] SFAD[{lm + pp, mN^2}];
  g2 = guard[FCLoopIntegralToGraph[rel, {lm}]];
  test["FCLoopIntegralToGraph: fails with the static propagator, gives the graph with a massive one", g1 === $Failed && ListQ[g2]];
  If[ListQ[g2], Print["   graph (edges): ", g2[[1]]]];
  tid = guard[TID[FVD[lm, mu] FVD[lm, nu] i1, lm]];
  test["TID: tensor integral with a static propagator is returned unreduced", ! FreeQ[tid, LorentzIndex[mu, D]] && ! FreeQ[tid, Momentum[lm, D]]];
  FCClearScalarProducts[]];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
