#!/usr/bin/env wolframscript
(* Check of src/Boost.wl, and of the 1/m vertices of the generator through Galilean covariance.

   1. Tree amplitude of gamma N -> pi N generated for one nucleon with pole terms, orders 1 and 2 (leading order and
      1/m).  Claim: the amplitude for a nucleon of momentum p is the amplitude in the photon-nucleon c.m. frame at
      the boosted momenta, energies and polarisation,
          M(k, q, p, eps, w) = M(kc, qc, -kc, epsc, wc) + O(1/m^2),      kc, ... the c.m. values of Boost.wl.
      Tested with exact numbers for all isospin components (charged and neutral pions) and the spin-independent
      and spin-dependent parts, photon and pion on their mass shells, Coulomb gauge.  The leading order alone is
      not invariant: the difference is what the 1/m vertices and pole terms supply.
   2. KCboost on the P-wave amplitude of pion photoproduction gives, at the threshold of the nucleus, the operators
      of Lenkewitz et al., Eur. Phys. J. A 49 (2013) 20 (thesis (5.42), (5.43)): pion momentum -(M/m)(p + k) in the
      c.m. frame, p + k the momentum of the nucleon after the reaction. *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Boost.wl"}]];

num[x_, vals_] := (ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]}) /.
   Normal[KeySelect[vals, ! ListQ[vals[#]] &]];
ok = True;
test[text_, cond_] := (Print[If[cond, "  ok      ", "  FAILED  "], text]; ok = ok && cond);
randVec[] := RandomInteger[{-9, 9}, 3]/RandomInteger[{1, 5}];
perp[x_] := Module[{y = randVec[]}, y - (y . x) x/(x . x)];

Print["gamma N -> pi N, tree level, orders 1 and 2"];
diags = KCgenerate[1, {"A", "pi"}, 2, <||>, (True &), "OneVertexPerNucleon" -> False];
close[x_] := Expand[ExpandScalarProduct[Contract[Expand[x CartesianPair[CartesianIndex[aout], CartesianMomentum[epi]]]]]];
amp = close[Total[#["amp"] & /@ diags]] /. eps0In -> 0;
amp1 = close[Total[#["amp"] & /@ Select[diags, #["order"] == 1 &]]] /. eps0In -> 0;
Print["  ", Length[diags], " diagrams, of order ", Tally[#["order"] & /@ diags]];
vars = <|"k" -> k, "q" -> kp, "p" -> p1, "w" -> w, "eps" -> epsIn|>;
point[] := Module[{v = Association[Table[s -> randVec[], {s, {sigma1, tau1, epi, p1}}]]},
   v = Join[v, <|F -> 92, gA -> 5/4, e -> 3/10, kv -> 37/10, ks -> -3/25, alpha -> 1/3, w -> 20, e3 -> {0, 0, 1}|>];      (* epi: isospin direction of the pion *)
   v[k] = v[w] {0, 0, 1}; v[kp] = randVec[]; v[epsIn] = perp[v[k]];
   v[M] = Sqrt[v[w]^2 - v[kp] . v[kp]];                (* pion on its mass shell *)
   v];
(* expansion in x = 1/mN to first order *)
ser[a_, v_] := Normal[Series[num[a, v] /. mN -> 1/x, {x, 0, 1}]];
SeedRandom[11];
res = Table[Module[{v = point[], vs, lhs, rhs, lo},
    vs = KCboostValues[v, vars, x]; vs[p1] = -vs[k];
    (* spin-dependent and spin-independent parts, all isospin components at once (tau1, e3 are random vectors) *)
    lhs = ser[amp, v]; rhs = ser[amp, vs];
    lo = Normal[Series[num[amp1, vs] - num[amp1, v], {x, 0, 1}]];
    <|"all" -> Simplify[lhs - rhs] === 0, "noSpin" -> Simplify[ser[amp, Join[v, <|sigma1 -> {0, 0, 0}|>]] - ser[amp, Join[vs, <|sigma1 -> {0, 0, 0}|>]]] === 0,
     "lo" -> Simplify[lo] =!= 0|>], {4}];
test["M(k, q, p, eps, w) = M(k*, q*, -k*, eps*, w*) to first order in 1/m", AllTrue[res, #["all"] &]];
test["the same for the spin-independent part", AllTrue[res, #["noSpin"] &]];
test["the leading order alone is not invariant", AllTrue[res, #["lo"] &]];


Print["P waves of pion photoproduction at the threshold of the nucleus"];
pw = 2 I KCcp[eps, s] KCcp[q, kh] P1 + 2 I KCcp[eps, q] KCcp[kh, s] P2 + Eps[CartesianMomentum[eps], CartesianMomentum[q], CartesianMomentum[kh]] P3;
bo = KCboost[pw, <|"k" -> k, "q" -> q, "p" -> p, "w" -> w, "wOut" -> wq, "eps" -> eps|>];
SeedRandom[12];
res2 = Table[Module[{v = Association[Table[a -> randVec[], {a, {s, p}}]], pf, expected},
    v = Join[v, <|w -> 7, wq -> 5, mN -> 939, P1 -> 2, P2 -> 3, P3 -> 5, k -> {0, 0, 7}, kh -> {0, 0, 1}, q -> {0, 0, 0}|>];
    v[eps] = perp[v[k]];
    pf = v[p] + v[k];                                                    (* nucleon after the reaction *)
    expected = -(v[wq]/v[mN]) (2 I (v[eps] . v[s]) (pf . v[kh]) v[P1] + 2 I (v[eps] . pf) (v[kh] . v[s]) v[P2] + Det[{v[eps], pf, v[kh]}] v[P3]);
    If[Simplify[num[bo, v] - expected] =!= 0, Print["   KCboost ", num[bo, v], "  expected ", expected]];
    Simplify[num[bo, v] - expected] === 0], {3}];
test["KCboost = -(M/m) [2i (eps.s)(p'.k^) P1 + 2i (eps.p')(k^.s) P2 + eps.(p' x k^) P3], p' = p + k", And @@ res2];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
