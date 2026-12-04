#!/usr/bin/env wolframscript
(* Check of the generated pi-nucleus threshold amplitudes against Liebig et al., EPJA 47 (2011) 69,
   arXiv:1003.3826: Eqs. (6), (7) [2N], (12) + App. B Eqs. (54)-(60) [3N], (14) [4N chain], and independence of
   the pion-field parametrization alpha. *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Numeric.wl"}]];

thr = <|"w" -> M, "k" -> 0, "kp" -> 0, "elimQ" -> True|>;
cp[a_, b_] := ExpandScalarProduct[CartesianPair[CartesianMomentum[a], CartesianMomentum[b]]];
ti[i_, a_] := CartesianPair[CartesianIndex[a], CartesianMomentum[Symbol["tau" <> ToString[i]]]];
tt[i_, j_] := cp[Symbol["tau" <> ToString[i]], Symbol["tau" <> ToString[j]]];
sq[i_, q_] := cp[Symbol["sigma" <> ToString[i]], q];
dab = CartesianPair[CartesianIndex[ain], CartesianIndex[aout]];
eps3[x_, y_, z_] := Eps[x, y, z];
ci = CartesianIndex; cm = CartesianMomentum;
a = ain; b = aout;

ok = True;   (* the script exits with status 1 if a comparison does not come out as expected *)
compare[name_, ours_, paper_, vecs_, nsample_ : 4, expect_ : True] := Module[{d, vals, r, same},
   r = Table[
     vals = KCrandomVals[vecs, {M, F, gA, alpha}];
     d = KCnum[ours - paper, vals]; {d, KCnum[ours, vals]}, {nsample}];
   same = Max[Abs[r[[All, 1]]]] == 0;
   Print[name, ":  max |ours - paper| = ", N[Max[Abs[r[[All, 1]]]]], "   (typical |ours| = ", N[Max[Abs[r[[All, 2]]]]], ")",
    If[same === expect, "", "   UNEXPECTED"]];
   ok = ok && same === expect;
   same];

alphaIndep[name_, ours_, vecs_] := Module[{vals, d},
   d = Table[vals = KCrandomVals[vecs, {M, F, gA}];
     KCnum[(ours /. alpha -> 0) - (ours /. alpha -> 7/3), vals], {3}];
   Print[name, ":  alpha dependence of the sum = ", N[Max[Abs[d]]]];
   ok = ok && Max[Abs[d]] == 0];

allvec[A_] := Join[Table[Symbol["Q" <> ToString[i]], {i, A}], Table[Symbol["sigma" <> ToString[i]], {i, A}],
   Table[Symbol["tau" <> ToString[i]], {i, A}], {ein, eout}];

(* ---------------- meson vertices with an odd number of pions ---------------- *)
(* VertexPi returns 0 for them without expanding the Lagrangian; here the expansion is done *)
odd = Table[Expand[I KCcoef[LpipiLO[legs], legs]], {legs, {{"pi"}, {"A", "pi"}, {"A", "A", "pi"}, {"pi", "pi", "pi"}, {"A", "pi", "pi", "pi"},
     {"A", "A", "pi", "pi", "pi"}}}];
Print["meson vertices with 1 or 3 pions and 0, 1, 2 photons from the expansion of L_pipi^(2): ", If[odd === {0, 0, 0, 0, 0, 0}, "all zero", odd]];
ok = ok && odd === {0, 0, 0, 0, 0, 0};

(* ---------------- two nucleons ---------------- *)
{t2, d2} = AbsoluteTiming[KCgenerate[2, {"pi", "pi"}, 3, thr]];
Print["2N: ", Length[d2], " non-vanishing diagrams at threshold (", Round[t2], " s)"];
sum2 = Total[#["amp"] & /@ d2];
q = Q1;
eq6 = I M^2/(4 F^4 cp[q, q]) (2 dab tt[1, 2] - ti[1, b] ti[2, a] - ti[1, a] ti[2, b]);
eq7 = -I gA^2 M^2/(4 F^4) sq[1, q] sq[2, q]/(cp[q, q] + M^2)^2 (dab tt[1, 2] - (ti[1, a] ti[2, b] + ti[1, b] ti[2, a]));
compare["2N  sum of diagrams vs Eq.(6)+Eq.(7)", sum2, eq6 + eq7, allvec[2]];
coul2 = Total[Select[#["amp"] & /@ d2, FreeQ[#, gA] &]];
compare["2N  diagrams without gA vs Eq.(6)", coul2, eq6, allvec[2]];
alphaIndep["2N", sum2, allvec[2]];

(* ---------------- three nucleons ---------------- *)
{t3, d3} = AbsoluteTiming[KCgenerate[3, {"pi", "pi"}, 5, thr]];  (* one vertex per nucleon (default) *)
Print["3N: ", Length[d3], " non-vanishing diagrams at threshold (", Round[t3], " s)"];
sum3 = Total[#["amp"] & /@ d3];
alphaIndep["3N", sum3, allvec[3]];

(* paper, roles (1,2,3) with nucleon 2 the special one; s2 = orientation of q2 relative to Q2 *)
paper3[s2_] := Module[{q1 = Q1, q3 = Q3, q2 = s2 Q2, dd = ci[dS], f = ci[fS], e = ci[eS], m = M, x},
   x = (m/(2 F^2))^3/(cp[q1, q1] cp[q3, q3]) Eps[ci[a], ci[b], e] (tt[1, 2] ti[3, eS] + tt[2, 3] ti[1, eS]);
   x += -gA^2 m/(32 F^6)/((cp[q1, q1] + m^2) (cp[q3, q3] + m^2)) sq[1, q1] sq[3, q3] *
     (Eps[ci[a], dd, f] (ti[1, b] ti[3, dS] + ti[1, dS] ti[3, b]) + Eps[dd, ci[b], f] (ti[1, a] ti[3, dS] + ti[1, dS] ti[3, a]) +
       2 Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   x += gA^2 m/(8 F^6)/(cp[q2, q2] (cp[q1, q1] + m^2) (cp[q3, q3] + m^2)) sq[1, q1] sq[3, q3] *
     (Eps[dd, ci[b], f] (cp[q1, q1] ti[1, a] ti[3, dS] + cp[q3, q3] ti[1, dS] ti[3, a]) + (cp[q2, q2] + m^2) Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   x += gA^2 m/(8 F^6)/(cp[q2, q2] (cp[q1, q1] + m^2) (cp[q3, q3] + m^2)) sq[1, q1] sq[3, q3] *
     (Eps[ci[a], dd, f] (cp[q1, q1] ti[1, b] ti[3, dS] + cp[q3, q3] ti[1, dS] ti[3, b]) + (cp[q2, q2] + m^2) Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   x += gA^2 m/(16 F^6)/(cp[q2, q2] (cp[q1, q1] + m^2)) sq[1, q1] *
     (Eps[dd, ci[b], f] (sq[3, q1] ti[1, a] ti[3, dS] - sq[3, q3] ti[1, dS] ti[3, a]) + sq[3, q2] Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   x += gA^2 m/(16 F^6)/(cp[q2, q2] (cp[q1, q1] + m^2)) sq[1, q1] *
     (Eps[ci[a], dd, f] (sq[3, q1] ti[1, b] ti[3, dS] - sq[3, q3] ti[1, dS] ti[3, b]) + sq[3, q2] Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   x += gA^2 m/(16 F^6)/(cp[q2, q2] (cp[q3, q3] + m^2)) sq[3, q3] *
     (Eps[dd, ci[b], f] (-sq[1, q1] ti[1, a] ti[3, dS] + sq[1, q3] ti[1, dS] ti[3, a]) + sq[1, q2] Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   x += gA^2 m/(16 F^6)/(cp[q2, q2] (cp[q3, q3] + m^2)) sq[3, q3] *
     (Eps[ci[a], dd, f] (-sq[1, q1] ti[1, b] ti[3, dS] + sq[1, q3] ti[1, dS] ti[3, b]) + sq[1, q2] Eps[ci[a], ci[b], f] tt[1, 3]) ti[2, fS];
   Contract[Expand[x]]];
(* relabel roles: special nucleon m, outer i, j *)
relabel[x_, {i_, m_, j_}] := x /. {tau1 -> tauX[i], tau2 -> tauX[m], tau3 -> tauX[j], sigma1 -> sigX[i], sigma2 -> sigX[m],
       sigma3 -> sigX[j], Q1 -> QX[i], Q2 -> QX[m], Q3 -> QX[j]} /. {tauX[n_] :> Symbol["tau" <> ToString[n]],
     sigX[n_] :> Symbol["sigma" <> ToString[n]], QX[n_] :> Symbol["Q" <> ToString[n]]};
elim3 = Q3 -> -Q1 - Q2;
Do[
  full = Total[relabel[paper3[s2], #] & /@ {{2, 1, 3}, {1, 2, 3}, {1, 3, 2}}];
  full = ExpandScalarProduct[full /. CartesianMomentum[x_] :> CartesianMomentum[Expand[x /. elim3]]];
  (* the paper does not say which way q2 points; the sum agrees for q2 into the nucleon (s2 = 1) and must not for s2 = -1 *)
  compare["3N  sum of diagrams vs Sum over special nucleon of [Eq.(12) + Eqs.(54)-(60)], q2 = " <> ToString[s2] <> " Q2" <>
    If[s2 == -1, " (must differ)", ""], sum3, full, allvec[3], 4, s2 == 1],
  {s2, {1, -1}}];
coul3 = Total[Select[#["amp"] & /@ d3, FreeQ[#, gA] &]];
eq12all = Total[relabel[(M/(2 F^2))^3/(cp[Q1, Q1] cp[Q3, Q3]) Eps[ci[a], ci[b], ci[eS]] (tt[1, 2] ti[3, eS] + tt[2, 3] ti[1, eS]), #] & /@
    {{2, 1, 3}, {1, 2, 3}, {1, 3, 2}}];
eq12all = ExpandScalarProduct[Contract[eq12all] /. CartesianMomentum[x_] :> CartesianMomentum[Expand[x /. elim3]]];
compare["3N  diagrams without gA vs Eq.(12) summed over the middle nucleon", coul3, eq12all, allvec[3]];

(* ---------------- four nucleons: chain 1-2-3-4, Eq. (14) ---------------- *)
chainQ[t_] := t[[1]] == 0 && Sort[DeleteCases[t[[2]], {_, 5} | {_, 6}]] == {{1, 2}, {2, 3}, {3, 4}} &&
   (MemberQ[t[[2]], {1, 5}] && MemberQ[t[[2]], {4, 6}] || MemberQ[t[[2]], {4, 5}] && MemberQ[t[[2]], {1, 6}]);
{t4, d4} = AbsoluteTiming[KCgenerate[4, {"pi", "pi"}, 7, Append[thr, "elimQ" -> False], chainQ]];
Print["4N: ", Length[d4], " chain diagrams (", Round[t4], " s)"];
sum4 = Total[#["amp"] & /@ d4];
(* chain: q1 between 1-2 (= -Q1), q2 between 2-3, q3 between 3-4 (= Q4) *)
q1v = Q1; q2v = Q1 + Q2; q3v = Q4;
eq14 = I (M/(2 F^2))^4/(cp[q1v, q1v] cp[q2v, q2v] cp[q3v, q3v]) (2 dab tt[1, 2] tt[3, 4] + tt[1, 4] (ti[2, a] ti[3, b] + ti[2, b] ti[3, a]) -
     tt[3, 4] (ti[1, a] ti[2, b] + ti[1, b] ti[2, a]) - tt[1, 2] (ti[3, a] ti[4, b] + ti[3, b] ti[4, a]));
(* threshold: Q4 = -(Q1+Q2+Q3) *)
elim4 = Q4 -> -Q1 - Q2 - Q3;
sum4 = ExpandScalarProduct[sum4 /. CartesianMomentum[x_] :> CartesianMomentum[Expand[x /. elim4]]];
eq14 = ExpandScalarProduct[eq14 /. CartesianMomentum[x_] :> CartesianMomentum[Expand[x /. elim4]]];
compare["4N  chain diagrams vs Eq.(14)", sum4, eq14, allvec[4]];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
