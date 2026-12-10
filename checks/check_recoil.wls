#!/usr/bin/env wolframscript
(* Check of src/Recoil.wl: the time-ordered decomposition of the static tree diagrams and the first correction in
   1/m_N of the energy denominators.

   1. Decomposition: for every diagram of order 3 (two nucleons, Compton scattering and pi0 photoproduction at
      threshold) the sum over the time orders is the static Feynman amplitude.
   2. Compton scattering against the retardation correction of Beane, Malheiro, McGovern, Phillips, van Kolck,
      Nucl. Phys. A 747 (2005) 311, Eqs. (35), (36): in the propagator of the pion that carries the energy w,
      w^2 -> w^2 + w (p'.k' - p.k)/m in the gamma-d c.m. frame; in any frame w^2 -> w^2 + w (gain_2 - gain_1) with
      the incoming photon on nucleon 1, gain_n = (p_n'^2 - p_n^2)/2m.  Their derivation assumes equal kinetic
      energies before and after, gain_1 + gain_2 = 0.  Tested: (i) on that shell the correction is Eq. (36) for every
      choice of the reference energy; (ii) off that shell the one-pion-exchange diagrams still give Eq. (36) for the
      reference (E_i + E_f)/2 and only for it.  The diagrams with two or three pions then differ from Eq. (36) by
      terms proportional to gain_1 + gain_2 (printed).
   3. pi0 photoproduction at threshold against Lenkewitz et al., Eur. Phys. J. A 49 (2013) 20, Eqs. (27), (28)
      (thesis (B.33)-(B.39)); time runs upwards in their Fig. 4, A = pion-nucleon vertex of nucleon 1, V = photon-pion
      vertex, B = vertex of nucleon 2 that emits the pi0.  Rule: reference (E_i + E_f)/2, states with one pion in
      flight between absorption and emission (real N N pi states) static (KCexpandClosed).  Frame: pair at rest after
      the reaction, which is the frame in which the printed kinematics is consistent.  Result:
        a1'  (B, A)     as printed
        b6'  (B, V, A)  as printed
        b2'  (A, B, V)  as printed, with q'.q' + q'.p12' replaced by q'.q' + 2 q'.p12' (the combination of the
        b5'  (V, B, A)  static terms a1, b1; with the printed one no frame gives the kinetic energies)
        b3'  (B, A, V)  the same replacement, and the denominator om' om'' (om' + om'' + M)^2 (om' + M)^2 in place of
                        the printed om' om''^3 (om' + om'' + M)^2 (om' + om'')^2, which has two powers of energy
                        more than the other terms
        b1'  (A, V, B)  not reproduced: these two orders end with the static N N pi state, and the printed
        b4'  (V, A, B)  expressions have a second term (thesis and paper differ in b4').  The source is the Q-box
                        calculation of H. Krebs, PhD thesis, Bonn 2003.  What the rule gives is printed.
      All with the factor -1/2 that the order-q^4 expressions of that paper have relative to i M / (4 m^2) of the
      generated diagrams when the order-q^3 expressions have the factor 1 (the same factor as for the static terms,
      checks/piphoto2n). *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Recoil.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Numeric.wl"}]];

prec = 40;
num[x_, vals_] := (ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]}) /.
   Normal[KeySelect[vals, ! ListQ[vals[#]] &]];
(* coefficient of T = tau1.tau2 - tau1_z tau2_z, and the rest *)
isoParts[x_, vals_] := Module[{ev, z = {0, 0, 1}, ex = {1, 0, 0}, ey = {0, 1, 0}, o = {0, 0, 0}, a, b, c, d, f, g},
   ev[t1_, t2_] := num[x, Join[vals, <|tau1 -> t1, tau2 -> t2, e3 -> z|>]];
   a = ev[o, o]; b = ev[z, o] - a; c = ev[o, z] - a; d = ev[ex, ex] - a; f = ev[z, z] - a - b - c - d; g = ev[ex, ey] - a;
   {a, b, c, d, f, g}];
ok = True;
test[text_, cond_] := (Print[If[cond, "  ok      ", "  FAILED  "], text]; ok = ok && cond);
small[x_] := Max[Abs[Flatten[{x}]]] < 10^-25;
closePi0[x_] := Expand[ExpandScalarProduct[Contract[Expand[x CartesianPair[CartesianIndex[aout], CartesianMomentum[e3]]]]] /.
    CartesianPair[CartesianMomentum[e3], CartesianMomentum[e3]] -> 1];
randVec[] := RandomInteger[{-9, 9}, 3]/RandomInteger[{1, 5}];
perp[x_] := Module[{y = randVec[]}, y - (y . x) x/(x . x)];

(* ---------------- Compton scattering, order 3 ---------------- *)
Print["Compton scattering on two nucleons, order 3"];
transverse = {eps0In -> 0, eps0Out -> 0,
   CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[k]] -> 0, CartesianPair[CartesianMomentum[k], CartesianMomentum[epsIn]] -> 0,
   CartesianPair[CartesianMomentum[epsOut], CartesianMomentum[kp]] -> 0, CartesianPair[CartesianMomentum[kp], CartesianMomentum[epsOut]] -> 0,
   CartesianPair[CartesianMomentum[k], CartesianMomentum[k]] -> w^2, CartesianPair[CartesianMomentum[kp], CartesianMomentum[kp]] -> w^2};
cdiags = Select[KCgenerate[2, {"A", "A"}, 3], (#["amp"] /. transverse) =!= 0 &];
ope = Flatten[Position[cdiags, _?(#["P"] == 0 &), {1}, Heads -> False]];        (* one-pion exchange *)
xs = {1/2, 0, 1};
crec = Table[KCrecoil[{d["P"], d["edges"]}, 2, {"A", "A"}, d["parts"], <||>, "Reference" -> x], {x, xs}, {d, cdiags}];
(* onShell: p2 shifted along Q2 until gain_1 + gain_2 = 0 *)
cpoint[onShell_] := Module[{v = Association[Table[s -> randVec[], {s, {sigma1, sigma2, Q1, p1, p2}}]], kk, kkp, Q2, g},
   v = Join[v, <|F -> 92, gA -> 5/4, mN -> 939, e -> 3/10, alpha -> 1/3, M -> 139|>];
   v[w] = RandomChoice[{5, 13, 17, 25, 29}]/RandomInteger[{1, 4}];        (* w < M *)
   kk = v[w] {0, 0, 1}; kkp = v[w] RandomChoice[{{3, 0, 4}/5, {5, 0, -12}/13, {-8, 0, 15}/17}];
   Q2 = kk - kkp - v[Q1];
   If[onShell, g = 2 v[p1] . v[Q1] + v[Q1] . v[Q1] + 2 v[p2] . Q2 + Q2 . Q2; v[p2] = v[p2] - g Q2/(2 Q2 . Q2)];
   Join[v, <|k -> kk, kp -> kkp, epsIn -> perp[kk], epsOut -> perp[kkp]|>]];
(* Beane et al. Eq. (35) with w^2 -> w^2 + dw2 w (gain_2 - gain_1) in D = w^2 - M^2 - q^2: {term (a), all terms} *)
beane[v_, dw2_] := Module[{kk = v[k], kkp = v[kp], ei = v[epsIn], eo = v[epsOut], mpi = v[M], Q2, u, g1, g2, pre, u12, u21},
   Q2 = kk - kkp - v[Q1];
   u[s1_, s2_, Q1_, Q2_, sh_] := Module[{q = kk - Q1, qp = -Q1, qpp = Q2, D, Dp, Dpp},
     D = v[w]^2 + sh - mpi^2 - q . q; Dp = qp . qp + mpi^2; Dpp = qpp . qpp + mpi^2;
     {(s1 . ei) (s2 . eo)/(2 D), (ei . eo) (s1 . qp) (s2 . qpp)/(2 Dp Dpp) - (eo . q) (s1 . ei) (s2 . qpp)/(D Dpp) -
       (ei . q) (s1 . qp) (s2 . eo)/(D Dp) + 2 (ei . q) (eo . q) (s1 . qp) (s2 . qpp)/(D Dp Dpp)}];
   g1 = (2 v[p1] . v[Q1] + v[Q1] . v[Q1])/(2 v[mN]); g2 = (2 v[p2] . Q2 + Q2 . Q2)/(2 v[mN]);
   pre = -v[e]^2 v[gA]^2/(2 v[F]^2);
   u12 = u[v[sigma1], v[sigma2], v[Q1], Q2, dw2 v[w] (g2 - g1)]; u21 = u[v[sigma2], v[sigma1], Q2, v[Q1], dw2 v[w] (g1 - g2)];
   pre {u12[[1]] + u21[[1]], Total[u12] + Total[u21]}];
ceval[v_] := Module[{ev, stat, feyn, rec, lit},
   ev[x_, d_] := isoParts[Expand[x /. transverse] /. N[Normal[Map[num[#, v] &, KComRules[{d["P"], d["edges"]}, 2]]], prec], N[v, prec]][[4]];
   stat = Table[ev[crec[[1, j]]["static"], cdiags[[j]]], {j, Length[cdiags]}];
   feyn = Table[isoParts[cdiags[[j]]["amp"] /. transverse, v][[4]], {j, Length[cdiags]}];
   rec = Table[ev[crec[[x, j]]["recoil"], cdiags[[j]]], {x, 3}, {j, Length[cdiags]}];
   lit = I D[beane[v, eps$], eps$] /. eps$ -> 0;
   <|"static" -> small[stat - feyn], "ope" -> Table[small[(Total[rec[[x, ope]]] - lit[[1]])/lit[[1]]], {x, 3}],
    "all" -> Table[small[(Total[rec[[x]]] - lit[[2]])/lit[[2]]], {x, 3}], "dev" -> N[Table[Total[rec[[x]]]/lit[[2]] - 1, {x, 3}]],
    "size" -> N[Abs[Total[rec[[1]]]/Total[feyn]]]|>];
SeedRandom[5];
con = Table[ceval[cpoint[True]], {2}]; coff = Table[ceval[cpoint[False]], {2}];
test["sum over the time orders = static Feynman amplitude, for each of the " <> ToString[Length[cdiags]] <> " diagrams", AllTrue[Join[con, coff], #["static"] &]];
test["equal kinetic energies before and after: first correction in 1/m = Beane et al. Eq. (36), reference energy (E_i + E_f)/2, E_i, E_f",
  AllTrue[con, And @@ #["all"] &]];
test["unequal: one-pion exchange = Eq. (36) for the reference (E_i + E_f)/2, not for E_i or E_f", AllTrue[coff, #["ope"] === {True, False, False} &]];
Print["  unequal, all diagrams: correction / Eq. (36) - 1 for the references (E_i + E_f)/2, E_i, E_f: ", #["dev"] & /@ coff];
Print["  size of the correction relative to order 3: ", #["size"] & /@ Join[con, coff]];

(* ---------------- pi0 photoproduction at threshold, order 3 ---------------- *)
Print["pi0 photoproduction on two nucleons at threshold, order 3"];
kin = <|"w" -> M, "k" -> k, "kp" -> 0, "elimQ" -> True|>;
cg = {eps0In -> 0, CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[k]] -> 0, CartesianPair[CartesianMomentum[k], CartesianMomentum[epsIn]] -> 0,
   CartesianPair[CartesianMomentum[k], CartesianMomentum[k]] -> M^2};
pdiags = KCgenerate[2, {"A", "pi"}, 3, kin];
(* one assignment of the nucleons, as the expressions of the paper are written (the other one is its "+ (1 <-> 2)"):
   (a) photon on nucleon 1, pi0 from nucleon 2; (b) photon on the pion in flight, pi0 from nucleon 2 *)
nodeOf[d_, n_] := First[DeleteCases[First[Select[d["edges"], MemberQ[#, n] &]], n]];
da = SelectFirst[pdiags, #["P"] == 0 && nodeOf[#, 3] == 1 && nodeOf[#, 4] == 2 &];
db = SelectFirst[pdiags, #["P"] == 1 && nodeOf[#, 4] == 3 && nodeOf[#, 5] == 2 &];
ra = KCrecoil[{da["P"], da["edges"]}, 2, {"A", "pi"}, da["parts"], kin, "Expand" -> KCexpandClosed];
rb = KCrecoil[{db["P"], db["edges"]}, 2, {"A", "pi"}, db["parts"], kin, "Expand" -> KCexpandClosed];
ppoint[] := Module[{v = Association[Table[s -> randVec[], {s, {sigma1, sigma2, Q1, p1}}]], kk},
   v = Join[v, <|F -> 92, gA -> 5/4, mN -> 939, e -> 3/10, alpha -> 1/3|>];
   v[M] = RandomChoice[{5, 13, 17}]/RandomInteger[{1, 4}];
   kk = v[M] {0, 0, 1};
   v = Join[v, <|k -> kk, epsIn -> perp[kk]|>];
   v[p2] = -kk - v[p1];                (* pair at rest after the reaction *)
   v];
(* Lenkewitz et al.: i T / (4 m^2), first assignment; q' = Q2, q'' = -Q1, p12' = p1 + Q1.
   c = 1: X = q'.q' + q'.p12' as printed; c = 2: X = q'.q' + 2 q'.p12' *)
lenk[v_, c_] := Module[{mpi = v[M], g = v[gA], f = v[F], m = v[mN], ee = v[e], ep = v[epsIn], kk = v[k], s1 = v[sigma1], qp, qpp, p, w1, w2, n8, n16, C, X, Y, Z},
   qp = kk - v[Q1]; qpp = -v[Q1]; p = v[p1] + v[Q1];
   w1 = Sqrt[qp . qp + mpi^2]; w2 = Sqrt[qpp . qpp + mpi^2];
   n8 = ee m g/(8 f^3)/(4 m^2); n16 = n8/2;
   C = (s1 . qpp) (ep . (qpp + qp));
   X = qp . qp + c qp . p; Y = 2 (qp + p) . kk - kk . kk; Z = X - Y;
   <|"a1" -> n8 (ep . s1) (w1 - mpi)/(w1 (w1 + mpi)^2) kk . (-2 qp - 2 p + kk),
    "b1" -> n16 C (w1 + mpi)/(w1 w2^3) ((-X + Y)/(w1 - mpi) + X/(w1 - w2 - mpi)),
    "b2" -> n16 C (w1 - mpi)/(w1 w2^3 (w1 + w2 + mpi)^2) (2 w2 Z + (w1 + mpi) (-Y)),
    "b3" -> n16 C (w1 - mpi)/(w1 w2^3 (w1 + w2 + mpi)^2 (w1 + w2)^2) (w2 Y + 2 (w1 + mpi) X),
    "b3den" -> n16 C (w1 - mpi)/(w1 w2 (w1 + w2 + mpi)^2 (w1 + mpi)^2) (w2 Y + 2 (w1 + mpi) X),
    "b4thesis" -> n16 C (w1 - mpi)/(w1 w2^3 (w1 + w2 + mpi)^2 (w1 + w2)^2) (w2 Z - (w1 + mpi) X),
    "b4paper" -> n16 C (w1 + mpi)/(w1 w2^3 (w1 + w2 + mpi)^2 (w1 + w2)^2) (w2 Z - (w1 - mpi) X),
    "b5" -> n16 C (w1 + mpi)/(w1 w2^3 (w1 + w2 - mpi)^2) (2 w2 Z + (w1 - mpi) (-Y)),
    "b6" -> n16 C (w1 - mpi)/(w1 w2^3 (w1 + mpi)^2) (w1 + w2 + mpi) Y,
    (* what the rule gives for the two orders that end with the N N pi state, in the same notation *)
    "b1rule" -> n16 C (w1 + mpi)/(w1 w2^3) Y/(w1 - mpi),
    "b4rule" -> n16 C (w1 + mpi)/(w1 w2 (w1 + w2 - mpi)^2 (w1 - mpi)) (2 X - Y)|>];
SeedRandom[6];
pres = Table[Module[{v = ppoint[], ev, L1, L2, o, fa, fb},
    ev[x_, d_] := isoParts[Expand[closePi0[x] /. cg] /. N[Normal[Map[num[#, v] &, KComRules[{d["P"], d["edges"]}, 2, kin]]], prec], N[v, prec]][[4]];
    L1 = N[lenk[v, 1], prec]; L2 = N[lenk[v, 2], prec];
    o[ord_] := ev[SelectFirst[rb["orders"], #["order"] === (If[# <= 2, {#, 1}, #] & /@ ord) &]["recoil"], db];
    fa = isoParts[closePi0[da["amp"]] /. cg, v][[4]]; fb = isoParts[closePi0[db["amp"]] /. cg, v][[4]];
    <|"static" -> small[{(ev[ra["static"], da] - fa)/fa, (ev[rb["static"], db] - fb)/fb}],
     "a1" -> ev[ra["recoil"], da]/(-L1["a1"]/2), "b6" -> o[{2, 3, 1}]/(-L1["b6"]/2),
     "b2" -> o[{1, 2, 3}]/(-L2["b2"]/2), "b5" -> o[{3, 2, 1}]/(-L2["b5"]/2), "b3" -> o[{2, 1, 3}]/(-L2["b3den"]/2),
     "b2printed" -> o[{1, 2, 3}]/(-L1["b2"]/2), "b5printed" -> o[{3, 2, 1}]/(-L1["b5"]/2), "b3printed" -> o[{2, 1, 3}]/(-L1["b3"]/2),
     "b1rule" -> o[{1, 3, 2}]/(-L2["b1rule"]/2), "b4rule" -> o[{3, 1, 2}]/(-L2["b4rule"]/2),
     "b1printed" -> {o[{1, 3, 2}]/(-L1["b1"]/2), o[{1, 3, 2}]/(-L2["b1"]/2)},
     "b4printed" -> {o[{3, 1, 2}]/(-L1["b4thesis"]/2), o[{3, 1, 2}]/(-L1["b4paper"]/2), o[{3, 1, 2}]/(-L2["b4thesis"]/2), o[{3, 1, 2}]/(-L2["b4paper"]/2)},
     "size" -> N[Abs[(ev[ra["recoil"], da] + ev[rb["recoil"], db])/(fa + fb)]]|>], {3}];
one[key_] := AllTrue[pres, small[#[key] - 1] &];
test["sum over the time orders = static Feynman amplitude, diagrams (a) and (b)", AllTrue[pres, #["static"] &]];
test["a1' = -1/2 of Eq. (27)", one["a1"]];
test["b6' = -1/2 of Eq. (28)", one["b6"]];
test["b2', b5' = -1/2 of Eq. (28) with q'.q' + 2 q'.p12'", one["b2"] && one["b5"]];
test["b3' = -1/2 of Eq. (28) with q'.q' + 2 q'.p12' and the denominator om' om'' (om' + om'' + M)^2 (om' + M)^2", one["b3"]];
test["orders (A, V, B) and (V, A, B): the closed forms b1rule, b4rule of this script", one["b1rule"] && one["b4rule"]];
Print["  not reproduced, ratio of the generated term to -1/2 of the printed one at the three points:"];
Print["    b2', b3', b5' as printed:            ", N[{#["b2printed"], #["b3printed"], #["b5printed"]}] & /@ pres];
Print["    b1' (printed X, X with 2 q'.p12'):   ", N[#["b1printed"]] & /@ pres];
Print["    b4' (thesis, paper; same with 2 q'.p12'): ", N[#["b4printed"]] & /@ pres];
Print["  size of the correction relative to order 3: ", #["size"] & /@ pres];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
