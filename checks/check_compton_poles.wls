#!/usr/bin/env wolframscript
(* Check of the two-nucleon Compton kernel against Beane, Malheiro, McGovern, Phillips, van Kolck,
   Nucl. Phys. A 747 (2005) 311, arXiv:nucl-th/0403088 (equation numbers of the arXiv version):
     order 3:  Eqs. (34), (35), the O(Q^3) kernel (without the retardation correction of Eq. (36)),
     order 4:  Eqs. (38), (39), the pole terms: one photon couples through a 1/m vertex (convection current
               e eps.(p + p')/2m, or magnetic moment) to a nucleon that is joined to its pion vertex by a static
               propagator, +1/omega or -1/omega for the two time orders.
   The pole terms need "OneVertexPerNucleon" -> False (generate.py --nucleon-poles) and both time orders.
   Real photons with transverse polarisation, as in generate.py: eps.k = eps'.k' = 0, eps_0 = 0, k^2 = k'^2 = w^2.
   Exact rational arithmetic at random vectors.

   The paper treats the deuteron and so has only the isospin operator T = tau1.tau2 - tau1_z tau2_z.  The same
   pole diagrams also give a term with (tau1 x tau2)_z.  Its formula follows from Eqs. (38), (39): the two time
   orders of the photon vertex A and the pion vertex B on a nucleon add up to (B A_1 - A_2 B)/omega, and with
   A = a Q + i mu sigma.b, Q = (1 + tau_3)/2, mu = (mu_s + mu_v tau_3)/2, B = sigma.c tau^x (x = 1, 2) this is
     [tau^x, tau_3] ( (a_1 + a_2)/4 sigma.c + i mu_v/2 c.b )  +  tau^x ( (a_1 - a_2)/2 sigma.c - mu_s sigma.(c x b) ).
   The first term is the paper's (a_1 + a_2 = eps.(p + p')/m).  The second has a_1 - a_2 = -eps.Q/m, so it follows
   from the first by  eps.Pi sigma.c + i mu_v c.B  ->  -i (eps.Q sigma.c + mu_s sigma.(c x B)),  T -> (tau1 x tau2)_z,
   with the opposite sign when the pole is on nucleon 2.  mu_s = 1 + kappa_s, mu_v = 1 + kappa_v. *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Numeric.wl"}]];

{tgen, diags} = AbsoluteTiming[KCgenerate[2, {"A", "A"}, 4, <||>, True &, "OneVertexPerNucleon" -> False]];
transverse = {eps0In -> 0, eps0Out -> 0,
   CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[k]] -> 0, CartesianPair[CartesianMomentum[k], CartesianMomentum[epsIn]] -> 0,
   CartesianPair[CartesianMomentum[epsOut], CartesianMomentum[kp]] -> 0, CartesianPair[CartesianMomentum[kp], CartesianMomentum[epsOut]] -> 0,
   CartesianPair[CartesianMomentum[k], CartesianMomentum[k]] -> w^2, CartesianPair[CartesianMomentum[kp], CartesianMomentum[kp]] -> w^2};
diags = Select[Map[Append[#, "amp" -> Expand[#["amp"] /. transverse]] &, diags], #["amp"] =!= 0 &];
poleQ[d_] := Max[Length /@ d["blocks"]] > 1;       (* a nucleon with more than one vertex *)
Print[Length[diags], " non-vanishing diagrams (", Round[tgen], " s): order 3: ", Count[diags, d_ /; d["order"] == 3],
  ", order 4 with one vertex per nucleon: ", Count[diags, d_ /; d["order"] == 4 && ! poleQ[d]],
  ", order 4 pole diagrams: ", Count[diags, d_ /; d["order"] == 4 && poleQ[d]]];
sumOf[sel_] := Total[#["amp"] & /@ Select[diags, sel]];

num[x_, vals_] := (ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]}) /.
   Normal[KeySelect[vals, ! ListQ[vals[#]] &]];
(* isospin content  a + b tau1_z + c tau2_z + d tau1.tau2 + f tau1_z tau2_z + g (tau1 x tau2)_z : returns {a, b, c, d, f, g} *)
isoParts[x_, vals_] := Module[{ev, z = {0, 0, 1}, ex = {1, 0, 0}, ey = {0, 1, 0}, o = {0, 0, 0}, a, b, c, d, f, g},
   ev[t1_, t2_] := num[x, Join[vals, <|tau1 -> t1, tau2 -> t2, e3 -> z|>]];
   a = ev[o, o]; b = ev[z, o] - a; c = ev[o, z] - a; d = ev[ex, ex] - a; f = ev[z, z] - a - b - c - d; g = ev[ex, ey] - a;
   {a, b, c, d, f, g}];

(* The kernel K of the paper multiplies T = tau1.tau2 - tau1_z tau2_z; i M = i K.
   Momenta: nucleon i has the momentum p_i before and p_i + Q_i after; q = k - Q1 (one photon on each nucleon),
   q' = -Q1 (no photon on nucleon 1), q'' = Q2 (no photon on nucleon 2), Pi_i = 2 p_i + Q_i. *)
paper[v_] := Module[{e2 = v[e]^2, kk = v[k], kkp = v[kp], ei = v[epsIn], eo = v[epsOut], w = v[w], mpi = v[M], muv = 1 + v[kv],
    mus = 1 + v[ks], Q2, u, pole, poleX},
   Q2 = kk - kkp - v[Q1];
   u[s1_, s2_, Q1_, Q2_] := Module[{q = kk - Q1, qp = -Q1, qpp = Q2, D, Dp, Dpp},
     D = w^2 - mpi^2 - q . q; Dp = qp . qp + mpi^2; Dpp = qpp . qpp + mpi^2;
     (s1 . ei) (s2 . eo)/(2 D) + (ei . eo) (s1 . qp) (s2 . qpp)/(2 Dp Dpp) - (eo . q) (s1 . ei) (s2 . qpp)/(D Dpp) -
      (ei . q) (s1 . qp) (s2 . eo)/(D Dp) + 2 (ei . q) (eo . q) (s1 . qp) (s2 . qpp)/(D Dp Dpp)];
   pole[s1_, s2_, Q1_, Q2_, P1_, P2_] := Module[{q = kk - Q1, qp = -Q1, qpp = Q2, D, Dp, Dpp},
     D = w^2 - mpi^2 - q . q; Dp = qp . qp + mpi^2; Dpp = qpp . qpp + mpi^2;
     -1/(2 Dpp) ((eo . P1) (s1 . ei) (s2 . qpp) + I muv (ei . Cross[eo, kkp]) (s2 . qpp)) +
      1/(2 Dpp) ((ei . P1) (s1 . eo) (s2 . qpp) - I muv (eo . Cross[ei, kk]) (s2 . qpp)) -
      1/(2 D) ((ei . P1) (s1 . q) (s2 . eo) - I muv (q . Cross[ei, kk]) (s2 . eo)) -
      1/(2 D) ((eo . P2) (s1 . ei) (s2 . q) + I muv (q . Cross[eo, kkp]) (s1 . ei)) +
      (ei . q)/(D Dp) ((eo . P2) (s1 . qp) (s2 . q) + I muv (q . Cross[eo, kkp]) (s1 . qp)) +
      (eo . q)/(D Dpp) ((ei . P1) (s1 . q) (s2 . qpp) - I muv (q . Cross[ei, kk]) (s2 . qpp))];
   (* the same terms with the isoscalar charge and magnetic moment: coefficient of (tau1 x tau2)_z *)
   poleX[s1_, s2_, Q1_, Q2_] := Module[{q = kk - Q1, qp = -Q1, qpp = Q2, D, Dp, Dpp},
     D = w^2 - mpi^2 - q . q; Dp = qp . qp + mpi^2; Dpp = qpp . qpp + mpi^2;
     -I (-1/(2 Dpp) ((eo . Q1) (s1 . ei) + mus s1 . Cross[ei, Cross[eo, kkp]]) (s2 . qpp) +
        1/(2 Dpp) ((ei . Q1) (s1 . eo) - mus s1 . Cross[eo, Cross[ei, kk]]) (s2 . qpp) -
        1/(2 D) ((ei . Q1) (s1 . q) - mus s1 . Cross[q, Cross[ei, kk]]) (s2 . eo) +
        1/(2 D) ((eo . Q2) (s2 . q) + mus s2 . Cross[q, Cross[eo, kkp]]) (s1 . ei) -
        (ei . q)/(D Dp) ((eo . Q2) (s2 . q) + mus s2 . Cross[q, Cross[eo, kkp]]) (s1 . qp) +
        (eo . q)/(D Dpp) ((ei . Q1) (s1 . q) - mus s1 . Cross[q, Cross[ei, kk]]) (s2 . qpp))];
   {-e2 v[gA]^2/(2 v[F]^2) (u[v[sigma1], v[sigma2], v[Q1], Q2] + u[v[sigma2], v[sigma1], Q2, v[Q1]]),
    e2 v[gA]^2/(4 v[F]^2 v[mN] w) (pole[v[sigma1], v[sigma2], v[Q1], Q2, 2 v[p1] + v[Q1], 2 v[p2] + Q2] +
       pole[v[sigma2], v[sigma1], Q2, v[Q1], 2 v[p2] + Q2, 2 v[p1] + v[Q1]]),
    e2 v[gA]^2/(4 v[F]^2 v[mN] w) (poleX[v[sigma1], v[sigma2], v[Q1], Q2] - poleX[v[sigma2], v[sigma1], Q2, v[Q1]])}];

(* random point with |k| = |k'| = w and transverse polarisations *)
point[] := Module[{v = KCrandomVals[{sigma1, sigma2, Q1, p1, p2}, {M, F, gA, mN, e, kv, ks, alpha}], kk, kkp, perp},
   perp[x_] := Module[{y = RandomInteger[{-9, 9}, 3]/RandomInteger[{1, 5}, 3]}, y - (y . x) x/(x . x)];
   v[w] = RandomChoice[{5, 13, 17, 25, 29}]/RandomInteger[{1, 4}];
   kk = v[w] {0, 0, 1}; kkp = v[w] RandomChoice[{{3, 0, 4}/5, {5, 0, -12}/13, {-8, 0, 15}/17, {0, 0, 1}, {0, 0, -1}}];
   Join[v, <|k -> kk, kp -> kkp, epsIn -> perp[kk], epsOut -> perp[kkp]|>]];

fmt[x_] := ToString[NumberForm[N[x], {10, 2}]];
ok = True;
test[text_, cond_] := (Print[If[cond, "  ok      ", "  FAILED  "], text]; ok = ok && cond);
s3 = sumOf[#["order"] == 3 &];
s4 = sumOf[#["order"] == 4 &];
s4single = sumOf[#["order"] == 4 && ! poleQ[#] &];
s4pole = sumOf[#["order"] == 4 && poleQ[#] &];
(* crossing: the photons exchanged, (k, eps, w) <-> (-k', eps', -w) *)
cross[v_] := Join[v, <|k -> -v[kp], kp -> -v[k], epsIn -> v[epsOut], epsOut -> v[epsIn], w -> -v[w]|>];
s4half = Total[#["amp"] & /@ Select[diags, #["order"] == 4 && ! KCnucleonCutQ[{#["P"], #["edges"]}, #["blocks"], 2] &]];
SeedRandom[20261204];
res = Table[Module[{v = point[], K3, K4, K4X},
    {K3, K4, K4X} = paper[v];
    <|"K3" -> K3, "K4" -> K4, "K4X" -> K4X, "i3" -> isoParts[s3, v], "i4" -> isoParts[s4, v], "i4single" -> isoParts[s4single, v],
     "i4pole" -> isoParts[s4pole, v], "i4half" -> isoParts[s4half, v],
     "cross3" -> isoParts[s3, v] === isoParts[s3, cross[v]], "cross4" -> isoParts[s4, v] === isoParts[s4, cross[v]],
     "cross4half" -> isoParts[s4half, v] === isoParts[s4half, cross[v]]|>], {4}];
Print["order 3"];
test["sum of the diagrams = i K T, K of Eqs. (34), (35)", AllTrue[res, #["i3"][[4]] === I #["K3"] && #["i3"][[5]] === -I #["K3"] &]];
test["no other isospin operator", AllTrue[res, #["i3"][[{1, 2, 3, 6}]] === {0, 0, 0, 0} &]];
test["crossing symmetric", AllTrue[res, #["cross3"] &]];
Print["order 4"];
test["part with T = tau1.tau2 - tau1_z tau2_z of all diagrams = i K T, K of Eqs. (38), (39)",
  AllTrue[res, #["i4"][[4]] === I #["K4"] && #["i4"][[5]] === -I #["K4"] &]];
test["no term without tau, with tau1_z or with tau2_z alone", AllTrue[res, #["i4"][[1 ;; 3]] === {0, 0, 0} &]];
test["diagrams with one vertex per nucleon contain only (tau1 x tau2)_z", AllTrue[res, #["i4single"][[1 ;; 5]] === {0, 0, 0, 0, 0} &]];
test["with only one time order of each pair (\"DropNucleonStates\") the T part is not that of the paper",
  AllTrue[res, #["i4half"][[4]] =!= I #["K4"] &]];
test["part with (tau1 x tau2)_z of the pole diagrams = formula derived from Eqs. (38), (39) (header of this file)",
  AllTrue[res, #["i4pole"][[6]] === I #["K4X"] &]];
test["crossing symmetric", AllTrue[res, #["cross4"] &]];
test["not crossing symmetric with only one time order of each pair", AllTrue[res, ! #["cross4half"] &]];
Print["  size of the (tau1 x tau2)_z part relative to the T part at the four points: pole diagrams ",
  fmt[Abs[#["i4pole"][[6]]/#["i4"][[4]]]] & /@ res, ", diagrams with one vertex per nucleon (1/m correction of the ",
  "pi-gamma-NN vertex) ", fmt[Abs[#["i4single"][[6]]/#["i4"][[4]]]] & /@ res];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
