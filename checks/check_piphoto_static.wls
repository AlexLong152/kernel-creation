#!/usr/bin/env wolframscript
(* Neutral-pion photoproduction on two nucleons at threshold against Lenkewitz et al., Eur. Phys. J. A 49 (2013) 20
   (thesis: M. Lenkewitz, Bonn 2013, Eqs. (5.46), (5.49), (B.28)-(B.32)), in exact arithmetic at random vectors.

   Order 3: the sum of the generated diagrams is the sum of their diagrams (a) and (b), with i M = i T / (4 m^2).
   Order 4 with pole terms ("OneVertexPerNucleon" -> False, the default of generate.py): the part that multiplies
   T = tau1.tau2 - tau1^z tau2^z has the form of their "static" corrections a1 ... a4, b1 in the frame in which the
   pair is at rest after the reaction (the formulas contain the relative momentum p12' only).  It is -1/2 times
   the sum of the printed expressions in the same normalisation.  The factor is the same for every term, and for
   the recoil corrections (check_recoil.wls); 1/2 is what one gets if the sigma of the order-q^4 expressions are
   spin operators s = sigma/2 as in the order-q^3 ones.  The sign is not explained.  The kernel of
   DensityScattering (varsub-PiPhotoThresh.2n) has the printed sign (checks/piphoto2n).

   Notation of the paper: q' = p12 - p12' + k/2 is the momentum that the nucleon without the photon receives, here
   Q2 for the first assignment of the nucleons; q'' = q' - k = -Q1.  Both assignments are summed on both sides. *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "..", "src", "Diagrams.wl"}]];
Get[FileNameJoin[{dir, "..", "src", "Numeric.wl"}]];
num[x_, vals_] := (ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]}) /.
   Normal[KeySelect[vals, ! ListQ[vals[#]] &]];
(* isospin parts {1, tau1z, tau2z, T, tau1z tau2z, (tau1 x tau2)z} *)
isoParts[x_, vals_] := Module[{ev, z = {0, 0, 1}, ex = {1, 0, 0}, ey = {0, 1, 0}, o = {0, 0, 0}, a, b, c, d, f, g},
   ev[t1_, t2_] := num[x, Join[vals, <|tau1 -> t1, tau2 -> t2, e3 -> z|>]];
   a = ev[o, o]; b = ev[z, o] - a; c = ev[o, z] - a; d = ev[ex, ex] - a; f = ev[z, z] - a - b - c - d; g = ev[ex, ey] - a;
   {a, b, c, d, f + d, g}];
ok = True;
test[text_, cond_] := (Print[If[cond, "  ok      ", "  FAILED  "], text]; ok = ok && cond);
closePi0[x_] := Expand[ExpandScalarProduct[Contract[Expand[x CartesianPair[CartesianIndex[aout], CartesianMomentum[e3]]]]] /.
    CartesianPair[CartesianMomentum[e3], CartesianMomentum[e3]] -> 1];

kin = <|"w" -> M, "k" -> k, "kp" -> 0, "elimQ" -> True|>;
cg = {eps0In -> 0, CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[k]] -> 0, CartesianPair[CartesianMomentum[k], CartesianMomentum[epsIn]] -> 0,
   CartesianPair[CartesianMomentum[k], CartesianMomentum[k]] -> M^2};
diags = KCgenerate[2, {"A", "pi"}, 4, kin, (True &), "OneVertexPerNucleon" -> False];
Print[Length[diags], " diagrams, of order ", Tally[#["order"] & /@ diags]];
s3 = closePi0[Total[#["amp"] & /@ Select[diags, #["order"] == 3 &]]] /. cg;
s4 = closePi0[Total[#["amp"] & /@ Select[diags, #["order"] == 4 &]]] /. cg;

(* one assignment (photon side = "1"): {order 3, a1, a2, a3, a4, b1}, i T / (4 m^2) *)
lenk[v_, s1_, s2_, qp_, qpp_, ppr_] := Module[{mpi = v[M], g = v[gA], f = v[F], m = v[mN], ee = v[e], ep = v[epsIn], kk = v[k], kV = v[kv], N0},
   N0 = ee m g/f^3/(4 m^2);
   {-(mpi ee g/(4 f^3)) (ep . s1)/(qp . qp) + (mpi ee g/(4 f^3)) (s1 . qpp) (ep . (qp + qpp))/((qpp . qpp + mpi^2) (qp . qp)),
    (1 - 2 g^2) N0/2 (ep . s1)/(qp . qp) (qp . qp + 2 qp . ppr),
    N0 ((ep . (qp + 2 ppr - kk)) (s1 . qp) + I (1 + kV) ep . Cross[qp, kk])/(qp . qp),
    N0 ((ep . (qp + 2 ppr - kk)) + I (1 + kV) ep . Cross[s1, kk]) (s2 . qp)/(qp . qp + mpi^2),
    g^2 N0 (-(ep . (qp + 2 ppr - kk)) + I ep . Cross[s1, qp - kk]) (s2 . qp)/(qp . qp + mpi^2),
    -(1 - 2 g^2) N0/2 (s1 . qpp) (ep . (qpp + qp))/((qpp . qpp + mpi^2) (qp . qp)) (qp . qp + 2 qp . ppr)}];
lenkBoth[v_] := Module[{Q1 = v[Q1], Q2, pr},
   Q2 = v[k] - Q1; pr = (v[p1] + Q1 - v[p2] - Q2)/2;
   lenk[v, v[sigma1], v[sigma2], Q2, -Q1, pr] + lenk[v, v[sigma2], v[sigma1], Q1, -Q2, -pr]];
point[atRest_] := Module[{v = KCrandomVals[{sigma1, sigma2, Q1, p1, p2}, {F, gA, mN, e, kv, ks, alpha, c1, c2, c3, c4}], kk, perp},
   perp[x_] := Module[{y = RandomInteger[{-9, 9}, 3]/RandomInteger[{1, 5}, 3]}, y - (y . x) x/(x . x)];
   v[M] = RandomChoice[{5, 13, 17}]/RandomInteger[{1, 4}];
   kk = v[M] {0, 0, 1};
   v = Join[v, <|k -> kk, epsIn -> perp[kk]|>];
   If[atRest, v[p2] = -kk - v[p1]];
   v];
SeedRandom[7];
res = Table[Module[{v = point[True], i3, i4, L},
    i3 = isoParts[s3, v]; i4 = isoParts[s4, v]; L = lenkBoth[v];
    <|"lo" -> Simplify[i3[[4]] - L[[1]]] === 0, "loOnlyT" -> (Simplify[Delete[i3, 4]] === {0, 0, 0, 0, 0}),
     "static" -> Simplify[i4[[4]] + Total[Rest[L]]/2] === 0, "ratio" -> i4[[4]]/Total[Rest[L]],
     "other" -> N[Abs[Delete[i4, 4]]/Abs[i4[[4]]], 3]|>], {3}];
test["order 3: sum of the diagrams = (5.46) + (5.49), and nothing but T occurs", AllTrue[res, #["lo"] && #["loOnlyT"] &]];
test["order 4, pair at rest after the reaction: part with T = -1/2 (a1 + a2 + a3 + a4 + b1)", AllTrue[res, #["static"] &]];
Print["  generated / printed at the three points: ", #["ratio"] & /@ res];
Print["  order 4, parts {1, tau1z, tau2z, tau1z tau2z, (tau1 x tau2)z} relative to the part with T: ", #["other"] & /@ res];
SeedRandom[8];
moving = Table[Module[{v = point[False], i4, L}, i4 = isoParts[s4, v]; L = lenkBoth[v]; N[i4[[4]]/Total[Rest[L]], 6]], {3}];
test["order 4, pair not at rest: differs (the generated kernel depends on both nucleon momenta)", AllTrue[moving, Abs[# + 1/2] > 10^-6 &]];
Print["  generated / printed with the pair not at rest: ", moving];
Print[If[ok, "all checks passed", "CHECKS FAILED"]];
Exit[If[ok, 0, 1]];
