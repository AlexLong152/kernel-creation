(* ::Package:: *)
(* Boost.wl
   A one-nucleon amplitude that is known in the probe-nucleon c.m. frame (multipoles, a fit, a loop calculation),
   rewritten for a nucleon that moves in the nucleus: the "boost corrections" of pion production on light nuclei.

   Why this is not a Feynman rule.  Inside the nucleus the struck nucleon has the momentum p, so the probe-nucleon
   c.m. frame moves with the velocity beta = (p + k)/m_N relative to the probe-nucleus c.m. frame, and it is a
   different frame for every p.  To first order in 1/m_N
       k*   = k - w beta                        momentum of the incoming probe (energy w)
       q*   = q - w' beta                       momentum of the outgoing probe (energy w')
       w*   = w - beta.k ,  w'* = w' - beta.q   energies
       eps* = eps + (beta.eps) k / w            photon polarisation, Coulomb gauge in both frames
   The spin is unchanged (the Wigner rotation is of order 1/m_N^2).  At the threshold of the nucleus q = 0, but
   q* = -(M/m_N)(p + k) is not, and the P waves of the one-nucleon amplitude feed the S wave of the nucleus:
   Lenkewitz et al., Eur. Phys. J. A 49 (2013) 20, Sec. 2.2; Beane et al., Nucl. Phys. A 618 (1997) 381, App. B.

   KCboost[amp, vars] substitutes this into amp and keeps the terms up to first order in 1/mN.
     amp    expression in FeynCalc notation (CartesianPair, Eps of CartesianMomentum) written with the symbols of vars
     vars   <|"k" -> k, "q" -> kp, "p" -> p1, "w" -> w, "wOut" -> w, "eps" -> epsIn|>: names of incoming and
            outgoing momentum, nucleon momentum before the reaction, energies, polarisation.  "eps" can be left out.
   Option "Order" -> 1 keeps the first order; 0 returns amp itself.

   Relation to the generator.  For a tree amplitude there is nothing to add: the diagrams generated for one nucleon
   with pole terms (the default) depend on p through the 1/m vertices, and that dependence is the boost of the leading
   order.  checks/check_boost.wls verifies this (photoproduction of charged and neutral pions, order 1/m), which
   is at the same time a test of the 1/m vertices.  KCboost is for the part of the one-nucleon amplitude that the
   generator does not make: loops and counter terms, in practice the empirical multipoles.
*)

If[! ValueQ[$KCtypeOrder], Get[FileNameJoin[{DirectoryName[$InputFileName], "Diagrams.wl"}]]];

Options[KCboost] = {"Order" -> 1};
KCboost[amp_, vars_Association, OptionsPattern[]] := Module[{k, q, p, w, wo, ep, bk, bq, rules, res, exp},
   If[OptionValue["Order"] === 0, Return[amp]];
   k = vars["k"]; q = vars["q"]; p = vars["p"]; w = vars["w"]; wo = Lookup[vars, "wOut", w]; ep = Lookup[vars, "eps", None];
   (* beta = x (p + k), x = 1/mN.  Scalars that multiply a momentum inside CartesianMomentum have to be FCVariable *)
   Scan[(DataType[#, FCVariable] = True) &, {KCboost$x, KCboost$c, w, wo}];
   exp[e_] := ExpandScalarProduct[EpsEvaluate[MomentumExpand[e]]];
   bk = KCboost$x (KCcp[p, k] + KCcp[k, k]); bq = KCboost$x (KCcp[p, q] + KCcp[k, q]);
   (* the rules are applied once, after the energies, so w and wo on their right-hand sides are the unshifted ones;
      the difference is of second order *)
   rules = {CartesianMomentum[k] -> CartesianMomentum[k - w KCboost$x (p + k)], CartesianMomentum[q] -> CartesianMomentum[q - wo KCboost$x (p + k)]};
   If[ep =!= None, AppendTo[rules, CartesianMomentum[ep] -> CartesianMomentum[ep + KCboost$x KCboost$c k]]];
   (* energies first, then the vectors; if "wOut" is the symbol of "w" both get the shift of the incoming probe *)
   res = exp[amp] /. If[wo === w, {w -> w - bk}, {w -> w - bk, wo -> wo - bq}];
   res = exp[res /. rules];
   If[ep =!= None, res = res /. KCboost$c -> (KCcp[p, ep] + KCcp[k, ep])/w];
   res = Normal[Series[res, {KCboost$x, 0, 1}]];
   Collect[res /. KCboost$x -> 1/mN, mN, Simplify]];

(* the same substitution for numerical vectors: values of the c.m. variables for a nucleon of momentum p, exact to
   first order in x = 1/mN (x is left symbolic so that the caller can expand) *)
KCboostValues[v_Association, vars_Association, x_] := Module[{k = vars["k"], q = vars["q"], p = vars["p"], w = vars["w"], ep = Lookup[vars, "eps", None], b, out},
   b = x (v[p] + v[k]);
   out = Join[v, <|k -> v[k] - v[w] b, q -> v[q] - v[w] b, w -> v[w] - b . v[k]|>];
   If[ep =!= None, out[ep] = v[ep] + (b . v[ep]) v[k]/v[w]];
   out];
