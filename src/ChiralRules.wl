(* ::Package:: *)
(* ChiralRules.wl
   Feynman rules of SU(2) chiral perturbation theory with static (heavy-baryon) nucleons and an external photon,
   derived from the Lagrangian by expanding in the fields.  No vertex is typed in by hand.

   Lagrangian (BKM, Int. J. Mod. Phys. E 4 (1995) 193, App. A; Liebig et al., App. A for the pion field):
     L_pipi^(2) = F^2/4 <D_mu U (D^mu U)^+> + F^2/4 <chi U^+ + U chi^+>,     chi = M^2,
     L_piN^(1)  = N^+ ( i v.D + gA S.u ) N,
     L_piN^(2)  = N^+ { (1/2m)((v.D)^2 - D.D) - (i gA/2m){S.D, v.u} + c1 <chi_+> + (c2 - gA^2/8m)(v.u)^2
                        + c3 u.u + (c4 + 1/4m)[S^mu,S^nu] u_mu u_nu
                        - (i/4m)[S^mu,S^nu]((1+kv) f+_munu + (ks-kv)/2 <f+_munu>) } N
   with  D_mu U = d_mu U - i r_mu U + i U l_mu,  Gamma_mu = 1/2[u^+(d_mu - i r_mu)u + u(d_mu - i l_mu)u^+],
         u_mu = i[u^+(d_mu - i r_mu)u - u(d_mu - i l_mu)u^+],  chi_+ = u^+ chi u^+ + u chi^+ u,
         f+_munu = u F^L_munu u^+ + u^+ F^R_munu u,  r_mu = l_mu = e Q A_mu,  Q = (1 + tau_3)/2.
   Pion field:  u = exp( i tau.pi g(pi^2/F^2) / (2F) ),  g(x) = 1 + (alpha + 1/6) x + alpha2 x^2
     (alpha = -1/6 exponential, alpha = 0 sigma gauge; observables do not depend on alpha).

   Delta(1232), static (BKM Eq. (3.71); Machleidt, Entem, Phys. Rep. 503 (2011) 1, Eq. (6.1); b1 term of Hemmert,
   Holstein, Kambor, J. Phys. G 24 (1998) 1831):
     L_Delta   = - T^+mu_a ( i v.D^ab - DeltaM delta^ab ) T_mu^b                    DeltaM = m_Delta - m_N
     L_piND^(1) = gpiND ( T^+mu_a w^a_mu N + h.c. ),      w^a_mu = 1/2 <tau^a u_mu>   gpiND = h_A/2
     L_gND^(2)  = (i b1/m) ( T^+mu_a S^nu f+^a_munu N + h.c. ),   f+^a_munu = 1/2 <tau^a f+_munu>
                  (b1 as in Compton.1n of DensityScattering: static form (e b1/2m)(S^+.B T^+_3 + h.c.), which gives
                   beta_M1 = 2 alpha_em b1^2/(9 DeltaM m^2) from the Delta pole)
   In the rest frame T^0 = 0 and T^i carries the 2x4 transition matrices: a vertex N -> Delta has S^+_i T^+_a, the
   vertex Delta -> N has S_i T_a, and S_i S^+_j = (2 delta_ij - i eps_ijk sigma_k)/3, likewise for T and tau.  With
   sigma.T = 0 the b1 term reduces to (b1/4m) eps^ijk f+^a_ij T^k.  Not included: couplings of two Deltas (the pi
   Delta Delta coupling g1; the charge of the Delta, which does not couple to a transverse real photon).
   rho(770), vector field rho_mu = tau^a rho^a_mu that transforms like the nucleon bilinears (Ecker et al., Phys.
   Lett. B 223 (1989) 425, model II; the rho pi pi coupling in the form of BKM, footnote on p. 48):
     L_rho      = - 1/8 <rho_munu rho^munu> + mrho^2/4 <rho_mu rho^mu>,   rho_munu = nabla_mu rho_nu - nabla_nu rho_mu,
                  nabla_mu rho_nu = d_mu rho_nu + [Gamma_mu, rho_nu]
     L_rhopipi  = - (i grpp F^2 / 4 mrho^2) <rho_munu [u^mu, u^nu]>     (on the mass shell: grpp eps^abc rho^a_mu pi^b d^mu pi^c)
     L_rhoN     = N^+ { (grNN/2) v.rho - (i grNN (1 + krho)/4m) [S^mu,S^nu] rho_munu } N
     L_gammarho = - (e Frho / 4 mrho) F^munu <tau_3 rho_munu>             (no contribution for real photons)
   A rho line counts two orders higher than a pion line (1/mrho^2 in place of 1/q^2).

   Method.  A vertex with legs j = 1..n: each field is a sum over legs, pi^a = Sum eps_j E_j^a exp(-i q_j.x),
   A_mu = Sum eps_j pol_j_mu exp(-i q_j.x), with q_j incoming four-momenta.  d_mu is the derivation
   Sum_j (-i q_j_mu) eps_j d/d eps_j (plus -i pN_mu when it acts on the incoming nucleon N).  The vertex is
   i * (coefficient of eps_1 ... eps_n).  2x2 isospin matrices are iso[s, V] = s + i tau.V, V a Cartesian
   vector with the free index CartesianIndex[$fi].

   Output symbols (legs incoming):  q<j> (Momentum), b<j> (CartesianIndex of a pion or rho leg), pol<j> (photon or
   rho polarization), v, S (spin, S.v = 0), SA/SB (the pair in [S^mu,S^nu] X_mu Y_nu), pN, pNp (residual momenta of
   the incoming and outgoing nucleon), tauN (nucleon isospin vector), e3 (isospin 3-axis); for a vertex between
   nucleon and Delta: ST (the transition spin vector, T^mu), STA/STB (the pair in T^mu S^nu X_mu Y_nu), tauT (the
   isospin transition vector).
*)

$FeynCalcStartupMessages = False;
If[! ValueQ[$FeynCalcVersion], Quiet[Get["FeynCalc`"]]];
(* FeynCalc is required; tested with FeynCalc 10.2 on Mathematica 14.2 *)
If[! StringQ[Global`$FeynCalcVersion] && ! StringQ[FeynCalc`$FeynCalcVersion],
  Print["kernel-creation: FeynCalc could not be loaded. Install it (https://feyncalc.github.io, e.g. evaluate\n",
   "  Import[\"https://raw.githubusercontent.com/FeynCalc/feyncalc/master/install.m\"]; InstallFeynCalc[]\n",
   "in a Mathematica/Wolfram Engine session) so that Get[\"FeynCalc`\"] works."];
  Exit[2]];
With[{fv = ToExpression[StringSplit[FeynCalc`$FeynCalcVersion, "."]]},
  If[fv[[1]] < 10, Print["kernel-creation: warning: FeynCalc ", FeynCalc`$FeynCalcVersion, " is older than the tested 10.2"]]];
If[$VersionNumber < 13, Print["kernel-creation: warning: Wolfram Language ", $VersionNumber, " is older than the tested 14.2"]];

KC$fi = CartesianIndex[$fi];
KCci[x_] := CartesianIndex[x];
KCcm[x_] := CartesianMomentum[x];
KCsym[s_String, j_] := Symbol[s <> ToString[j]];

(* ---------- isospin algebra on iso[s, V] = s + i tau.V ---------- *)
KCcontract[x_] := Module[{y = Expand[x]},
   y = If[Head[y] === Plus, Total[Contract /@ (List @@ y)], Contract[y]];
   Expand[y /. CartesianPair[KCcm[e3], KCcm[e3]] -> 1]];
KCrelabel[V_, new_] := V /. CartesianIndex[$fi] -> new;
KCvdot[V_, W_] := Module[{k = CartesianIndex[Unique["kd"]]}, KCcontract[KCrelabel[V, k] KCrelabel[W, k]]];
KCvcross[V_, W_] := Module[{k = CartesianIndex[Unique["kx"]], l = CartesianIndex[Unique["ky"]]},
   KCcontract[Eps[KC$fi, k, l] KCrelabel[V, k] KCrelabel[W, l]]];

(* keep only terms multilinear in the leg parameters *)
KCtrunc[x_] := Expand[x] /. eps[_]^n_ /; n >= 2 -> 0;
KCtrunc[iso[s_, V_]] := iso[KCtrunc[s], KCtrunc[V]];

isoMul[iso[s1_, V1_], iso[s2_, V2_]] := If[s1 === 0 && V1 === 0 || s2 === 0 && V2 === 0, iso[0, 0], iso[
   KCtrunc[s1 s2 - KCvdot[V1, V2]],
   KCtrunc[s1 V2 + s2 V1 - KCvcross[V1, V2]]]];
isoMul[a_, b_, c__] := isoMul[isoMul[a, b], c];
isoDagReal[iso[s_, V_]] := iso[s, -V];      (* only for functions of the fields with real coefficients *)
isoPlus[a_iso, b_iso, c__iso] := isoPlus[isoPlus[a, b], c];
isoPlus[iso[s1_, V1_], iso[s2_, V2_]] := iso[s1 + s2, V1 + V2];
isoScale[c_, iso[s_, V_]] := iso[KCtrunc[c s], KCtrunc[c V]];
isoComm[a_iso, b_iso] := isoPlus[isoMul[a, b], isoScale[-1, isoMul[b, a]]];
isoTr[iso[s_, _]] := 2 s;
iso1 = iso[1, 0];

(* ---------- fields of a vertex with given leg types ---------- *)
(* legs: list like {"pi","pi","A"}; global $KClegs set by KCwithLegs *)
KCpiField[legs_] := Sum[If[legs[[j]] === "pi", eps[j] CartesianPair[KC$fi, KCcm[KCsym["E", j]]], 0], {j, Length[legs]}];
KCAfield[legs_, mu_] := Sum[If[legs[[j]] === "A", eps[j] FV[KCsym["pol", j], mu], 0], {j, Length[legs]}];
(* rho_mu = tau.rho_mu = iso[0, -i rho^a_mu] *)
KCrho[legs_, mu_] := iso[0, -I Sum[If[legs[[j]] === "rho", eps[j] FV[KCsym["pol", j], mu] CartesianPair[KC$fi, KCcm[KCsym["E", j]]], 0], {j, Length[legs]}]];

(* d_mu on a function of the fields; withN: also the factor of the incoming nucleon *)
KCd[x_, mu_, legs_] := KCtrunc[Sum[-I FV[KCsym["q", j], mu] eps[j] D[x, eps[j]], {j, Length[legs]}]];
KCd[iso[s_, V_], mu_, legs_] := iso[KCd[s, mu, legs], KCd[V, mu, legs]];

(* u = C(y) + i tau.pi S(y),  y = g^2 pi^2/(4F^2) *)
KCu[legs_] := Module[{piV = KCpiField[legs], n = Count[legs, "pi"], pi2, g, y, kmax, cpart, spart, pw},
   kmax = Floor[n/2] + 1;
   pi2 = KCtrunc[KCvdot[piV, piV]];
   g = 1 + (alpha + 1/6) pi2/F^2 + alpha2 pi2^2/F^4;
   y = KCtrunc[g^2 pi2/(4 F^2)];
   pw[k_] := If[k == 0, 1, KCtrunc[y^k]];
   cpart = KCtrunc[Sum[(-1)^k pw[k]/(2 k)!, {k, 0, kmax}]];
   spart = KCtrunc[g/(2 F) Sum[(-1)^k pw[k]/(2 k + 1)!, {k, 0, kmax}]];
   iso[cpart, KCtrunc[spart piV]]];

(* external source r_mu = l_mu = e Q A_mu *)
KCr[legs_, mu_] := Module[{A = KCAfield[legs, mu]}, iso[e A/2, -I e A/2 CartesianPair[KC$fi, KCcm[e3]]]];

(* building blocks, cached per leg list *)
KCblocks[legs_] := KCblocks[legs] = Module[{u, ud, U, Ud},
   u = KCu[legs]; ud = isoDagReal[u]; U = isoMul[u, u]; Ud = isoDagReal[U];
   <|"u" -> u, "ud" -> ud, "U" -> U, "Ud" -> Ud|>];

(* Gamma_mu and u_mu with Lorentz index mu *)
KCGamma[legs_, mu_] := Module[{b = KCblocks[legs], r = KCr[legs, mu], t1, t2},
   t1 = isoPlus[KCd[b["u"], mu, legs], isoScale[-I, isoMul[r, b["u"]]]];   (* (d - i r) u *)
   t2 = isoPlus[KCd[b["ud"], mu, legs], isoScale[-I, isoMul[r, b["ud"]]]]; (* (d - i l) u^+ *)
   isoScale[1/2, isoPlus[isoMul[b["ud"], t1], isoMul[b["u"], t2]]]];
KCumu[legs_, mu_] := Module[{b = KCblocks[legs], r = KCr[legs, mu], t1, t2},
   t1 = isoPlus[KCd[b["u"], mu, legs], isoScale[-I, isoMul[r, b["u"]]]];
   t2 = isoPlus[KCd[b["ud"], mu, legs], isoScale[-I, isoMul[r, b["ud"]]]];
   isoScale[I, isoPlus[isoMul[b["ud"], t1], isoScale[-1, isoMul[b["u"], t2]]]]];

(* D_mu acting on (X N): d_mu X + X (-i pN_mu) + Gamma_mu X *)
KCDN[X_iso, mu_, legs_] := isoPlus[KCd[X, mu, legs], isoScale[-I FV[pN, mu], X], isoMul[KCGamma[legs, mu], X]];

(* field strength f+_{mu nu} *)
KCfplus[legs_, mu_, nu_] := Module[{b = KCblocks[legs], Fmn},
   Fmn = isoPlus[KCd[KCr[legs, nu], mu, legs], isoScale[-1, KCd[KCr[legs, mu], nu, legs]]];
   isoPlus[isoMul[b["u"], Fmn, b["ud"]], isoMul[b["ud"], Fmn, b["u"]]]];

(* rho_munu = nabla_mu rho_nu - nabla_nu rho_mu,  nabla_mu X = d_mu X + [Gamma_mu, X] *)
KCrhoFS[legs_, mu_, nu_] := Module[{rm = KCrho[legs, mu], rn = KCrho[legs, nu]},
   isoPlus[KCd[rn, mu, legs], isoComm[KCGamma[legs, mu], rn], isoScale[-1, KCd[rm, nu, legs]], isoScale[-1, isoComm[KCGamma[legs, nu], rm]]]];

(* ---------- Lagrangian pieces (operators between N^+ ... N, or pure-pion scalars) ---------- *)
KClm[] := LorentzIndex[Unique["mu"]];

(* mesons with a rho: kinetic and mass term (their two-point part is the propagator), rho pi pi, gamma-rho mixing *)
LrhoMeson[legs_] := Module[{mu = KClm[], nu = KClm[], fs, r, um, un, Fmn},
   fs = KCrhoFS[legs, mu, nu]; r = KCrho[legs, mu]; um = KCumu[legs, mu]; un = KCumu[legs, nu];
   Fmn = isoPlus[KCd[KCr[legs, nu], mu, legs], isoScale[-1, KCd[KCr[legs, mu], nu, legs]]];   (* e Q F_munu *)
   -1/8 isoTr[isoMul[fs, fs]] + mrho^2/4 isoTr[isoMul[r, r]] - I grpp F^2/(4 mrho^2) isoTr[isoMul[fs, isoComm[um, un]]] -
    Frho/(2 mrho) isoTr[isoMul[isoPlus[Fmn, isoScale[-1/2 isoTr[Fmn], iso1]], fs]]];
(* the last term: e F_munu <tau_3 rho_munu> = 2 <(e Q F_munu - its trace part) rho_munu> *)

(* rho N N, returned by order *)
LrhoN[legs_] := Module[{mu = KClm[], nu = KClm[]},
   <|"LO" -> isoScale[grNN/2 FV[v, mu], KCrho[legs, mu]],
    "NLO" -> isoScale[-I grNN (1 + krho)/(4 mN) FV[SA, mu] FV[SB, nu], KCrhoFS[legs, mu, nu]]|>];

(* nucleon - Delta transition operators; the same expression for N -> Delta and Delta -> N (see the header).
   1/2 <tau^a X> of X = iso[s, V] is i V^a; the isovector index is contracted with tauT *)
KCisoTrans[iso[_, V_]] := I KCcontract[V /. KC$fi -> KCcm[tauT]];
LpiND[legs_] := Module[{mu = KClm[], nu = KClm[]},
   <|"LO" -> gpiND KCcontract[FV[ST, mu] KCisoTrans[KCumu[legs, mu]]],
    "NLO" -> I b1/mN KCcontract[FV[STA, mu] FV[STB, nu] KCisoTrans[KCfplus[legs, mu, nu]]]|>];

LpipiLO[legs_] := Module[{b = KCblocks[legs], mu = KClm[], DU, DUd, r},
   r = KCr[legs, mu];
   DU = isoPlus[KCd[b["U"], mu, legs], isoScale[-I, isoComm[r, b["U"]]]];
   DUd = isoPlus[KCd[b["Ud"], mu, legs], isoScale[-I, isoComm[r, b["Ud"]]]];
   F^2/4 isoTr[isoMul[DU, DUd]] + F^2 M^2/4 isoTr[isoPlus[b["U"], b["Ud"]]]];

LpiNLO[legs_] := Module[{mu = KClm[]},
   isoPlus[isoScale[I FV[v, mu], KCGamma[legs, mu]], isoScale[gA FV[S, mu], KCumu[legs, mu]],
    If[MemberQ[legs, "rho"], LrhoN[legs]["LO"], iso[0, 0]]]];

(* NLO pieces, returned separately so that they can be switched off *)
LpiNNLO[legs_] := Module[{b = KCblocks[legs], mu = KClm[], nu = KClm[], al = KClm[], be = KClm[], vu, kin, sdv, out},
   vu = isoScale[FV[v, al], KCumu[legs, al]];
   out = <||>;
   (* 1/2m ((v.D)^2 - D.D) *)
   kin = isoPlus[
      isoScale[FV[v, mu] FV[v, nu], KCDN[KCDN[iso1, nu, legs], mu, legs]],
      isoScale[-1, KCDN[KCDN[iso1, nu, legs], nu, legs]]];
   out["kin"] = isoScale[1/(2 mN), kin];
   (* -(i gA/2m){S.D, v.u} *)
   sdv = isoPlus[isoScale[FV[S, mu], KCDN[vu, mu, legs]],
      isoMul[vu, isoScale[FV[S, mu], KCDN[iso1, mu, legs]]]];
   out["SDvu"] = isoScale[-I gA/(2 mN), sdv];
   out["c1"] = iso[c1 M^2 isoTr[isoPlus[b["U"], b["Ud"]]], 0];
   out["c2"] = isoScale[c2 - gA^2/(8 mN), isoMul[vu, vu]];
   out["c3"] = isoScale[c3, isoMul[KCumu[legs, be], KCumu[legs, be]]];
   out["c4"] = isoScale[(c4 + 1/(4 mN)) FV[SA, mu] FV[SB, nu], isoMul[KCumu[legs, mu], KCumu[legs, nu]]];
   out["mag"] = Module[{fp = KCfplus[legs, mu, nu]},
      isoScale[-I/(4 mN) FV[SA, mu] FV[SB, nu],
       isoPlus[isoScale[1 + kv, fp], iso[(ks - kv)/2 isoTr[fp], 0]]]];
   If[MemberQ[legs, "rho"], out["rho"] = LrhoN[legs]["NLO"]];
   out];

(* ---------- vertex rules ---------- *)
KCcoef[x_, legs_] := Module[{c = KCcontract[x]},
   Do[c = Coefficient[c, eps[j]], {j, Length[legs]}];
   c = c /. Table[KCcm[KCsym["E", j]] -> KCci[KCsym["b", j]], {j, Length[legs]}];
   KCcontract[c]];

KCisoToOp[iso[s_, V_]] := s + I KCcontract[V /. KC$fi -> KCcm[tauN]];

(* nucleon vertex: legs = list of leg types; part: "LO" or one of the NLO keys or "NLO" (sum) *)
VertexN[legs_List, part_String] := VertexN[legs, part] = Module[{x},
   x = Which[
     part === "LO", KCisoToOp[LpiNLO[legs]],
     part === "NLO", Total[KCisoToOp /@ Values[LpiNNLO[legs]]],
     True, KCisoToOp[LpiNNLO[legs][part]]];
   Expand[I KCcoef[x, legs]]];

(* L_pipi^(2) with r_mu = l_mu is invariant under U <-> U^+, that is pi -> -pi, so a meson vertex with an odd number
   of pions vanishes for any number of photons.  The expansion gives the same (checks/check_piA_paper.wls does it for
   one and three pions) but needs minutes for five pions, which three nucleons and two pion probes ask for. *)
VertexPi[legs_List] /; FreeQ[legs, "rho"] && OddQ[Count[legs, "pi"]] := 0;
VertexPi[legs_List] := VertexPi[legs] = Expand[I KCcoef[If[MemberQ[legs, "rho"], LrhoMeson[legs], LpipiLO[legs]], legs]];

(* vertex between nucleon and Delta (either direction): linear in ST or the pair STA, STB, and in tauT *)
VertexND[legs_List, part_String] := VertexND[legs, part] = Expand[I KCcoef[LpiND[legs][part], legs]];

PionPropagator[q2_] := I/(q2 - M^2);
(* static Delta: i/(E - DeltaM) times the spin-3/2 and isospin-3/2 projectors, which are in S_i S^+_j and T_a T^+_b;
   rho: -i (g^munu - q^mu q^nu/mrho^2)/(q^2 - mrho^2) *)
DeltaPropagator[en_] := I/(en - DeltaM);
RhoPropagator[q2_] := I/(q2 - mrho^2);
