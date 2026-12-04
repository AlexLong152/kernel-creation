(* ::Package:: *)
(* RSpace.wl  -  coordinate-space form of generated kernels (Fourier transform in the momentum transfers).

   Definitions.  Q_i is the momentum transferred to nucleon i, Sum_i Q_i = k - kp = q.  The stored amplitudes
   depend on Q_1..Q_{A-1} (Q_A eliminated).  With s_i = r_i - r_2 (s_2 = 0),
     Sum_i Q_i.r_i = q.r_2 + Sum_i Q_i.s_i,
     F(s) = Int prod_{i != 2} d^3Q_i/(2 pi)^3 exp(i Sum_i Q_i.s_i) iM,
   so that the operator is exp(i q.r_2) F; the caller adds exp(i q.r_2).

   Branches.  For a middle nucleon m, Sum_i Q_i.s_i = q.s_m + Sum_{i != m} Q_i.(s_i - s_m).  The variables
   L_i = Q_i (i != m) have Jacobian 1, and F = exp(i q.s_m) Int prod_{i != m} d^3L_i/(2pi)^3 exp(i L_i.d_i) iM,
   d_i = r_i - r_m.  m is chosen such that every pion propagator depends on one L_i only (the pion lines between
   m and end nucleon i form branch i); the numerator may mix the L_i.  Then F is a sum of products of branch
   transforms
     T_b[alpha](d) = Int d^3l/(2pi)^3 exp(i l.d) l^alpha / prod_j ((l + a_j)^2 + c_j),
   evaluated in Fortran by Feynman parameters (rs_branch in the generated module).

   Contact terms.  T_b[alpha] with |alpha| = 2 n_b (n_b propagators in the branch) contains <lhat^alpha> delta^3(d);
   operator_r returns the function for d != 0 (principal value at d -> 0), contact_r the coefficient of the delta
   function.  |alpha| > 2 n_b (derivatives of delta) is not supported and stops the generator. *)

SetAttributes[RSsp, Orderless];

RSnum[s_Symbol, pre_String] := With[{n = SymbolName[s]},
   If[StringMatchQ[n, pre ~~ DigitCharacter ..], ToExpression[StringDrop[n, StringLength[pre]]], None]];
RSnum[_, _] := None;

(* FeynCalc form -> RSsp[a, b] (scalar product), RSeps[a, b, c] (triple product) of plain vector symbols *)
RStoSP[x_] := Module[{y = ExpandScalarProduct[EpsEvaluate[ExpandScalarProduct[x]]]},
   y = y /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> RSsp[a, b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> RSeps[a, b, c]};
   If[! FreeQ[y, CartesianPair | Eps | CartesianMomentum | CartesianIndex],
    Print["rspace: unexpected FeynCalc object left: ", Short[Cases[y, (CartesianPair | Eps | CartesianIndex)[___], Infinity, 1]]]; Abort[]];
   Expand[y]];

(* scalar product of two linear combinations of vector symbols *)
RSlinTerms[v_] := Module[{y = Expand[v]}, If[y === 0, {}, Map[{# /. s_Symbol /; MemberQ[$RSvecs, s] -> 1,
       First[Cases[#, s_Symbol /; MemberQ[$RSvecs, s], {0, Infinity}]]} &, If[Head[y] === Plus, List @@ y, {y}]]]];
RSspx[u_, v_] := Expand[Sum[a[[1]] b[[1]] RSsp[a[[2]], b[[2]]], {a, RSlinTerms[u]}, {b, RSlinTerms[v]}]];

(* rules for real transverse photons (Coulomb gauge), as used in the stored amplitudes *)
RSphotonRules[amp_] := Join[
   If[! FreeQ[amp, epsIn], {RSsp[k, k] -> w^2, RSsp[epsIn, k] -> 0}, {}],
   If[! FreeQ[amp, epsOut], {RSsp[kp, kp] -> w^2, RSsp[epsOut, kp] -> 0}, {}]];

(* Cartesian components; sg, tu: spin/isospin, lv[b, j]: branch momentum b, fv: Fortran vectors (see Export.wl) *)
RScomp[s_, A_, bOf_] := Which[
   RSnum[s, "sigma"] =!= None, Table[sg[RSnum[s, "sigma"], j], {j, 3}],
   RSnum[s, "tau"] =!= None, Table[tu[RSnum[s, "tau"], j], {j, 3}],
   RSnum[s, "L"] =!= None, Table[lv[bOf[RSnum[s, "L"]], j], {j, 3}],
   s === e3, {0, 0, 1},
   KeyExistsQ[KCfortVecs[A], s], Table[fv[ToString[s], j], {j, 3}],
   True, (Print["rspace: unknown vector ", s]; Abort[])];
RStoComp[x_, A_, bOf_] := Expand[x /. {RSsp[a_, b_] :> RScomp[a, A, bOf] . RScomp[b, A, bOf],
     RSeps[a_, b_, c_] :> Det[{RScomp[a, A, bOf], RScomp[b, A, bOf], RScomp[c, A, bOf]}]}];

(* monomial index, as rs_mono in the Fortran: degree s = e1+e2+e3 first, then e1 descending, then e2 descending *)
RSmono[{e1_, e2_, e3_}] := With[{s = e1 + e2 + e3}, s (s + 1) (s + 2)/6 + (s - e1) (s - e1 + 1)/2 + (s - e1 - e2) + 1];
RSnmono[m_] := (m + 1) (m + 2) (m + 3)/6;
(* angular average of lhat^alpha *)
RSangavg[{a_, b_, c_}] := If[AnyTrue[{a, b, c}, OddQ], 0, (a - 1)!! (b - 1)!! (c - 1)!!/(a + b + c + 1)!!];

(* try middle nucleon m: returns Failure or the decomposition *)
RStryMiddle[amp_, A_, m_] := Catch[Module[{ends = DeleteCases[Range[A], m], L, sub, y, num, den, fl, const = 1, props, bOf,
     prules = RSphotonRules[amp], nb, poly, vars, cr, groups = <||>, deg, maxdeg, nprop, contact, cdeg},
    L[i_] := Symbol["L" <> ToString[i]];
    bOf = Association[MapIndexed[#1 -> #2[[1]] &, ends]];
    $RSvecs = Join[{k, kp}, L /@ ends];
    sub = Table[CartesianMomentum[Symbol["Q" <> ToString[i]]] -> CartesianMomentum[If[i == m, k - kp - Total[L /@ ends], L[i]]], {i, A - 1}];
    y = Expand[RStoSP[amp /. sub] //. prules];
    {num, den} = {Numerator[#], Denominator[#]} &[Together[y]];
    fl = FactorList[den];
    props = Table[{}, {A - 1}];
    Do[Module[{f = fe[[1]], e = fe[[2]], dep, b, s, g, lin, a, c0, ceff, Lb},
       dep = Select[ends, ! FreeQ[f, L[#]] &];
       Which[
        dep === {}, const = const f^e,
        Length[dep] > 1, Throw[$Failed],
        True,
        Lb = L[dep[[1]]]; b = bOf[dep[[1]]];
        s = Coefficient[f, RSsp[Lb, Lb]];
        If[! FreeQ[s, Alternatives @@ (L /@ ends)] || s === 0, Throw[$Failed]];
        g = Expand[f/s];
        lin = DeleteDuplicates[Cases[g, RSsp[Lb, x_] /; x =!= Lb, {0, Infinity}] /. RSsp[Lb, x_] :> x];
        a = Sum[Coefficient[g, RSsp[Lb, x]] x, {x, lin}]/2;
        If[! FreeQ[a, Alternatives @@ (L /@ ends)], Throw[$Failed]];
        c0 = Expand[g - RSsp[Lb, Lb] - 2 RSspx[Lb, a]];
        If[! FreeQ[c0, Alternatives @@ (L /@ ends)], Print["rspace: propagator not of the form (l+a)^2+c: ", f]; Abort[]];
        ceff = Expand[(c0 - RSspx[a, a]) //. prules];
        const = const s^e;
        props[[b]] = Join[props[[b]], ConstantArray[{Expand[a], ceff}, e]]]],
     {fe, fl}];
    If[AnyTrue[props, # === {} &], Throw[$Failed]];
    (* numerator over components *)
    poly = RStoComp[num/const, A, bOf];
    vars = Join[Flatten[Table[{sg[i, j], tu[i, j]}, {i, A}, {j, 3}]], Flatten[Table[lv[b, j], {b, A - 1}, {j, 3}]]];
    cr = CoefficientRules[poly, vars];
    Do[Module[{ex = r[[1]], ia = 0, ib = 0, monos, key},
       Do[If[ex[[6 (i - 1) + 2 j - 1]] > 1 || ex[[6 (i - 1) + 2 j]] > 1, Print["rspace: sigma/tau not linear"]; Abort[]];
        If[ex[[6 (i - 1) + 2 j - 1]] == 1, ia += j 4^(i - 1)];
        If[ex[[6 (i - 1) + 2 j]] == 1, ib += j 4^(i - 1)], {i, A}, {j, 3}];
       monos = Table[ex[[6 A + 3 (b - 1) + {1, 2, 3}]], {b, A - 1}];
       key = {ia, ib, monos};
       groups[key] = Lookup[groups, Key[key], 0] + r[[2]]],
     {r, cr}];
    groups = Select[Together /@ groups, # =!= 0 &];
    nprop = Length /@ props;
    maxdeg = Table[Max[0, Total /@ (Keys[groups][[All, 3, b]])], {b, A - 1}];
    Do[If[maxdeg[[b]] > 2 nprop[[b]],
       Print["rspace: numerator degree ", maxdeg[[b]], " > 2 x ", nprop[[b]], " propagators in a branch: derivatives of delta functions (not supported)"];
       Abort[]], {b, A - 1}];
    (* contact terms: branch b with |alpha| = 2 n_b and non-vanishing angular average *)
    contact = Table[Module[{cg = <||>},
       KeyValueMap[Function[{key, cf}, If[Total[key[[3, b]]] == 2 nprop[[b]],
          With[{k2 = {key[[1]], key[[2]], Delete[key[[3]], b]}}, cg[k2] = Lookup[cg, Key[k2], 0] + cf RSangavg[key[[3, b]]]]]], groups];
       Select[Together /@ cg, # =!= 0 &]], {b, A - 1}];
    <|"mid" -> m, "ends" -> ends, "props" -> props, "nprop" -> nprop, "maxdeg" -> maxdeg, "terms" -> groups,
     "contact" -> contact, "contactQ" -> (Length[#] > 0 & /@ contact)|>]];

RSanalyse[d_Association, A_] := Module[{amp = d["amp"], res = $Failed, order},
   If[! FreeQ[amp, Alternatives @@ Table[Symbol["p" <> ToString[i]], {i, A}]],
    Print["rspace: diagram ", d["id"], " depends on nucleon momenta p_i (not supported)"]; Abort[]];
   If[! FreeQ[amp, CartesianIndex], Print["rspace: open isospin index in diagram ", d["id"]]; Abort[]];
   order = If[A >= 2, Prepend[DeleteCases[Range[A], 2], 2], {1}];
   Do[res = RStryMiddle[amp, A, m]; If[res =!= $Failed, Break[]], {m, order}];
   If[res === $Failed, Print["rspace: diagram ", d["id"], ": no nucleon such that every propagator depends on one branch momentum"]; Abort[]];
   res];

(* ---------- Fortran ---------- *)
RSfort[x_, A_] := KCfortranString[RStoComp[x, A, <||>], A];
RSfortVec[v_, A_] := Module[{t = RSlinTerms[v]},
   Table[If[t === {}, "0.0_dp", KCfortranString[Total[#[[1]] fv[ToString[#[[2]]], j] & /@ t], A]], {j, 3}]];

RSdiagramCode[dnum_, an_, A_] := Module[{lines = {}, add, nsp = 4^A, m = an["mid"], ends = an["ends"], sidx},
   add[s_] := AppendTo[lines, s];
   (* s_i = r_i - r_2 from r(:, j) *)
   sidx[i_] := Which[i == 2, None, i == 1, 1, True, i - 1];
   add["  subroutine rdiag" <> ToString[dnum] <> "(mode, r, k, kp, w, epsin, epsout, C)"];
   add["    integer, intent(in) :: mode"];
   add["    real(dp), intent(in) :: r(3, nnucl - 1), k(3), kp(3), w"];
   add["    complex(dp), intent(in) :: epsin(3), epsout(3)"];
   add["    complex(dp), intent(inout) :: C(0:" <> ToString[nsp - 1] <> ", 0:" <> ToString[nsp - 1] <> ")"];
   add["    real(dp) :: rsS(3, nnucl), rsD(3), rsA(3, " <> ToString[Max[an["nprop"]]] <> "), rsC(" <> ToString[Max[an["nprop"]]] <> ")"];
   Do[add["    complex(dp) :: rsT" <> ToString[b] <> "(" <> ToString[RSnmono[an["maxdeg"][[b]]]] <> ")"], {b, A - 1}];
   add["    complex(dp) :: rsPh"];
   add["    rsS = 0"];
   Do[If[sidx[i] =!= None, add["    rsS(:, " <> ToString[i] <> ") = r(:, " <> ToString[sidx[i]] <> ")"]], {i, A}];
   add["    rsPh = exp(ci * dot_product(k - kp, rsS(:, " <> ToString[m] <> ")))"];
   Do[Module[{pr = an["props"][[b]], n = an["nprop"][[b]], tb = "rsT" <> ToString[b]},
      add["    ! branch " <> ToString[b] <> ": nucleon " <> ToString[ends[[b]]] <> " - nucleon " <> ToString[m]];
      add["    rsD = rsS(:, " <> ToString[ends[[b]]] <> ") - rsS(:, " <> ToString[m] <> ")"];
      Do[Module[{av = RSfortVec[pr[[j, 1]], A]},
        Do[add[KCsplitLine["    rsA(" <> ToString[i] <> ", " <> ToString[j] <> ") = " <> av[[i]], "    "]], {i, 3}];
        add[KCsplitLine["    rsC(" <> ToString[j] <> ") = " <> RSfort[pr[[j, 2]], A], "    "]]], {j, n}];
      add["    if (btest(mode, " <> ToString[b - 1] <> ")) then"];
      add["      call rs_contact(" <> ToString[n] <> ", " <> ToString[an["maxdeg"][[b]]] <> ", " <> tb <> ")"];
      add["    else"];
      add["      call rs_branch(" <> ToString[n] <> ", rsA, rsC, rsD, " <> ToString[an["maxdeg"][[b]]] <> ", " <> tb <> ")"];
      add["    end if"]], {b, A - 1}];
   KeyValueMap[Function[{key, cf}, Module[{c = ToString[key[[1]]] <> ", " <> ToString[key[[2]]]},
      add[KCsplitLine["    C(" <> c <> ") = C(" <> c <> ") + rsPh * (" <> KCfortranString[cf, A] <> ")" <>
         StringJoin[Table[" * rsT" <> ToString[b] <> "(" <> ToString[RSmono[key[[3, b]]]] <> ")", {b, A - 1}]], "    "]]]],
    an["terms"]];
   add["  end subroutine rdiag" <> ToString[dnum]];
   lines];

RSwriteFortran[file_, template_, modname_, A_, ans_List, names_List, header_String] := Module[{decl = {}, disp = {}, body = {}, nd = Length[ans], txt},
   decl = {
     "  integer, parameter, public :: nnucl = " <> ToString[A] <> ", ndiag = " <> ToString[nd],
     "  character(len=80), parameter, public :: diagname(ndiag) = [character(len=80) :: &",
     "    " <> StringRiffle[("'" <> StringReplace[StringTake[#, UpTo[80]], "'" -> "''"] <> "'") & /@ names, ", &\n    "] <> "]",
     "  !> middle nucleon m of each diagram; branch b joins nucleon end_nucleon(b, idiag) to m, d_b = r_end - r_m",
     KCsplitLine["  integer, parameter, public :: mid_nucleon(ndiag) = [" <> StringRiffle[ToString[#["mid"]] & /@ ans, ", "] <> "]", "    "],
     KCsplitLine["  integer, parameter, public :: end_nucleon(nnucl - 1, ndiag) = reshape([" <>
       StringRiffle[ToString /@ Flatten[#["ends"] & /@ ans], ", "] <> "], [nnucl - 1, ndiag])", "    "],
     "  !> has_contact(b, idiag): branch b of the diagram has a delta^3(d_b) term (see contact_r)",
     KCsplitLine["  logical, parameter, public :: has_contact(nnucl - 1, ndiag) = reshape([" <>
       StringRiffle[If[#, ".true.", ".false."] & /@ Flatten[#["contactQ"] & /@ ans], ", "] <> "], [nnucl - 1, ndiag])", "    "],
     "  integer, parameter :: nsp = " <> ToString[4^A - 1]};
   Do[AppendTo[disp, "    case (" <> ToString[d] <> "); call rdiag" <> ToString[d] <> "(mode, r, k, kp, w, epsin, epsout, C)"], {d, nd}];
   Do[body = Join[body, {""}, RSdiagramCode[d, ans[[d]], A]], {d, nd}];
   txt = Import[template, "Text"];
   txt = StringReplace[txt, {"@HEADER@" -> StringRiffle[("!> " <> #) & /@ StringSplit[header, "\n"], "\n"], "@MODNAME@" -> modname,
      "@DECLS@" -> StringRiffle[decl, "\n"], "@DISPATCH@" -> StringRiffle[disp, "\n"], "@DIAGRAMS@" -> StringRiffle[body, "\n"]}];
   Export[file, txt, "Text"]];
