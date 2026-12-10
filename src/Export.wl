(* ::Package:: *)
(* Export.wl  -  probes, readable output, Fortran kernels. *)

(* ---------- probes ---------- *)
(* name -> {leg type, isospin vector of the particle (pions)} ; outgoing vectors are complex-conjugated *)
KCprobes = <|
   "photon" -> {"A", None},
   "pion" -> {"pi", Automatic},                     (* Cartesian index left open: ein, eout general vectors *)
   "pion+" -> {"pi", {-1, -I, 0}/Sqrt[2]},
   "pion-" -> {"pi", {1, -I, 0}/Sqrt[2]},
   "pion0" -> {"pi", {0, 0, 1}}|>;
KCprobeLeg[name_] := If[KeyExistsQ[KCprobes, name], KCprobes[name][[1]],
   Print["unknown probe ", name, "; known: ", Keys[KCprobes]]; Exit[1]];

(* contract the open pion indices with the charge states (symbolic where possible) *)
KCchargeClose[x_, pin_, pout_] := Module[{y = x, vin, vout},
   vin = KCprobes[pin][[2]]; vout = KCprobes[pout][[2]];
   If[KCprobes[pin][[1]] === "pi" && vin =!= Automatic,
    y = Contract[Expand[y CartesianPair[CartesianIndex[ain], CartesianMomentum[If[pin === "pion0", e3, ein]]]]]];
   If[KCprobes[pout][[1]] === "pi" && vout =!= Automatic,
    y = Contract[Expand[y CartesianPair[CartesianIndex[aout], CartesianMomentum[If[pout === "pion0", e3, eout]]]]]];
   Expand[ExpandScalarProduct[y] /. CartesianPair[CartesianMomentum[e3], CartesianMomentum[e3]] -> 1]];

(* ---------- readable form ---------- *)
KCpretty[x_] := x /. {
    CartesianPair[CartesianMomentum[e3], CartesianMomentum[t_]] :> Symbol[ToString[t] <> "z"],
    CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> dot[a, b],
    CartesianPair[CartesianIndex[a_], CartesianMomentum[b_]] :> comp[b, a],
    CartesianPair[CartesianIndex[a_], CartesianIndex[b_]] :> delta[a, b],
    Eps[a_, b_, c_] :> eps @@ ({a, b, c} /. {CartesianMomentum[z_] :> z, CartesianIndex[z_] :> z})};

KCtex[x_] := Module[{s},
   s = ToString[TeXForm[KCpretty[x] /. {dot[a_, b_] :> Dot[bf[a], bf[b]], eps[a_, b_, c_] :> Subscript[epsilon, Row[{a, b, c}]],
         comp[t_, a_] :> Superscript[bf[t], a], delta[a_, b_] :> Subscript[delta, Row[{a, b}]]}]];
   StringReplace[s, {"\\text{bf}(" ~~ Shortest[z__] ~~ ")" :> "\\boldsymbol{" <> z <> "}",
     "\\text{tau" ~~ n : DigitCharacter .. ~~ "z}" :> "\\tau_{" <> n <> "z}"}]];

(* ---------- Fortran ---------- *)
(* vector symbols of an amplitude: name -> Fortran array element pattern *)
KCfortVecs[A_] := Join[
   Association@Table[With[{si = ToString[i]}, Symbol["Q" <> si] -> ("Q(" <> # <> "," <> si <> ")" &)], {i, A}],
   Association@Table[With[{si = ToString[i]}, Symbol["p" <> si] -> ("p(" <> # <> "," <> si <> ")" &)], {i, A}],
   <|k -> ("k(" <> # <> ")" &), kp -> ("kp(" <> # <> ")" &), epsIn -> ("epsin(" <> # <> ")" &),
    epsOut -> ("epsout(" <> # <> ")" &), ein -> ("ein(" <> # <> ")" &), eout -> ("eout(" <> # <> ")" &),
    e3 -> ({"0", "0", "1"}[[ToExpression[#]]] &)|>];

(* amplitude -> {exponent rules over sigma/tau components, coefficient} *)
KCcomponents[x_, A_] := Module[{y, vecs = KCfortVecs[A], sg, tu, rules, comp, vars, cr},
   comp[s_] := Which[
     StringMatchQ[ToString[s], "sigma" ~~ DigitCharacter ..], Table[sg[ToExpression[StringDrop[ToString[s], 5]], j], {j, 3}],
     StringMatchQ[ToString[s], "tau" ~~ DigitCharacter ..], Table[tu[ToExpression[StringDrop[ToString[s], 3]], j], {j, 3}],
     s === e3, {0, 0, 1},
     KeyExistsQ[vecs, s], Table[fv[ToString[s], j], {j, 3}],
     True, (Print["Fortran export: unknown vector ", s]; Abort[])];
   y = x;
   If[! FreeQ[y, CartesianIndex[ain]], y = Contract[Expand[y CartesianPair[CartesianIndex[ain], CartesianMomentum[ein]]]]];
   If[! FreeQ[y, CartesianIndex[aout]], y = Contract[Expand[y CartesianPair[CartesianIndex[aout], CartesianMomentum[eout]]]]];
   y = ExpandScalarProduct[EpsEvaluate[y]];
   If[! FreeQ[y, CartesianIndex], Print["Fortran export: open isospin index left (use a definite pion charge or pass ein/eout)"]; Abort[]];
   y = y /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> comp[a] . comp[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{comp[a], comp[b], comp[c]}]};
   vars = Flatten[Table[{sg[i, j], tu[i, j]}, {i, A}, {j, 3}]];
   cr = CoefficientRules[Expand[y], vars];
   (* exponent vector -> (spin index, isospin index) *)
   Table[Module[{ex = r[[1]], ia = 0, ib = 0},
      Do[Do[If[ex[[Position[vars, sg[i, j]][[1, 1]]]] == 1, ia += j 4^(i - 1)];
         If[ex[[Position[vars, tu[i, j]][[1, 1]]]] == 1, ib += j 4^(i - 1)], {j, 3}], {i, A}];
      {ia, ib, Together[r[[2]]]}], {r, cr}]];

KCfortranString[x_, A_] := Module[{s, vecs = KCfortVecs[A], y},
   y = x /. Complex[a_, b_] :> a + b ci /. Rational[a_, b_] :> rr[a, b];
   s = ToString[FortranForm[y]];
   s = StringReplace[s, "rr(" ~~ a : ("-" | "") ~~ n : DigitCharacter .. ~~ "," ~~ d : DigitCharacter .. ~~ ")" :>
      "(" <> a <> n <> ".0_dp/" <> d <> ".0_dp)"];
   s = StringReplace[s, "fv(\"" ~~ nm : WordCharacter .. ~~ "\"," ~~ j : DigitCharacter ~~ ")" :> vecs[Symbol[nm]][j]];
   s];

(* a scalar expression (dot products of the momenta, om[j], constants) as Fortran *)
KCscalarFortran[x_, A_] := Module[{vecs = KCfortVecs[A], comp, y},
   comp[s_] := Which[s === e3, {0, 0, 1}, KeyExistsQ[vecs, s], Table[fv[ToString[s], j], {j, 3}],
     True, (Print["Fortran export: unknown vector ", s]; Abort[])];
   y = ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> comp[a] . comp[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{comp[a], comp[b], comp[c]}]};
   KCfortranString[y /. {eps0In -> eps0in, eps0Out -> eps0out}, A]];

(* split a Fortran statement into lines of at most 132 characters (free form): break after an operator or comma
   where possible, otherwise anywhere (the continuation line starts with "&", so even a token may be split) *)
KCsplitLine[s_String, indent_String : "      "] := Module[{out = {}, rest = s, cut, pos, max = 100},
   While[StringLength[rest] > max,
    pos = Select[StringPosition[rest, "+" | "-" | "*" | "," | "/"][[All, 1]], 50 < # < max &&
        ! StringMatchQ[StringTake[rest, {# - 1, # + 1}], "**" ~~ _ | _ ~~ "**"] &];
    cut = If[pos === {}, max, Last[pos] - 1];
    AppendTo[out, StringTake[rest, cut] <> "&"]; rest = indent <> "&" <> StringDrop[rest, cut]];
   StringRiffle[Append[out, rest], "\n"]];

(* write a Fortran module with subroutine amplitude(idiag, Q, p, k, kp, w, epsin, eps0in, epsout, eps0out, ein, eout, C);
   each term is its own subroutine (one routine for all makes gfortran's memory and time explode).
   An element of amps is an amplitude, or <|"defs" -> {{n, expr}, ...}, "pieces" -> {{operator, scalar}, ...}|> for the
   amplitude Sum operator * scalar, where the scalars may contain om[n] with om[n] = expr (recoil corrections).
   orders, kinds: Weinberg order and class ("tree", "pole", "delta", "rho", "recoil") of every term, written as the
   public arrays diagorder and diagkind so that a calling program can select terms. *)
KCwriteFortran[file_, modname_, A_, amps_List, names_List, header_String, orders_List : {}, kinds_List : {}] := Module[{lines = {}, add, comps, nsp = 4^A,
    argl = "Q, p, k, kp, w, epsin, eps0in, epsout, eps0out, ein, eout, C", decl, ord, knd, dim},
   add[s_] := AppendTo[lines, s];
   dim = "(0:" <> ToString[nsp - 1] <> ", 0:" <> ToString[nsp - 1] <> ")";
   ord = If[orders === {}, ConstantArray[0, Length[amps]], orders];
   knd = If[kinds === {}, ConstantArray["tree", Length[amps]], kinds];
   decl[intentC_] := {
     "    real(dp), intent(in) :: Q(3, nnucl), p(3, nnucl), k(3), kp(3), w",
     "    complex(dp), intent(in) :: epsin(3), eps0in, epsout(3), eps0out, ein(3), eout(3)",
     "    complex(dp), intent(" <> intentC <> ") :: C" <> dim};
   add["!> " <> #] & /@ StringSplit[header, "\n"];
   add["module " <> modname];
   add["  use kc_support"];
   add["  implicit none"];
   add["  private"];
   add["  integer, parameter, public :: nnucl = " <> ToString[A] <> ", ndiag = " <> ToString[Length[amps]]];
   add["  character(len=80), parameter, public :: diagname(ndiag) = [character(len=80) :: &"];
   add["    " <> StringRiffle[("'" <> StringReplace[StringTake[#, UpTo[80]], "'" -> "''"] <> "'") & /@ names, ", &\n    "] <> "]"];
   add["  !> Weinberg order of every term, and its class: tree (one vertex per nucleon), pole (nucleon propagators),"];
   add["  !> delta (Delta(1232) between two vertices), rho (rho exchange), recoil (1/m correction of the energy denominators)"];
   add["  integer, parameter, public :: diagorder(ndiag) = [ &"];
   add["    " <> StringRiffle[StringRiffle[ToString /@ #, ", "] & /@ Partition[ord, UpTo[30]], ", &\n    "] <> "]"];
   add["  character(len=6), parameter, public :: diagkind(ndiag) = [character(len=6) :: &"];
   add["    " <> StringRiffle[StringRiffle[("'" <> # <> "'") & /@ #, ", "] & /@ Partition[knd, UpTo[12]], ", &\n    "] <> "]"];
   add["  public :: amplitude"];
   add["contains"];
   add["  !> i*M of term idiag as coefficients C(ia, ib) of sigma-structure ia and tau-structure ib,"];
   add["  !> ia = sum_i alpha_i 4^(i-1) (alpha_i = 0 unit, 1..3 Pauli x,y,z of nucleon i), ib likewise."];
   add["  subroutine amplitude(idiag, " <> argl <> ")"];
   add["    integer, intent(in) :: idiag"];
   add /@ decl["out"];
   add["    C = (0.0_dp, 0.0_dp)"];
   add["    select case (idiag)"];
   Do[add["    case (" <> ToString[d] <> "); call diagram" <> ToString[d] <> "(" <> argl <> ")"], {d, Length[amps]}];
   add["    end select"];
   add["  end subroutine amplitude"];
   Do[
    add[""];
    add["  subroutine diagram" <> ToString[d] <> "(" <> argl <> ")"];
    add /@ decl["inout"];
    If[AssociationQ[amps[[d]]],
     With[{defs = amps[[d]]["defs"], pieces = amps[[d]]["pieces"]},
      add["    real(dp) :: om(" <> ToString[Max[1, Max[First /@ defs]]] <> ")"];
      add["    complex(dp) :: T" <> dim];
      add["    om = 0.0_dp"];
      Do[add[KCsplitLine["    om(" <> ToString[df[[1]]] <> ") = " <> KCscalarFortran[df[[2]], A], "    "]], {df, defs}];
      Do[
       add["    T = (0.0_dp, 0.0_dp)"];
       comps = KCcomponents[pc[[1]] /. {eps0In -> eps0in, eps0Out -> eps0out}, A];
       Do[add[KCsplitLine["    T(" <> ToString[c[[1]]] <> ", " <> ToString[c[[2]]] <> ") = " <> KCfortranString[c[[3]], A], "    "]], {c, comps}];
       add[KCsplitLine["    C = C + T*(" <> KCscalarFortran[pc[[2]], A] <> ")", "    "]],
       {pc, pieces}]],
     comps = KCcomponents[amps[[d]] /. {eps0In -> eps0in, eps0Out -> eps0out}, A];
     Do[add[KCsplitLine["    C(" <> ToString[c[[1]]] <> ", " <> ToString[c[[2]]] <> ") = C(" <> ToString[c[[1]]] <> ", " <>
          ToString[c[[2]]] <> ") + " <> KCfortranString[c[[3]], A], "    "]], {c, comps}]];
    add["  end subroutine diagram" <> ToString[d]],
    {d, Length[amps]}];
   add["end module " <> modname];
   Export[file, StringRiffle[lines, "\n"] <> "\n", "Text"]];
