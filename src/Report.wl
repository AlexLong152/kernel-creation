(* ::Package:: *)
(* Report.wl  -  LaTeX report.  Sections: what the document contains (table of all contributions by order),
   conventions, one section per order O(q^nu) with the Feynman diagrams of each class and the sets that belong
   together, recoil corrections, boost corrections, one-loop diagrams (integrands), checks; appendix: constants,
   Lagrangians, Feynman rules. *)

(* ---------- atoms -> TeX ---------- *)
KCvecTeX[s_] := Module[{n = ToString[s], m},
   Which[
    StringMatchQ[n, "sigma" ~~ DigitCharacter ..], "\\boldsymbol{\\sigma}_{" <> StringDrop[n, 5] <> "}",
    StringMatchQ[n, "tau" ~~ DigitCharacter ..], "\\boldsymbol{\\tau}_{" <> StringDrop[n, 3] <> "}",
    StringMatchQ[n, "Q" ~~ DigitCharacter ..], "\\boldsymbol{Q}_{" <> StringDrop[n, 1] <> "}",
    StringMatchQ[n, "p" ~~ DigitCharacter ..], "\\boldsymbol{p}_{" <> StringDrop[n, 1] <> "}",
    StringMatchQ[n, "ll" ~~ DigitCharacter ..], "\\boldsymbol{l}_{" <> StringDrop[n, 2] <> "}",
    n == "prel", "\\boldsymbol{p}", n == "pprel", "\\boldsymbol{p}'", n == "Ptot", "\\boldsymbol{P}",
    n == "k", "\\boldsymbol{k}", n == "kp", "\\boldsymbol{k}'",
    n == "epsIn", "\\boldsymbol{\\epsilon}", n == "epsOut", "\\boldsymbol{\\epsilon}'^{*}",
    n == "ein", "\\boldsymbol{e}", n == "eout", "\\boldsymbol{e}'^{*}", n == "e3", "\\hat{\\boldsymbol{e}}_3",
    n == "tauN", "\\boldsymbol{\\tau}", n == "tauT", "\\boldsymbol{\\Theta}", n == "lv", "\\boldsymbol{\\ell}",
    True, n]];
(* superscript s on x; joins with a trailing ^{*} (outgoing polarization) instead of a double superscript *)
KCsupTeX[x_String, s_String] := If[StringEndsQ[x, "^{*}"], StringDrop[x, -1] <> s <> "}", x <> "^{" <> s <> "}"];
(* Cartesian component s of vector t: plain (not bold) symbol *)
KCcompTeX[t_, s_String] := KCsupTeX[StringReplace[KCvecTeX[t], "\\boldsymbol{" ~~ z : Shortest[__] ~~ "}" :> z], s];
KCidxTeX[s_] := Module[{n = ToString[s]},
   Which[n == "ain", "a", n == "aout", "b", StringMatchQ[n, "b" ~~ DigitCharacter ..], "b_{" <> StringDrop[n, 1] <> "}",
    StringMatchQ[n, "c" ~~ DigitCharacter ..], "c_{" <> StringDrop[n, 1] <> "}", True, n]];
(* four-vectors in covariant rules *)
KC4TeX[s_] := Module[{n = ToString[s]},
   Which[StringMatchQ[n, "q" ~~ DigitCharacter ..], "q_{" <> StringDrop[n, 1] <> "}",
    StringMatchQ[n, "pol" ~~ DigitCharacter ..], "\\epsilon_{" <> StringDrop[n, 3] <> "}",
    n == "pN", "p", n == "v", "v", n == "S", "S", True, n]];
KCscalTeX = {gA -> "g_A", F -> "F", M -> "m_\\pi", mN -> "m_N", w -> "\\omega", eps0In -> "\\epsilon_0",
   eps0Out -> "\\epsilon'^{*}_0", kv -> "\\kappa_v", ks -> "\\kappa_s", c1 -> "c_1", c2 -> "c_2", c3 -> "c_3", c4 -> "c_4",
   alpha -> "\\alpha", alpha2 -> "\\alpha_2", e -> "e", gpiND -> "g_{\\pi N\\Delta}", b1 -> "b_1", DeltaM -> "\\Delta", mrho -> "m_\\rho",
   grpp -> "g_{\\rho\\pi\\pi}", grNN -> "g_{\\rho NN}", krho -> "\\kappa_\\rho", Frho -> "F_\\rho", l0 -> "\\ell_0", qabs -> "|\\boldsymbol q|"};

(* epsilon with indices, the 3-axis and vectors: epsilon^{..e..} v^e *)
KCepsTeX[slots_] := Module[{dummies = {"e", "f", "g"}, k = 0, idx, fac = ""},
   idx = Map[Function[sl, Which[
       MatchQ[sl, CartesianIndex[_]], KCidxTeX[sl[[1]]],
       sl === CartesianMomentum[e3], "3",
       True, k++; fac = fac <> KCcompTeX[sl[[1]], dummies[[k]]];
       dummies[[k]]]], slots];
   "\\epsilon^{" <> StringJoin[idx] <> "}" <> fac];

(* replace every tensor structure by an atom zzN and remember its TeX *)
KCatomize[expr_] := Module[{tab = <||>, n = 0, at, y},
   at[tex_] := (If[! KeyExistsQ[tab, tex], n++; tab[tex] = Symbol["zz" <> ToString[n] <> "zz"]]; tab[tex]);
   (* two passes: the commutator rule matches inside a product, whose other factors ReplaceAll would not revisit *)
   y = expr /. Pair[Momentum[SA], Momentum[a_]] Pair[Momentum[SB], Momentum[b_]] :> at["[S\\cdot " <> KC4TeX[a] <> ",S\\cdot " <> KC4TeX[b] <> "]"];
   y = y /. Pair[Momentum[STA], Momentum[a_]] Pair[Momentum[STB], Momentum[b_]] :> at["\\bar T^{\\mu}S^{\\nu}(" <> KC4TeX[a] <> ")_{\\mu}(" <> KC4TeX[b] <> ")_{\\nu}"];
   y = y /. Pair[Momentum[ST], Momentum[a_]] :> at["\\bar T\\cdot " <> KC4TeX[a]];
   y = y /. {
      Pair[Momentum[a_], Momentum[a_]] :> at[KC4TeX[a] <> "^2"],
      Pair[Momentum[a_], Momentum[b : (S | v)]] :> at[KC4TeX[b] <> "\\cdot " <> KC4TeX[a]],
      Pair[Momentum[a_], Momentum[b_]] :> at[KC4TeX[a] <> "\\cdot " <> KC4TeX[b]],
      CartesianPair[CartesianMomentum[e3], CartesianMomentum[t_]] :> at[KCcompTeX[t, "3"]],
      CartesianPair[CartesianMomentum[a_], CartesianMomentum[a_]] :> at[KCsupTeX[KCvecTeX[a], "2"]],
      CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> at["(" <> KCvecTeX[a] <> "\\cdot " <> KCvecTeX[b] <> ")"],
      CartesianPair[CartesianIndex[a_], CartesianMomentum[e3]] :> at["\\delta^{" <> KCidxTeX[a] <> "3}"],
      CartesianPair[CartesianIndex[a_], CartesianMomentum[t_]] :> at[KCcompTeX[t, KCidxTeX[a]]],
      CartesianPair[CartesianIndex[a_], CartesianIndex[b_]] :> at["\\delta^{" <> KCidxTeX[a] <> KCidxTeX[b] <> "}"],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] /; FreeQ[{a, b, c}, e3] :>
       at["[" <> KCvecTeX[a] <> "\\cdot(" <> KCvecTeX[b] <> "\\times " <> KCvecTeX[c] <> ")]"],
      Eps[x_, y_, z_] :> at[KCepsTeX[{x, y, z}]]};
   {y, tab}];

KCtexScalar[x_, tab_] := Module[{s = ToString[TeXForm[x]]},
   s = StringReplace[s, Normal[KeyValueMap[("\\text{" <> SymbolName[#2] <> "}") -> #1 &, tab]]];
   s = StringReplace[s, Normal[KeyValueMap[SymbolName[#2] -> #1 &, tab]]];
   s = StringReplace[s, Table[With[{nm = SymbolName[r[[1]]]}, ("\\text{" <> nm <> "}") -> r[[2]]], {r, Select[KCscalTeX, StringLength[SymbolName[#[[1]]]] > 1 &]}]];
   s = StringReplace[s, RegularExpression["\\\\text\\{om\\}\\((\\d+)\\)"] -> "\\omega_{$1}"];
   (* a power of a squared vector: l^{2}^2 -> l^{4} *)
   s = StringReplace[s, RegularExpression["\\^(?:\\{2\\}|2)\\^\\{?(\\d+)\\}?"] :> "^{" <> ToString[2 ToExpression["$1"]] <> "}"];
   s = StringReplace[s, {RegularExpression["(?<![\\\\a-zA-Z])M(?![a-zA-Z])"] -> "m_\\pi", RegularExpression["(?<![\\\\a-zA-Z])w(?![a-zA-Z])"] -> "\\omega"}];
   s];

(* expression -> list of TeX summands, grouped by spin-isospin structure; a summand whose coefficient is too long
   for one line is returned as a list of lines *)
KCtexTerms[x_, tab_, structQ_, maxlen_ : 85] := Module[{y = Expand[x], terms, groups},
   terms = If[Head[y] === Plus, List @@ y, {y}];
   groups = GatherBy[terms, Times @@ Cases[#, s_Symbol /; structQ[s], {0, 1}] &];
   Map[Function[g, Module[{st = Times @@ Cases[First[g], s_Symbol /; structQ[s], {0, 1}], coef, cs, sts, ls, pre, inner, ps},
       coef = Factor[Total[g]/st];
       cs = KCtexScalar[coef, tab];
       sts = If[st === 1, "", "\\," <> KCtexScalar[st, tab]];
       {pre, inner} = If[Head[coef] === Times && Count[List @@ coef, _Plus] >= 1,
         With[{pl = Last[SortBy[Cases[List @@ coef, _Plus], LeafCount]]}, {coef/pl, pl}], {1, coef}];
       Which[
        Head[inner] === Plus && KCvis[cs] + KCvis[sts] > maxlen,
        ps = KCtexScalar[pre, tab]; ps = Which[ps === "1", "", ps === "-1", "-", True, ps];
        (* a long factor in front of the bracket gets a line of its own *)
        If[KCvis[ps] > 40,
         ls = KCwrap[KCtexScalar[#, tab] & /@ (List @@ Expand[inner]), maxlen - 6];
         ls = Join[{ps <> "\\times", "\\big(" <> First[ls]}, Rest[ls]],
         ls = KCwrap[KCtexScalar[#, tab] & /@ (List @@ Expand[inner]), Max[maxlen - KCvis[ps] - 10, 30]];
         ls = Join[{ps <> "\\big(" <> First[ls]}, Rest[ls]]];
        ls[[-1]] = ls[[-1]] <> "\\big)";
        If[KCvis[ls[[-1]]] + KCvis[sts] > maxlen, Append[ls, sts], ls /. {l___, last_} :> {l, last <> sts}],
        st === 1, cs,
        True, If[Head[coef] === Plus, "\\big(" <> cs <> "\\big)", If[cs === "1", "", If[cs === "-1", "-", cs]]] <> sts]]], groups]];

(* approximate printed width of a TeX string *)
KCvis[t_String] := StringLength[StringReplace[t, {RegularExpression["\\\\(boldsymbol|big|Big|frac|left|right|,|quad|text)"] -> "",
     "\\cdot" -> "xxx", RegularExpression["\\\\[a-zA-Z]+"] -> "x", RegularExpression["[{}^_ ]"] -> ""}]];

(* join summands into lines of about maxlen characters; list summands are kept on lines of their own *)
KCwrap[summands_List, maxlen_ : 85] := Module[{lines = {}, cur = "", s, sgn},
   sgn[t_, first_] := If[first || StringStartsQ[t, "-"], t, "+" <> t];
   Do[
    If[ListQ[t],
     If[cur =!= "", AppendTo[lines, cur]];
     lines = Join[lines, MapIndexed[If[#2[[1]] == 1, sgn[#1, lines === {}], #1] &, t]]; cur = "",
     s = sgn[t, cur === "" && lines === {}];
     If[KCvis[cur] + KCvis[s] > maxlen && cur =!= "", AppendTo[lines, cur]; cur = sgn[t, False], cur = cur <> s]],
    {t, summands}];
   If[cur =!= "", AppendTo[lines, cur]];
   lines];

KCtexAmp[x_, lhs_String, maxlen_ : 78, pre_String : ""] := Module[{num, den, y, tab, isStruct, summ, lines, dtex},
   {y, tab} = KCatomize[x];
   isStruct[s_] := KeyExistsQ[Association[Reverse /@ Normal[tab]], s] &&
     StringContainsQ[Association[Reverse /@ Normal[tab]][s], "sigma" | "tau" | "\\tau" | "\\delta" | "\\epsilon^{" | "Theta" | "bar T"];
   y = Together[y]; num = Numerator[y]; den = Denominator[y];
   If[StringStartsQ[KCtexScalar[Factor[den], tab], "-"], num = -num; den = -den];
   summ = KCtexTerms[num, tab, isStruct, maxlen];
   lines = KCwrap[summ, maxlen];
   dtex = If[den === 1, "", "\\frac{1}{" <> KCtexScalar[Factor[den], tab] <> "}"];
   (* an equation of more than 30 lines must be able to break across pages: align instead of split *)
   With[{long = Length[lines] > 30},
    With[{br = If[long, "\\notag\\\\\n &\\quad ", "\\\\\n &\\quad "]},
     If[long, "\\begin{align}\n", "\\begin{equation}\n\\begin{split}\n"] <> lhs <> " &= " <> pre <> dtex <> If[Length[lines] > 1 || dtex =!= "", "\\Big[", ""] <>
      If[dtex =!= "" && KCvis[dtex] + KCvis[lines[[1]]] > maxlen - 12, br, ""] <> lines[[1]] <>
      StringJoin[(br <> # &) /@ Rest[lines]] <> If[Length[lines] > 1 || dtex =!= "", "\\Big]", ""] <>
      If[long, "\n\\end{align}", "\n\\end{split}\n\\end{equation}"]]]];

(* ---------- display variables: momenta of the internal pion lines ---------- *)
(* pair variables of the two-body density code (varsub-2n-core, varsub-PiPhotoThresh.2n):
   p_1 = P/2 + p, p_2 = P/2 - p, p_1' = P/2 + (k-k')/2 + p', p_2' = P/2 + (k-k')/2 - p'  =>  Q_1 = p'-p+(k-k')/2, Q_2 = p-p'+(k-k')/2 *)
KCpairSub[A_, kk_] := If[A == 2, {Q1 -> pprel - prel + (kk["k"] - kk["kp"])/2, Q2 -> prel - pprel + (kk["k"] - kk["kp"])/2}, {}];

(* returns {amplitude in display variables, TeX definitions of the l_j, edge -> {label TeX, reversed?}} *)
KCdisplayVars[d_, A_, kin_Association, post_List : {}] := Module[{P = d["P"], ed = d["edges"], kk = Join[$KCkinDefault, kin], ksub, internal,
    sol = {}, defs = {}, j = 0, amp = d["amp"], qs, back = {}, chk, lab = <||>, QA, restoreQA, labelOf, alias = {}, reserved},
   ksub = {w$ -> kk["w"], kin$ -> kk["k"], kout$ -> kk["kp"]};
   QA = KCsym["Q", A];
   If[kk["elimQ"], AppendTo[ksub, QA -> kk["k"] - kk["kp"] - Sum[KCsym["Q", i], {i, A - 1}]]];
   restoreQA = If[kk["elimQ"], {QA -> (QA /. ksub)}, {}];
   qs = Table[KCsym["Q", i], {i, If[kk["elimQ"], A - 1, A]}];
   internal = Select[ed, Max[#] <= A + P &];
   (* label of a line from its momentum: arrow reversed when every term is negative *)
   labelOf[x_] := Module[{t = Expand[x], terms, neg},
     terms = If[Head[t] === Plus, List @@ t, {t}];
     neg = t =!= 0 && AllTrue[terms, Function[term, With[{sy = Select[Variables[term], ! NumericQ[#] &]},
          If[sy === {}, term, term/First[sy]] < 0]]];
     {KCvecTeXsum[If[neg, -t, t]], neg}];
   (* Q's carried directly by a line stay variables of the display *)
   reserved = Select[qs, Function[q, AnyTrue[internal, MemberQ[{q, -q}, Expand[KCedgeFlow[ed, #, A, P][[2]] /. ksub]] &]]];
   Do[Module[{fl = Expand[KCedgeFlow[ed, edg, A, P] /. ksub], vec, en, cand, l, sgnQA},
      en = fl[[1]]; vec = Expand[fl[[2]] /. sol];
      cand = Select[qs, MemberQ[{1, -1}, Coefficient[vec, #]] && FreeQ[sol[[All, 1]], #] && ! MemberQ[reserved, #] &];
      sgnQA = If[kk["elimQ"], Simplify[vec/Expand[(QA /. ksub) /. sol]], 0];
      Which[
       MemberQ[{1, -1}, sgnQA] && cand === {} && (qs === {} || ! MemberQ[{1, -1}, Simplify[vec/First[qs]]]),
       (* Q_A on a line, but the independent Q's are taken: name it Q_A for display only *)
       AppendTo[alias, {QA, sgnQA vec, en}]; lab[edg] = labelOf[sgnQA QA],
       MemberQ[{1, -1}, sgnQA] && cand =!= {},
       (* the line carries the eliminated Q_A itself: write it as Q_A *)
       sol = Join[sol /. (cand[[1]] -> Solve[vec == sgnQA QA, cand[[1]]][[1, 1, 2]]),
         {cand[[1]] -> Expand[Solve[vec == sgnQA QA, cand[[1]]][[1, 1, 2]]]}];
       lab[edg] = labelOf[sgnQA QA],
       cand =!= {} && vec =!= cand[[1]] && vec =!= -cand[[1]],
       j++; l = Symbol["ll" <> ToString[j]]; AppendTo[back, l -> Expand[fl[[2]] /. ksub]];
       AppendTo[defs, KCvecTeX[l] <> "=" <> KCvecTeXsum[Expand[fl[[2]] /. ksub /. restoreQA]] <>
         If[A == 2, "=" <> KCvecTeXsum[Expand[fl[[2]] /. ksub /. KCpairSub[A, kk]]], ""] <>
         If[en =!= 0, "$, $" <> StringReplace[KCvecTeX[l], "\\boldsymbol{l}" -> "l"] <> "^0=" <> KCtexScalar[en, <||>], ""]];
       sol = Join[sol /. (cand[[1]] -> Solve[vec == l, cand[[1]]][[1, 1, 2]]), {cand[[1]] -> Expand[Solve[vec == l, cand[[1]]][[1, 1, 2]]]}];
       lab[edg] = {KCvecTeX[l], False},
       (* dependent line: named only for display (its propagator is written with l_j) *)
       cand === {} && Length[Variables[vec]] > 1,
       j++; l = Symbol["ll" <> ToString[j]]; AppendTo[back, l -> Expand[fl[[2]] /. ksub]];
       AppendTo[defs, KCvecTeX[l] <> "=" <> KCvecTeXsum[vec] <>
         If[A == 2, "=" <> KCvecTeXsum[Expand[fl[[2]] /. ksub /. KCpairSub[A, kk]]], ""] <>
         If[en =!= 0, "$, $" <> StringReplace[KCvecTeX[l], "\\boldsymbol{l}" -> "l"] <> "^0=" <> KCtexScalar[en, <||>], ""]];
       AppendTo[alias, {l, vec, en}];
       lab[edg] = {KCvecTeX[l], False},
       True, lab[edg] = labelOf[vec]]],
    {edg, internal}];
   If[sol =!= {}, amp = Expand[Expand[EpsEvaluate[ExpandScalarProduct[MomentumExpand[amp /. CartesianMomentum[x_] :> CartesianMomentum[Expand[x /. sol]]]]]] /. post]];
   (* the display form must equal the stored amplitude *)
   If[sol =!= {},
    chk = Expand[EpsEvaluate[ExpandScalarProduct[MomentumExpand[amp /. CartesianMomentum[x_] :>
            CartesianMomentum[Expand[x /. back /. restoreQA]]]]] /. post];
    If[Together[chk - Expand[d["amp"]]] =!= 0, Print["report: display variables failed for diagram ", d["id"], "; using Q's"];
     Return[{d["amp"], {}, Association[# -> {"", False} & /@ internal]}]]];
   (* write the propagators of the dependent lines with their names *)
   If[alias =!= {}, Module[{y = Together[amp], num, den, fl, sq},
      sq[v_] := Expand[ExpandScalarProduct[CartesianPair[CartesianMomentum[v], CartesianMomentum[v]]]];
      num = Numerator[y]; den = Denominator[y];
      fl = FactorList[den];
      den = Times @@ Table[Module[{f = Expand[ExpandScalarProduct[fac[[1]]]], rep = fac[[1]]},
          Do[With[{t = Expand[Expand[sq[al[[2]]] + M^2 - al[[3]]^2] /. post], tl = CartesianPair[CartesianMomentum[al[[1]]], CartesianMomentum[al[[1]]]] + M^2 - al[[3]]^2},
             Which[Expand[f - t] === 0, rep = tl, Expand[f + t] === 0, rep = -tl]], {al, alias}];
          rep^fac[[2]]], {fac, fl}];
      amp = num/den]];
   {amp, defs, lab}];
KCvecTeXsum[x_] := Module[{t = Expand[x], terms},
   terms = If[Head[t] === Plus, List @@ t, {t}];
   terms = SortBy[terms, With[{sy = Select[Variables[#], ! NumericQ[#] &]}, If[sy === {}, 99, Position[$KCvecOrder, First[sy]] /. {{{n_}} :> n, {} -> 50}]] &];
   StringJoin[MapIndexed[Function[{term, pos}, Module[{sy, c, cs},
        sy = Select[Variables[term], ! NumericQ[#] &]; c = If[sy === {}, term, term/First[sy]];
        cs = Which[Abs[c] === 1, "", IntegerQ[Abs[c]], ToString[Abs[c]], True, "\\tfrac{" <> ToString[Numerator[Abs[c]]] <> "}{" <> ToString[Denominator[Abs[c]]] <> "}"];
       (If[c < 0, "-", If[pos[[1]] > 1, "+", ""]]) <> cs <> If[sy === {}, "", KCvecTeX[First[sy]]]]], terms]]];
$KCvecOrder = {Ptot, prel, pprel, Q1, Q2, Q3, Q4, Q5, Q6, k, kp};

(* ---------- diagram drawing (TikZ) ---------- *)
(* labels: edge -> {TeX, reversed}; names: {in TeX, out TeX} of the probes.  Draws trees, Delta segments (double
   line), rho lines (zigzag) and graphs with a loop (two lines between the same vertices are bent, a line that
   returns to its vertex is an arc). *)
KCtikz[d_, A_, probes_, labels_, names_] := Module[{P = d["P"], ed = d["edges"], bl = d["blocks"], nin, nout, pos = <||>, out = {}, ydist,
    pt, xmin, xmax, et = Lookup[d, "etype", <||>], segs = Lookup[d, "segs", {}], slot, placed, todo, guard = 0},
   nin = A + P + 1; nout = A + P + 2;
   ydist = If[P > 0, 2.4, 1.8];
   pt[{x_, y_}] := "(" <> ToString[NumberForm[N[x], {4, 2}]] <> "," <> ToString[NumberForm[N[y], {4, 2}]] <> ")";
   Do[With[{m = Length[bl[[i]]]}, Do[pos[{i, j}] = {1.6 (j - (m + 1)/2), -ydist (i - 1)}, {j, m}]], {i, A}];
   (* where the end s of an edge sits *)
   slot[e_, s_] := With[{n = e[[s]]}, If[n <= A, pos[{n, First[FirstPosition[bl[[n]], If[e[[1]] === e[[2]], KCend[e, s], e]]]}], pos[n]]];
   (* meson vertices: next to the nucleon vertices they are joined to, then next to each other *)
   todo = Range[A + 1, A + P];
   While[todo =!= {} && guard++ < 20,
    Do[Module[{nb = Select[ed, MemberQ[#[[1 ;; 2]], n] && #[[1]] =!= #[[2]] &], pts, nuc, off = 0.9 (n - A - (P + 1)/2)},
       nuc = Flatten[Table[With[{s = If[e[[1]] === n, 2, 1]}, If[e[[s]] <= A, {slot[e, s]}, {}]], {e, nb}], 1];
       pts = If[nuc =!= {}, nuc, Flatten[Table[With[{o = If[e[[1]] === n, e[[2]], e[[1]]]}, If[KeyExistsQ[pos, o], {pos[o]}, {}]], {e, nb}], 1]];
       Which[
        nuc =!= {} && Length[Union[Last /@ nuc]] > 1, pos[n] = Mean[nuc] + {2.0, 0},
        (* joined to one nucleon: above the line for one nucleon, else between the lines *)
        nuc =!= {}, pos[n] = Mean[nuc] + {off, Which[A == 1, 1.3, nuc[[1, 2]] > -0.01, -ydist/2, True, ydist/2]},
        pts =!= {} && guard > 1, pos[n] = Mean[pts] + {off + 0.6, 1.0}]],
     {n, todo}];
    todo = Select[todo, ! KeyExistsQ[pos, #] &]];
   Do[pos[n] = {0.9 (n - A), 1.5}, {n, todo}];
   xmin = Min[First /@ Values[pos]] - 2.4; xmax = Max[First /@ Values[pos]] + 2.4;
   AppendTo[out, "\\begin{tikzpicture}[scale=0.9,every node/.style={font=\\small}]"];
   Do[With[{y = -ydist (i - 1), si = ToString[i]},
      AppendTo[out, "\\draw[nucleon] " <> pt[{xmin, y}] <> " node[left]{$\\boldsymbol p_{" <> si <> "}$} -- " <> pt[{xmax, y}] <>
        " node[right]{$\\boldsymbol p_{" <> si <> "}'$};"];
      If[Length[segs] >= i, Do[If[segs[[i, j]] === "D", AppendTo[out, "\\draw[delta] " <> pt[pos[{i, j}]] <> " -- node[above]{$\\Delta$} " <> pt[pos[{i, j + 1}]] <> ";"]], {j, Length[segs[[i]]]}]]], {i, A}];
   Do[Module[{u = e[[1]], v = e[[2]], pu, pv, t, sty = If[Lookup[et, Key[e], "pi"] === "rho", "rho", "scalar"]},
      Which[
       v == nin || v == nout, Module[{pn, ext, up},
        pn = slot[e, 1];
        If[u <= A,
         up = If[A > 1 && u == A, -1, 1];
         ext = pn + If[v == nin, {-1.7, 0.9 up}, {1.7, 0.9 up}],
         up = If[pn[[2]] >= -ydist (A - 1)/2, 1, -1];
         ext = If[A == 1, pn + If[v == nin, {-1.4, 0.9}, {1.4, 0.9}], {pn[[1]] + If[v == nin, 0.9, 1.7], If[up > 0, 1.0, -ydist (A - 1) - 1.0]}]];
        t = If[v == nin, probes[[1]], probes[[2]]];
        AppendTo[out, "\\draw[" <> If[t === "A", "photon", "scalar"] <> "] " <> pt[ext] <> " node[" <> If[up > 0, "above", "below"] <> If[v == nin, " left", " right"] <> ",inner sep=1pt]{$" <>
          If[v == nin, names[[1]], names[[2]]] <> "$} -- " <> pt[pn] <> ";"]],
       u === v, Module[{p1 = slot[e, 1], p2 = slot[e, 2], lb = Lookup[labels, Key[e], {"", False}], dn = u <= A && u > 1},
        AppendTo[out, If[p1 === p2,
          "\\draw[" <> sty <> "] " <> pt[p1] <> " to[out=" <> If[dn, "-60", "60"] <> ",in=" <> If[dn, "-120", "120"] <> ",min distance=1.4cm] node[" <> If[dn, "below", "above"] <> "]{$" <> lb[[1]] <> "$} " <> pt[p2] <> ";",
          "\\draw[" <> sty <> ",flow] " <> pt[p1] <> " to[out=" <> If[dn, "-90", "90"] <> ",in=" <> If[dn, "-90", "90"] <> ",looseness=1.6] node[" <> If[dn, "below", "above"] <> "]{$" <> lb[[1]] <> "$} " <> pt[p2] <> ";"]]],
       True,
       pu = slot[e, 1]; pv = slot[e, 2];
       With[{lb = Lookup[labels, Key[e], {"", False}], bend = If[Length[e] == 3, If[e[[3]] === "a", "to[bend left=35] ", "to[bend right=35] "], "-- "]},
        If[lb[[2]] && Length[e] == 2, {pu, pv} = {pv, pu}];
        AppendTo[out, "\\draw[" <> sty <> ",flow] " <> pt[pu] <> " " <> bend <> "node[" <> If[Length[e] == 3, If[e[[3]] === "a", "left", "right"], "right,xshift=2pt"] <> "]{$" <> lb[[1]] <> "$} " <> pt[pv] <> ";"]]]], {e, ed}];
   Do[Do[With[{p = pos[{i, j}]}, AppendTo[out, If[d["parts"][[i, j]] === "NLO",
        "\\fill " <> pt[p] <> " +(-0.1,-0.1) rectangle +(0.1,0.1);", "\\fill " <> pt[p] <> " circle (0.08);"]]], {j, Length[bl[[i]]]}], {i, A}];
   Do[AppendTo[out, "\\fill " <> pt[pos[n]] <> " circle (0.08);"], {n, A + 1, A + P}];
   AppendTo[out, "\\end{tikzpicture}"];
   StringRiffle[out, "\n"]];

(* ---------- vertex list ---------- *)
(* {"N" | "ND" | "M", leg types, "LO" | "NLO"} of every vertex of the diagrams *)
KCvertexKeys[diags_, A_, probes_] := Module[{keys = {}},
   Do[Module[{P = d["P"], ed = d["edges"], nin, nout, typ, et = Lookup[d, "etype", <||>], segs = Lookup[d, "segs", {}], srt},
      nin = A + P + 1; nout = A + P + 2;
      srt[l_] := SortBy[l, Position[$KCtypeOrder, #][[1, 1]] &];
      (* types of the legs that the line he (an edge, or KCend[edge, s]) gives to the vertex at node n *)
      typ[n_, he_] := Module[{e = he /. KCend[x_, _] :> x, ss, ty},
        ty[s_] := With[{o = e[[3 - s]]}, Which[o == nin, probes[[1]], o == nout, probes[[2]], True, Lookup[et, Key[e], "pi"]]];
        ss = Which[Head[he] === KCend, {he[[2]]}, e[[1]] === e[[2]], {1, 2}, e[[1]] === n, {1}, True, {2}];
        ty /@ ss];
      Do[Do[With[{tr = Length[segs] >= i && ((j <= Length[segs[[i]]] && segs[[i, j]] === "D") || (j > 1 && segs[[i, j - 1]] === "D"))},
         AppendTo[keys, {If[tr, "ND", "N"], srt[Flatten[typ[i, #] & /@ d["blocks"][[i, j]]]], d["parts"][[i, j]]}]],
        {j, Length[d["blocks"][[i]]]}], {i, A}];
      Do[AppendTo[keys, {"M", srt[Flatten[typ[n, #] & /@ Select[ed, MemberQ[#[[1 ;; 2]], n] &]]], "LO"}], {n, A + 1, A + P}]],
    {d, diags}];
   SortBy[DeleteDuplicates[keys], {#[[1]], #[[3]], Length[#[[2]]], #[[2]]} &]];

KClegsTeX[legs_] := StringRiffle[MapIndexed[With[{j = ToString[#2[[1]]]}, Which[
       #1 === "pi", "\\pi(q_{" <> j <> "},b_{" <> j <> "})",
       #1 === "rho", "\\rho(q_{" <> j <> "},\\epsilon_{" <> j <> "},b_{" <> j <> "})",
       True, "\\gamma(q_{" <> j <> "},\\epsilon_{" <> j <> "})"]] &, legs], ",\\ "];

(* ---------- texts ---------- *)
$KCprobeTeX = <|"photon" -> {"\\gamma(\\boldsymbol k,\\boldsymbol\\epsilon)", "\\gamma(\\boldsymbol k',\\boldsymbol\\epsilon')"},
   "pion" -> {"\\pi^a(\\boldsymbol k)", "\\pi^b(\\boldsymbol k')"}, "pion0" -> {"\\pi^0(\\boldsymbol k)", "\\pi^0(\\boldsymbol k')"},
   "pion+" -> {"\\pi^+(\\boldsymbol k)", "\\pi^+(\\boldsymbol k')"}, "pion-" -> {"\\pi^-(\\boldsymbol k)", "\\pi^-(\\boldsymbol k')"}|>;

(* the classes of contributions: name, where they come from, explanation for the section that lists them.
   The same texts (without TeX) are printed by the driver: $KCclassPlain *)
$KCclassOrder = {"tree", "pole", "delta", "rho", "recoil", "loop"};
$KCclassName = <|"tree" -> "Diagrams with one vertex on each nucleon", "pole" -> "Nucleon-pole terms",
   "delta" -> "$\\Delta(1232)$ terms", "rho" -> "$\\rho$-meson exchange", "recoil" -> "Recoil corrections", "loop" -> "One-loop diagrams",
   "boost" -> "Boost corrections"|>;
$KCclassShort = <|"tree" -> "diagrams with one vertex per nucleon", "pole" -> "nucleon-pole terms", "delta" -> "$\\Delta(1232)$ terms", "rho" -> "$\\rho$-exchange terms"|>;
$KCclassOrigin = <|
   "tree" -> "Feynman diagrams, one vertex per nucleon",
   "pole" -> "Feynman diagrams with static nucleon propagators $\\pm1/\\omega$",
   "delta" -> "Feynman diagrams with a $\\Delta$ propagator $1/(\\pm\\omega-\\Delta)$",
   "rho" -> "Feynman diagrams with a $\\rho$ line",
   "recoil" -> "not a Feynman rule: kinetic energies $\\boldsymbol p^2/2m_N$ in the energy denominators of the diagrams of the order below",
   "loop" -> "Feynman diagrams with one closed loop",
   "boost" -> "not a diagram: the one-nucleon amplitude taken from its c.m.\\ frame to a moving nucleon"|>;
$KCclassPlain = <|
   "tree" -> "one vertex on every nucleon, joined by pion lines: the Feynman rules of L_piN^(1) (order 2A-1), plus one vertex of L_piN^(2) (1/m, c_i, kappa) per further order",
   "pole" -> "a nucleon has several vertices joined by static propagators +-1/omega; the orders of the vertices are separate terms and only their sum is a Feynman amplitude; time orders with a propagator of zero energy are iterations of the potential and are left out",
   "delta" -> "as the nucleon-pole terms with a Delta(1232) between two vertices, propagator 1/(+-omega - Delta); if they are used, the constants c_i must be the ones without the Delta contribution",
   "rho" -> "a pion line replaced by a rho(770); counted two orders higher than the pion line; doubles what the constants of the higher-order Lagrangians contain",
   "recoil" -> "not a Feynman rule: each static diagram of the order below is written as a sum of time orders and the kinetic energies p^2/2m of the nucleons are put into the energy denominators, to first order in 1/m",
   "loop" -> "one closed loop, leading-order vertices; given as integrands with the integral over the loop momentum explicit; the integrals are not evaluated",
   "boost" -> "not a diagram: the one-nucleon amplitude in its c.m. frame, used for a nucleon that moves in the nucleus"|>;

KCclassText["tree", A_] := "Every nucleon takes part through one vertex; the vertices are joined by pion lines and by vertices of $\\mathcal L_{\\pi\\pi}^{(2)}$. " <>
   "At the lowest order, $\\nu=2A-1=" <> ToString[2 A - 1] <> "$, all vertices are from $\\mathcal L_{\\pi N}^{(1)}$; one order higher one of them is from " <>
   "$\\mathcal L_{\\pi N}^{(2)}$ (a square in the drawing): the $1/m_N$ corrections of the vertices, the constants $c_i$ and the anomalous magnetic moments.";
KCclassText["pole", A_] := "A nucleon has two or more vertices, joined by the static propagator $i/(v\\cdot l+i0)$. Between two of its vertices the nucleon is off its energy shell by " <>
   "the energy of the probe, so the propagators are $\\pm1/\\omega$, which gives these terms their name. A further vertex of $\\mathcal L_{\\pi N}^{(1)}$ with its propagator does not change the order. " <>
   "Every order of the vertices on a nucleon is listed as a diagram of its own. Two orders of a pair of vertices have propagators of opposite sign and cancel in part; " <>
   "only the sum over the orders is a Feynman amplitude (the sets are named below), so these diagrams have to be kept or dropped together. " <>
   "A time order with a propagator of zero energy has the nucleons on their energy shell between two interactions; it is an iteration of the potential, is contained in the wave functions, and is left out. " <>
   "The corrections of order $1/m_N$ to the propagators $\\pm1/\\omega$ are not vertices of the Lagrangian here: they are recoil corrections (\\cref{sec:recoil}).";
KCclassText["delta", A_] := "The nucleon-pole terms with the nucleon between two vertices replaced by a $\\Delta(1232)$ (double line): propagator $i/(v\\cdot l-\\Delta+i0)$ with $\\Delta=m_\\Delta-m_N$, " <>
   "vertices from $\\mathcal L_{\\pi N\\Delta}$ and $\\mathcal L_{\\gamma N\\Delta}$ (\\cref{sec:lagrangians}). They are counted like the nucleon-pole terms ($\\Delta\\sim q$, small-scale expansion); " <>
   "the $\\gamma N\\Delta$ coupling $b_1$ counts like a vertex of $\\mathcal L_{\\pi N}^{(2)}$. " <>
   "In the theory without $\\Delta$ the same physics is in the constants $c_2$, $c_3$, $c_4$ (for static pions the $\\Delta$ terms of $\\pi N$ scattering equal the $c_3$, $c_4$ vertex with " <>
   "$c_3=-2c_4=-4g_{\\pi N\\Delta}^2/9\\Delta$). \\emph{If these terms are added, the $c_i$ have to be the values from which the $\\Delta$ contribution has been removed; with the usual $c_i$ the $\\Delta$ is counted twice.} " <>
   "Couplings of two $\\Delta$s are not included, so a $\\Delta$ line has exactly one vertex at each end.";
KCclassText["rho", A_] := "A pion line is replaced by a $\\rho(770)$ (zigzag line), with the couplings of \\cref{sec:lagrangians}. A $\\rho$ line counts two orders higher than a pion line " <>
   "($1/m_\\rho^2$ in place of $1/q^2$). In the theory without $\\rho$ its effect is in the constants of the Lagrangians of higher order; these terms are a model for those constants and must not be added to an amplitude that already contains them.";

(* ---------- kinematics ---------- *)
KCkinematicsTeX[A_, pin_, pout_, kinMode_] := Module[{t = {}, add},
   add[x_] := AppendTo[t, x];
   add["The incoming probe $" <> $KCprobeTeX[pin][[1]] <> "$ has energy $\\omega$ and momentum $\\boldsymbol k$; the outgoing probe $" <>
     $KCprobeTeX[pout][[2]] <> "$ has momentum $\\boldsymbol k'$. The nucleons are static, so they absorb no energy and the outgoing probe also has energy $\\omega$" <>
     If[kinMode === "threshold", ". At threshold $\\omega=m_\\pi$, and pion probes are at rest ($\\boldsymbol k=0$ for an incoming, $\\boldsymbol k'=0$ for an outgoing pion).", "."]];
   If[A == 2,
    add["The nucleon momenta are those of the two-body density code (\\texttt{varsub-2n-core} and \\texttt{varsub-PiPhotoThresh.2n}). " <>
      "With $\\boldsymbol p$ and $\\boldsymbol p'$ the relative momenta of the active pair before and after the reaction and $\\boldsymbol P$ the total momentum of the pair before it,"];
    add["\\begin{equation}\\begin{aligned}\n\\boldsymbol p_1 &= \\tfrac12\\boldsymbol P+\\boldsymbol p, &\\qquad \\boldsymbol p_1' &= \\tfrac12\\boldsymbol P+\\tfrac12(\\boldsymbol k-\\boldsymbol k')+\\boldsymbol p',\\\\\n" <>
      "\\boldsymbol p_2 &= \\tfrac12\\boldsymbol P-\\boldsymbol p, & \\boldsymbol p_2' &= \\tfrac12\\boldsymbol P+\\tfrac12(\\boldsymbol k-\\boldsymbol k')-\\boldsymbol p'.\n\\end{aligned}\\label{eq:nucleonmomenta}\\end{equation}"];
    add["The momenta transferred to the nucleons, $\\boldsymbol Q_i=\\boldsymbol p_i'-\\boldsymbol p_i$, are"];
    add["\\begin{equation}\n\\boldsymbol Q_1=\\boldsymbol p'-\\boldsymbol p+\\tfrac12(\\boldsymbol k-\\boldsymbol k'),\\qquad " <>
      "\\boldsymbol Q_2=\\boldsymbol p-\\boldsymbol p'+\\tfrac12(\\boldsymbol k-\\boldsymbol k'),\\qquad \\boldsymbol Q_1+\\boldsymbol Q_2=\\boldsymbol k-\\boldsymbol k'.\\label{eq:transfers}\n\\end{equation}"];
    add["In this notation the pion exchanged between the nucleons in the code carries $\\boldsymbol q=\\boldsymbol p-\\boldsymbol p'+\\tfrac12(\\boldsymbol k+\\boldsymbol k')=\\boldsymbol k-\\boldsymbol Q_1$ " <>
      "(\\texttt{calculateQs}), which reduces to $\\boldsymbol p-\\boldsymbol p'+\\boldsymbol k/2$ at threshold. The amplitudes below are written in $\\boldsymbol Q_i$, $\\boldsymbol p_i$, " <>
      "$\\boldsymbol k$, $\\boldsymbol k'$ and the momenta $\\boldsymbol l_j$ of the internal pion lines; every $\\boldsymbol l_j$ is given in terms of " <>
      "$\\boldsymbol p$, $\\boldsymbol p'$, $\\boldsymbol k$, $\\boldsymbol k'$ beneath its diagram, and arrows in the drawings show the direction of each momentum."],
    add["Nucleon $i$ has incoming momentum $\\boldsymbol p_i$ and outgoing momentum $\\boldsymbol p_i'$; $\\boldsymbol Q_i=\\boldsymbol p_i'-\\boldsymbol p_i$ is the momentum transferred to it, " <>
      "with $\\sum_i\\boldsymbol Q_i=\\boldsymbol k-\\boldsymbol k'$. The momenta $\\boldsymbol l_j$ of internal pion lines are given beneath each diagram, " <>
      "arrows in the drawings show their direction." <> If[A >= 3, " (For $A\\ge3$ the relation of $\\boldsymbol p_i$, $\\boldsymbol p_i'$ to the Jacobi momenta of the density code is not yet fixed here.)", ""]]];
   StringRiffle[t, "\n\n"]];

(* ---------- appendix: constants and Lagrangians ---------- *)
(* default values of kc_support.f90 *)
KCsupportValues[file_] := Module[{txt = If[FileExistsQ[file], Import[file, "Text"], ""]},
   Association[StringCases[txt, n : (WordCharacter ..) ~~ " = " ~~ v : (("-" | "") ~~ (DigitCharacter | ".") .. ~~ (("e" ~~ ("-" | "") ~~ DigitCharacter ..) | "")) ~~ "_dp" :> (n -> v)]]];
(* {symbol, TeX, Fortran name, unit, meaning, Lagrangian} *)
$KCconstants = {
   {F, "F", "F", "MeV", "pion decay constant", "$\\mathcal L_{\\pi\\pi}^{(2)}$"},
   {M, "m_\\pi", "M", "MeV", "pion mass", "$\\mathcal L_{\\pi\\pi}^{(2)}$"},
   {e, "e", "e", "", "proton charge, $e^2/4\\pi=\\alpha_{\\rm em}$", "external field"},
   {gA, "g_A", "gA", "", "axial coupling of the nucleon", "$\\mathcal L_{\\pi N}^{(1)}$"},
   {mN, "m_N", "mN", "MeV", "nucleon mass", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {c1, "c_1", "c1", "MeV$^{-1}$", "low-energy constant", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {c2, "c_2", "c2", "MeV$^{-1}$", "low-energy constant", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {c3, "c_3", "c3", "MeV$^{-1}$", "low-energy constant", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {c4, "c_4", "c4", "MeV$^{-1}$", "low-energy constant", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {kv, "\\kappa_v", "kv", "", "isovector anomalous magnetic moment", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {ks, "\\kappa_s", "ks", "", "isoscalar anomalous magnetic moment", "$\\mathcal L_{\\pi N}^{(2)}$"},
   {alpha, "\\alpha", "alpha", "", "parametrization of the pion field (no observable depends on it)", "pion field"},
   {DeltaM, "\\Delta", "DeltaM", "MeV", "$m_\\Delta-m_N$", "$\\mathcal L_\\Delta$"},
   {gpiND, "g_{\\pi N\\Delta}", "gpiND", "", "$\\pi N\\Delta$ coupling, $h_A/2$", "$\\mathcal L_{\\pi N\\Delta}$"},
   {b1, "b_1", "b1", "", "$\\gamma N\\Delta$ (M1) coupling", "$\\mathcal L_{\\gamma N\\Delta}$"},
   {mrho, "m_\\rho", "mrho", "MeV", "$\\rho$ mass", "$\\mathcal L_\\rho$"},
   {grpp, "g_{\\rho\\pi\\pi}", "grpp", "", "$\\rho\\pi\\pi$ coupling (from the width)", "$\\mathcal L_{\\rho\\pi\\pi}$"},
   {grNN, "g_{\\rho NN}", "grNN", "", "$\\rho NN$ vector coupling (universality: $g_{\\rho\\pi\\pi}$)", "$\\mathcal L_{\\rho N}$"},
   {krho, "\\kappa_\\rho", "krho", "", "tensor-to-vector ratio of the $\\rho NN$ coupling", "$\\mathcal L_{\\rho N}$"},
   {Frho, "F_\\rho", "Frho", "MeV", "$\\gamma\\rho$ coupling (from the width to $e^+e^-$)", "$\\mathcal L_{\\gamma\\rho}$"}};

KCconstantsTeX[used_List, supportFile_] := Module[{vals = KCsupportValues[supportFile], rows},
   rows = Map[Function[c, "$" <> c[[2]] <> "$ & \\texttt{" <> c[[3]] <> "} & " <> Lookup[vals, c[[3]], "--"] <> If[c[[4]] === "", "", "~" <> c[[4]]] <> " & " <> c[[5]] <> " & " <>
       c[[6]] <> " & " <> If[MemberQ[used, c[[1]]], "yes", "--"] <> "\\\\"], $KCconstants];
   "The constants of the Lagrangians of \\cref{sec:lagrangians}, their names in the Fortran module \\texttt{kc\\_support} with the default values there, and whether an amplitude of this document depends on them. " <>
    "The values are module variables and can be set by the calling program.\n\n" <>
    "\\begin{center}\\footnotesize\n\\begin{tabular}{lll>{\\raggedright\\arraybackslash}p{5.2cm}ll}\n\\hline\nsymbol & Fortran & default & meaning & enters through & used\\\\\n\\hline\n" <> StringRiffle[rows, "\n"] <>
    "\n\\hline\n\\end{tabular}\n\\end{center}"];

$KClagrangianTeX = StringRiffle[{
    "The Feynman rules of \\cref{sec:rules} are obtained by expanding these Lagrangians in the fields; no vertex is entered by hand. " <>
     "The pion and nucleon parts are those of Bernard, Kaiser and Mei\\ss ner (Int.\\ J.\\ Mod.\\ Phys.\\ E 4 (1995) 193, App.~A), with static (heavy-baryon) nucleons of velocity $v$ and spin $S$:",
    "\\begin{align}\n\\mathcal L_{\\pi\\pi}^{(2)} &= \\frac{F^2}{4}\\big\\langle \\nabla_\\mu U(\\nabla^\\mu U)^\\dagger\\big\\rangle+\\frac{F^2m_\\pi^2}{4}\\big\\langle U+U^\\dagger\\big\\rangle ,\\\\\n" <>
     "\\mathcal L_{\\pi N}^{(1)} &= N^\\dagger\\big(i\\,v\\cdot D+g_A\\,S\\cdot u\\big)N ,\\\\\n" <>
     "\\mathcal L_{\\pi N}^{(2)} &= N^\\dagger\\Big\\{\\frac{(v\\cdot D)^2-D^2}{2m_N}-\\frac{ig_A}{2m_N}\\{S\\cdot D,v\\cdot u\\}+c_1\\langle\\chi_+\\rangle+\\Big(c_2-\\frac{g_A^2}{8m_N}\\Big)(v\\cdot u)^2+c_3\\,u\\cdot u\\nonumber\\\\\n" <>
     "&\\qquad+\\Big(c_4+\\frac{1}{4m_N}\\Big)[S^\\mu,S^\\nu]u_\\mu u_\\nu-\\frac{i}{4m_N}[S^\\mu,S^\\nu]\\Big((1+\\kappa_v)f^+_{\\mu\\nu}+\\frac{\\kappa_s-\\kappa_v}{2}\\langle f^+_{\\mu\\nu}\\rangle\\Big)\\Big\\}N .\n\\end{align}",
    "Here $U=u^2$, $\\nabla_\\mu U=\\partial_\\mu U-ir_\\mu U+iUl_\\mu$, $D_\\mu=\\partial_\\mu+\\Gamma_\\mu$, " <>
     "$\\Gamma_\\mu=\\tfrac12[u^\\dagger(\\partial_\\mu-ir_\\mu)u+u(\\partial_\\mu-il_\\mu)u^\\dagger]$, $u_\\mu=i[u^\\dagger(\\partial_\\mu-ir_\\mu)u-u(\\partial_\\mu-il_\\mu)u^\\dagger]$, " <>
     "$\\chi_+=m_\\pi^2(U+U^\\dagger)$, $f^+_{\\mu\\nu}=uF^L_{\\mu\\nu}u^\\dagger+u^\\dagger F^R_{\\mu\\nu}u$, and the photon enters through $r_\\mu=l_\\mu=eQA_\\mu$, $Q=(1+\\tau_3)/2$. " <>
     "The pion field is $u=\\exp\\!\\big(i\\boldsymbol\\tau\\cdot\\boldsymbol\\pi\\,g(\\boldsymbol\\pi^2/F^2)/2F\\big)$ with $g(x)=1+(\\alpha+\\tfrac16)x+\\alpha_2x^2$; " <>
     "$\\alpha=-\\tfrac16$ is the exponential parametrization, $\\alpha=0$ the $\\sigma$ gauge.",
    "The $\\Delta(1232)$ is a static field $T^\\mu_a$ (BKM Eq.~(3.71); Machleidt and Entem, Phys.\\ Rep.\\ 503 (2011) 1, Eq.~(6.1); the $b_1$ term of Hemmert, Holstein and Kambor, J.\\ Phys.\\ G 24 (1998) 1831):",
    "\\begin{align}\n\\mathcal L_\\Delta &= -T^{\\dagger\\mu}_a\\big(i\\,v\\cdot D^{ab}-\\Delta\\,\\delta^{ab}\\big)T_\\mu^b ,\\\\\n" <>
     "\\mathcal L_{\\pi N\\Delta} &= g_{\\pi N\\Delta}\\big(T^{\\dagger\\mu}_a\\,w^a_\\mu\\,N+\\text{h.c.}\\big),\\qquad w^a_\\mu=\\tfrac12\\langle\\tau^au_\\mu\\rangle ,\\\\\n" <>
     "\\mathcal L_{\\gamma N\\Delta} &= \\frac{ib_1}{m_N}\\big(T^{\\dagger\\mu}_a\\,S^\\nu f^{+a}_{\\mu\\nu}\\,N+\\text{h.c.}\\big),\\qquad f^{+a}_{\\mu\\nu}=\\tfrac12\\langle\\tau^af^+_{\\mu\\nu}\\rangle .\n\\end{align}",
    "In the rest frame $T^0=0$ and $T^i$ carries the $2\\times4$ spin and isospin transition matrices, with $S_iS_j^\\dagger=(2\\delta_{ij}-i\\epsilon_{ijk}\\sigma_k)/3$ and the same for the isospin. " <>
     "$g_{\\pi N\\Delta}=h_A/2$; $b_1$ is normalized so that the $\\Delta$ pole gives $\\beta_{M1}=2\\alpha_{\\rm em}b_1^2/(9\\Delta m_N^2)$. Not included: couplings of two $\\Delta$s.",
    "The $\\rho(770)$ is a vector field $\\rho_\\mu=\\tau^a\\rho^a_\\mu$ that transforms like the nucleon bilinears (Ecker et al., Phys.\\ Lett.\\ B 223 (1989) 425; the $\\rho\\pi\\pi$ coupling as in BKM, footnote on p.~48):",
    "\\begin{align}\n\\mathcal L_\\rho &= -\\tfrac18\\langle\\rho_{\\mu\\nu}\\rho^{\\mu\\nu}\\rangle+\\tfrac14m_\\rho^2\\langle\\rho_\\mu\\rho^\\mu\\rangle,\\qquad \\rho_{\\mu\\nu}=\\nabla_\\mu\\rho_\\nu-\\nabla_\\nu\\rho_\\mu,\\quad \\nabla_\\mu\\rho_\\nu=\\partial_\\mu\\rho_\\nu+[\\Gamma_\\mu,\\rho_\\nu] ,\\\\\n" <>
     "\\mathcal L_{\\rho\\pi\\pi} &= -\\frac{ig_{\\rho\\pi\\pi}F^2}{4m_\\rho^2}\\langle\\rho_{\\mu\\nu}[u^\\mu,u^\\nu]\\rangle ,\\\\\n" <>
     "\\mathcal L_{\\rho N} &= N^\\dagger\\Big\\{\\frac{g_{\\rho NN}}{2}\\,v\\cdot\\rho-\\frac{ig_{\\rho NN}(1+\\kappa_\\rho)}{4m_N}[S^\\mu,S^\\nu]\\rho_{\\mu\\nu}\\Big\\}N ,\\\\\n" <>
     "\\mathcal L_{\\gamma\\rho} &= -\\frac{eF_\\rho}{4m_\\rho}F^{\\mu\\nu}\\langle\\tau_3\\rho_{\\mu\\nu}\\rangle .\n\\end{align}",
    "On the mass shell $\\mathcal L_{\\rho\\pi\\pi}$ is $g_{\\rho\\pi\\pi}\\epsilon^{abc}\\rho^a_\\mu\\pi^b\\partial^\\mu\\pi^c$; $\\mathcal L_{\\gamma\\rho}$ does not contribute for real photons."}, "\n\n"];

(* ---------- pieces of the report ---------- *)
KCvertexName[n_, blocks_, A_] := If[ListQ[n], If[Length[blocks[[n[[1]]]]] == 1, "N_{" <> ToString[n[[1]]] <> "}", "N_{" <> ToString[n[[1]]] <> "}^{(" <> ToString[n[[2]]] <> ")}"], "V_{" <> ToString[n - A] <> "}"];

(* a scalar with dot products, as TeX *)
KCtexScal[x_] := Module[{y, tab}, {y, tab} = KCatomize[x]; KCtexScalar[Factor[Together[y]], tab]];

(* recoil correction of one diagram: states, vertex products and time orders *)
KCrecoilTeX[r_, A_] := Module[{out = {}, add, bl = r["blocks"], states, sid, pats, pid, ords = r["orders"], vn},
   add[s_] := AppendTo[out, s];
   vn[n_] := KCvertexName[n, bl, A];
   states = DeleteDuplicatesBy[Flatten[#["states"] & /@ ords], Sort[#["done"]] &];
   sid = Association[MapIndexed[Sort[#1["done"]] -> #2[[1]] &, states]];
   pats = DeleteDuplicates[#["num"] & /@ ords];
   pid = Association[MapIndexed[#1 -> #2[[1]] &, pats]];
   If[r["omDefs"] =!= {},
    add["Energies of the pion lines: " <> StringRiffle[Map["$\\omega_{" <> ToString[#[[1]]] <> "}=\\sqrt{m_\\pi^2+\\boldsymbol q_{" <> ToString[#[[1]]] <> "}^2}$, $\\boldsymbol q_{" <> ToString[#[[1]]] <> "}=" <> KCvecTeXsum[#[[3]]] <> "$" &, r["omDefs"]], "; "] <> "."]];
   add["Intermediate states (the vertices that have acted; static denominator $D$; kinetic term $\\delta$" <> If[AllTrue[states, #["expanded"] &], "", "; states marked $\\ast$ are real and stay static"] <> "):"];
   add["\\begin{align*}\n" <> StringRiffle[Map[Function[s, With[{a = ToString[sid[Sort[s["done"]]]]},
          "s_{" <> a <> "}" <> If[s["expanded"], "", "^{\\ast}"] <> "&=\\{" <> StringRiffle[vn /@ Sort[s["done"]], ","] <> "\\}: & D_{" <> a <> "}&=" <> KCtexScal[s["D"]] <>
           If[s["delta"] === 0, ", & \\delta_{" <> a <> "}&=0", ""]]], states], "\\\\\n"] <> "\n\\end{align*}"];
   (* the kinetic terms are long: one broken equation each; equal ones are written once *)
   Do[With[{same = Select[states, #["delta"] === dl &]},
     add[KCtexAmp[dl, StringRiffle[("\\delta_{" <> ToString[sid[Sort[#["done"]]]] <> "}") & /@ same, "="]]]],
    {dl, DeleteCases[DeleteDuplicates[#["delta"] & /@ states], 0]}];
   add["Products of the vertices (they depend on the time order through the directions in which the pion lines carry their energy):"];
   Do[add[KCtexAmp[pt, "N^{(" <> ToString[pid[pt]] <> ")}"]], {pt, pats}];
   add["Time orders (order of the vertices; vertex product; chain of states):"];
   add["\\begin{center}\\small\n\\begin{tabular}{rlll}\n\\hline\n$t$ & vertices & $N$ & states\\\\\n\\hline\n" <>
     StringRiffle[MapIndexed[Function[{o, i}, ToString[i[[1]]] <> " & $" <> StringRiffle[vn /@ o["order"], ",\\,"] <> "$ & $N^{(" <> ToString[pid[o["num"]]] <> ")}$ & $" <>
          StringRiffle[("s_{" <> ToString[sid[Sort[#["done"]]]] <> "}") & /@ o["states"], ",\\,"] <> "$\\\\"], ords], "\n"] <> "\n\\hline\n\\end{tabular}\n\\end{center}"];
   StringRiffle[out, "\n\n"]];

(* a loop diagram: integrand with the integral explicit *)
KCloopTeX[d_, tag_String] := Module[{out = {}, add, nps, num, qdefs, den, fac = d["factor"]},
   add[s_] := AppendTo[out, s];
   nps = Cases[d["num"], _KCnp, Infinity] // DeleteDuplicates;
   (* the factors i of the propagators go into the numerator *)
   num = (d["num"] /. KCnp[_] -> 1) I^(Length[d["pions"]] + Total[Exponent[d["num"], #] & /@ nps]);
   den = StringJoin[Table["(q_{" <> ToString[j] <> "}^2-m_\\pi^2+i0)", {j, Length[d["pions"]]}]] <>
     StringJoin[Map[Function[np, With[{ex = Exponent[d["num"], np]}, "(" <> KCtexScal[First[np]] <> "+i0)" <> If[ex > 1, "^{" <> ToString[ex] <> "}", ""]]], nps]];
   add["\\begin{equation}\ni\\mathcal M_{" <> tag <> "}=" <> If[fac === 1, "", "\\frac{" <> ToString[Numerator[fac]] <> "}{" <> ToString[Denominator[fac]] <> "}"] <>
     "\\int\\!\\frac{d^4\\ell}{(2\\pi)^4}\;\\frac{\\mathcal N_{" <> tag <> "}}{" <> den <> "}\n\\end{equation}"];
   add["with " <> StringRiffle[MapIndexed["$q_{" <> ToString[#2[[1]]] <> "}=(" <> KCtexScal[#1[[1]]] <> ",\\ " <> If[#1[[2]] === 0, "\\boldsymbol 0", KCvecTeXsum[#1[[2]]]] <> ")$" &, d["pions"]], ", "] <> " and"];
   add[KCtexAmp[num, "\\mathcal N_{" <> tag <> "}"]];
   Which[
    d["pole"] === $Failed, add["The nucleon poles of this diagram lie on both sides of the real axis of $\\ell_0$ or are of second order; no nucleon-pole part is separated."],
    d["pole"] =!= 0, add["Nucleon-pole part (residue of the nucleon pole in $\\ell_0$; the nucleon is on its energy shell between two of its vertices):"];
    add[KCtexAmp[If[fac === 1, 1, fac] d["pole"], "i\\mathcal M_{" <> tag <> "}^{\\rm pole}", 78, "\\int\\!\\frac{d^3\\ell}{(2\\pi)^3}\;"]]];
   StringRiffle[out, "\n\n"]];

(* ---------- the report ---------- *)
(* info: "title", "A", "nu", "pin", "pout", "kinMode", "kin", "postRules", "intro" (TeX), "conventions" (TeX),
     "overview" -> rows {order, class TeX, origin TeX, number, section label or "", status TeX},
     "groups" -> <|order -> {TeX lines}|>, "recoilIntro", "boost", "loopIntro" (TeX), "checks", "supportFile", "used" (constants)
   diags: static diagrams (kinds tree, pole, delta, rho); recoils; loops *)
KCwriteReport[file_, info_Association, diags_, recoils_, loops_, A_, probes_] := Module[{tex = {}, add, orders, vk, names, kin = Lookup[info, "kin", <||>], post = Lookup[info, "postRules", {}]},
   add[s_] := AppendTo[tex, s];
   names = {$KCprobeTeX[info["pin"]][[1]], $KCprobeTeX[info["pout"]][[2]]};
   add["\\documentclass[11pt,a4paper]{article}"];
   add["\\usepackage[T1]{fontenc}\n\\usepackage{lmodern}\n\\usepackage{microtype}\n\\usepackage[margin=2.5cm]{geometry}\n\\usepackage{amsmath,amssymb,mathtools}\n\\usepackage{bm}\n\\usepackage{array}\n\\usepackage{tikz}"];
   add["\\usetikzlibrary{decorations.pathmorphing,decorations.markings,arrows.meta}"];
   add["\\usepackage[colorlinks=true,allcolors=blue!50!black]{hyperref}\n\\usepackage[capitalise]{cleveref}"];
   add["\\tikzset{nucleon/.style={thick},scalar/.style={dashed},photon/.style={decorate,decoration={snake,amplitude=1.5pt,segment length=5pt}},\n" <>
     "  rho/.style={decorate,decoration={zigzag,amplitude=1.5pt,segment length=4pt}},delta/.style={double,double distance=1.3pt,thick},\n" <>
     "  flow/.style={postaction={decorate,decoration={markings,mark=at position 0.55 with {\\arrow{Stealth[length=4pt]}}}}}}"];
   add["\\allowdisplaybreaks\n\\setlength{\\emergencystretch}{3em}"];
   add["\\title{" <> info["title"] <> "}\n\\author{}\n\\date{" <> DateString[{"Day", " ", "MonthName", " ", "Year"}] <> "}"];
   add["\\begin{document}\n\\maketitle\n\\tableofcontents"];
   (* 1 *)
   add["\\section{What this document contains}\n\\label{sec:overview}"];
   add[info["intro"]];
   add["\\begin{center}\\small\n\\begin{tabular}{c>{\\raggedright\\arraybackslash}p{3.3cm}>{\\raggedright\\arraybackslash}p{5.3cm}r>{\\raggedright\\arraybackslash}p{3.9cm}}\n\\hline\norder & contribution & where it comes from & terms & where / status\\\\\n\\hline\n" <>
     StringRiffle[Map[Function[r, r[[1]] <> " & " <> r[[2]] <> " & " <> r[[3]] <> " & " <> r[[4]] <> " & " <> If[r[[5]] === "", "", "\\cref{" <> r[[5]] <> "}" <> If[r[[6]] === "", "", "; "]] <> r[[6]] <> "\\\\"], info["overview"]], "\n"] <>
     "\n\\hline\n\\end{tabular}\n\\end{center}"];
   add[info["overviewNote"]];
   (* 2 *)
   add["\\section{Conventions}\n\\label{sec:conventions}"];
   add[info["conventions"]];
   add["\\subsection{Kinematics}\n\\label{sec:kinematics}"];
   add[KCkinematicsTeX[A, info["pin"], info["pout"], Lookup[info, "kinMode", "general"]]];
   (* 3: one section per order *)
   orders = Range[2 A - 1, info["nu"]];
   Do[Module[{dd = Select[diags, #["order"] == o &], rr = Select[recoils, #["order"] == o &], ll = Select[loops, #["order"] == o &], cnt},
     add["\\clearpage\n\\section{Order \\texorpdfstring{$\\mathcal O(q^{" <> ToString[o] <> "})$}{q^" <> ToString[o] <> "}}\n\\label{sec:order" <> ToString[o] <> "}"];
     cnt = Join[Table[With[{n = Count[dd, _?(#["kind"] === c &)]}, If[n > 0, $KCclassShort[c] <> ": " <> ToString[n], Nothing]], {c, {"tree", "pole", "delta", "rho"}}],
       {If[rr =!= {}, "recoil corrections (not Feynman diagrams; \\cref{sec:recoil}): " <> ToString[Length[rr]], Nothing],
        If[ll =!= {}, "one-loop diagrams (\\cref{sec:loops}): " <> ToString[Length[ll]], Nothing]}];
     add["Weinberg order $\\nu=" <> ToString[o] <> "$. " <> If[cnt === {}, "No term of this order is different from zero in this run.",
        "Terms of this order: " <> StringRiffle[cnt, "; "] <> ". The Fortran module returns each diagram of this section" <> If[rr =!= {}, " and each recoil correction", ""] <> " under its number."]];
     If[Lookup[info["groups"], o, {}] =!= {},
      add["\\subsection{Sets of diagrams that belong together}\n\\label{sec:sets" <> ToString[o] <> "}"];
      add["A single diagram is in general neither gauge invariant nor independent of the parametrization of the pion field, and a diagram with several vertices on a nucleon is one of several orders of these vertices. " <>
        "The sets below were found from the amplitudes themselves (\\cref{sec:checks}); a set has to be kept or dropped as a whole."];
      add["\\begin{itemize}\n" <> StringRiffle[("\\item " <> # &) /@ info["groups"][o], "\n"] <> "\n\\end{itemize}"]];
     Do[With[{dc = Select[dd, #["kind"] === c &]},
       If[dc =!= {},
        add["\\subsection{" <> $KCclassName[c] <> "}\n\\label{sec:" <> c <> ToString[o] <> "}"];
        add[KCclassText[c, A]];
        Do[Module[{amp2, defs, labs},
          {amp2, defs, labs} = KCdisplayVars[d, A, kin, post];
          add["\\subsubsection*{Diagram " <> ToString[d["id"]] <> "}\\phantomsection\\label{diag:" <> ToString[d["id"]] <> "}"];
          add["\\begin{center}\n" <> KCtikz[d, A, probes, labs, names] <> "\n\\end{center}"];
          add[KCtexAmp[amp2, "i\\mathcal M_{" <> ToString[d["id"]] <> "}"]];
          If[defs =!= {}, add["with " <> StringRiffle[("$" <> # <> "$") & /@ defs, ", "] <> "."]];
          If[Lookup[d, "note", ""] =!= "", add[d["note"]]];
          add["\\medskip"]], {d, dc}]]], {c, {"tree", "pole", "delta", "rho"}}]],
    {o, orders}];
   (* recoil *)
   add["\\clearpage\n\\section{Recoil corrections}\n\\label{sec:recoil}"];
   add[info["recoilIntro"]];
   Do[
    add["\\subsection*{Term " <> ToString[r["id"]] <> ": recoil correction of " <> If[r["parent"] > 0, "\\hyperref[diag:" <> ToString[r["parent"]] <> "]{diagram " <> ToString[r["parent"]] <> "}",
       "a diagram that vanishes for transverse photons"] <> ", order $\\mathcal O(q^{" <> ToString[r["order"]] <> "})$}"];
    If[r["parent"] == 0, add["\\begin{center}\n" <> KCtikz[r, A, probes, <||>, names] <> "\n\\end{center}"]];
    add[KCrecoilTeX[r, A]], {r, recoils}];
   (* boost *)
   add["\\clearpage\n\\section{Boost corrections}\n\\label{sec:boost}"];
   add[info["boost"]];
   (* loops *)
   add["\\clearpage\n\\section{One-loop diagrams}\n\\label{sec:loops}"];
   add[info["loopIntro"]];
   Do[
    add["\\subsection*{Loop diagram L" <> ToString[d["lid"]] <> "}"];
    add["\\begin{center}\n" <> KCtikz[d, A, probes, Association[MapIndexed[#1 -> {"q_{" <> ToString[#2[[1]]] <> "}", False} &, d["internal"]]], names] <> "\n\\end{center}"];
    add[KCloopTeX[d, "L" <> ToString[d["lid"]]]], {d, loops}];
   (* checks *)
   add["\\clearpage\n\\section{Checks}\n\\label{sec:checks}"];
   add[info["checks"]];
   (* appendix *)
   add["\\clearpage\n\\appendix"];
   add["\\section{Constants}\n\\label{sec:constants}"];
   add[KCconstantsTeX[Lookup[info, "used", {}], Lookup[info, "supportFile", ""]]];
   add["\\section{Lagrangians}\n\\label{sec:lagrangians}"];
   add[$KClagrangianTeX];
   add["\\section{Feynman rules}\n\\label{sec:rules}"];
   add["The vertices that occur in the diagrams of this document, as they follow from the Lagrangians of \\cref{sec:lagrangians}. All momenta are incoming. The rules are given in heavy-baryon form; the static reduction used in the diagrams is " <>
     "$v=(1,\\boldsymbol 0)$, $S=(0,\\boldsymbol\\sigma/2)$ and $[S\\cdot a,S\\cdot b]\\equiv[S^\\mu,S^\\nu]a_\\mu b_\\nu=\\tfrac{i}{2}\\boldsymbol\\sigma\\cdot(\\boldsymbol a\\times\\boldsymbol b)$. " <>
     "$p$ is the residual momentum of the incoming nucleon, $\\boldsymbol\\tau$ its isospin, $q_j$ the momentum and $b_j$ the isospin index of leg $j$, $\\epsilon_j$ the polarization of a photon or $\\rho$ leg. " <>
     "In a vertex between nucleon and $\\Delta$, $\\bar T^\\mu$ stands for the spin transition operator and $\\Theta^a$ for the isospin transition operator; the same expression holds for $N\\to\\Delta$ and $\\Delta\\to N$. The propagators are"];
   add["\\begin{equation}\n\\frac{i\\,\\delta^{ab}}{l^2-m_\\pi^2+i0}\\ \\text{(pion)},\\qquad \\frac{i}{v\\cdot l+i0}\\ \\text{(nucleon)},\\qquad \\frac{i}{v\\cdot l-\\Delta+i0}\\ \\text{($\\Delta$)},\\qquad " <>
     "\\frac{-i\\,\\delta^{ab}\\,(g^{\\mu\\nu}-l^\\mu l^\\nu/m_\\rho^2)}{l^2-m_\\rho^2+i0}\\ \\text{($\\rho$)}.\n\\end{equation}"];
   vk = KCvertexKeys[Join[diags, loops], A, probes];
   Do[Module[{grp = Select[vk, #[[1]] === g[[1]] && #[[3]] === g[[2]] && (g[[4]] === Automatic || MemberQ[#[[2]], "rho"] === g[[4]]) &]},
      If[grp =!= {},
       add["\\subsection{" <> g[[3]] <> "}"];
       Do[Module[{ex = Which[key[[1]] === "N", VertexN[key[[2]], key[[3]]], key[[1]] === "ND", VertexND[key[[2]], key[[3]]], True, VertexPi[key[[2]]]]},
          add["Vertex " <> Which[key[[1]] === "N", "$NN$ ", key[[1]] === "ND", "$N\\Delta$ ", True, ""] <> "$" <> KClegsTeX[key[[2]]] <> "$:"];
          add[KCtexAmp[ex, "V", 80]]], {key, grp}]]],
    {g, {{"M", "LO", "$\\mathcal L_{\\pi\\pi}^{(2)}$", False}, {"M", "LO", "$\\mathcal L_\\rho$, $\\mathcal L_{\\rho\\pi\\pi}$, $\\mathcal L_{\\gamma\\rho}$", True},
      {"N", "LO", "$\\mathcal L_{\\pi N}^{(1)}$", False}, {"N", "LO", "$\\mathcal L_{\\rho N}$, vector coupling", True},
      {"N", "NLO", "$\\mathcal L_{\\pi N}^{(2)}$", False}, {"N", "NLO", "$\\mathcal L_{\\rho N}$, tensor coupling", True},
      {"ND", "LO", "$\\mathcal L_{\\pi N\\Delta}$", Automatic}, {"ND", "NLO", "$\\mathcal L_{\\gamma N\\Delta}$", Automatic}}}];
   add["\\end{document}"];
   Export[file, StringRiffle[tex, "\n"] <> "\n", "Text"]];
