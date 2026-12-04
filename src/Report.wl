(* ::Package:: *)
(* Report.wl  -  LaTeX report: conventions, Feynman rules used, diagrams (TikZ) and amplitudes by order. *)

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
    n == "tauN", "\\boldsymbol{\\tau}",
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
   alpha -> "\\alpha", alpha2 -> "\\alpha_2", e -> "e"};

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
        ls = KCwrap[KCtexScalar[#, tab] & /@ (List @@ Expand[inner]), Max[maxlen - KCvis[ps] - 10, 30]];
        ls = Join[{ps <> "\\big(" <> First[ls]}, Rest[ls]];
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

KCtexAmp[x_, lhs_String, maxlen_ : 78] := Module[{num, den, y, tab, isStruct, summ, lines, dtex},
   {y, tab} = KCatomize[x];
   isStruct[s_] := KeyExistsQ[Association[Reverse /@ Normal[tab]], s] &&
     StringContainsQ[Association[Reverse /@ Normal[tab]][s], "sigma" | "tau" | "\\tau" | "\\delta" | "\\epsilon^{"];
   y = Together[y]; num = Numerator[y]; den = Denominator[y];
   If[StringStartsQ[KCtexScalar[Factor[den], tab], "-"], num = -num; den = -den];
   summ = KCtexTerms[num, tab, isStruct, maxlen];
   lines = KCwrap[summ, maxlen];
   dtex = If[den === 1, "", "\\frac{1}{" <> KCtexScalar[Factor[den], tab] <> "}"];
   "\\begin{equation}\n\\begin{split}\n" <> lhs <> " &= " <> dtex <> If[Length[lines] > 1 || dtex =!= "", "\\Big[", ""] <>
    If[dtex =!= "" && KCvis[dtex] + KCvis[lines[[1]]] > maxlen - 12, "\\\\\n &\\quad ", ""] <> lines[[1]] <>
    StringJoin[("\\\\\n &\\quad " <> # &) /@ Rest[lines]] <> If[Length[lines] > 1 || dtex =!= "", "\\Big]", ""] <> "\n\\end{split}\n\\end{equation}"];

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
       MemberQ[{1, -1}, sgnQA] && cand === {} && ! MemberQ[{1, -1}, Simplify[vec/First[qs, 0]]],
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
(* labels: edge -> {TeX, reversed}; names: {in TeX, out TeX} of the probes *)
KCtikz[d_, A_, probes_, labels_, names_] := Module[{P = d["P"], ed = d["edges"], nin, nout, pos = <||>, out = {}, nodeOf, ydist = If[d["P"] > 0, 2.4, 1.6],
    lineStyle, xs, pt, xmin, xmax},
   nin = A + P + 1; nout = A + P + 2;
   pt[{x_, y_}] := "(" <> ToString[NumberForm[N[x], {4, 2}]] <> "," <> ToString[NumberForm[N[y], {4, 2}]] <> ")";
   lineStyle[t_] := If[t === "A", "photon", "scalar"];
   Do[With[{m = Length[d["blocks"][[i]]]}, Do[pos[{i, j}] = {1.6 (j - (m + 1)/2), -ydist (i - 1)}, {j, m}]], {i, A}];
   nodeOf[n_, e_] := If[n <= A, {n, First[Position[d["blocks"][[n]], e][[1]]]}, n];
   Do[Module[{nbrs = Select[ed, MemberQ[#, n] &], pts},
      pts = Table[With[{o = First[DeleteCases[e, n]]}, If[o <= A, pos[nodeOf[o, e]], Nothing]], {e, nbrs}];
      pos[n] = If[pts === {}, {0, 0}, Mean[pts] + {2.0, 0}]], {n, A + 1, A + P}];
   xmin = Min[First /@ Values[pos]] - 2.4; xmax = Max[First /@ Values[pos]] + 2.4;
   AppendTo[out, "\\begin{tikzpicture}[scale=0.9,every node/.style={font=\\small}]"];
   Do[With[{y = -ydist (i - 1), si = ToString[i]},
      AppendTo[out, "\\draw[nucleon] " <> pt[{xmin, y}] <> " node[left]{$\\boldsymbol p_{" <> si <> "}$} -- " <> pt[{xmax, y}] <>
        " node[right]{$\\boldsymbol p_{" <> si <> "}'$};"]], {i, A}];
   Do[Module[{u = e[[1]], v = e[[2]], pu, pv, t},
      Which[
       v == nin || v == nout, Module[{pn, ext, up},
        pn = pos[nodeOf[u, e]];
        If[u <= A,
         up = If[A > 1 && u == A, -1, 1];
         ext = pn + If[v == nin, {-1.7, 0.9 up}, {1.7, 0.9 up}],
         (* meson vertex between the nucleon lines: leg from beyond the nearest outer line *)
         up = If[pn[[2]] >= -ydist (A - 1)/2, 1, -1];
         ext = {pn[[1]] + If[v == nin, 0.9, 1.7], If[up > 0, 1.0, -ydist (A - 1) - 1.0]}];
        t = If[v == nin, probes[[1]], probes[[2]]];
        AppendTo[out, "\\draw[" <> lineStyle[t] <> "] " <> pt[ext] <> " node[" <> If[up > 0, "above", "below"] <> "]{$" <>
          If[v == nin, names[[1]], names[[2]]] <> "$} -- " <> pt[pn] <> ";"]],
       True,
       pu = pos[nodeOf[u, e]]; pv = pos[nodeOf[v, e]];
       With[{lb = Lookup[labels, Key[e], {"", False}]},
        If[lb[[2]], {pu, pv} = {pv, pu}];
        AppendTo[out, "\\draw[scalar,flow] " <> pt[pu] <> " -- node[right,xshift=2pt]{$" <> lb[[1]] <> "$} " <> pt[pv] <> ";"]]]], {e, ed}];
   Do[Do[With[{p = pos[{i, j}]}, AppendTo[out, If[d["parts"][[i, j]] === "NLO",
        "\\fill " <> pt[p] <> " +(-0.1,-0.1) rectangle +(0.1,0.1);", "\\fill " <> pt[p] <> " circle (0.08);"]]], {j, Length[d["blocks"][[i]]]}], {i, A}];
   Do[AppendTo[out, "\\fill " <> pt[pos[n]] <> " circle (0.08);"], {n, A + 1, A + P}];
   AppendTo[out, "\\end{tikzpicture}"];
   StringRiffle[out, "\n"]];

(* ---------- vertex list ---------- *)
KCvertexKeys[diags_, A_, probes_] := Module[{keys = {}},
   Do[Module[{P = d["P"], ed = d["edges"], nin, nout, typ},
      nin = A + P + 1; nout = A + P + 2;
      typ[n_, e_] := With[{o = First[DeleteCases[e, n]]}, Which[o == nin, probes[[1]], o == nout, probes[[2]], True, "pi"]];
      Do[Do[AppendTo[keys, {"N", SortBy[typ[i, #] & /@ d["blocks"][[i, j]], Position[$KCtypeOrder, #][[1, 1]] &], d["parts"][[i, j]]}],
        {j, Length[d["blocks"][[i]]]}], {i, A}];
      Do[AppendTo[keys, {"M", SortBy[typ[n, #] & /@ Select[ed, MemberQ[#, n] &], Position[$KCtypeOrder, #][[1, 1]] &], "LO"}], {n, A + 1, A + P}]],
    {d, diags}];
   SortBy[DeleteDuplicates[keys], {#[[1]], #[[3]], Length[#[[2]]], #[[2]]} &]];

KClegsTeX[legs_] := StringRiffle[MapIndexed[If[#1 === "pi", "\\pi(q_{" <> ToString[#2[[1]]] <> "},b_{" <> ToString[#2[[1]]] <> "})",
      "\\gamma(q_{" <> ToString[#2[[1]]] <> "},\\epsilon_{" <> ToString[#2[[1]]] <> "})"] &, legs], ",\\ "];

(* ---------- the report ---------- *)
$KCprobeTeX = <|"photon" -> {"\\gamma(\\boldsymbol k,\\boldsymbol\\epsilon)", "\\gamma(\\boldsymbol k',\\boldsymbol\\epsilon')"},
   "pion" -> {"\\pi^a(\\boldsymbol k)", "\\pi^b(\\boldsymbol k')"}, "pion0" -> {"\\pi^0(\\boldsymbol k)", "\\pi^0(\\boldsymbol k')"},
   "pion+" -> {"\\pi^+(\\boldsymbol k)", "\\pi^+(\\boldsymbol k')"}, "pion-" -> {"\\pi^-(\\boldsymbol k)", "\\pi^-(\\boldsymbol k')"}|>;

KCkinematicsTeX[A_, pin_, pout_, kinMode_] := Module[{t = {}, add},
   add[x_] := AppendTo[t, x];
   add["The incoming probe $" <> $KCprobeTeX[pin][[1]] <> "$ has energy $\\omega$ and momentum $\\boldsymbol k$; the outgoing probe $" <>
     $KCprobeTeX[pout][[2]] <> "$ has momentum $\\boldsymbol k'$. The nucleons are static, so they absorb no energy and the outgoing probe also has energy $\\omega$" <>
     If[kinMode === "threshold", ". At threshold $\\omega=m_\\pi$, and pion probes are at rest ($\\boldsymbol k=0$ for an incoming, $\\boldsymbol k'=0$ for an outgoing pion).", "."]];
   If[A == 2,
    add["The nucleon momenta follow the two-body density code (\\texttt{varsub-2n-core}, \\texttt{varsub-PiPhotoThresh.2n}). " <>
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
      "arrows in the drawings show their direction. (For $A\\ge3$ the relation of $\\boldsymbol p_i$, $\\boldsymbol p_i'$ to the Jacobi momenta of the density code is not yet fixed here.)"]];
   StringRiffle[t, "\n\n"]];

KCwriteReport[file_, info_Association, diags_, A_, probes_] := Module[{tex = {}, add, orders, vk, names, kin = Lookup[info, "kin", <||>]},
   add[s_] := AppendTo[tex, s];
   names = {$KCprobeTeX[info["pin"]][[1]], $KCprobeTeX[info["pout"]][[2]]};
   add["\\documentclass[11pt,a4paper]{article}"];
   add["\\usepackage[T1]{fontenc}\n\\usepackage{lmodern}\n\\usepackage{microtype}\n\\usepackage[margin=2.5cm]{geometry}\n\\usepackage{amsmath,amssymb,mathtools}\n\\usepackage{bm}\n\\usepackage{tikz}"];
   add["\\usetikzlibrary{decorations.pathmorphing,decorations.markings,arrows.meta}"];
   add["\\usepackage[colorlinks=true,allcolors=blue!50!black]{hyperref}\n\\usepackage[capitalise]{cleveref}"];
   add["\\tikzset{nucleon/.style={thick},scalar/.style={dashed},photon/.style={decorate,decoration={snake,amplitude=1.5pt,segment length=5pt}},\n" <>
     "  flow/.style={postaction={decorate},decoration={markings,mark=at position 0.55 with {\\arrow{Stealth[length=4pt]}}}}}"];
   add["\\allowdisplaybreaks"];
   add["\\title{" <> info["title"] <> "}\n\\author{}\n\\date{" <> DateString[{"Day", " ", "MonthName", " ", "Year"}] <> "}"];
   add["\\begin{document}\n\\maketitle"];
   add["\\section{Conventions}\n\\label{sec:conventions}"];
   add[info["conventions"]];
   add["\\subsection{Kinematics}\n\\label{sec:kinematics}"];
   add[KCkinematicsTeX[A, info["pin"], info["pout"], Lookup[info, "kinMode", "general"]]];
   add["\\section{Feynman rules}\n\\label{sec:rules}"];
   add["All momenta are incoming. The rules are given in heavy-baryon form; the static reduction used in the diagrams is " <>
     "$v=(1,\\boldsymbol 0)$, $S=(0,\\boldsymbol\\sigma/2)$ and $[S\\cdot a,S\\cdot b]\\equiv[S^\\mu,S^\\nu]a_\\mu b_\\nu=\\tfrac{i}{2}\\boldsymbol\\sigma\\cdot(\\boldsymbol a\\times\\boldsymbol b)$. " <>
     "$p$ is the residual momentum of the incoming nucleon, $\\boldsymbol\\tau$ its isospin, $q_j$ the momentum and $b_j$ the isospin index of leg $j$, $\\epsilon_j$ the polarization of a photon leg. The propagators are"];
   add["\\begin{equation}\n\\frac{i\\,\\delta^{ab}}{l^2-m_\\pi^2+i0}\\quad\\text{(pion)},\\qquad \\frac{i}{v\\cdot l+i0}\\quad\\text{(static nucleon)}.\n\\end{equation}"];
   vk = KCvertexKeys[diags, A, probes];
   Do[Module[{grp = Select[vk, #[[1]] === g[[1]] && #[[3]] === g[[2]] &]},
      If[grp =!= {},
       add["\\subsection{" <> g[[3]] <> "}"];
       Do[Module[{ex = If[key[[1]] === "N", VertexN[key[[2]], key[[3]]], VertexPi[key[[2]]]]},
          add["Vertex " <> If[key[[1]] === "N", "$NN$ ", ""] <> "$" <> KClegsTeX[key[[2]]] <> "$:"];
          add[KCtexAmp[ex, "V", 80]]], {key, grp}]]],
    {g, {{"M", "LO", "$\\mathcal L_{\\pi\\pi}^{(2)}$"}, {"N", "LO", "$\\mathcal L_{\\pi N}^{(1)}$"}, {"N", "NLO", "$\\mathcal L_{\\pi N}^{(2)}$"}}}];
   orders = Union[#["order"] & /@ diags];
   Do[
    add["\\clearpage\n\\section{Diagrams of order \\texorpdfstring{$\\nu=" <> ToString[o] <> "$}{nu=" <> ToString[o] <> "}}"];
    Do[Module[{amp2, defs, labs},
      {amp2, defs, labs} = KCdisplayVars[d, A, kin, Lookup[info, "postRules", {}]];
      add["\\subsection*{Diagram " <> ToString[d["id"]] <> "}"];
      add["\\begin{center}\n" <> KCtikz[d, A, probes, labs, names] <> "\n\\end{center}"];
      add[KCtexAmp[amp2, "i\\mathcal M_{" <> ToString[d["id"]] <> "}"]];
      If[defs =!= {}, add["with " <> StringRiffle[("$" <> # <> "$") & /@ defs, ", "] <> "."]];
      add["\\medskip"]],
     {d, Select[diags, #["order"] == o &]}],
    {o, orders}];
   add["\\section{Checks}\n\\label{sec:checks}"];
   add[info["checks"]];
   add["\\end{document}"];
   Export[file, StringRiffle[tex, "\n"] <> "\n", "Text"]];
