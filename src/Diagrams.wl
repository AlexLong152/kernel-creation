(* ::Package:: *)
(* Diagrams.wl
   Enumeration and evaluation of static tree diagrams  probe + A nucleons -> probe' + A nucleons.

   Diagram class (what is generated):
   - tree level (pion lines and nucleon lines together form no loop), every nucleon is active;
   - by default every nucleon carries one vertex.  With "OneVertexPerNucleon" -> False a nucleon may carry several
     vertices, in every time order, joined by static propagators i/(v.l).  A time order with a propagator whose
     static energy v.l vanishes is an iteration of the potential and is dropped.  All others are kept: the two
     orders of a pair of vertices have the energies +w and -w and only their sum is a Feynman amplitude (for
     Compton scattering it gives the 1/w pole terms of Beane et al., Nucl. Phys. A 747 (2005) 311, Eqs. (38), (39);
     see checks/check_compton_poles.wls).  Kinetic (1/m) corrections to the propagators (recoil) are not included;
   - internal lines are pions; pure-meson vertices from L_pipi^(2) (any number of pion legs, photons);
   - nucleon vertices from L_piN^(1) (Delta = 0) or L_piN^(2) (Delta = 1);
   - order nu = 2A - 1 + (number of L_piN^(2) vertices)  (Weinberg counting, tree level; a further L_piN^(1) vertex
     with its static propagator does not change the order).
   Kinematics (static): nucleons absorb no energy; both probes have the energy w; probe momenta k (in), kp (out);
   nucleon i receives the three-momentum Q<i> (Sum_i Q<i> = k - kp) and has incoming residual momentum p<i>.
   External pion isospin: Cartesian indices ain (in), aout (out); photon polarizations epsIn, epsOut (complex conjugate of the outgoing one),
   time components eps0In, eps0Out.
   Result: i M (sum of Feynman diagrams); the operator of each nucleon is reduced to the form a + sigma.b (and
   likewise in tau) by sigma^j sigma^l = delta^jl + i eps^jlm sigma^m, so sigma<i>, tau<i> appear at most linearly
   and can be handled as commuting Cartesian vectors.
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "ChiralRules.wl"}]];

$KCtypeOrder = {"A", "rho", "pi"};
KCprobeType["photon"] = "A"; KCprobeType["pion"] = "pi";

(* ---------- tree enumeration ---------- *)
(* nodes: 1..A nucleons, A+1..A+P meson vertices, A+P+1 = in, A+P+2 = out *)
KCpruferTrees[degs_List] := Module[{nn = Length[degs], seqs},
   If[Total[degs] != 2 (nn - 1), Return[{}]];
   If[nn == 2, Return[{{{1, 2}}}]];
   seqs = Permutations[Flatten[Table[ConstantArray[i, degs[[i]] - 1], {i, nn}]]];
   Map[KCpruferDecode[#, nn] &, seqs]];
KCpruferDecode[seq_, nn_] := Module[{deg = ConstantArray[1, nn], s = seq, edges = {}, leaf},
   Scan[deg[[#]]++ &, s];
   Do[leaf = First[Select[Range[nn], deg[[#]] == 1 &]];
    AppendTo[edges, Sort[{leaf, s[[i]]}]]; deg[[leaf]]--; deg[[s[[i]]]]--, {i, Length[s]}];
   AppendTo[edges, Sort[Select[Range[nn], deg[[#]] == 1 &]]];
   Sort[edges]];

(* canonical form under permutations of the meson vertices *)
KCcanon[edges_, A_, P_] := Module[{perms = Permutations[Range[A + 1, A + P]]},
   First[Sort[Table[Sort[Sort /@ (edges /. Thread[Range[A + 1, A + P] -> p])], {p, perms}]]]];

KCtrees[A_Integer, maxP_Integer] := Module[{out = {}, nn, degsList, P},
   Do[
    nn = A + P + 2;
    (* degrees of nucleons >= 1, meson vertices >= 3, externals 1; total 2(nn-1) *)
    degsList = If[A - P < 0, {},
      Map[# + Join[ConstantArray[1, A], ConstantArray[3, P]] &,
       Join @@ (Permutations /@ IntegerPartitions[A - P, {A + P}, Range[0, A - P]])]];
    Do[out = Join[out, {P, #} & /@ DeleteDuplicates[KCcanon[#, A, P] & /@ KCpruferTrees[Join[d, {1, 1}]]]], {d, degsList}],
    {P, 0, maxP}];
   DeleteDuplicates[out]];

(* ---------- momentum routing ---------- *)
(* momentum (energy, 3-vector) flowing along edge {u,w} from u to w *)
KCcomponent[edges_, e_, start_] := Module[{g = Graph[UndirectedEdge @@@ DeleteCases[edges, e]]},
   If[MemberQ[VertexList[g], start], VertexComponent[g, start], {start}]];

KCedgeFlow[edges_, e : {u_, w_}, A_, P_] := Module[{su = KCcomponent[edges, e, u], sw, nin = A + P + 1, nout = A + P + 2, flowFrom},
   (* net inflow into a side = flow out of it through e *)
   flowFrom[side_] := {If[MemberQ[side, nin], w$, 0] - If[MemberQ[side, nout], w$, 0],
     If[MemberQ[side, nin], kin$, 0] - If[MemberQ[side, nout], kout$, 0] - Total[Table[If[MemberQ[side, i], KCsym["Q", i], 0], {i, A}]]};
   sw = Complement[Range[A + P + 2], su];
   (* external leg: the probe's own energy and momentum; internal line: inflow on u's side *)
   If[sw === {nin} || sw === {nout}, -flowFrom[sw], flowFrom[su]]];

(* ---------- static-frame reduction of a vertex ---------- *)
(* kin: association symbol -> {energy, vector (linear combination of symbols)} *)
KCvec[x_] := Module[{y = Expand[x]}, If[y === 0, 0, CartesianMomentum[y]]];
KCcp[a_, b_] := If[a === 0 || b === 0, 0, ExpandScalarProduct[CartesianPair[KCvec[a], KCvec[b]]]];
KCeps3[a_, b_, c_] := If[a === 0 || b === 0 || c === 0, 0, EpsEvaluate[ExpandScalarProduct[Eps[KCvec[a], KCvec[b], KCvec[c]]]]];

(* trans = {sT, tT}: the symbols of the spin and isospin transition vectors of a vertex between nucleon and Delta.
   T^mu S^nu X_mu Y_nu with antisymmetric X_mu Y_nu is -(i/4) T.(X x Y) (sigma.T = 0), T^mu X_mu = -T.X *)
KCstatic[expr_, kin_Association, i_, trans_ : None] := Module[{x = expr, en, ve, sig = KCsym["sigma", i]},
   en[s_] := kin[s][[1]]; ve[s_] := kin[s][[2]];
   x = x /. Pair[Momentum[SA], Momentum[a_]] Pair[Momentum[SB], Momentum[b_]] :> I/2 KCeps3[sig, ve[a], ve[b]];
   If[trans =!= None,
    x = x /. Pair[Momentum[STA], Momentum[a_]] Pair[Momentum[STB], Momentum[b_]] :> -I/4 KCeps3[trans[[1]], ve[a], ve[b]];
    x = x /. Pair[Momentum[ST], Momentum[a_]] :> -KCcp[trans[[1]], ve[a]];
    x = x /. CartesianMomentum[tauT] -> CartesianMomentum[trans[[2]]]];
   x = x /. Pair[Momentum[S], Momentum[a_]] :> -1/2 KCcp[sig, ve[a]];
   x = x /. Pair[Momentum[v], Momentum[a_]] :> en[a];
   x = x /. Pair[Momentum[a_], Momentum[b_]] :> en[a] en[b] - KCcp[ve[a], ve[b]];
   x = x /. CartesianMomentum[tauN] -> CartesianMomentum[KCsym["tau", i]];
   Expand[ExpandScalarProduct[x]]];

(* (vertex Delta -> N) . (vertex N -> Delta) on nucleon i: S_j S^+_l = (2 delta_jl - i eps_jlm sigma_m)/3, the same for
   the isospin.  down, up: the two vertices, linear in the transition vectors {sT, tT} given in dn, upp *)
KCtransPair[down_, up_, i_, dn_, upp_] := Module[{j1 = CartesianIndex[Unique["j"]], j2 = CartesianIndex[Unique["j"]],
    a1 = CartesianIndex[Unique["a"]], a2 = CartesianIndex[Unique["a"]], prod, tt},
   prod = Expand[down up] /. {CartesianMomentum[dn[[1]]] -> j1, CartesianMomentum[upp[[1]]] -> j2,
      CartesianMomentum[dn[[2]]] -> a1, CartesianMomentum[upp[[2]]] -> a2};
   tt = If[Head[prod] === Plus, List @@ prod, {prod}];
   Expand[ExpandScalarProduct[EpsEvaluate[Total[Map[Contract[Expand[# (2/3 CartesianPair[j1, j2] - I/3 Eps[j1, j2, CartesianMomentum[KCsym["sigma", i]]]) *
           (2/3 CartesianPair[a1, a2] - I/3 Eps[a1, a2, CartesianMomentum[KCsym["tau", i]]])]] &, tt]]]]]];

(* ---------- operator products on one nucleon ---------- *)
KCdeg[term_, t_] := Count[{term}, CartesianMomentum[t], Infinity];
(* x . y on nucleon i (x to the left); sigma and tau of y are renamed before either reduction *)
KCopMul[x_, y_, i_] := Module[{s = KCsym["sigma", i], t = KCsym["tau", i], sp = Unique["sp"], tp = Unique["tq"], prod, terms,
    j1 = CartesianIndex[Unique["j"]], j2 = CartesianIndex[Unique["j"]], red},
   prod = Expand[x (y /. {CartesianMomentum[s] -> CartesianMomentum[sp], CartesianMomentum[t] -> CartesianMomentum[tp]})];
   red[expr_, a_, ap_] := Module[{tt = If[Head[expr] === Plus, List @@ expr, {expr}]},
     Expand[Total[Map[Function[tm, Which[
          KCdeg[tm, a] == 1 && KCdeg[tm, ap] == 1,
          Contract[(tm /. {CartesianMomentum[a] -> j1, CartesianMomentum[ap] -> j2}) (CartesianPair[j1, j2] + I Eps[j1, j2, CartesianMomentum[a]])],
          KCdeg[tm, ap] == 1, tm /. CartesianMomentum[ap] -> CartesianMomentum[a],
          True, tm]], tt]]]];
   Expand[ExpandScalarProduct[red[Expand[ExpandScalarProduct[red[prod, s, sp]]], t, tp]]]];

(* ordered partitions of a list into m non-empty blocks *)
KCorderedBlocks[l_List, m_Integer] := Module[{d = Length[l]},
   Map[Function[lab, Table[Pick[l, lab, j], {j, m}]], Select[Tuples[Range[m], d], Length[Union[#]] == m &]]];
KCnucleonArrangements[{P_, edges_}, A_] := Tuples[Table[
    With[{inc = Select[edges, MemberQ[#, i] &]}, Join @@ Table[KCorderedBlocks[inc, m], {m, Length[inc]}]], {i, A}]];

(* ---------- evaluation of one diagram ---------- *)
(* probes: {typeIn, typeOut}, types "A" or "pi"; blocks[[i]]: time-ordered list of the edge lists of the vertices
   of nucleon i; parts[[i]]: list of "LO" | "NLO" per vertex of nucleon i *)
(* kinematics: <|"w" -> energy, "k" -> in momentum, "kp" -> out momentum, "elimQ" -> True|False|>.  Further keys:
   "segs" -> for every nucleon the list of what runs between its vertices, "N" or "D" (Delta); default all "N"
   "edgeType" -> <|edge -> "rho"|> for the internal lines that are not pions
   "edgeEnergy" -> <|edge -> energy|>, "noPionPropagators" -> True, "keepZeroEnergy" -> True (used by Recoil.wl)
   "edgeFlow" -> <|edge -> {E, vec}|>, "nucleonPropagator" -> function of the energy (used by Loops.wl)
   An edge is {node, node} or {node, node, tag}; KCend[edge, 1 | 2] in a block names one end of a line that begins
   and ends on the same nucleon (Loops.wl). *)
$KCkinDefault = <|"w" -> w, "k" -> k, "kp" -> kp, "elimQ" -> True|>;

KCevalDiagram[{P_, edges_}, blocks_, A_, probes_, parts_, kinOpt_Association : $KCkinDefault] := Catch[Module[
   {nin = A + P + 1, nout = A + P + 2, flow, total = 1, idx, kk = Join[$KCkinDefault, kinOpt], ksub, legsOf, vertexExpr, etype, segs, rsym, ends},
   ksub = {w$ -> kk["w"], kin$ -> kk["k"], kout$ -> kk["kp"]};
   If[kk["elimQ"], AppendTo[ksub, KCsym["Q", A] -> kk["k"] - kk["kp"] - Sum[KCsym["Q", i], {i, A - 1}]]];
   etype = Lookup[kk, "edgeType", <||>];
   segs = Lookup[kk, "segs", Table[ConstantArray["N", Max[Length[blocks[[i]]] - 1, 0]], {i, A}]];
   (* "edgeFlow" -> <|edge -> {E, vec}|> gives the momenta of all lines (from the first to the second node) instead
      of the routing through the tree: for graphs with a loop (Loops.wl) *)
   flow = If[KeyExistsQ[kk, "edgeFlow"], kk["edgeFlow"],
     Association[Table[e -> Expand[KCedgeFlow[edges, e, A, P] /. ksub], {e, edges}]]];
   (* "edgeEnergy": energies of internal lines (from the first to the second node of the edge) in place of the static
      ones, for the time-ordered decomposition of Recoil.wl *)
   If[KeyExistsQ[kk, "edgeEnergy"], Do[flow[e] = {kk["edgeEnergy"][e], flow[e][[2]]}, {e, Keys[kk["edgeEnergy"]]}]];
   idx = Association[Table[edges[[j]] -> CartesianIndex[KCsym["c", j]], {j, Length[edges]}]];
   (* polarization symbols of the two ends of a rho line: {time component, vector} *)
   rsym[ed_, s_] := With[{j = First[FirstPosition[edges, ed]]}, {Symbol["rz" <> ToString[j] <> "x" <> ToString[s]], Symbol["rv" <> ToString[j] <> "x" <> ToString[s]]}];
   (* the ends of the lines at a vertex: a line that begins and ends at the vertex has both *)
   ends[n_, inc_] := Flatten[Map[Which[Head[#] === KCend, {#}, #[[1]] === #[[2]], {KCend[#, 1], KCend[#, 2]}, True, {KCend[#, If[#[[1]] === n, 1, 2]]}] &, inc], 1];
   (* legs of a vertex at node n with incident edges inc: {type, incoming {E, vec}, tag, polarization} sorted by type *)
   legsOf[n_, inc_] := SortBy[Table[Module[{ed = he[[1]], s = he[[2]], other},
        other = ed[[3 - s]];
        {Which[other == nin, probes[[1]], other == nout, probes[[2]], True, Lookup[etype, Key[ed], "pi"]],
         If[s == 1, -flow[ed], flow[ed]],
         Which[other == nin, "in", other == nout, "out", True, idx[ed]],
         If[other != nin && other != nout && Lookup[etype, Key[ed], "pi"] === "rho", rsym[ed, s], None]}], {he, ends[n, inc]}],
      {Position[$KCtypeOrder, #[[1]]][[1, 1]] &}];
   (* static vertex expression; nuc = 0 for a meson vertex; pNkin = {E, vec} of the incoming nucleon;
      trans = None or the transition vectors {sT, tT} of a vertex between nucleon and Delta *)
   vertexExpr[legs_, nuc_, part_, pNkin_, trans_ : None] := Module[{kin = <|v -> {1, 0}|>, rep = {}, ve},
     Do[With[{l = legs[[j]]},
        kin[KCsym["q", j]] = l[[2]];
        Which[
         l[[1]] === "pi", AppendTo[rep, CartesianIndex[KCsym["b", j]] ->
            Which[l[[3]] === "in", CartesianIndex[ain], l[[3]] === "out", CartesianIndex[aout], True, l[[3]]]],
         l[[1]] === "rho", AppendTo[rep, CartesianIndex[KCsym["b", j]] -> l[[3]]]; kin[KCsym["pol", j]] = l[[4]],
         l[[1]] === "A", kin[KCsym["pol", j]] = Which[l[[3]] === "in", {eps0In, epsIn}, l[[3]] === "out", {eps0Out, epsOut}, True, Abort[]]]],
      {j, Length[legs]}];
     If[nuc > 0, kin[pN] = pNkin];
     ve = Which[nuc > 0 && trans =!= None, VertexND[legs[[All, 1]], part], nuc > 0, VertexN[legs[[All, 1]], part], True, VertexPi[legs[[All, 1]]]];
     If[ve === 0, Throw[0]];
     KCstatic[ve /. rep, kin, Max[nuc, 1], trans]];
   (* nucleon lines *)
   Do[Module[{bl = blocks[[i]], sg = segs[[i]], en = 0, mom = KCsym["p", i], op = 1, first = True, legs, ve, pend = None, upQ, downQ,
       tu = {Symbol["sTu" <> ToString[i]], Symbol["tTu" <> ToString[i]]}, td = {Symbol["sTd" <> ToString[i]], Symbol["tTd" <> ToString[i]]}},
      Do[
       upQ = j < Length[bl] && sg[[j]] === "D"; downQ = j > 1 && sg[[j - 1]] === "D";
       If[upQ && downQ, Throw[0]];                                        (* would need a coupling of two Deltas *)
       legs = legsOf[i, bl[[j]]];
       ve = vertexExpr[legs, i, parts[[i, j]], {en, mom}, Which[upQ, tu, downQ, td, True, None]];
       en = Expand[en + Total[legs[[All, 2, 1]]]]; mom = Expand[mom + Total[legs[[All, 2, 2]]]];
       Which[
        upQ, pend = ve DeltaPropagator[en],                                 (* N -> Delta: wait for the partner *)
        True,
        If[downQ, ve = KCtransPair[ve, pend, i, td, tu]];
        op = If[first, ve, KCopMul[ve, op, i]]; first = False;
        If[j < Length[bl],
         If[PossibleZeroQ[en] && ! TrueQ[Lookup[kk, "keepZeroEnergy", False]], Throw[$KCreducible]];
         op = op Lookup[kk, "nucleonPropagator", I/# &][en]]],
       {j, Length[bl]}];
      total = total op],
    {i, A}];
   (* meson vertices *)
   Do[total = total vertexExpr[legsOf[n, Select[edges, MemberQ[#, n] &]], 0, "LO", {0, 0}], {n, A + 1, A + P}];
   (* propagators of the internal lines *)
   Do[If[FreeQ[ed, nin] && FreeQ[ed, nout],
     If[Lookup[etype, Key[ed], "pi"] === "rho",
      (* -i (g^munu - q^mu q^nu/mrho^2)/(q^2 - mrho^2) between the polarization slots of the two ends *)
      Module[{a = rsym[ed, 1], b = rsym[ed, 2], x = Expand[total], t00, tss, tqq, i1 = CartesianIndex[Unique["r"]], fl = flow[ed]},
       t00 = Coefficient[Coefficient[x, a[[1]]], b[[1]]];
       tss = (x /. {a[[1]] -> 0, b[[1]] -> 0}) /. {CartesianMomentum[a[[2]]] -> i1, CartesianMomentum[b[[2]]] -> i1};
       tss = If[Head[tss] === Plus, Total[Contract /@ (List @@ tss)], Contract[tss]];
       tqq = x /. {a[[1]] -> fl[[1]], b[[1]] -> fl[[1]]};
       tqq = If[fl[[2]] === 0, tqq /. (CartesianPair | Eps)[___, CartesianMomentum[a[[2]] | b[[2]]], ___] -> 0,
         ExpandScalarProduct[EpsEvaluate[MomentumExpand[tqq /. CartesianMomentum[a[[2]] | b[[2]]] -> CartesianMomentum[fl[[2]]]]]]];
       total = (-(t00 - tss) + tqq/mrho^2) RhoPropagator[fl[[1]]^2 - KCcp[fl[[2]], fl[[2]]]]],
      If[! TrueQ[Lookup[kk, "noPionPropagators", False]],
       total = total PionPropagator[flow[ed][[1]]^2 - KCcp[flow[ed][[2]], flow[ed][[2]]]]]]], {ed, edges}];
   KCsimplifyAmp[total]]];

(* contraction of the internal isospin indices and tidy-up *)
KCsimplifyAmp[x_] := Module[{y = Expand[x]},
   y = If[Head[y] === Plus, Total[Contract /@ List @@ y], Contract[y]];
   y = Expand[ExpandScalarProduct[EpsEvaluate[y]] /. CartesianPair[CartesianMomentum[e3], CartesianMomentum[e3]] -> 1];
   y];

(* ---------- nucleon-reducibility ---------- *)
(* True if the time order has an intermediate state of nucleons only: a cut through nucleon lines alone (each line
   cut once, between or outside its vertices) with the incoming probe before and the outgoing probe after the cut.
   The state has the energy of the probe, so in the static limit its propagator is 1/w and the time order is part
   of the kernel (the default).  "DropNucleonStates" -> True removes these time orders, for a calculation that
   treats the propagation of the nucleons in that state itself (rescattering); what is left is then one half of each
   pair of time orders and not a Feynman amplitude. *)
KCnucleonCutQ[t_, blocks_, A_] := Module[{P = t[[1]], ed = t[[2]], nin, nout, node, g, comps, cin, cout, others, ok = False},
   nin = A + P + 1; nout = A + P + 2;
   node[n_, e_] := If[n <= A, {n, First[FirstPosition[blocks[[n]], e]]}, n];
   g = Graph[Join[Flatten[Table[{i, j}, {i, A}, {j, Length[blocks[[i]]]}], 1], Range[A + 1, A + P + 2]],
     UndirectedEdge[node[#[[1]], #], node[#[[2]], #]] & /@ ed];
   comps = ConnectedComponents[g];
   cin = First[Select[comps, MemberQ[#, nin] &]]; cout = First[Select[comps, MemberQ[#, nout] &]];
   If[cin === cout, Return[False]];
   others = DeleteCases[comps, cin | cout];
   Do[Module[{B = Join[cin, Flatten[sub, 1]]},
      (* the part before the cut must be a prefix of every nucleon line *)
      If[AllTrue[Range[A], Function[i, Module[{js = Sort[Cases[B, {i, j_} :> j]]}, js === Range[Length[js]]]]], ok = True]],
     {sub, Subsets[others]}];
   ok];

(* ---------- driver ---------- *)
(* all diagrams of order <= nu; returns a list of associations with the keys
     "id", "P", "edges", "blocks", "parts", "segs", "etype", "order", "amp" and
     "kind": "tree"   every nucleon has one vertex
             "pole"   a nucleon has several vertices, joined by static nucleon propagators
             "delta"  as "pole", with a Delta(1232) between two of the vertices
             "rho"    a rho meson is exchanged
   Options: "OneVertexPerNucleon" -> True | False, "Delta" -> False | True, "Rho" -> False | True,
            "DropNucleonStates" -> False | True, "MaxNLO" -> 2, "Verbose" -> False
   Order: nu = 2A - 1 + (number of vertices of L_piN^(2) and of the b1 coupling) + 2 (number of rho lines). *)
KCgenerate[A_Integer, probes_List, nu_Integer, kinOpt_Association : <||>, treeFilter_ : (True &), opts___Rule] :=
  Module[{trees, res = {}, parts, amp, id = 0, budget, arr, nvert, single = TrueQ[Lookup[{opts}, "OneVertexPerNucleon", True]], verbose = TrueQ[Lookup[{opts}, "Verbose", False]], tev,
    dropRed = TrueQ[Lookup[{opts}, "DropNucleonStates", False]], delta = TrueQ[Lookup[{opts}, "Delta", False]], rho = TrueQ[Lookup[{opts}, "Rho", False]],
    maxNLO = Lookup[{opts}, "MaxNLO", 2], internal, et, segChoices},
   budget = nu - (2 A - 1);
   If[budget < 0, Return[{}]];
   trees = Select[KCtrees[A, A], treeFilter];
   Do[
    internal = Select[t[[2]], Max[#] <= A + t[[1]] &];
    Do[
     et = Association[# -> "rho" & /@ rl];
     arr = KCnucleonArrangements[t, A];
     If[single, arr = Select[arr, AllTrue[#, Length[#] == 1 &] &]];
     If[dropRed, arr = Select[arr, ! KCnucleonCutQ[t, #, A] &]];
     Do[
      nvert = Length /@ blocks;
      (* what runs between the vertices of each nucleon: N, or a Delta between two transition vertices *)
      segChoices = Tuples[Table[If[delta, Select[Tuples[{"N", "D"}, nvert[[i]] - 1], FreeQ[Partition[#, 2, 1], {"D", "D"}] &],
          {ConstantArray["N", nvert[[i]] - 1]}], {i, A}]];
      Do[
       (* vertices numbered over all nucleons; choose which are NLO *)
       Do[
        parts = Module[{c = 0}, Table[c++; If[MemberQ[nlo, c], "NLO", "LO"], {i, A}, {j, nvert[[i]]}]];
        {tev, amp} = AbsoluteTiming[KCevalDiagram[t, blocks, A, probes, parts, Join[kinOpt, <|"segs" -> sg, "edgeType" -> et|>]]];
        If[verbose, Print["  tree ", t, " vertices ", blocks, " ", parts, " ", sg, If[rl === {}, "", {" rho ", rl}], ": ",
          Which[amp === 0, "0", amp === $KCreducible, "reducible", True, "ok"], " (", Round[tev, 0.1], " s)"]];
        If[amp =!= 0 && amp =!= $KCreducible,
         id++;
         AppendTo[res, <|"id" -> id, "P" -> t[[1]], "edges" -> t[[2]], "blocks" -> blocks, "parts" -> parts, "segs" -> sg, "etype" -> et,
            "kind" -> Which[rl =!= {}, "rho", MemberQ[Flatten[sg], "D"], "delta", Max[nvert] > 1, "pole", True, "tree"],
            "order" -> 2 A - 1 + Length[nlo] + 2 Length[rl], "amp" -> amp|>]],
        {nlo, Subsets[Range[Total[nvert]], {0, Min[budget - 2 Length[rl], maxNLO]}]}],
       {sg, segChoices}],
      {blocks, arr}],
     {rl, If[rho, Subsets[internal, {0, Floor[budget/2]}], {{}}]}],
    {t, trees}];
   res];
