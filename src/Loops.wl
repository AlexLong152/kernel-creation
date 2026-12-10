(* ::Package:: *)
(* Loops.wl
   One-loop diagrams with static nucleons: enumeration of the graphs, the integrand of each from the Feynman rules of
   the generator, written with the integral over the loop momentum explicit, and the part of a loop that is a
   multiple-scattering term.  What FeynCalc can and cannot do for the rest is recorded below.

   Graph.  As in Diagrams.wl, nodes 1 ... A are nucleons, A+1 ... A+P meson vertices, A+P+1 and A+P+2 the probes.
   An edge is {node, node}; two lines between the same pair of nodes are {node, node, "a"} and {node, node, "b"}, a
   line that begins and ends at the same node is {node, node, "s"}.  blocks[[i]] is the list of vertices of nucleon i
   in time order, each vertex the list of its lines; the two ends of an "s" line on a nucleon are KCend[edge, 1] (where
   the loop momentum leaves) and KCend[edge, 2].

   KCloopGraphs[A]                     all connected graphs with one loop: {P, edges}
   KCloopArrangements[graph, A]        the ways to put the lines of each nucleon on time-ordered vertices, each with
                                       its symmetry factor: {blocks, factor}.  Two arrangements that differ by an
                                       exchange of equivalent lines or meson vertices are one diagram; an arrangement
                                       that such an exchange leaves unchanged has the factor 1/2.
   KCloopFlows[graph, A, kinOpt]       momentum of every line with the loop momentum (l0, lv) on one line of the loop
   KCloopIntegrand[A, P, edges, blocks, probes, parts, flows, kinOpt]
       i M before the integration Int d^4 l / (2 pi)^4: vertices, pion propagators i/(E^2 - q^2 - M^2) and the
       static nucleon propagators as KCnp[E], which stands for i/(E + i 0).
   KCloopGenerate[A, probes, kinOpt]   all one-loop diagrams with leading-order vertices (order nu = 2A + 1), except
       loops on external pion lines and arrangements with a nucleon on its energy shell outside the loop (numbers in
       $KCloopExternal, $KCloopZero), and
       those with a vertex of more than "MaxLegs" -> 4 lines (their number is left in $KCloopSkipped; the expansion
       of the Lagrangian to five and six fields takes minutes to hours):
       list of <|"P", "edges", "blocks", "parts", "factor", "flows", "num" (vertices and nucleon propagators),
       "pions" (momenta {E, vec} of the pion propagators), "integrand", "pinch"|>.
       i M = factor Int d^4 l/(2 pi)^4 integrand.
       A diagram in which two nucleon propagators have their poles at the same loop energy on opposite sides of the
       real axis ("pinch" -> True) is an iteration of the potential or of the one-nucleon amplitude: the two nucleons
       are on their energy shell between two interactions.  It is dropped, like the tree diagrams with a propagator
       of zero energy.

   Two parts of a loop.  A static nucleon between two of its vertices, with a pion in flight, can be on its
   energy shell.  At that pole of KCnp the pions run between static sources: a term of the multiple-scattering
   series (scattering on nucleon 1, then 2, then 1 again), which is not suppressed like a loop.  Close the contour of
   the l0 integral on the side of that pole:
     nucleon pole   the multiple-scattering term: the triple-scattering term of pion-nucleus scattering, 1/(8|q|)
                    in Liebig et al., Eur. Phys. J. A 47 (2011) 69, Eq. (8).  KCloopNucleonPole.
     pion poles on that side   the rest of the loop, with its ultraviolet divergences and counter terms.  For
                    the triple-scattering loop it is delta I_0 of Liebig Eqs. (32), (33): 7 % of the pole term at
                    |q| = 0.7 M.
   This holds for a nucleon that has absorbed the incoming probe and not yet emitted the outgoing one.  In the time
   order with the two vertices exchanged the nucleon pole lies next to pion poles on the same side of the axis; its
   residue would cancel against theirs, and the whole diagram is counted as "rest".  (The split
   i/(E + i0) = i P(1/E) + pi delta(E) is not this separation: the principal-value part of the uncrossed order
   contains the other half of the pole term.)
   In time-ordered language the first part is the sum of the time orders in which every intermediate state is a
   real one, the probe absorbed, not yet emitted, one pion in flight: the states that Recoil.wl keeps static.

   KCloopNucleonPole[integrand, l0]
       Int dl0/(2 pi) of the integrand, residues of the poles of KCnp[c0 + c1 l0] with c0 > 0 only (the nucleon has
       absorbed the incoming probe and not yet emitted the outgoing one), the other KCnp as i/E.  Result: integrand
       for Int d^3 l / (2 pi)^3; $Failed if such poles lie on both sides of the real axis or are of second order.
   KCint3[c, lq]    Int d^3 l/(2 pi)^3  c / ((l^2 + a^2) ((l - q)^2 + b^2)) = c/(4 pi |q|) ArcTan[|q|/(a + b)],
       lq = {a, b, |q|}; for a = b = 0 this is c/(8 |q|).  c must not depend on l.

   FeynCalc 10.2 and heavy-baryon loops (found by trying, checks/check_loops.wls):
     FCLoopFindTopologies        works with the static propagator SFAD[{{0, v.l}, -w}]; finds subtopologies
     FCLoopFindTopologyMappings  does not map two topologies that differ by a shift of l: it cannot derive momentum
                                 shifts when a propagator is not quadratic
     FCLoopFindIntegralMappings  works: recognises equal integrals from their parametric (Pak) form, if the
                                 kinematics is declared (v.v = 1, v.q = 0).  This is the tool to identify integrals
     FCFeynmanParametrize        works (parametric representation of the integral)
     FCLoopIntegralToGraph       fails for a static propagator.  With the nucleon propagator replaced by a massive
                                 one, 1/((l + p)^2 - m^2), it returns the graph: the way to identify a diagram
     TID                         leaves tensor integrals with a static propagator as they are: the reduction to
                                 the functions J_n, gamma_n of Bernard, Kaiser, Meissner (Int. J. Mod. Phys. E 4
                                 (1995) 193, App. B) has to be coded (split l into v (v.l) and the rest)

   Not done: the integrals.  The multiple-scattering part needs three-dimensional integrals beyond the one of KCint3;
   the rest needs the tensor reduction, the loop functions and the counter terms (L_piN^(3), L_pipi^(4), two-nucleon
   contact terms with probes).  Vertices of L_piN^(2) in a loop (order 2A + 2) are not generated.
*)

If[! ValueQ[$KCtypeOrder], Get[FileNameJoin[{DirectoryName[$InputFileName], "Diagrams.wl"}]]];

(* ---------- enumeration ---------- *)
KCloopTag[edges_] := Module[{s = Sort[edges], t},
   t = Tally[s];
   Sort[Flatten[Map[Which[#[[1, 1]] === #[[1, 2]], {Append[#[[1]], "s"]}, #[[2]] == 2, {Append[#[[1]], "a"], Append[#[[1]], "b"]}, True, {#[[1]]}] &, t], 1]]];
KCloopCanon[edges_, A_, P_] := First[Sort[Table[Sort[Sort /@ (edges /. Thread[Range[A + 1, A + P] -> p])], {p, Permutations[Range[A + 1, A + P]]}]]];

KCloopGraphs[A_Integer] := KCloopGraphs[A] = Module[{out = {}},
   Do[Module[{nn = A + P, base, excess = A - P + 2, degs},
      base = Join[ConstantArray[1, A], ConstantArray[3, P]];
      degs = Map[# + base &, Join @@ (Permutations /@ IntegerPartitions[excess, {nn}, Range[0, excess]])];
      Do[Do[Module[{dt = d},
          dt[[uv[[1]]]]--; dt[[uv[[2]]]]--;
          If[Min[dt] >= 1,
           out = Join[out, {P, KCloopTag[KCloopCanon[Append[#, uv], A, P]]} & /@ KCpruferTrees[Join[dt, {1, 1}]]]]],
         {uv, Select[Tuples[Range[nn], 2], #[[1]] <= #[[2]] &]}], {d, degs}]],
    {P, 0, A + 2}];
   DeleteDuplicates[out]];

(* maps of the lines onto themselves that leave the graph unchanged: permutations of the meson vertices, exchange of
   the two lines "a", "b".  Each is a list of rules edge -> edge. *)
KCloopAut[{P_, edges_}, A_] := Module[{maps = {}, par = Select[edges, Length[#] == 3 && #[[3]] === "a" &], img},
   Do[
    img = Map[If[Length[#] == 3, Append[Sort[#[[1 ;; 2]] /. Thread[Range[A + 1, A + P] -> p]], #[[3]]], Sort[# /. Thread[Range[A + 1, A + P] -> p]]] &, edges];
    If[Sort[img] === Sort[edges],
     AppendTo[maps, Thread[edges -> img]];
     If[par =!= {}, AppendTo[maps, Thread[edges -> (img /. {"a" -> "b", "b" -> "a"})]]]],
    {p, Permutations[Range[A + 1, A + P]]}];
   maps];

KCloopArrangements[t : {P_, edges_}, A_] := Module[{aut = KCloopAut[t, A], ends, per, arr, nf, act, selfN, selfM},
   ends[i_] := Flatten[Map[Which[#[[1]] === i && #[[2]] === i, {KCend[#, 1], KCend[#, 2]}, MemberQ[#[[1 ;; 2]], i], {#}, True, {}] &, edges], 1];
   per = Table[With[{inc = ends[i]}, Join @@ Table[KCorderedBlocks[inc, m], {m, Length[inc]}]], {i, A}];
   (* a line that begins and ends on a nucleon: its end 1 is not later than its end 2 *)
   per = Table[Select[per[[i]], Function[bl, AllTrue[Cases[bl, KCend[e_, 1] :> e, Infinity],
         Function[e, FirstPosition[bl, KCend[e, 1]][[1]] <= FirstPosition[bl, KCend[e, 2]][[1]]]]]], {i, A}];
   arr = Tuples[per];
   nf[x_] := Map[Sort, x, {2}];
   act[x_, g_] := nf[x /. g];
   selfN[x_] := Count[Flatten[x, 1], bl_ /; ! FreeQ[bl, KCend[_, 1]] && ! FreeQ[bl, KCend[_, 2]]];   (* both ends at one vertex *)
   selfM = Count[edges, e_ /; Length[e] == 3 && e[[3]] === "s" && e[[1]] > A];
   Flatten[Map[Function[x, Module[{orbit = act[x, #] & /@ aut, me = nf[x]},
        If[me === First[Sort[orbit]], {{x, 1/(Count[orbit, me] 2^(selfN[x] + selfM))}}, {}]]], arr], 1]];

(* ---------- momenta ---------- *)
(* the line of the loop that carries (l0, lv), from its first to its second node *)
KCloopLine[{P_, edges_}, A_] := Module[{s = Select[edges, Length[#] == 3 &], cyc},
   Which[
    s =!= {}, First[s],
    True, cyc = FindCycle[Graph[UndirectedEdge @@@ edges], Infinity, 1];
    First[Select[edges, MemberQ[List @@@ First[cyc], # | Reverse[#]] &]]]];

KCloopFlows[t : {P_, edges_}, A_, kinOpt_Association : <||>] := Module[{kk = Join[$KCkinDefault, kinOpt], ksub, c = KCloopLine[t, A], tree, nin = A + P + 1, nout = A + P + 2, fl = <||>, flowFrom, pair},
   ksub = {w$ -> kk["w"], kin$ -> kk["k"], kout$ -> kk["kp"]};
   If[kk["elimQ"], AppendTo[ksub, KCsym["Q", A] -> kk["k"] - kk["kp"] - Sum[KCsym["Q", i], {i, A - 1}]]];
   tree = DeleteCases[edges, c];
   pair[e_] := e[[1 ;; 2]];
   flowFrom[side_] := {If[MemberQ[side, nin], w$, 0] - If[MemberQ[side, nout], w$, 0],
       If[MemberQ[side, nin], kin$, 0] - If[MemberQ[side, nout], kout$, 0] - Total[Table[If[MemberQ[side, i], KCsym["Q", i], 0], {i, A}]]} +
     {l0, lv} (Boole[MemberQ[side, c[[2]]]] - Boole[MemberQ[side, c[[1]]]]);
   Do[Module[{g = Graph[Range[A + P + 2], UndirectedEdge @@@ (pair /@ DeleteCases[tree, e])], su, sw},
      su = VertexComponent[g, e[[1]]]; sw = Complement[Range[A + P + 2], su];
      fl[e] = Expand[If[sw === {nin} || sw === {nout}, -flowFrom[sw], flowFrom[su]] /. ksub]], {e, tree}];
   fl[c] = {l0, lv};
   fl];

(* ---------- integrand ---------- *)
KCloopIntegrand[A_, P_, edges_, blocks_, probes_, parts_, flows_Association, kinOpt_Association : <||>] :=
  KCevalDiagram[{P, edges}, blocks, A, probes, parts, Join[kinOpt, <|"edgeFlow" -> flows, "nucleonPropagator" -> (KCnp[#] &)|>]];

(* two nucleon propagators with their poles at the same l0 on opposite sides of the real axis *)
KCloopPinchQ[x_, l0_] := Module[{nps = Union[Cases[x, _KCnp, Infinity]], pl},
   pl = Select[Map[{D[First[#], l0], First[#]} &, nps], ! PossibleZeroQ[#[[1]]] &];
   AnyTrue[Subsets[pl, {2}], #[[1, 1]] #[[2, 1]] < 0 && PossibleZeroQ[Together[(#[[1, 2]] /. l0 -> 0)/#[[1, 1]] - (#[[2, 2]] /. l0 -> 0)/#[[2, 1]]]] &]];

(* number of pion legs and of all legs of the meson vertices of a graph *)
KCloopMesonLegs[{P_, edges_}, A_, probes_] := Table[Module[{inc = Select[edges, MemberQ[#[[1 ;; 2]], n] &], types},
     types = Flatten[Map[Function[e, Table[With[{o = e[[3 - s]]}, Which[o == A + P + 1, probes[[1]], o == A + P + 2, probes[[2]], True, "pi"]],
          {s, Which[e[[1]] === e[[2]], {1, 2}, e[[1]] === n, {1}, True, {2}]}]], inc]];
     {Count[types, "pi"], Length[types]}], {n, A + 1, A + P}];

Options[KCloopGenerate] = {"Verbose" -> False, "Graphs" -> All, "MaxLegs" -> 4};
$KCloopSkipped = 0;   (* graphs and arrangements left out because a vertex has more than "MaxLegs" legs *)
$KCloopExternal = 0;  (* arrangements left out because a pion line outside the loop carries the momentum of a probe: a
                         self-energy insertion on an external pion line, which is the renormalization of the pion field
                         and mass and not a diagram (its propagator is 1/0 on the mass shell) *)
$KCloopZero = 0;      (* arrangements left out because a nucleon propagator outside the loop has zero energy: self-energy
                         of an external nucleon line, or an iteration *)
KCloopExternalQ[fl_, internal_List, kinOpt_Association] := Module[{w0 = Lookup[kinOpt, "w", w], pk = {Lookup[kinOpt, "k", k], Lookup[kinOpt, "kp", kp]}},
   AnyTrue[internal, Function[e, With[{q = fl[e]}, FreeQ[q, l0 | lv] &&
        AnyTrue[Tuples[{pk, {1, -1}}], Function[t, PossibleZeroQ[q[[1]] - t[[2]] w0] && Expand[q[[2]] - t[[2]] t[[1]]] === 0]]]]]];
KCloopGenerate[A_Integer, probes_List, kinOpt_Association : <||>, OptionsPattern[]] := Module[{res = {}, graphs, nin, nout, internal, verbose = TrueQ[OptionValue["Verbose"]], ml},
   graphs = If[OptionValue["Graphs"] === All, KCloopGraphs[A], OptionValue["Graphs"]];
   (* a meson vertex with an odd number of pions vanishes *)
   graphs = Select[graphs, AllTrue[KCloopMesonLegs[#, A, probes], EvenQ[#[[1]]] &] &];
   $KCloopExternal = 0; $KCloopZero = 0;
   $KCloopSkipped = Count[graphs, _?(Max[0, KCloopMesonLegs[#, A, probes][[All, 2]]] > OptionValue["MaxLegs"] &)];
   graphs = Select[graphs, Max[0, KCloopMesonLegs[#, A, probes][[All, 2]]] <= OptionValue["MaxLegs"] &];
   Do[Module[{P = t[[1]], ed = t[[2]], fl, arrs},
      nin = A + P + 1; nout = A + P + 2;
      fl = KCloopFlows[t, A, kinOpt];
      internal = Select[ed, FreeQ[#[[1 ;; 2]], nin] && FreeQ[#[[1 ;; 2]], nout] &];
      arrs = KCloopArrangements[t, A];
      With[{n0 = Length[arrs]},
       arrs = Select[arrs, Max[Length /@ Flatten[#[[1]], 1]] <= OptionValue["MaxLegs"] &];   (* lines at each nucleon vertex *)
       $KCloopSkipped += n0 - Length[arrs]];
      If[KCloopExternalQ[fl, internal, kinOpt], $KCloopExternal += Length[arrs]; arrs = {}];
      If[verbose, Print["loop graph ", t, ": ", Length[arrs], " arrangements"]];
      Do[Module[{blocks = a[[1]], parts, num},
         parts = Map[ConstantArray["LO", Length[#]] &, blocks];
         num = KCevalDiagram[t, blocks, A, probes, parts, Join[kinOpt, <|"edgeFlow" -> fl, "nucleonPropagator" -> (KCnp[#] &), "noPionPropagators" -> True|>]];
         If[num === $KCreducible, $KCloopZero++];
         If[num =!= 0 && num =!= $KCreducible,
          AppendTo[res, <|"P" -> P, "edges" -> ed, "blocks" -> blocks, "parts" -> parts, "factor" -> a[[2]], "flows" -> fl, "num" -> num,
            "pions" -> (fl /@ internal), "pinch" -> KCloopPinchQ[num, l0],
            "integrand" -> num Product[PionPropagator[fl[e][[1]]^2 - KCcp[fl[e][[2]], fl[e][[2]]]], {e, internal}],
            "kind" -> "loop", "order" -> 2 A + 1|>]]],
       {a, arrs}]],
    {t, graphs}];
   res];

(* ---------- the nucleon pole ---------- *)
(* A static propagator KCnp[c0 + c1 l0] between two vertices of a nucleon belongs to a real intermediate state if
   c0 > 0: the nucleon has absorbed the energy of the incoming probe and the outgoing probe is not yet emitted (the
   sign is taken at w = M = 1).  Its pole is at l0 = -c0/c1, where the pions of the loop carry the energy c0 forward
   in time; the contour is closed on the side of that pole.  Poles with c0 <= 0 are left to the rest of the loop:
   with the contour on their side they would cancel against the pion poles next to them. *)
KCloopNucleonPole[integrand_, l0_] := Module[{x = Expand[integrand], nps, sel, one, pos},
   pos[c_] := TrueQ[(c /. {w -> 1, M -> 1}) > 0];
   nps = Union[Cases[x, _KCnp, Infinity]];
   If[AnyTrue[nps, ! FreeQ[D[First[#], l0], l0] &], Return[$Failed]];    (* the energies have to be linear in l0 *)
   sel = Select[nps, ! PossibleZeroQ[D[First[#], l0]] && pos[First[#] /. l0 -> 0] &];
   If[sel === {}, Return[0]];
   If[Length[Union[Sign[D[First[#], l0]] & /@ sel]] > 1, Return[$Failed]];  (* poles on both sides: no unique separation *)
   If[AnyTrue[sel, Exponent[x, #] > 1 &], Return[$Failed]];               (* a pole of second order *)
   one[np_] := Module[{en = First[np], c1, sol},
     c1 = D[en, l0];
     sol = First[Solve[en == 0, l0]];
     (* Int dl0/(2 pi) i/(E + i0) f, contour closed on the side of the pole: f / |c1| at the pole *)
     (Coefficient[x, np, 1] /. sol /. KCnp[e_] :> I/e)/Abs[c1]];
   Total[one /@ sel]];

KCint3[c_, {a_, b_, q_}] := If[a === 0 && b === 0, c/(8 q), c/(4 Pi q) ArcTan[q/(a + b)]];
