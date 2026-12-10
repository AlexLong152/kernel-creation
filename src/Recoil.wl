(* ::Package:: *)
(* Recoil.wl
   Time-ordered decomposition of a static tree diagram, and the first correction in 1/m_N of its energy denominators
   (recoil of the nucleons; for Compton scattering the "retardation" of the exchanged pion).

   Why this is not a Feynman rule.  In a static diagram every nucleon line has the energy 0, and the energy of every pion
   line follows from the energies of the probes.  With kinetic energies p^2/2m the energy of a pion line follows from
   energy conservation at either of its two ends, and the two values agree only if the nucleons are on their energy
   shell.  Between nuclear wave functions they are not: the kernel is needed at momenta p_i, p_i' with
   Sum p_i^2/2m + w_in /= Sum p_i'^2/2m + w_out.  Time-ordered perturbation theory says what to do: each time order of
   the vertices has its own denominators 1/(E - E_j), E_j the energy of the intermediate state j, and E has to be chosen.

   Decomposition.  A tree with V vertices (the vertices on the nucleons, in the given order on each nucleon, and the meson
   vertices), L pion lines and N_p static nucleon propagators, V - 1 = L + N_p:
     i M = Sum over the time orders of   Prod(vertices)  i^N_p  Prod_lines i/(2 om_e)  Prod_states 1/D_j ,
     D_j = w_in [in absorbed before j] - w_out [out emitted before j] - Sum_{pions in flight in j} om_e   (static),
   om_e = Sqrt[M^2 + q_e^2].  The vertices are the Feynman rules, with the energy +om_e flowing along the line in the
   direction of time.  This is the decomposition of each propagator into its two poles; it reproduces the Feynman
   amplitude as long as the product of the two vertices at the ends of a line is at most linear in the energy of that
   line (true for the leading vertices: at most one Weinberg-Tomozawa vertex per line).  KCrecoil returns the sum as
   "static"; KCrecoilStaticQ compares it with the Feynman amplitude.  Do not use the result if they differ.

   Recoil.  With kinetic energies D_j -> D_j + delta_j,
     delta_j = T_ref - T_j ,   T_j = Sum_n (momentum of nucleon n in state j)^2 / 2 m_N ,
     T_ref = (1 - x) T_initial + x T_final ,
   and the correction of first order in 1/m_N is
     i M_recoil = Sum over time orders of (term) * Sum_j ( - delta_j / D_j ).
   The reference energy matters only off the shell T_initial = T_final: results for different x differ by terms
   proportional to T_final - T_initial.  Between nuclear states such terms are (E - H_0) on a wave function, that is
   the potential times the kernel, which belongs to the reducible part.  x = 1/2 ("Reference" -> 1/2, the default)
   treats initial and final state alike and is what the literature uses:
     Compton scattering   Beane et al., Nucl. Phys. A 747 (2005) 311, Eq. (36): w^2 -> w^2 + w (p'.k' - p.k)/m in the
                          propagator of the pion that carries the energy w.  Reproduced on the shell for every x, and
                          off the shell by the one-pion-exchange diagrams for x = 1/2 only.
     pi0 photoproduction  Lenkewitz et al., Eur. Phys. J. A 49 (2013) 20, Eqs. (27), (28): a1', b2', b3', b5', b6'
                          reproduced (with two corrections of the printed expressions), b1', b4' not.
   Both in checks/check_recoil.wls, which lists the details.

   Which states.  A state whose static denominator can vanish (the probe absorbed, the outgoing probe not yet emitted,
   one pion in flight, w >= M: a real N N pi state) must not be expanded: the expansion replaces a cut by a pole of
   second order.  Option "Expand" -> f selects the states (f gets <|"D", "pions", "absorbed", "emitted", "done"|>):
     KCexpandAll           every state: for w below the pion threshold (Compton scattering),
     KCexpandClosed        every state but those with one pion in flight between the absorption of the incoming and the
                           emission of the outgoing probe: pion production at threshold ("intermediate N N pi states
                           are taken in the static limit", Lenkewitz et al.).

   Nucleons with several vertices (option "Blocks" -> blocks of the diagram): the static nucleon propagators become
   denominators of states like the others, and their correction is the kinetic energy of the nucleon between its
   vertices.  This part has been compared with no publication; the decomposition itself is tested (KCrecoilStaticQ).

   Iterations.  A time order with a state of nucleons only that has the energy of the initial state (both probes
   have acted or neither, no pion in flight) is an iteration of the potential: its static denominator is zero.  Such
   time orders occur in diagrams in which every single static propagator has a non-zero energy (the two nucleons have
   the energies +w and -w); the Feynman amplitude then contains their finite remainder.  KCtimeOrders leaves them
   out, KCrecoil reports their number as "zeroStates", and the sum "static" then differs from the Feynman amplitude:
   no recoil correction should be used for such a diagram.

   Not covered: Delta lines, loops, the second term that Lenkewitz et al. have in the two time orders that end with the
   N N pi state (from the Q-box calculation of H. Krebs, PhD thesis, Bonn 2003), and the terms that restore the
   orthonormality of the nuclear states (Okubo / unitary transformation), which are of the same order for an
   energy-dependent kernel.

   Nucleon labels: a diagram is one assignment of the vertices to the nucleons 1 ... A; the generator lists every
   assignment as its own diagram (the "+ (1 <-> 2)" of the two-nucleon formulas, all permutations for A = 3), and
   KCrecoil is called per diagram.
*)

If[! ValueQ[$KCtypeOrder], Get[FileNameJoin[{DirectoryName[$InputFileName], "Diagrams.wl"}]]];

SetAttributes[om, NHoldAll];        (* om[j]: on-shell energy of internal line j; the index is not a number to round *)
KCexpandAll = (True &);
KCexpandClosed = (! (#["absorbed"] == 1 && #["emitted"] == 0 && #["pions"] == 1) &);

(* three-momentum along every edge (first to second node), with the kinematics of kinOpt *)
KCflow3[{P_, edges_}, A_, kk_] := Module[{ksub = {w$ -> kk["w"], kin$ -> kk["k"], kout$ -> kk["kp"]}},
   If[kk["elimQ"], AppendTo[ksub, KCsym["Q", A] -> kk["k"] - kk["kp"] - Sum[KCsym["Q", i], {i, A - 1}]]];
   Association[Table[e -> Expand[KCedgeFlow[edges, e, A, P][[2]] /. ksub], {e, edges}]]];

(* on-shell energy of the internal line number j of the edge list: om[j]; KComRules gives the square roots *)
KComRules[t : {P_, edges_}, A_, kinOpt_Association : <||>] := Module[{kk = Join[$KCkinDefault, kinOpt], nin = A + P + 1, nout = A + P + 2, fl},
   fl = KCflow3[t, A, kk];
   Association[Table[With[{e = edges[[j]]}, If[FreeQ[e, nin] && FreeQ[e, nout], om[j] -> Sqrt[M^2 + KCcp[fl[e], fl[e]]], Nothing]], {j, Length[edges]}]]];

(* all time orders of a diagram.  blocks: the vertices of each nucleon in time order (Automatic: one vertex each).
   Returns a list of <|"order" -> vertices in time order ({nucleon, number} or the node of a meson vertex),
     "num" -> product of the vertices, "dirs" -> +1 | -1 per internal line (energy om from its first to its second
     node or back), "factor" -> i^N_p Prod i/(2 om), "amp" -> the term (static denominators), "states" -> list of
     <|"D" -> static denominator, "pions", "absorbed", "emitted", "done" -> vertices before the state|>|> *)
KCtimeOrders[t : {P_, edges_}, A_, probes_, parts_, kinOpt_Association : <||>, blocksIn_ : Automatic] := Module[
   {kk = Join[$KCkinDefault, kinOpt], nin = A + P + 1, nout = A + P + 2, nodes, internal, blocks, vin, vout, win, wout, endNode, cache = <||>, np, eval, perms},
   blocks = If[blocksIn === Automatic, Table[{Select[edges, MemberQ[#, i] &]}, {i, A}], blocksIn];
   nodes = Join[Flatten[Table[{i, j}, {i, A}, {j, Length[blocks[[i]]]}], 1], Range[A + 1, A + P]];
   internal = Select[Range[Length[edges]], FreeQ[edges[[#]], nin] && FreeQ[edges[[#]], nout] &];
   endNode[e_, s_] := With[{n = e[[s]]}, If[n <= A, {n, First[FirstPosition[blocks[[n]], e]]}, n]];
   vin = With[{e = First[Select[edges, MemberQ[#, nin] &]]}, endNode[e, If[e[[1]] == nin, 2, 1]]];
   vout = With[{e = First[Select[edges, MemberQ[#, nout] &]]}, endNode[e, If[e[[1]] == nout, 2, 1]]];
   win = kk["w"]; wout = Lookup[kk, "wOut", kk["w"]];
   np = Total[Length /@ blocks] - A;
   (* the product of the vertices depends on the time order only through the directions of the lines *)
   eval[en_] := (If[! KeyExistsQ[cache, en], cache[en] = KCevalDiagram[t, blocks, A, probes, parts,
        Join[kinOpt, <|"edgeEnergy" -> en, "noPionPropagators" -> True, "nucleonPropagator" -> (1 &), "keepZeroEnergy" -> True|>]]]; cache[en]);
   (* the vertices of a nucleon keep their order *)
   perms = Select[Permutations[nodes], Function[pm, AllTrue[Range[A], Function[i, Cases[pm, {i, j_} :> j] === Range[Length[blocks[[i]]]]]]]];
   $KCzeroStateOrders = 0;
   Table[Module[{pos, en, amp, states},
     pos = Association[Thread[perm -> Range[Length[perm]]]];
     (* energy along the edge from its first to its second node: +om if the first node is the earlier one *)
     en = Association[Table[edges[[j]] -> If[pos[endNode[edges[[j]], 1]] < pos[endNode[edges[[j]], 2]], om[j], -om[j]], {j, internal}]];
     states = Table[Module[{done = Take[perm, n], fly},
        fly = Select[internal, Xor[MemberQ[done, endNode[edges[[#]], 1]], MemberQ[done, endNode[edges[[#]], 2]]] &];
        <|"D" -> win Boole[MemberQ[done, vin]] - wout Boole[MemberQ[done, vout]] - Total[om /@ fly],
         "pions" -> Length[fly], "absorbed" -> Boole[MemberQ[done, vin]], "emitted" -> Boole[MemberQ[done, vout]], "done" -> done|>],
       {n, Length[perm] - 1}];
     (* a state of nucleons only with the energy of the initial state: an iteration of the potential.  Its static
        denominator vanishes; the time order is left out and counted in $KCzeroStateOrders *)
     If[AnyTrue[states, PossibleZeroQ[#["D"]] &], $KCzeroStateOrders++; Nothing,
      amp = eval[en];
      If[amp === 0 || amp === $KCreducible, Nothing,
       <|"order" -> perm, "num" -> amp, "dirs" -> Table[If[en[edges[[j]]] === om[j], 1, -1], {j, internal}],
        "factor" -> I^np Product[I/(2 om[j]), {j, internal}],
        "amp" -> amp I^np Product[I/(2 om[j]), {j, internal}]/Product[s["D"], {s, states}], "states" -> states|>]]],
    {perm, perms}]];

(* kinetic energy of the nucleons when the vertices `done` have acted: Sum_n (p_n + what n has absorbed)^2/2m *)
KCkinetic[done_, blocks_, fl_, A_] := Sum[Module[{pn = KCsym["p", n]},
     Do[If[MemberQ[done, {n, j}], Do[pn = pn + If[e[[1]] == n, -fl[e], fl[e]], {e, blocks[[n, j]]}]], {j, Length[blocks[[n]]]}];
     KCcp[Expand[pn], Expand[pn]]/(2 mN)], {n, A}];

Options[KCrecoil] = {"Reference" -> 1/2, "Expand" -> KCexpandAll, "Blocks" -> Automatic};
(* returns <|"static" -> sum of the time orders, "recoil" -> first correction in 1/mN, "orders" -> the time orders with
   their corrections and, per state, "delta" -> T_ref - T_j and "expanded" -> True | False, "omRules" -> om[j] -> Sqrt[...]|> *)
KCrecoil[t : {P_, edges_}, A_, probes_, parts_, kinOpt_Association : <||>, OptionsPattern[]] := Module[
   {kk = Join[$KCkinDefault, kinOpt], ords, x = OptionValue["Reference"], sel = OptionValue["Expand"], blocks = OptionValue["Blocks"], fl, all, ti, tf, tref},
   If[blocks === Automatic, blocks = Table[{Select[edges, MemberQ[#, i] &]}, {i, A}]];
   ords = KCtimeOrders[t, A, probes, parts, kinOpt, blocks];
   fl = KCflow3[t, A, kk];
   all = Flatten[Table[{i, j}, {i, A}, {j, Length[blocks[[i]]]}], 1];
   ti = KCkinetic[{}, blocks, fl, A]; tf = KCkinetic[all, blocks, fl, A]; tref = (1 - x) ti + x tf;
   ords = Map[Function[o, Module[{st},
       st = Map[Append[#, <|"delta" -> Expand[tref - KCkinetic[#["done"], blocks, fl, A]], "expanded" -> TrueQ[sel[#]]|>] &, o["states"]];
       Join[o, <|"states" -> st, "recoil" -> o["amp"] Total[Map[If[#["expanded"], -#["delta"]/#["D"], 0] &, st]]|>]]], ords];
   <|"static" -> Total[#["amp"] & /@ ords], "recoil" -> Total[#["recoil"] & /@ ords], "orders" -> ords, "omRules" -> KComRules[t, A, kinOpt],
    "zeroStates" -> $KCzeroStateOrders, "flow" -> fl|>];

(* does the sum of the time orders reproduce the Feynman amplitude?  Numerically, at the values vals (exact numbers
   for the vectors and constants of the amplitude; the om[j] become square roots).  KCnum of Numeric.wl is needed. *)
KCrecoilStaticQ[r_Association, feynman_, vals_Association, tol_ : 10^-20] := Module[{a, b},
   a = N[KCnum[r["static"] /. Normal[r["omRules"]], vals], 40]; b = N[KCnum[feynman, vals], 40];
   Abs[a - b] <= tol Max[Abs[b], Abs[a], 10^-30]];
