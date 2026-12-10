#!/usr/bin/env wolframscript
(* Driver: all contributions to the kernel of a process, order by order; readable, Mathematica, LaTeX and Fortran
   output.  Called by ../generate.py; arguments as key=value:
     n=<nucleons> order=<nu> in=<probe> out=<probe> kin=general|threshold name=<dir> outdir=<path>
     poles=1|0 delta=1|0 rho=0|1 recoil=1|0 recoilref=<x> loops=1|0 sets=1|0 dropreducible=0|1
     gauge=coulomb|general topology=all|chain fortran=1|0 pdf=1|0 fortrantest=1|0 verbose=0|1
   Classes of contributions (see src/Report.wl, $KCclassPlain, for what each one is):
     tree, pole, delta, rho   Feynman diagrams (src/Diagrams.wl)
     recoil                   1/m corrections of the energy denominators (src/Recoil.wl)
     loop                     one-loop diagrams, integrands (src/Loops.wl)
   and src/Groups.wl finds the sets of diagrams that belong together. *)
root = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
Get[FileNameJoin[{root, "src", "Tools.wl"}]];
Get[FileNameJoin[{root, "src", "Diagrams.wl"}]];
Get[FileNameJoin[{root, "src", "Numeric.wl"}]];
Get[FileNameJoin[{root, "src", "Export.wl"}]];
Get[FileNameJoin[{root, "src", "Recoil.wl"}]];
Get[FileNameJoin[{root, "src", "Boost.wl"}]];
Get[FileNameJoin[{root, "src", "Loops.wl"}]];
Get[FileNameJoin[{root, "src", "Groups.wl"}]];
Get[FileNameJoin[{root, "src", "Report.wl"}]];

args = Association[Rule @@@ (StringSplit[#, "=", 2] & /@ Select[Rest[$ScriptCommandLine], StringContainsQ[#, "="] &])];
flag[key_, default_] := Lookup[args, key, default] === "1";
A = ToExpression[args["n"]]; nu = ToExpression[args["order"]];
pin = args["in"]; pout = args["out"];
kinMode = Lookup[args, "kin", "general"];
name = Lookup[args, "name", "n" <> ToString[A] <> "_o" <> ToString[nu] <> "_" <> pin <> "_" <> pout];
outdir = FileNameJoin[{Lookup[args, "outdir", FileNameJoin[{root, "out"}]], name}];
doFortran = flag["fortran", "1"]; doPdf = flag["pdf", "1"]; doFtest = flag["fortrantest", "1"];
poles = flag["poles", "1"]; dropRed = flag["dropreducible", "0"]; verbose = flag["verbose", "0"];
deltaQ = flag["delta", "1"] && poles; rhoQ = flag["rho", "0"]; recoilQ = flag["recoil", "1"]; loopQ = flag["loops", "1"]; setsQ = flag["sets", "1"];
recoilRef = ToExpression[Lookup[args, "recoilref", "1/2"]];
gauge = Lookup[args, "gauge", "coulomb"];
Quiet[CreateDirectory[outdir]];

probes = {KCprobeLeg[pin], KCprobeLeg[pout]};
photonQ = MemberQ[{pin, pout}, "photon"];
reaction = Which[pin === "photon" && pout === "photon", "Compton", pin =!= "photon" && pout =!= "photon", "pion",
   pin === "photon", "photoproduction", True, "radiativecapture"];
base = reaction <> "-diagrams";
topology = Lookup[args, "topology", "all"];
chainQ[t_] := Module[{P = t[[1]], ed = t[[2]], nin, nout, inner},
   nin = A + P + 1; nout = A + P + 2;
   inner = Select[ed, Max[#] <= A &];
   P == 0 && Length[inner] == A - 1 && Max[Count[Flatten[inner], #] & /@ Range[A]] <= 2 &&
    With[{ends = Select[Range[A], Count[Flatten[inner], #] <= 1 &]},
     A == 1 || (Sort[First /@ Select[ed, MemberQ[#, nin | nout] &]] === Sort[ends] &&
        First[First[Select[ed, MemberQ[#, nin] &]]] =!= First[First[Select[ed, MemberQ[#, nout] &]]])]];
treeFilter = If[topology === "chain", chainQ, True &];
kin = <|"w" -> w, "k" -> k, "kp" -> kp, "elimQ" -> True|>;   (* Q_A = k - kp - Sum_{i<A} Q_i *)
If[kinMode === "threshold",
  kin["w"] = M;
  If[probes[[1]] === "pi", kin["k"] = 0];
  If[probes[[2]] === "pi", kin["kp"] = 0]];

say[x__] := Print[x];
say["process: ", pin, " + ", A, "N -> ", pout, " + ", A, "N,  orders nu = ", 2 A - 1, " ... ", nu, " (O(q^nu)),  kinematics: ", kinMode];
If[nu < 2 A - 1, say["lowest order for ", A, " nucleons is nu = ", 2 A - 1, "; nothing to do"]; Exit[0]];
loopQ = loopQ && nu >= 2 A + 1;
classOn = <|"tree" -> True, "pole" -> poles, "delta" -> deltaQ, "rho" -> rhoQ && nu >= 2 A + 1, "recoil" -> recoilQ && nu >= 2 A, "loop" -> loopQ|>;
say["\nwhat is generated (every class is listed separately in the report and the Fortran module):"];
Do[say["  ", StringPadRight[c, 7], If[classOn[c], "yes  ", "no   "], $KCclassPlain[c]], {c, $KCclassOrder}];
say["  boost  ", "text ", $KCclassPlain["boost"], "\n"];

t0 = AbsoluteTime[]; stage[x_] := (say["  [", x, ": ", Round[AbsoluteTime[] - t0], " s]"]; t0 = AbsoluteTime[]);
checks = {};
(* ================= Feynman diagrams at tree level ================= *)
{tgen, all} = AbsoluteTiming[KCgenerate[A, probes, nu, kin, treeFilter, "Verbose" -> verbose,
    "DropNucleonStates" -> dropRed, "OneVertexPerNucleon" -> ! poles, "Delta" -> deltaQ, "Rho" -> rhoQ]];
(* real photons with transverse polarization (Coulomb gauge): eps_0 = 0, eps.k = 0, k^2 = omega^2 *)
photonRules = Join[
   If[pin === "photon", {eps0In -> 0, CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[kin["k"]]] -> 0,
      CartesianPair[CartesianMomentum[kin["k"]], CartesianMomentum[epsIn]] -> 0,
      CartesianPair[CartesianMomentum[kin["k"]], CartesianMomentum[kin["k"]]] -> kin["w"]^2}, {}],
   If[pout === "photon", {eps0Out -> 0, CartesianPair[CartesianMomentum[epsOut], CartesianMomentum[kin["kp"]]] -> 0,
      CartesianPair[CartesianMomentum[kin["kp"]], CartesianMomentum[epsOut]] -> 0,
      CartesianPair[CartesianMomentum[kin["kp"]], CartesianMomentum[kin["kp"]]] -> kin["w"]^2}, {}]];
post = If[gauge === "coulomb", photonRules, {}];
fix[x_] := Expand[KCchargeClose[x, pin, pout] /. post];     (* definite pion charges, gauge *)
fixS[x_] := x /. post;
(* "raw": open pion indices, any gauge; "ampG": pion charges closed, any gauge; "amp": what is printed and exported *)
all = Map[Join[#, <|"raw" -> #["amp"], "ampG" -> KCchargeClose[#["amp"], pin, pout]|>] &, all];
all = Map[Append[#, "amp" -> Expand[#["ampG"] /. post]] &, all];
all = Module[{c = 0}, Map[Append[#, "id" -> If[#["amp"] =!= 0, ++c, 0]] &, SortBy[all, {#["order"], Position[$KCclassOrder, #["kind"]][[1, 1]]} &]]];
diags = Select[all, #["id"] > 0 &];
If[post =!= {}, say["photon: transverse polarization (Coulomb gauge), eps_0 = 0, eps.k = 0, k^2 = omega^2"]];
say[Length[diags], " non-vanishing Feynman diagrams at tree level (", Round[tgen], " s)",
  If[Length[all] > Length[diags], "; " <> ToString[Length[all] - Length[diags]] <> " more vanish for transverse photons", ""]];
Put[diags, FileNameJoin[{outdir, base <> ".m"}]];
stage["tree-level diagrams"];

(* description of a diagram *)
describe[d_] := Module[{P = d["P"], ed = d["edges"], nin, nout, lab, vtx, et = Lookup[d, "etype", <||>], segs = Lookup[d, "segs", {}]},
   nin = A + P + 1; nout = A + P + 2;
   lab[n_] := Which[n <= A, "N" <> ToString[n], n == nin, "in", n == nout, "out", True, "V" <> ToString[n - A]];
   vtx[n_, es_] := StringRiffle[(lab[First[DeleteCases[#, n]]] <> If[Lookup[et, Key[#], "pi"] === "rho", "~", ""]) & /@ es, ","];
   StringRiffle[Join[
     Table["N" <> ToString[i] <> "(" <> StringJoin[Riffle[MapThread[vtx[i, #1] <> If[#2 === "NLO", "*", ""] &, {d["blocks"][[i]], d["parts"][[i]]}],
          If[Length[segs] >= i, (" " <> If[# === "D", "=D=", ";"] <> " ") & /@ segs[[i]], " ; "]]] <> ")", {i, A}],
     Table[lab[n] <> "(" <> vtx[n, Select[ed, MemberQ[#, n] &]] <> ")", {n, A + 1, A + P}]], "  "]];

(* ================= sets of diagrams that belong together ================= *)
groups = <||>;
(* a set of diagram numbers; three or more consecutive numbers are written as a range *)
setTeX[ids_] := "$\\{" <> StringRiffle[If[Length[#] >= 3, ToString[First[#]] <> "\\text{--}" <> ToString[Last[#]], Sequence @@ (ToString /@ #)] & /@ Split[Sort[ids], #2 == #1 + 1 &], ",\\,"] <> "\\}$";
plain[s_] := StringReplace[s, {"$" -> "", "\\text{--}" -> "-", "\\Delta" -> "Delta", "\\{" -> "{", "\\}" -> "}", "\\," -> " ", "\\alpha" -> "alpha", "\\epsilon^\\mu\\to k^\\mu" -> "eps^mu -> k^mu", "\\cref{sec:checks}" -> "the report"}];
If[setsQ,
  Do[Module[{sel = Select[all, #["order"] == o &], lst = Select[diags, #["order"] == o &], lines = {}, res, ids, tos, txt},
     ids[pos_] := Select[#["id"] & /@ pos, # > 0 &];
     (* time orders *)
     tos = KCtimeOrderSets[lst];
     If[tos =!= {}, AppendTo[lines, "Orders of the vertices on a nucleon: each of the sets " <> StringRiffle[setTeX[(#["id"] & /@ lst[[#]])] & /@ tos, ", "] <>
        " is the set of time orders of one Feynman diagram."]];
     (* gauge invariance: eps^mu -> k^mu for one photon at a time; a second photon is transverse.  (With both
        photons in a general gauge nothing cancels: the time orders in which the nucleons are on their energy shell
        between the two photon couplings are left out of the kernel.) *)
     If[photonQ && sel =!= {},
      Module[{phs, trans, other, var, r, phName, otherName, gtxt = {}, allInv = True, failed = False, badKinds = {}, plus = False},
       phs = Join[If[pin === "photon", {"in"}, {}], If[pout === "photon", {"out"}, {}]];
       trans["in"] = {eps0In -> 0, CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[kin["k"]]] -> 0, CartesianPair[CartesianMomentum[kin["k"]], CartesianMomentum[epsIn]] -> 0};
       trans["out"] = {eps0Out -> 0, CartesianPair[CartesianMomentum[epsOut], CartesianMomentum[kin["kp"]]] -> 0, CartesianPair[CartesianMomentum[kin["kp"]], CartesianMomentum[epsOut]] -> 0};
       other[ph_] := Flatten[trans /@ DeleteCases[phs, ph]];
       var[ph_][x_] := KCgaugeVariation[ph, kin][If[other[ph] === {}, x, Expand[ExpandScalarProduct[x] /. other[ph]]]];
       phName = <|"in" -> "Incoming photon", "out" -> "Outgoing photon"|>; otherName = <|"in" -> "outgoing", "out" -> "incoming"|>;
       Do[
        r[ph] = TimeConstrained[KCvariationSets[#["ampG"] & /@ sel, var[ph], KCgroupPoints[#, A, kin, pin, pout] &], 1800, $Failed];
        If[r[ph] === $Failed, failed = True; AppendTo[gtxt, If[Length[phs] > 1, phName[ph] <> ": ", ""] <> "not analysed (time limit)."],
         Module[{sets = r[ph][[1]], withVar, body, vis, show, single, hidden, inv},
          withVar = Flatten[First /@ sets];
          inv = ids[sel[[Complement[Range[Length[sel]], withVar]]]];
          vis = Select[sets, ids[sel[[#[[1]]]]] =!= {} &];
          hidden = Length[sets] - Length[vis];
          single = Select[vis, Length[#[[1]]] == 1 && ! #[[2]] &]; vis = Complement[vis, single];   (* diagrams that change alone *)
          If[! AllTrue[sets, #[[2]] &], allInv = False;
           badKinds = Union[badKinds, #["kind"] & /@ sel[[Flatten[First /@ Select[sets, ! #[[2]] &]]]]]];
          show[st_] := With[{h = Count[sel[[st[[1]]]], _?(#["id"] == 0 &)]}, setTeX[ids[sel[[st[[1]]]]]] <> If[h > 0, plus = True; " (+" <> ToString[h] <> ")", ""] <>
             If[AllTrue[vis, #[[2]] &], "", If[st[[2]], " (sum gauge invariant)", " (sum not gauge invariant)"]]];
          body = Which[sets === {}, "every diagram is gauge invariant by itself.",
            vis === {} && single === {}, "only diagrams that vanish for transverse photons change.",
            True, StringTrim[If[vis =!= {}, "the diagrams whose changes can cancel each other form the sets " <> StringRiffle[show /@ vis, ", "] <>
                If[AllTrue[vis, #[[2]] &], "; the sum of each set is gauge invariant.", "."], ""] <>
              If[single =!= {}, " Each of the diagrams " <> setTeX[Flatten[ids[sel[[#[[1]]]]] & /@ single]] <> " changes independently of all other diagrams of this order (not gauge invariant).", ""] <>
              If[inv =!= {}, " Gauge invariant by themselves: " <> setTeX[inv] <> ".", ""] <>
              If[hidden > 0, " " <> ToString[hidden] <> " further sets consist only of diagrams that vanish for transverse photons.", ""]]];
          AppendTo[gtxt, If[Length[phs] > 1, phName[ph] <> ": ", ""] <> body];
          AppendTo[checks, "Order $\\nu=" <> ToString[o] <> "$, gauge invariance" <> If[Length[phs] > 1, ", " <> ToLowerCase[phName[ph]] <> " (" <> otherName[ph] <> " photon transverse)", ""] <>
            ": the change of every diagram under $\\epsilon^\\mu\\to k^\\mu$ was evaluated in exact arithmetic at " <>
            "random momenta and couplings (" <> ToString[r[ph][[2]]] <> " diagrams change, " <> ToString[r[ph][[3]]] <> " of the changes are linearly independent); the sum over all diagrams of the order is " <>
            If[AllTrue[sets, #[[2]] &], "gauge invariant.", "not gauge invariant (see \\cref{sec:sets" <> ToString[o] <> "})."]]]], {ph, phs}];
       (* two photons: sets that are invariant for both are unions of sets of each *)
       If[Length[phs] > 1 && ! failed,
        Module[{sets = Join[r["in"][[1]], r["out"][[1]]], comps, good, lone},
         comps = If[sets === {}, {}, SortBy[Sort /@ ConnectedComponents[Graph[Union[Flatten[First /@ sets]], Flatten[(Function[st, UndirectedEdge[First[st[[1]]], #] & /@ Rest[st[[1]]]] /@ sets)]]], First]];
         good = Select[comps, Function[c, ids[sel[[c]]] =!= {} && AllTrue[Select[sets, IntersectingQ[#[[1]], c] &], #[[2]] &]]];
         lone = ids[sel[[Complement[Range[Length[sel]], Flatten[First /@ sets]]]]];
         AppendTo[gtxt, "Both photons: " <> Which[
            good === {} && lone === {}, "no set of diagrams of this order is gauge invariant for both.",
            True, StringTrim[If[good =!= {}, "gauge invariant for both are the sets " <> StringRiffle[
                  Map[Function[c, With[{h = Count[sel[[c]], _?(#["id"] == 0 &)]}, setTeX[ids[sel[[c]]]] <> If[h > 0, plus = True; " (+" <> ToString[h] <> ")", ""]]], good], ", "] <> ".", ""] <>
              If[lone =!= {}, " Gauge invariant by themselves: " <> setTeX[lone] <> ".", ""]]]]]];
       txt = "Gauge invariance (change of the amplitude under $\\epsilon^\\mu\\to k^\\mu$" <> If[Length[phs] > 1, " for one photon, the other photon transverse", ", any gauge"] <> "): " <>
         StringRiffle[gtxt, " "] <> If[plus, " ($+n$: the set contains $n$ further diagrams that vanish for transverse photons.)", ""] <>
         If[! allInv && Intersection[badKinds, {"tree", "pole"}] =!= {}, " A set whose sum is not gauge invariant is completed by terms that are not Feynman diagrams of this order: the recoil corrections of the pole terms of the order below (their change is not analysed here)" <>
           If[A >= 2, ", and the diagrams in which the nucleons are on their energy shell between two interactions, which are part of the wave functions.", "."], ""] <>
         If[! allInv && MemberQ[badKinds, "delta"], " The sets of $\\Delta$ diagrams are incomplete: the coupling of a photon to the charge of the $\\Delta$, which vanishes for transverse photons, is not in the program.", ""];
       AppendTo[lines, txt]]];
     (* parametrization of the pion field *)
     If[lst =!= {},
      res = TimeConstrained[KCvariationSets[#["amp"] & /@ lst, KCalphaVariation, KCgroupPoints[#, A, kin, pin, pout] &], 1800, $Failed];
      Which[res === $Failed, AppendTo[lines, "Pion-field parametrization: not analysed (time limit)."],
       res[[1]] === {}, AppendTo[checks, "Order $\\nu=" <> ToString[o] <> "$: no diagram depends on the pion-field parametrization $\\alpha$."],
       True,
       AppendTo[lines, "Pion-field parametrization: the diagrams that depend on $\\alpha$ form the sets " <>
         StringRiffle[Map[setTeX[#["id"] & /@ lst[[#[[1]]]]] <> If[#[[2]], " (sum independent of $\\alpha$)", " (sum depends on $\\alpha$)"] &, res[[1]]], ", "] <> "; all other diagrams do not depend on it."];
       AppendTo[checks, "Order $\\nu=" <> ToString[o] <> "$: the sum of the diagrams is " <> If[AllTrue[res[[1]], #[[2]] &], "independent", "NOT independent"] <>
         " of the pion-field parametrization $\\alpha$ (exact arithmetic at random vectors; single diagrams depend on $\\alpha$)."]]];
     groups[o] = lines;
     If[lines =!= {}, say["order ", o, ", sets of diagrams that belong together:"]; Scan[say["  ", plain[#]] &, lines]]],
   {o, Union[#["order"] & /@ all]}];
  stage["sets of diagrams"]];

(* ================= recoil corrections ================= *)
recoils = {}; recoilNotes = {};
expandF = If[pin === "photon" && pout === "photon", KCexpandAll, KCexpandClosed];
If[classOn["recoil"],
  SeedRandom[4711];
  Do[If[d["order"] + 1 <= nu && MemberQ[{"tree", "pole"}, d["kind"]],
     Module[{r, v, a, b, ok, ords, pats, pieces, defs, internal, edg = d["edges"]},
      r = KCrecoil[{d["P"], edg}, A, probes, d["parts"], kin, "Reference" -> recoilRef, "Expand" -> expandF, "Blocks" -> d["blocks"]];
      (* the sum of the time orders has to be the Feynman amplitude *)
      (* in the gauge and with the pion charges of this run: in a general gauge the photon vertex of a pion in flight
         has a further power of the energy *)
      v = First[KCgroupPoints[1, A, kin, pin, pout]];
      a = N[KCnumC[Total[Map[fix[#["num"]] #["factor"]/Product[fixS[s["D"]], {s, #["states"]}] &, r["orders"]]] /. Normal[fixS /@ r["omRules"]], v], 40];
      b = N[KCnumC[d["amp"], v], 40];
      ok = r["zeroStates"] == 0 && NumericQ[a] && NumericQ[b] && Abs[a - b] <= 10^-25 Max[Abs[a], Abs[b], 10^-40];
      If[! ok,
       If[d["id"] > 0, AppendTo[recoilNotes, d["id"] -> If[r["zeroStates"] > 0, "iteration", "energy"]]],
       ords = Map[Join[KeyTake[#, {"order", "dirs", "factor"}], <|"num" -> fix[#["num"]],
            "states" -> Map[<|"done" -> #["done"], "D" -> fixS[#["D"]], "delta" -> fixS[#["delta"]], "expanded" -> #["expanded"]|> &, #["states"]]|>] &, r["orders"]];
       ords = Select[ords, #["num"] =!= 0 && AnyTrue[#["states"], #["expanded"] &] &];
       If[ords =!= {},
        pats = DeleteDuplicates[#["num"] & /@ ords];
        pieces = Table[With[{os = Select[ords, #["num"] === pt &]},
           {os[[1]]["num"], Total[Map[Function[o2, o2["factor"]/Product[s["D"], {s, o2["states"]}] Total[If[#["expanded"], -#["delta"]/#["D"], 0] & /@ o2["states"]]], os]]}], {pt, pats}];
        internal = Select[Range[Length[edg]], Max[edg[[#]]] <= A + d["P"] &];
        defs = Table[{j, fixS[r["omRules"][om[j]]], r["flow"][edg[[j]]]}, {j, internal}];
        AppendTo[recoils, Join[KeyTake[d, {"P", "edges", "blocks", "parts", "segs", "etype"}],
          <|"kind" -> "recoil", "order" -> d["order"] + 1, "parent" -> d["id"], "parentKind" -> d["kind"], "orders" -> ords, "omDefs" -> defs,
           "item" -> <|"defs" -> defs[[All, 1 ;; 2]], "pieces" -> pieces|>, "amp" -> Total[#[[1]] #[[2]] & /@ pieces]|>]]]]]],
   {d, all}];
  recoils = MapIndexed[Append[#1, "id" -> Length[diags] + #2[[1]]] &, SortBy[recoils, #["order"] &]];
  say[Length[recoils], " recoil corrections (reference energy x = ", recoilRef, ", ", If[expandF === KCexpandAll, "all intermediate states expanded", "real N N pi states kept static"], ")"];
  With[{it = Cases[recoilNotes, (i_ -> "iteration") :> i], en = Cases[recoilNotes, (i_ -> "energy") :> i]},
   If[it =!= {}, say["  no recoil correction for diagrams ", it, ": they contain time orders with the nucleons on their energy shell (iterations of the potential)"]];
   If[en =!= {}, say["  no recoil correction for diagrams ", en, ": the sum of their time orders does not reproduce the Feynman amplitude (vertices with a higher power of the energy of a line)"]]];
  If[recoils =!= {}, AppendTo[checks, "Recoil corrections: for each of the " <> ToString[Length[recoils]] <> " diagrams the sum of the time orders with static denominators reproduces the Feynman amplitude (numerically, 40 digits, at a random point)."]];
  Put[recoils, FileNameJoin[{outdir, base <> "-recoil.m"}]];
  stage["recoil corrections"]];

(* ================= one-loop diagrams ================= *)
loops = {}; npinch = 0; nskip = 0; nextern = 0; nzero = 0;
If[loopQ,
  say["one-loop diagrams (this can take long: ", Length[KCloopGraphs[A]], " graphs)"];
  loops = KCloopGenerate[A, probes, kin, "Verbose" -> verbose];
  nskip = $KCloopSkipped; nextern = $KCloopExternal; nzero = $KCloopZero; npinch = Count[loops, _?(#["pinch"] &)];
  loops = Select[loops, ! #["pinch"] &];
  loops = Map[Function[d, Module[{nin = A + d["P"] + 1, nout = A + d["P"] + 2, numf = fix[d["num"]], intf},
      If[numf === 0, Nothing,
       intf = numf Product[PionPropagator[q[[1]]^2 - KCcp[q[[2]], q[[2]]]], {q, d["pions"]}];
       Join[d, <|"num" -> numf, "integrand" -> intf, "pole" -> Quiet[KCloopNucleonPole[intf, l0]],
         "internal" -> Select[d["edges"], FreeQ[#[[1 ;; 2]], nin] && FreeQ[#[[1 ;; 2]], nout] &]|>]]]], loops];
  loops = MapIndexed[Append[#1, "lid" -> #2[[1]]] &, loops];
  say[Length[loops], " one-loop diagrams with leading-order vertices (order ", 2 A + 1, "); ", npinch, " iterations (pinched nucleon poles) left out; ",
   nzero, " arrangements with a nucleon on its energy shell outside the loop left out (self-energy of an external nucleon line, or an iteration); ",
   nextern, " with a loop on an external pion line left out (renormalization of the pion field and mass); ",
   nskip, " graphs or vertex arrangements with a vertex of more than 4 lines not generated; ",
   Count[loops, _?(#["pole"] =!= 0 && #["pole"] =!= $Failed &)], " have a nucleon-pole part (nucleon on its energy shell inside the loop)"];
  Put[loops, FileNameJoin[{outdir, base <> "-loops.m"}]];
  stage["one-loop diagrams"]];

(* ================= summary by order ================= *)
terms = Join[diags, recoils];
count[o_, c_] := Count[Join[terms, loops], _?(#["order"] == o && #["kind"] === c &)];
say["\ncontributions by order:"];
Do[say["  O(q^", o, "): ", StringRiffle[Table[With[{n = count[o, c]}, If[n > 0, ToString[n] <> " " <> c, Nothing]], {c, $KCclassOrder}], ", "] /. "" -> "none"], {o, 2 A - 1, nu}];
say[""];

(* ================= readable text ================= *)
KCtidy[x_] := Module[{y = Expand[x], pats},
   pats = DeleteDuplicates[Cases[y, (CartesianPair | Eps)[___, CartesianMomentum[(sy_Symbol) /; StringMatchQ[SymbolName[sy], ("sigma" | "tau") ~~ __]], ___], Infinity]];
   Collect[y, pats, Together]];
txt = {"process: " <> pin <> " + " <> ToString[A] <> "N -> " <> pout <> " + " <> ToString[A] <> "N, orders " <> ToString[2 A - 1] <> " ... " <> ToString[nu] <>
    ", kinematics " <> kinMode <> "   (the full write-up is " <> base <> ".pdf)",
   "classes of terms:", Sequence @@ Table["  " <> c <> ": " <> $KCclassPlain[c], {c, Select[$KCclassOrder, classOn]}],
   "notation: i*M; Q<i> momentum transferred to nucleon i; p<i> incoming momentum of nucleon i; k, kp probe momenta; w probe energy;",
   "  dot[x,y], eps[x,y,z], comp[v,a], delta[a,b]; tau<i>z = tau_i . e3; epsIn, eps0In, epsOut, eps0Out photon polarizations (out conjugated);",
   "  ein, eout pion isospin vectors (eout conjugated); N<i>(legs ; legs) vertices of nucleon i in time order, * = L_piN^(2) or b1, =D= a Delta between two",
   "  vertices, ~ a rho line; V<j> meson vertex.", ""};
Do[txt = Join[txt, {"[" <> ToString[d["id"]] <> "] order " <> ToString[d["order"]] <> " " <> d["kind"] <> ":  " <> describe[d],
     "    " <> ToString[InputForm[KCpretty[KCtidy[d["amp"]]]]], ""}], {d, diags}];
Do[txt = Join[txt, {"[" <> ToString[r["id"]] <> "] order " <> ToString[r["order"]] <> " recoil correction of [" <> ToString[r["parent"]] <> "]:  " <> describe[r] <>
     "   (" <> ToString[Length[r["orders"]]] <> " time orders; formula in " <> base <> ".pdf, expression in " <> base <> "-recoil.m)", ""}], {r, recoils}];
Do[txt = Join[txt, {"[L" <> ToString[d["lid"]] <> "] order " <> ToString[d["order"]] <> " one-loop diagram, symmetry factor " <> ToString[InputForm[d["factor"]]] <>
     ": integrand in " <> base <> ".pdf and " <> base <> "-loops.m", ""}], {d, loops}];
Export[FileNameJoin[{outdir, base <> ".txt"}], StringRiffle[txt, "\n"], "Text"];
stage["diagrams.txt"];

(* ================= Fortran ================= *)
If[doFortran && Length[terms] > 0,
  Module[{mod = "kernel_" <> StringReplace[name, {"+" -> "p", "-" -> "m", "." -> "_"}], f90, vals, ref, test, ok, items, hp, scal, numC, numS, refItem, fmt, cplx, vec, cvec},
   f90 = FileNameJoin[{outdir, mod <> ".f90"}];
   items = Join[#["amp"] & /@ diags, #["item"] & /@ recoils];
   KCwriteFortran[f90, mod, A, items,
    Join[("[" <> ToString[#["id"]] <> "] " <> #["kind"] <> " " <> describe[#]) & /@ diags, ("[" <> ToString[#["id"]] <> "] recoil of [" <> ToString[#["parent"]] <> "] " <> describe[#]) & /@ recoils],
    "Generated by kernel-creation/run/generate.wls: " <> pin <> " + " <> ToString[A] <> "N -> " <> pout <> ", orders " <> ToString[2 A - 1] <> " ... " <>
     ToString[nu] <> ", kinematics " <> kinMode <> ".\nTerms: Feynman diagrams (tree, pole, delta, rho) and recoil corrections; select with diagkind and diagorder.\nSee " <>
     base <> ".txt and " <> base <> ".pdf for the terms; kc_support.f90 for the conventions.",
    #["order"] & /@ terms, #["kind"] & /@ terms];
   CopyFile[FileNameJoin[{root, "src", "kc_support.f90"}], FileNameJoin[{outdir, "kc_support.f90"}], OverwriteTarget -> True];
   (* self-test: Fortran against Mathematica at a random point *)
   SeedRandom[12345];
   hp[x_] := SetPrecision[x, 40];
   vals = Join[
     Association@Table[Symbol["Q" <> ToString[i]] -> RandomReal[{-300, 300}, 3], {i, A}],
     Association@Table[Symbol["p" <> ToString[i]] -> RandomReal[{-300, 300}, 3], {i, A}],
     <|k -> RandomReal[{-100, 100}, 3], kp -> RandomReal[{-100, 100}, 3], epsIn -> RandomComplex[{-1 - I, 1 + I}, 3],
      epsOut -> RandomComplex[{-1 - I, 1 + I}, 3], ein -> RandomComplex[{-1 - I, 1 + I}, 3], eout -> RandomComplex[{-1 - I, 1 + I}, 3],
      w -> 150., eps0In -> 0.3 + 0.1 I, eps0Out -> -0.2 + 0.4 I,
      M -> 139.57039, F -> 92.4, gA -> 1.27, mN -> 938.918, e -> 0.302822120872, c1 -> -0.81*^-3, c2 -> 3.28*^-3,
      c3 -> -4.69*^-3, c4 -> 3.40*^-3, kv -> 3.706, ks -> -0.120, alpha -> 0.37, alpha2 -> 0.,
      gpiND -> 1.425, b1 -> 5.0, DeltaM -> 293.0, mrho -> 775.26, grpp -> 5.94, grNN -> 5.94, krho -> 6.0, Frho -> 154.0|>];
   scal = Normal[hp /@ KeySelect[vals, ! ListQ[vals[#]] &]];
   numC[c_] := N[c /. fv[nm_, j_] :> hp[vals[Symbol[nm]][[j]]] /. scal, 30];
   numS[x_, omv_] := N[(ExpandScalarProduct[EpsEvaluate[x]] /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> hp[vals[a]] . hp[vals[b]],
          Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[hp /@ {vals[a], vals[b], vals[c]}]}) /. omv /. scal, 30];
   refItem[item_] := If[AssociationQ[item],
     Module[{omv = Table[om[df[[1]]] -> numS[df[[2]], {}], {df, item["defs"]}], acc = <||>},
      Do[With[{sv = numS[pc[[2]], omv]},
        Do[acc[{c[[1]], c[[2]]}] = Lookup[acc, Key[{c[[1]], c[[2]]}], 0] + (numC[c[[3]]] /. omv) sv, {c, KCcomponents[pc[[1]], A]}]], {pc, item["pieces"]}];
      KeyValueMap[{#1[[1]], #1[[2]], #2} &, acc]],
     Table[{c[[1]], c[[2]], numC[c[[3]]]}, {c, KCcomponents[item, A]}]];
   ref = refItem /@ items;
   fmt[x_] := ToString[NumberForm[x, 17, NumberFormat -> (Row[{#1, If[#3 == "", "", "e" <> #3]}] &)]];
   cplx[z_] := "(" <> fmt[Re[N[z]]] <> "_dp, " <> fmt[Im[N[z]]] <> "_dp)";
   vec[x_] := "[" <> StringRiffle[(fmt[#] <> "_dp") & /@ N[x], ", "] <> "]";
   cvec[x_] := "[" <> StringRiffle[cplx /@ N[x], ", "] <> "]";
   test = {"program test_kernel", "  use kc_support", "  use " <> mod, "  implicit none",
     "  real(dp) :: Q(3, nnucl), p(3, nnucl), k(3), kp(3), dev, big", "  complex(dp) :: C(0:" <> ToString[4^A - 1] <> ", 0:" <> ToString[4^A - 1] <> "), R(0:" <>
      ToString[4^A - 1] <> ", 0:" <> ToString[4^A - 1] <> ")",
     "  alpha = 0.37_dp",
     Sequence @@ Table["  Q(:, " <> ToString[i] <> ") = " <> vec[vals[Symbol["Q" <> ToString[i]]]], {i, A}],
     Sequence @@ Table["  p(:, " <> ToString[i] <> ") = " <> vec[vals[Symbol["p" <> ToString[i]]]], {i, A}],
     "  k = " <> vec[vals[k]], "  kp = " <> vec[vals[kp]], "  dev = 0; big = 0"};
   Do[test = Join[test, {"  R = 0",
       Sequence @@ Table["  R(" <> ToString[c[[1]]] <> ", " <> ToString[c[[2]]] <> ") = " <> cplx[c[[3]]], {c, ref[[d]]}],
       "  call amplitude(" <> ToString[d] <> ", Q, p, k, kp, 150.0_dp, " <> cvec[vals[epsIn]] <> ", " <> cplx[vals[eps0In]] <> ", &",
       "    " <> cvec[vals[epsOut]] <> ", " <> cplx[vals[eps0Out]] <> ", &",
       "    " <> cvec[vals[ein]] <> ", " <> cvec[vals[eout]] <> ", C)",
       "  dev = max(dev, maxval(abs(C - R))); big = max(big, maxval(abs(R)))"}], {d, Length[items]}];
   test = Join[test, {"  write (*, '(a, es10.3, a, es10.3)') ' Fortran vs Mathematica: max deviation ', dev, ' of max coefficient ', big",
      "  if (dev > 1.0e-9_dp * big) stop 1", "end program test_kernel"}];
   Export[FileNameJoin[{outdir, "test_kernel.f90"}], StringRiffle[KCsplitLine[#, "    "] & /@ test, "\n"] <> "\n", "Text"];
   If[! doFtest, say["Fortran self-test skipped (no Fortran compiler)"]];
   If[doFtest,
    ok = KCrun[Join[{KCfc[]}, KCfflags[], {"-o", KCexe["test_kernel"], "kc_support.f90", mod <> ".f90", "test_kernel.f90"}], outdir, "build.log"];
    If[ok == 0, ok = KCrun[{FileNameJoin[{outdir, KCexe["test_kernel"]}]}, outdir, "test.log"], Quiet[DeleteFile[FileNameJoin[{outdir, "test.log"}]]]];
    say["Fortran self-test (", Length[items], " terms): ", If[ok == 0, "passed", "FAILED (see build.log, test.log)"], "  ",
     If[FileExistsQ[FileNameJoin[{outdir, "test.log"}]], StringTrim[Import[FileNameJoin[{outdir, "test.log"}], "Text"]], ""]];
    AppendTo[checks, "Fortran kernel \\texttt{" <> StringReplace[mod, "_" -> "\\_"] <> ".f90} (" <> ToString[Length[items]] <> " terms: Feynman diagrams and recoil corrections) against Mathematica at a random point: " <>
      If[ok == 0, "agreement to $10^{-9}$ of the largest coefficient (" <> StringReplace[StringTrim[Import[FileNameJoin[{outdir, "test.log"}], "Text"]], {"_" -> "\\_"}] <> ").",
       "FAILED (see build.log, test.log)."]]]]];
stage["Fortran"];

(* ================= report ================= *)
probeTeX = <|"photon" -> "\\gamma", "pion" -> "\\pi", "pion0" -> "\\pi^0", "pion+" -> "\\pi^+", "pion-" -> "\\pi^-"|>;
nN = If[A == 1, "N", ToString[A] <> "N"];
procTeX = "$" <> probeTeX[pin] <> "\\," <> nN <> "\\to" <> probeTeX[pout] <> "\\," <> nN <> "$";
ordTeX[o_] := "$\\mathcal O(q^{" <> ToString[o] <> "})$";
(* overview table: {order, contribution, origin, number, section label, status} *)
overview = {};
Do[
  Do[With[{n = count[o, c]}, If[n > 0, AppendTo[overview, {ordTeX[o], StringReplace[$KCclassName[c], "Diagrams with one vertex on each nucleon" -> "one vertex per nucleon"], $KCclassOrigin[c], ToString[n],
        Which[c === "recoil", "sec:recoil", c === "loop", "sec:loops", True, "sec:" <> c <> ToString[o]],
        Which[c === "loop", "integrands; integrals not evaluated", c === "delta", "needs $c_i$ without $\\Delta$", True, ""]}]]], {c, $KCclassOrder}];
  If[o >= 2 A && ! recoilQ, AppendTo[overview, {ordTeX[o], "recoil corrections", $KCclassOrigin["recoil"], "--", "", "switched off"}]];
  If[o >= 2 A && recoilQ && expandF =!= KCexpandAll, AppendTo[overview, {ordTeX[o], "recoil in real $NN\\pi$ states", "non-analytic in $m_\\pi/m_N$; these states are kept static", "--", "", "not generated"}]];
  If[o >= 2 A && A >= 2, AppendTo[overview, {ordTeX[o], "normalization of the nuclear states", "not a diagram: an energy-dependent kernel changes the orthonormality of the states (unitary transformation)", "--", "", "not generated"}]];
  If[o >= 2 A + 1 && ! loopQ, AppendTo[overview, {ordTeX[o], "one-loop diagrams", $KCclassOrigin["loop"], "--", "", "switched off"}]];
  If[o >= 2 A + 1, AppendTo[overview, {ordTeX[o], "vertices of $\\mathcal L_{\\pi N}^{(3)}$, $\\mathcal L_{\\pi\\pi}^{(4)}$; counter terms of the loops", "Lagrangians that are not in this program", "--", "", "not generated"}]];
  If[o >= 2 A + 1 && ! rhoQ, AppendTo[overview, {ordTeX[o], "$\\rho$-meson exchange", $KCclassOrigin["rho"], "--", "", "switched off (a model for the constants of the row above)"}]],
  {o, 2 A - 1, nu}];
If[! poles, AppendTo[overview, {"all", "nucleon-pole terms", $KCclassOrigin["pole"], "--", "", "switched off"}]];
If[poles && ! deltaQ, AppendTo[overview, {"all", "$\\Delta(1232)$ terms", $KCclassOrigin["delta"], "--", "", "switched off"}]];
AppendTo[overview, {"--", "boost corrections", $KCclassOrigin["boost"], "--", "sec:boost", If[A == 1, "", "not part of the " <> ToString[A] <> "-nucleon kernel"]}];
If[A >= 2, AppendTo[overview, {"all", "short-range interactions between nucleons", "contact terms of the two-nucleon Lagrangian, which is not in this program", "--", "", "not generated"}]];

intro = StringRiffle[{
    "This document lists every contribution to the kernel of " <> procTeX <> If[A == 1, " on one nucleon,", " in which all " <> ToString[A] <> " nucleons are active,"] <>
     " order by order in the chiral expansion, from the lowest order $\\nu=2A-1=" <> ToString[2 A - 1] <> "$ to $\\nu=" <> ToString[nu] <> "$. " <>
     "The Weinberg order $\\nu$ is the power of small momenta: a term of order $\\nu$ is called $\\mathcal O(q^\\nu)$ here. " <>
     "The table names the classes of contributions at each order, where each class comes from, how many terms it has, and what is \\emph{not} generated, so that nothing has to be remembered. " <>
     "Feynman diagrams are listed in the section of their order (\\cref{sec:order" <> ToString[2 A - 1] <> "}" <> If[nu > 2 A - 1, "--\\ref{sec:order" <> ToString[nu] <> "}", ""] <> "). " <>
     "Contributions that do not come from a Feynman rule have sections of their own: recoil corrections (\\cref{sec:recoil}), boost corrections (\\cref{sec:boost}); loops are in \\cref{sec:loops}. " <>
     "Each section begins with an explanation of what its terms are. The constants, the Lagrangians and the Feynman rules are in the appendix."},
   "\n\n"];
overviewNote = "Terms are numbered through; the Fortran module \\texttt{kernel\\_*.f90} returns the term with a given number (\\texttt{amplitude(idiag, ...)}), with its order in \\texttt{diagorder} and its class in \\texttt{diagkind}. Loop diagrams (L1, L2, \\dots) are not in the Fortran module. " <>
   If[A >= 2, "A reaction on a nucleus also needs the kernels with fewer active nucleons (one-nucleon amplitude, \\dots); they are generated by running the program with a smaller number of nucleons.", ""] <>
   " Sets of diagrams that have to be taken together (gauge invariance, parametrization of the pion field, orders of the vertices on a nucleon) are named at the beginning of each order.";

conv = StringRiffle[{
   "Each amplitude is $i\\mathcal M$ in the normalization of Liebig et al.\\ (arXiv:1003.3826): the kernel enters " <>
    "$\\langle O\\rangle=\\int\\psi^\\dagger\\mathcal M\\psi$ with a factor $(2\\pi)^{-3}$ per independent momentum. The Weinberg order is $\\nu=2A-1$, plus one for every vertex of " <>
    "$\\mathcal L_{\\pi N}^{(2)}$ (and for the coupling $b_1$), plus two for every loop and every $\\rho$ line; a recoil correction is one order above its diagram.",
   "The vertices follow from the Lagrangians of \\cref{sec:lagrangians}; the rules that occur are listed in \\cref{sec:rules}. Single diagrams depend on the parametrization $\\alpha$ of the pion field, their sum does not (\\cref{sec:checks}).",
   "Isospin: $\\tau_3=+1$ for the proton. A pion has isospin vector $\\boldsymbol e$ when incoming and $\\boldsymbol e'^*$ when outgoing, with " <>
    "$\\boldsymbol e(\\pi^\\pm)=\\mp(1,\\pm i,0)/\\sqrt2$ and $\\boldsymbol e(\\pi^0)=\\hat{\\boldsymbol e}_3$; for a pion of unspecified charge the Cartesian " <>
    "isospin indices $a$ (incoming) and $b$ (outgoing) are left open. A photon has polarization $(\\epsilon_0,\\boldsymbol\\epsilon)$ when incoming and " <>
    "$(\\epsilon_0',\\boldsymbol\\epsilon')^*$ when outgoing.",
   "Nucleon labels: a diagram is one assignment of the vertices to the nucleons $1,\\dots,A$; every assignment is a diagram of its own (the ``$+(1\\leftrightarrow2)$'' of two-nucleon formulas, all permutations for $A=3$).",
   "In the drawings, solid lines are nucleons (time runs to the right), dashed lines pions, wavy lines photons, double lines a $\\Delta(1232)$ and zigzag lines a $\\rho$; dots mark vertices of " <>
    "$\\mathcal L_{\\pi N}^{(1)}$ and $\\mathcal L_{\\pi\\pi}^{(2)}$, squares vertices of $\\mathcal L_{\\pi N}^{(2)}$." <>
    If[dropRed, " In this run the time orders with an intermediate state of nucleons only have been removed (option \\texttt{-{}-drop-reducible}), so the pole terms are not complete Feynman amplitudes.", ""],
   If[gauge === "coulomb" && photonRules =!= {},
    "Real photons are taken with transverse polarization (Coulomb gauge): $\\epsilon_0=0$, $\\boldsymbol\\epsilon\\cdot\\boldsymbol k=0$ and " <>
     "$\\boldsymbol k^2=\\omega^2$ (likewise for an outgoing photon), which have been used in all amplitudes and in the Fortran kernel; " <>
     "the polarization vectors passed to it must therefore be transverse, as the helicity vectors $\\boldsymbol\\epsilon_\\lambda=\\mp(1,\\pm i,0)/\\sqrt2$ " <>
     "for $\\boldsymbol k\\parallel\\hat{\\boldsymbol z}$ are. Single diagrams are then not gauge invariant.",
    Nothing]}, "\n\n"];

recoilIntro = StringRiffle[{
    "\\emph{Where these terms come from.} They are not Feynman diagrams with a new vertex. In a static diagram every nucleon has the energy zero, and the energy of each pion line follows from the energies of the probes. " <>
     "With kinetic energies $\\boldsymbol p^2/2m_N$ the energy of a pion line depends on which of its ends is used, unless the nucleons are on their energy shell; between nuclear wave functions they are not. " <>
     "Time-ordered perturbation theory says what to do: each order in time of the vertices of a diagram has its own energy denominators $1/(E-E_j)$, one for every intermediate state $j$.",
    "\\emph{The formula.} A static diagram with the pion lines $e$ (energies $\\omega_e=\\sqrt{m_\\pi^2+\\boldsymbol q_e^2}$), $N_p$ nucleon propagators and the time orders $t$ is",
    "\\begin{equation}\ni\\mathcal M=\\sum_t\\frac{i^{N_p}\\,N^{(t)}}{\\prod_e(-2i\\omega_e)\\,\\prod_{j\\in t}D_j},\\qquad D_j=\\omega\\,[\\text{in absorbed}]-\\omega\\,[\\text{out emitted}]-\\!\\!\\sum_{\\text{pions in flight}}\\!\\!\\omega_e ,\n\\label{eq:topt}\\end{equation}",
    "where $N^{(t)}$ is the product of the vertices with the energy $+\\omega_e$ flowing along each line in the direction of time. With kinetic energies $D_j\\to D_j+\\delta_j$, " <>
     "$\\delta_j=T_{\\rm ref}-T_j$, $T_j=\\sum_n\\boldsymbol p_{n,j}^2/2m_N$ the kinetic energy of the nucleons in the state $j$, and to first order in $1/m_N$ the recoil correction of the diagram is",
    "\\begin{equation}\ni\\mathcal M^{\\rm rec}=\\sum_t\\frac{i^{N_p}\\,N^{(t)}}{\\prod_e(-2i\\omega_e)\\,\\prod_{j\\in t}D_j}\;\\Big(-\\sum_{j\\in t}\\frac{\\delta_j}{D_j}\\Big).\n\\label{eq:recoil}\\end{equation}",
    "It is one order higher than the diagram it corrects. For each term below the states $s_j$ with $D_j$, $\\delta_j$, the vertex products $N$ and the time orders are listed; they are to be put into \\cref{eq:recoil}.",
    "\\emph{Choices.} The reference energy is $T_{\\rm ref}=(1-x)T_{\\rm initial}+xT_{\\rm final}$ with $x=" <> ToString[TeXForm[recoilRef]] <> "$" <>
     If[recoilRef === 1/2, " (initial and final state treated alike, as in Beane et al., Nucl.\\ Phys.\\ A 747 (2005) 311, Eq.~(36))", ""] <>
     "; other $x$ differ by terms proportional to $T_{\\rm final}-T_{\\rm initial}$, which vanish on the energy shell. " <>
     If[expandF === KCexpandAll, "All intermediate states are expanded (the energy of the photon is below the pion threshold).",
      "A state with one pion in flight between the absorption of the incoming and the emission of the outgoing probe can be a real $NN\\pi$ state; its denominator can vanish and is not expanded (marked $\\ast$; " <>
       "``intermediate $NN\\pi$ states are taken in the static limit'', Lenkewitz et al., Eur.\\ Phys.\\ J.\\ A 49 (2013) 20)."],
    "\\emph{What is not here.} Recoil corrections of the $\\Delta$ and $\\rho$ terms and of loops; terms of second order in $1/m_N$; the corrections that restore the orthonormality of the nuclear states. " <>
     With[{it = Cases[recoilNotes, (i_ -> "iteration") :> i], en = Cases[recoilNotes, (i_ -> "energy") :> i]},
      If[it =!= {}, "No correction is given for the diagrams " <> StringRiffle[ToString /@ it, ", "] <> ": some of their time orders have the nucleons on their energy shell between two interactions (an iteration of the potential, " <>
          "$D_j=0$ in the static limit), so that their static amplitude is not the sum \\cref{eq:topt}. ", ""] <>
       If[en =!= {}, "No correction is given for the diagrams " <> StringRiffle[ToString /@ en, ", "] <> ": the sum \\cref{eq:topt} does not reproduce their Feynman amplitude (vertices with a higher power of the energy of a line). ", ""]] <>
     If[recoils === {}, If[recoilQ, If[nu < 2 A, "Recoil corrections begin at $\\nu=2A=" <> ToString[2 A] <> "$, above the order of this document.", "No recoil correction is different from zero in this run."], "Recoil corrections were switched off in this run."], ""]}, "\n\n"];

(* boost *)
boostTeX = StringRiffle[{
    "\\emph{Where these terms come from.} They are not diagrams of the " <> ToString[A] <> "-nucleon kernel. The one-nucleon amplitude (multipoles, a fit, a loop calculation) is known in the c.m.\\ frame of probe and nucleon. " <>
     "Inside a nucleus the struck nucleon has the momentum $\\boldsymbol p$, and that frame moves with the velocity $\\boldsymbol\\beta=(\\boldsymbol p+\\boldsymbol k)/m_N$, differently for every $\\boldsymbol p$. To first order in $1/m_N$",
    "\\begin{equation}\n\\boldsymbol k^*=\\boldsymbol k-\\omega\\boldsymbol\\beta,\\quad \\boldsymbol k'^*=\\boldsymbol k'-\\omega\\boldsymbol\\beta,\\quad \\omega^*=\\omega-\\boldsymbol\\beta\\cdot\\boldsymbol k,\\quad " <>
     "\\boldsymbol\\epsilon^*=\\boldsymbol\\epsilon+(\\boldsymbol\\beta\\cdot\\boldsymbol\\epsilon)\\,\\boldsymbol k/\\omega ,\n\\end{equation}",
    "and the amplitude for the moving nucleon is the c.m.\\ amplitude at these arguments. At the threshold of the nucleus the pion is at rest, but $\\boldsymbol k'^*=-(m_\\pi/m_N)(\\boldsymbol p+\\boldsymbol k)$ is not, so the P waves of the one-nucleon amplitude feed the S wave of the nucleus " <>
     "(Lenkewitz et al., Eur.\\ Phys.\\ J.\\ A 49 (2013) 20, Sec.~2.2; Beane et al., Nucl.\\ Phys.\\ A 618 (1997) 381, App.~B). The function \\texttt{KCboost} of \\texttt{src/Boost.wl} makes this substitution for any amplitude.",
    If[A == 1, "For the tree diagrams of this document nothing has to be added: the terms of $\\mathcal L_{\\pi N}^{(2)}$ that depend on the nucleon momentum $\\boldsymbol p_1$ are the boost of the leading order " <>
      "(verified for pion photoproduction in \\texttt{checks/check\\_boost.wls}). The substitution is needed for the part of the one-nucleon amplitude that is taken from elsewhere.",
     "For $A=" <> ToString[A] <> "$ the kernels of this document do not have such terms: they belong to the one-nucleon amplitude, and have to be added there (run the program with one nucleon, or boost an empirical amplitude with \\texttt{KCboost})."]}, "\n\n"];

loopIntro = StringRiffle[{
    "\\emph{Where these terms come from.} Feynman diagrams with one closed loop and vertices of leading order are of order $\\nu=2A+1=" <> ToString[2 A + 1] <> "$. " <>
     If[! loopQ, If[nu < 2 A + 1, "This is above the order of this document; no loop diagram is listed.", "They were switched off in this run."],
      "All of them are generated: every connected graph with one loop, every arrangement of the lines on the nucleons in time order, with the symmetry factor $1/2$ for a diagram that is unchanged when two equivalent lines are exchanged. " <>
       "Each is given as an integral over the loop momentum $\\ell=(\\ell_0,\\boldsymbol\\ell)$, which runs through the line $q_1$; the numerator $\\mathcal N$ is the product of the vertices and of the factors $i$ of the propagators. " <>
       ToString[Length[loops]] <> " diagrams are different from zero" <>
       If[npinch > 0, "; " <> ToString[npinch] <> " further diagrams, in which the poles of two nucleon propagators pinch the $\\ell_0$ contour, are iterations of the potential and are left out", ""] <>
       If[nskip > 0, "; " <> ToString[nskip] <> " graphs or arrangements with a vertex of more than four lines are not generated (the expansion of the Lagrangian to that many fields is slow)", ""] <> "." <>
       If[nzero > 0, " Not listed either are " <> ToString[nzero] <> " arrangements in which a nucleon is on its energy shell between two of its vertices outside the loop: the loop is then a self-energy of an external nucleon line (renormalization of the nucleon field and mass)" <>
         If[A > 1, ", or the diagram is an iteration, as for the tree diagrams", ""] <> ".", ""] <>
       If[nextern > 0, " " <> ToString[nextern] <> " arrangements with a loop on an external pion line are left out as well: the line that joins the loop to the rest of the diagram is on its mass shell, and such a term is the renormalization of the pion field and mass, not a diagram.", ""]],
    "\\emph{Two parts of a loop.} A static nucleon between two of its vertices can be on its energy shell while a pion is in flight (the incoming probe absorbed, the outgoing one not yet emitted). " <>
     "At that pole of its propagator the pions run between static sources. For two and more nucleons this is a term of the multiple-scattering series, " <>
     "which is not suppressed like a loop (for pion scattering on two nucleons the triple-scattering term $\\propto1/8|\\boldsymbol q|$ of Liebig et al., Eq.~(8)); for one nucleon it is the rescattering through a real $\\pi N$ state. " <>
     "Where such a pole exists, its residue is given as an integral over $\\boldsymbol\\ell$ (``nucleon-pole part''). The remainder of the loop is the genuine loop correction.",
    "\\emph{What still has to be done.} The integrals are not evaluated. The remainder needs dimensional regularization, the tensor reduction for static propagators, and the counter terms of $\\mathcal L_{\\pi N}^{(3)}$, $\\mathcal L_{\\pi\\pi}^{(4)}$, which are not in this program.",
    "\\emph{Loops and nuclear densities.} A density (or a pair of wave functions) limits the momenta of the nucleons that enter and leave the kernel. It does not limit a momentum that runs around a loop inside the kernel: " <>
     "whether the loop integral converges does not depend on the density, and its divergences have to be removed in the kernel, with the counter terms of the Lagrangian, before the kernel is folded with the density. " <>
     "After that the loop is a function of the external momenta like a tree diagram, in closed form or as a table on a grid of its scalar arguments. " <>
     "A nucleon-pole part that converges (the triple-scattering integral does) is a three-dimensional integral that can be done numerically for every point of the kernel, or tabulated. " <>
     "(Loops that consist of two-nucleon intermediate states are not in the kernel at all: they are the iterations that the wave functions contain, and there the regulator of the nuclear interaction acts.)"}, "\n\n"];

used = Select[$KCconstants[[All, 1]], Function[c, ! FreeQ[{#["amp"] & /@ terms, #["num"] & /@ loops}, c]]];
title = "Kernels for " <> procTeX <> ": all contributions up to $\\mathcal O(q^{" <> ToString[nu] <> "})$";
KCwriteReport[FileNameJoin[{outdir, base <> ".tex"}], <|"title" -> title, "A" -> A, "nu" -> nu, "intro" -> intro, "overview" -> overview, "overviewNote" -> overviewNote,
   "conventions" -> conv, "kin" -> kin, "pin" -> pin, "pout" -> pout, "kinMode" -> kinMode, "postRules" -> post, "groups" -> groups,
   "recoilIntro" -> recoilIntro, "boost" -> boostTeX, "loopIntro" -> loopIntro, "used" -> used, "supportFile" -> FileNameJoin[{root, "src", "kc_support.f90"}],
   "checks" -> If[checks === {}, "No check applies to this run.", StringRiffle[checks, "\n\n"]]|>, diags, recoils, loops, A, probes];
stage["report.tex"];
If[doPdf,
  okTex = 0;   (* three passes, for the table of contents and the cross-references *)
  Do[If[okTex == 0, okTex = KCrun[{KCpdflatex[], "-interaction=nonstopmode", "-halt-on-error", base <> ".tex"}, outdir, base <> ".latexlog"]], {3}];
  say["report: ", If[okTex == 0, FileNameJoin[{outdir, base <> ".pdf"}], "pdflatex FAILED, see " <> base <> ".latexlog"]],
  say["report: ", FileNameJoin[{outdir, base <> ".tex"}], " (no PDF: pdflatex or a LaTeX package missing, see python generate.py --check)"]];
say["output: ", outdir];
