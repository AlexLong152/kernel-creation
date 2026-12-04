#!/usr/bin/env wolframscript
(* Driver: generate all diagrams of a process, write readable, Mathematica, LaTeX and Fortran output.
   Called by ../generate.py; arguments as key=value:
     n=<nucleons> order=<nu> in=<probe> out=<probe> kin=general|threshold name=<dir> outdir=<path> fortran=1|0
     pdf=1|0 fortrantest=1|0 poles=1|0 dropreducible=1|0 gauge=coulomb|general topology=all|chain verbose=1|0 *)
root = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
Get[FileNameJoin[{root, "src", "Tools.wl"}]];
Get[FileNameJoin[{root, "src", "Diagrams.wl"}]];
Get[FileNameJoin[{root, "src", "Numeric.wl"}]];
Get[FileNameJoin[{root, "src", "Export.wl"}]];
Get[FileNameJoin[{root, "src", "Report.wl"}]];

args = Association[Rule @@@ (StringSplit[#, "=", 2] & /@ Select[Rest[$ScriptCommandLine], StringContainsQ[#, "="] &])];
A = ToExpression[args["n"]]; nu = ToExpression[args["order"]];
pin = args["in"]; pout = args["out"];
kinMode = Lookup[args, "kin", "general"];
name = Lookup[args, "name", "n" <> ToString[A] <> "_o" <> ToString[nu] <> "_" <> pin <> "_" <> pout];
outdir = FileNameJoin[{Lookup[args, "outdir", FileNameJoin[{root, "out"}]], name}];
doFortran = Lookup[args, "fortran", "1"] === "1";
dropRed = Lookup[args, "dropreducible", "0"] === "1";
poles = Lookup[args, "poles", "0"] === "1";
doPdf = Lookup[args, "pdf", "1"] === "1";          (* pdflatex with the needed packages present *)
doFtest = Lookup[args, "fortrantest", "1"] === "1"; (* Fortran compiler present *)
Quiet[CreateDirectory[outdir]];

probes = {KCprobeLeg[pin], KCprobeLeg[pout]};
(* reaction name: prefix of the output files, <reaction>-diagrams.* *)
reaction = Which[pin === "photon" && pout === "photon", "Compton", pin =!= "photon" && pout =!= "photon", "pion",
   pin === "photon", "photoproduction", True, "radiativecapture"];
base = reaction <> "-diagrams";
(* topology filter: all trees, or chains (nucleons joined in a line by pion exchange, probes at the two ends) *)
topology = Lookup[args, "topology", "all"];
chainQ[t_] := Module[{P = t[[1]], ed = t[[2]], nin, nout, inner, g},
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
If[pin === "photon" && kinMode === "threshold", Null];

Print["process: ", pin, " + ", A, "N -> ", pout, " + ", A, "N,  order nu <= ", nu, ",  kinematics: ", kinMode];
Print["vertices on a nucleon: ", If[poles, "any number, all time orders, static propagators (--nucleon-poles)" <>
    If[dropRed, "; time orders with an intermediate state of nucleons only removed (--drop-reducible)", ""],
   "one (terms with a nucleon propagator, such as the 1/omega pole terms of Compton scattering, need --nucleon-poles)"]];
If[nu < 2 A - 1, Print["lowest order for ", A, " nucleons is nu = ", 2 A - 1, "; nothing to do"]; Exit[0]];
If[A == 1, Print["note: A = 1 gives only diagrams with one vertex on the nucleon (no nucleon-pole terms); "
   , "the one-nucleon amplitude is normally taken from the one-body codes"]];

{tgen, diags} = AbsoluteTiming[KCgenerate[A, probes, nu, kin, treeFilter, "Verbose" -> (Lookup[args, "verbose", "0"] === "1"),
    "DropNucleonStates" -> dropRed, "OneVertexPerNucleon" -> ! poles]];
(* definite pion charges, photon gauge choice left open *)
diags = Map[Append[#, "amp" -> KCchargeClose[#["amp"], pin, pout]] &, diags];
(* real photons with transverse polarization (Coulomb gauge): eps_0 = 0, eps.k = 0, k^2 = omega^2; the general form is kept as "ampGeneral" *)
gauge = Lookup[args, "gauge", "coulomb"];
photonRules = Join[
   If[pin === "photon", {eps0In -> 0, CartesianPair[CartesianMomentum[epsIn], CartesianMomentum[kin["k"]]] -> 0,
      CartesianPair[CartesianMomentum[kin["k"]], CartesianMomentum[epsIn]] -> 0,
      CartesianPair[CartesianMomentum[kin["k"]], CartesianMomentum[kin["k"]]] -> kin["w"]^2}, {}],
   If[pout === "photon", {eps0Out -> 0, CartesianPair[CartesianMomentum[epsOut], CartesianMomentum[kin["kp"]]] -> 0,
      CartesianPair[CartesianMomentum[kin["kp"]], CartesianMomentum[epsOut]] -> 0,
      CartesianPair[CartesianMomentum[kin["kp"]], CartesianMomentum[kin["kp"]]] -> kin["w"]^2}, {}]];
If[gauge === "coulomb" && photonRules =!= {},
  diags = Map[Append[Append[#, "ampGeneral" -> #["amp"]], "amp" -> Expand[#["amp"] /. photonRules]] &, diags];
  Print["photon: transverse polarization (Coulomb gauge), eps_0 = 0, eps.k = 0, k^2 = omega^2"]];
diags = Select[diags, #["amp"] =!= 0 &];
diags = MapIndexed[Append[#1, "id" -> #2[[1]]] &, diags];
Print[Length[diags], " non-vanishing diagrams (", Round[tgen, 0.1], " s)"];
Put[diags, FileNameJoin[{outdir, base <> ".m"}]];
checks = {};

(* description of a diagram *)
describe[d_] := Module[{P = d["P"], ed = d["edges"], nin, nout, lab, vtx},
   nin = A + P + 1; nout = A + P + 2;
   lab[n_] := Which[n <= A, "N" <> ToString[n], n == nin, "in", n == nout, "out", True, "V" <> ToString[n - A]];
   vtx[n_, es_] := StringRiffle[lab[First[DeleteCases[#, n]]] & /@ es, ","];
   StringRiffle[Join[
     Table["N" <> ToString[i] <> "(" <> StringRiffle[MapThread[vtx[i, #1] <> If[#2 === "NLO", "*", ""] &,
          {d["blocks"][[i]], d["parts"][[i]]}], " ; "] <> ")", {i, A}],
     Table[lab[n] <> "(" <> vtx[n, Select[ed, MemberQ[#, n] &]] <> ")", {n, A + 1, A + P}]], "  "]];

t0 = AbsoluteTime[]; stage[x_] := (Print["  [", x, ": ", Round[AbsoluteTime[] - t0, 0.1], " s]"]; t0 = AbsoluteTime[]);
(* parametrization independence of the sum, by order *)
Do[Module[{sumo = Total[#["amp"] & /@ Select[diags, #["order"] == o &]], vecs, dev},
   If[! FreeQ[sumo, alpha],
    vecs = Cases[sumo, CartesianMomentum[x_Symbol] :> x, Infinity] // DeleteDuplicates;
    dev = Max[Table[Abs[KCnum[(sumo /. alpha -> 0) - (sumo /. alpha -> 5/7),
          KCrandomVals[Join[vecs, {ein, eout}], {M, F, gA, mN, e, w, eps0In, eps0Out, c1, c2, c3, c4, kv, ks}]]], {3}]];
    Print["order ", o, ": sum over diagrams independent of the pion-field parametrization: ", If[dev == 0, "yes", "NO (" <> ToString[N[dev]] <> ")"]];
    AppendTo[checks, "Order $\\nu=" <> ToString[o] <> "$: the sum of the diagrams is " <> If[dev == 0, "independent", "NOT independent"] <>
      " of the pion-field parametrization $\\alpha$ (exact arithmetic at random vectors; individual diagrams depend on $\\alpha$)."],
    Print["order ", o, ": no diagram depends on the pion-field parametrization"];
    AppendTo[checks, "Order $\\nu=" <> ToString[o] <> "$: no diagram depends on the pion-field parametrization."]]],
  {o, Union[#["order"] & /@ diags]}];

stage["parametrization check"];
(* ---- readable text ---- *)
KCtidy[x_] := Module[{y = Expand[x], pats},
   pats = DeleteDuplicates[Cases[y, (CartesianPair | Eps)[___, CartesianMomentum[(sy_Symbol) /; StringMatchQ[SymbolName[sy], ("sigma" | "tau") ~~ __]], ___], Infinity]];
   Collect[y, pats, Together]];
txt = {"process: " <> pin <> " + " <> ToString[A] <> "N -> " <> pout <> " + " <> ToString[A] <> "N, order <= " <> ToString[nu] <>
    ", kinematics " <> kinMode <> "   (the full write-up is " <> base <> ".pdf)",
   "notation: i*M; Q<i> momentum transferred to nucleon i; p<i> incoming momentum of nucleon i; k, kp probe momenta; w probe energy;",
   "  dot[x,y], eps[x,y,z], comp[v,a], delta[a,b]; tau<i>z = tau_i . e3; epsIn, eps0In, epsOut, eps0Out photon polarizations (out conjugated);",
   "  ein, eout pion isospin vectors (eout conjugated); N<i>(legs ; legs) vertices of nucleon i in time order, * = L_piN^(2); V<j> meson vertex.", ""};
Do[txt = Join[txt, {"[" <> ToString[d["id"]] <> "] order " <> ToString[d["order"]] <> ":  " <> describe[d],
     "    " <> ToString[InputForm[KCpretty[KCtidy[d["amp"]]]]], ""}], {d, diags}];
Export[FileNameJoin[{outdir, base <> ".txt"}], StringRiffle[txt, "\n"], "Text"];

stage["diagrams.txt"];
(* ---- Fortran ---- *)
If[doFortran && Length[diags] > 0,
  Module[{mod = "kernel_" <> StringReplace[name, {"+" -> "p", "-" -> "m", "." -> "_"}], f90, vals, ref, test, ok},
   f90 = FileNameJoin[{outdir, mod <> ".f90"}];
   KCwriteFortran[f90, mod, A, #["amp"] & /@ diags, ("[" <> ToString[#["id"]] <> "] " <> describe[#]) & /@ diags,
    "Generated by kernel-creation/run/generate.wls: " <> pin <> " + " <> ToString[A] <> "N -> " <> pout <> ", order <= " <>
     ToString[nu] <> ", kinematics " <> kinMode <> ".\nSee " <> base <> ".txt and " <> base <> ".pdf for the diagrams; kc_support.f90 for the conventions."];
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
      c3 -> -4.69*^-3, c4 -> 3.40*^-3, kv -> 3.706, ks -> -0.120, alpha -> 0.37, alpha2 -> 0.|>];
   ref = Table[Module[{comps = KCcomponents[d["amp"], A]},
       (* evaluate each coefficient at vals *)
       Table[{c[[1]], c[[2]], N[c[[3]] /. fv[nm_, j_] :> hp[vals[Symbol[nm]][[j]]] /. Normal[hp /@ KeySelect[vals, ! ListQ[vals[#]] &]], 30]}, {c, comps}]],
     {d, diags}];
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
       "  dev = max(dev, maxval(abs(C - R))); big = max(big, maxval(abs(R)))"}], {d, Length[diags]}];
   test = Join[test, {"  write (*, '(a, es10.3, a, es10.3)') ' Fortran vs Mathematica: max deviation ', dev, ' of max coefficient ', big",
      "  if (dev > 1.0e-9_dp * big) stop 1", "end program test_kernel"}];
   Export[FileNameJoin[{outdir, "test_kernel.f90"}], StringRiffle[KCsplitLine[#, "    "] & /@ test, "\n"] <> "\n", "Text"];
   If[! doFtest, Print["Fortran self-test skipped (no Fortran compiler)"]];
   If[doFtest,
    ok = KCrun[Join[{KCfc[]}, KCfflags[], {"-o", KCexe["test_kernel"], "kc_support.f90", mod <> ".f90", "test_kernel.f90"}], outdir, "build.log"];
    If[ok == 0, ok = KCrun[{FileNameJoin[{outdir, KCexe["test_kernel"]}]}, outdir, "test.log"], Quiet[DeleteFile[FileNameJoin[{outdir, "test.log"}]]]];
    Print["Fortran self-test: ", If[ok == 0, "passed", "FAILED (see build.log, test.log)"], "  ",
     If[FileExistsQ[FileNameJoin[{outdir, "test.log"}]], StringTrim[Import[FileNameJoin[{outdir, "test.log"}], "Text"]], ""]];
    AppendTo[checks, "Fortran kernel \\texttt{" <> StringReplace[mod, "_" -> "\\_"] <> ".f90} against Mathematica at a random point: " <>
      If[ok == 0, "agreement to $10^{-9}$ of the largest coefficient (" <> StringReplace[StringTrim[Import[FileNameJoin[{outdir, "test.log"}], "Text"]], {"_" -> "\\_"}] <> ").",
       "FAILED (see build.log, test.log)."]]]]];

stage["Fortran"];
(* ---- report ---- *)
probeTeX = <|"photon" -> "\\gamma", "pion" -> "\\pi", "pion0" -> "\\pi^0", "pion+" -> "\\pi^+", "pion-" -> "\\pi^-"|>;
procTeX = "$" <> probeTeX[pin] <> "\\," <> If[A == 1, "N", ToString[A] <> "N"] <> "\\to" <> probeTeX[pout] <> "\\," <> If[A == 1, "N", ToString[A] <> "N"] <> "$";
conv = StringRiffle[{
   "This document lists the " <> ToString[A] <> "-nucleon kernels of " <> procTeX <> " up to Weinberg order $\\nu=" <> ToString[nu] <>
    "$, where $\\nu=2A-1$ plus the number of vertices from $\\mathcal L_{\\pi N}^{(2)}$, at tree level. " <>
    "Each amplitude is $i\\mathcal M$ of one Feynman diagram in the normalization of Liebig et al.\\ (arXiv:1003.3826): the kernel enters " <>
    "$\\langle O\\rangle=\\int\\psi^\\dagger\\mathcal M\\psi$ with a factor $(2\\pi)^{-3}$ per independent momentum.",
   "The vertices follow from $\\mathcal L_{\\pi\\pi}^{(2)}$, $\\mathcal L_{\\pi N}^{(1)}$ and $\\mathcal L_{\\pi N}^{(2)}$ of Bernard, Kaiser and Mei\\ss ner " <>
    "(Int.\\ J.\\ Mod.\\ Phys.\\ E 4 (1995) 193, App.~A), with the photon in $r_\\mu=l_\\mu=eQA_\\mu$, $Q=(1+\\tau_3)/2$. The pion field enters through " <>
    "$u=\\exp(i\\boldsymbol\\tau\\cdot\\boldsymbol\\pi\\,g/2F)$ with $g=1+(\\alpha+\\tfrac16)\\pi^2/F^2+\\alpha_2\\pi^4/F^4$; " <>
    "$\\alpha=-\\tfrac16$ is the exponential parametrization of the Mathematica rules, $\\alpha=0$ the $\\sigma$-gauge of BKM. " <>
    "Single diagrams depend on $\\alpha$, the sum of the diagrams of one order does not (\\cref{sec:checks}).",
   "Isospin: $\\tau_3=+1$ for the proton. A pion has isospin vector $\\boldsymbol e$ when incoming and $\\boldsymbol e'^*$ when outgoing, with " <>
    "$\\boldsymbol e(\\pi^\\pm)=\\mp(1,\\pm i,0)/\\sqrt2$ and $\\boldsymbol e(\\pi^0)=\\hat{\\boldsymbol e}_3$; for a pion of unspecified charge the Cartesian " <>
    "isospin indices $a$ (incoming) and $b$ (outgoing) are left open. A photon has polarization $(\\epsilon_0,\\boldsymbol\\epsilon)$ when incoming and " <>
    "$(\\epsilon_0',\\boldsymbol\\epsilon')^*$ when outgoing.",
   "In the drawings, solid lines are nucleons (time runs to the right), dashed lines pions and wavy lines photons; dots mark vertices of " <>
    "$\\mathcal L_{\\pi N}^{(1)}$ and $\\mathcal L_{\\pi\\pi}^{(2)}$, squares vertices of $\\mathcal L_{\\pi N}^{(2)}$. " <>
    If[! poles, "Each nucleon carries one vertex, as in Liebig et al. Terms with a nucleon propagator between two vertices on one nucleon " <>
      "(for Compton scattering the $1/\\omega$ pole terms) are not included; they are generated with the option \\texttt{-{}-nucleon-poles}.",
     "This run includes nucleon propagators (option \\texttt{-{}-nucleon-poles}): a nucleon carries any number of vertices, in every time order, " <>
      "joined by static propagators $i/(v\\cdot l)$. A time order with a propagator of zero energy is an iteration of the potential and is omitted. " <>
      "The two orders of a pair of vertices have propagators of opposite sign, $\\pm1/\\omega$, and only their sum is a Feynman amplitude; " <>
      "for Compton scattering on two nucleons it is the pole part of the kernel of Beane et al.\\ (Nucl.\\ Phys.\\ A 747 (2005) 311, Eqs.~(38), (39))." <>
      If[dropRed, " In this run the time orders with an intermediate state of nucleons only have been removed (option \\texttt{-{}-drop-reducible}), " <>
        "so the pole terms listed here are not complete Feynman amplitudes.", ""]] <>
    " Loops, recoil corrections and the $\\Delta(1232)$ are not included.",
   If[gauge === "coulomb" && photonRules =!= {},
    "Real photons are taken with transverse polarization (Coulomb gauge): $\\epsilon_0=0$, $\\boldsymbol\\epsilon\\cdot\\boldsymbol k=0$ and " <>
     "$\\boldsymbol k^2=\\omega^2$ (likewise for an outgoing photon), which have been used in all amplitudes and in the Fortran kernel; " <>
     "the polarization vectors passed to it must therefore be transverse, as the helicity vectors $\\boldsymbol\\epsilon_\\lambda=\\mp(1,\\pm i,0)/\\sqrt2$ " <>
     "for $\\boldsymbol k\\parallel\\hat{\\boldsymbol z}$ are. Single diagrams are then not gauge invariant; only the full amplitude is.",
    Nothing]}, "\n\n"];
title = "Kernels for " <> procTeX <> " up to order $\\nu=" <> ToString[nu] <> "$";
KCwriteReport[FileNameJoin[{outdir, base <> ".tex"}], <|"title" -> title, "conventions" -> conv, "kin" -> kin, "pin" -> pin, "pout" -> pout, "kinMode" -> kinMode,
   "postRules" -> If[gauge === "coulomb", photonRules, {}],
   "checks" -> StringRiffle[checks, "\n\n"]|>, diags, A, probes];
stage["report.tex"];
If[doPdf,
  okTex = 0;   (* two passes, for the cross-references *)
  Do[If[okTex == 0, okTex = KCrun[{KCpdflatex[], "-interaction=nonstopmode", "-halt-on-error", base <> ".tex"}, outdir, base <> ".latexlog"]], {2}];
  Print["report: ", If[okTex == 0, FileNameJoin[{outdir, base <> ".pdf"}], "pdflatex FAILED, see " <> base <> ".latexlog"]],
  Print["report: ", FileNameJoin[{outdir, base <> ".tex"}], " (no PDF: pdflatex or a LaTeX package missing, see python generate.py --check)"]];

Print["output: ", outdir];
