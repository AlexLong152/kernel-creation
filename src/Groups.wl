(* ::Package:: *)
(* Groups.wl  -  which diagrams belong together.

   A single diagram is in general not gauge invariant, not independent of the parametrization of the pion field, and,
   for a nucleon with several vertices, not a Feynman amplitude but one time order of it.  Only sums over certain
   sets of diagrams have these properties, and such a set has to be kept or dropped as a whole.  The sets are found
   from the amplitudes themselves:

   Variation.  For every diagram d the change v_d of its amplitude under the transformation in question,
     gauge            eps^mu -> k^mu of one photon (the amplitude with eps_0, eps.k kept, real photon k^2 = w^2);
                      a second photon is taken transverse, see run/generate.wls,
     parametrization  alpha -> another value,
   evaluated in exact arithmetic at random momenta, spin and isospin vectors and random values of all constants,
   more points than there are independent variations.  (Linear relations are then searched modulo a prime, see
   KCdependentSets.)
   Sets.  Two diagrams are put into the same set if their variations enter a common linear relation; the sets are
   the connected components of the linear dependencies among the v_d (rows of the reduced row echelon form of the
   matrix of the v_d join the columns they involve).  Variations in different sets are linearly independent, so
   nothing can cancel between two sets, and the sum of each set is invariant if and only if the sum of all diagrams
   is.  A diagram with v_d = 0 is invariant by itself.
   For each set the sum is tested.  A set of kernel diagrams whose sum is not invariant is not an error: the
   kernel leaves out the diagrams in which the nucleons are on their energy shell between two interactions (they
   are part of the wave functions), and the gauge variation of the kernel is cancelled by theirs (in the language
   of currents: k.J of the two-nucleon current is the commutator of the potential with the one-nucleon charge).

   Time orders.  Diagrams that differ only in the order of the vertices on the nucleons are the time orders of one
   Feynman diagram.

   KCdependentSets[vecs]        vecs: one list of numbers per diagram.  Returns {{indices, sum is zero}, ...} for the
                                diagrams with a non-zero vector.
   KCgroupPoints[...]           random points
   KCvariationSets[amps, variation, points]   sets for a variation given as a function of the amplitude
   KCtimeOrderSets[diags]       lists of positions of diagrams that are time orders of each other
*)

(* The linear algebra is done in the field of integers modulo a prime P = 1 mod 4, into which the complex rational
   numbers are mapped with i -> a root of -1.  A linear relation among the vectors holds there as well, and one that
   holds only there needs a coincidence of probability ~ 1/P; exact row reduction of the rational matrix takes hours
   for 150 diagrams.  Whether the sum of a set vanishes is tested with the exact numbers. *)
$KCmodP = NestWhile[NextPrime, NextPrime[10^18], Mod[#, 4] != 1 &];
$KCmodI = PowerMod[-1, 1/2, $KCmodP];
KCmodNumber[x_] := With[{re = Re[x], im = Im[x]},
   Mod[Numerator[re] PowerMod[Denominator[re], -1, $KCmodP] + $KCmodI Numerator[im] PowerMod[Denominator[im], -1, $KCmodP], $KCmodP]];
KCmodMatrix[m_List] := Map[KCmodNumber, m, {2}];
KCmodRank[m_List] := If[m === {} || First[m] === {}, 0, MatrixRank[KCmodMatrix[m], Modulus -> $KCmodP]];

KCdependentSets[vecs_List] := Module[{nz, m, red, gr, cc},
   nz = Select[Range[Length[vecs]], AnyTrue[vecs[[#]], Function[x, x =!= 0]] &];
   If[nz === {}, Return[{}]];
   m = Transpose[KCmodMatrix[vecs[[nz]]]];
   red = Select[RowReduce[m, Modulus -> $KCmodP], AnyTrue[#, Function[x, x =!= 0]] &];
   gr = Graph[Range[Length[nz]], Flatten[Table[With[{c = Select[Range[Length[row]], row[[#]] =!= 0 &]}, UndirectedEdge[First[c], #] & /@ Rest[c]], {row, red}]]];
   cc = SortBy[Sort /@ ConnectedComponents[gr], First];
   Map[{nz[[#]], AllTrue[Total[vecs[[nz[[#]]]]], Function[x, x === 0]]} &, cc]];

(* rational unit vectors, for photon momenta with a rational length *)
$KCunitVectors = Flatten[Table[Permutations[s u], {u, {{1, 2, 2}/3, {2, 3, 6}/7, {1, 4, 8}/9, {4, 4, 7}/9, {2, 6, 9}/11, {6, 6, 7}/11}}, {s, {1, -1}}], 2];

(* n random points for A nucleons.  kin: the kinematics of the run; real photons get |k| = w *)
KCgroupPoints[n_Integer, A_Integer, kin_Association, pin_String, pout_String] := Table[Module[{v, vecs, scal},
     vecs = Join[Flatten[Table[{KCsym["Q", i], KCsym["p", i], KCsym["sigma", i], KCsym["tau", i]}, {i, A}]], {epsIn, epsOut, ein, eout, k, kp}];
     scal = {M, F, gA, mN, e, c1, c2, c3, c4, kv, ks, eps0In, eps0Out, w, gpiND, b1, DeltaM, grpp, grNN, krho, mrho, Frho, alpha, KCzz};
     v = KCrandomVals[vecs, {}];
     (* constants: fractions that do not coincide with each other, so that no denominator such as w - DeltaM vanishes *)
     Do[v[c] = RandomInteger[{1, 60}]/RandomChoice[{7, 11, 13, 17, 19, 23}], {c, scal}];
     v[e3] = {0, 0, 1}; v[alpha2] = 0;
     If[kin["w"] === M, v[w] = v[M]];
     If[pin === "photon", v[k] = v[w] RandomChoice[$KCunitVectors]];
     If[pout === "photon", v[kp] = v[w] RandomChoice[$KCunitVectors]];
     If[kin["k"] === 0, v[k] = {0, 0, 0}]; If[kin["kp"] === 0, v[kp] = {0, 0, 0}];
     v], {n}];

(* amplitude prepared for repeated numerical evaluation *)
KCcloseIsoC = KCcloseIso;   (* Numeric.wl *)
KCnumPrep[x_] := ExpandScalarProduct[EpsEvaluate[KCcloseIsoC[x]]];
KCnumC[x_, vals_Association] := KCnumEval[KCnumPrep[x], vals];
KCnumEval[y_, vals_Association] := (y /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]}) /. Normal[KeySelect[vals, ! ListQ[vals[#]] &]];

(* sets for one variation; more points are taken until they outnumber the independent variations.
   makePoints[n] gives n points.  Returns {sets, number of diagrams with a variation, rank} *)
KCvariationSets[amps_List, variation_, makePoints_, n0_ : 16] := Module[{prep, vecs, rank, n = n0, nz, eval},
   prep = KCnumPrep[variation[#]] & /@ amps;
   nz = Count[prep, x_ /; x =!= 0];
   If[nz == 0, Return[{{}, 0, 0}]];
   (* the variations at n points; a point at which a denominator happens to vanish is left out *)
   eval[m_] := Module[{pts = makePoints[m], t, good},
     t = Quiet[Table[KCnumEval[p, v], {p, prep}, {v, pts}]];
     good = Select[Range[m], Function[j, AllTrue[t[[All, j]], NumericQ[#] && FreeQ[#, _DirectedInfinity | Indeterminate] &]]];
     t[[All, good]]];
   vecs = eval[n];
   rank = KCmodRank[vecs];
   While[rank > Length[First[vecs]] - 4 && n < 4 Length[amps] + 16,
    vecs = MapThread[Join, {vecs, eval[n]}];
    n = 2 n; rank = KCmodRank[vecs]];
   {KCdependentSets[vecs], nz, rank}];

(* gauge variation of the photon probe "in" or "out": eps^mu -> k^mu.  kin: kinematics association *)
KCgaugeVariation[which_String, kin_Association][x_] := Expand[ExpandScalarProduct[EpsEvaluate[MomentumExpand[
      If[which === "in", x /. eps0In -> kin["w"] /. CartesianMomentum[epsIn] -> CartesianMomentum[kin["k"]],
       x /. eps0Out -> kin["w"] /. CartesianMomentum[epsOut] -> CartesianMomentum[kin["kp"]]]]]]];
KCalphaVariation[x_] := If[FreeQ[x, alpha], 0, Expand[(x /. alpha -> 2/7) - (x /. alpha -> -3/5)]];

(* positions of diagrams that are the time orders of one Feynman diagram: the same lines and the same vertices on
   every nucleon, in a different order *)
KCtimeOrderSets[diags_List] := Module[{key, trans},
   (* is vertex j of a nucleon with the segments sg a vertex between nucleon and Delta? *)
   trans[sg_, n_] := Table[(j <= Length[sg] && sg[[j]] === "D") || (j > 1 && sg[[j - 1]] === "D"), {j, n}];
   key[d_] := {d["P"], d["edges"], Lookup[d, "etype", <||>], d["order"], Lookup[d, "kind", ""],
     Table[With[{bl = d["blocks"][[i]], sg = If[Length[Lookup[d, "segs", {}]] >= i, d["segs"][[i]], {}]},
       Sort[Transpose[{Sort /@ bl, d["parts"][[i]], trans[sg, Length[bl]]}]]], {i, Length[d["blocks"]]}]};
   Select[GatherBy[Range[Length[diags]], key[diags[[#]]] &], Length[#] > 1 &]];
