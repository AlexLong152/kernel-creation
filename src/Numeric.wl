(* ::Package:: *)
(* Numeric.wl  -  evaluation of amplitudes at numerical vectors, for comparisons.
   sigma<i>, tau<i> are treated as commuting vectors: an amplitude is at most linear in each, so equality at
   random vectors is equality of the spin-isospin operators. *)

(* contract free pion indices with vectors ein (ain) and eout (aout); an amplitude without such an index (photons,
   pions of definite charge) is left as it is *)
KCcloseIso[x_] := Module[{y = x},
   If[! FreeQ[y, CartesianIndex[ain]], y = Contract[Expand[y CartesianPair[CartesianIndex[ain], CartesianMomentum[ein]]]]];
   If[! FreeQ[y, CartesianIndex[aout]], y = Contract[Expand[y CartesianPair[CartesianIndex[aout], CartesianMomentum[eout]]]]];
   y];

KCnum[x_, vals_Association] := Module[{y},
   y = ExpandScalarProduct[EpsEvaluate[KCcloseIso[x]]];
   y = y /. {CartesianPair[CartesianMomentum[a_], CartesianMomentum[b_]] :> vals[a] . vals[b],
      Eps[CartesianMomentum[a_], CartesianMomentum[b_], CartesianMomentum[c_]] :> Det[{vals[a], vals[b], vals[c]}]};
   y /. Normal[KeySelect[vals, ! ListQ[vals[#]] &]]];

KCrandomVals[syms_List, scal_List : {}] := Join[
   Association[Table[s -> RandomInteger[{-9, 9}, 3]/RandomInteger[{1, 5}], {s, syms}]],
   Association[Table[s -> RandomInteger[{1, 9}]/RandomInteger[{1, 5}], {s, scal}]]];
