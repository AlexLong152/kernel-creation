(* Load the vertex definitions of the SU(2) Feynman-rules notebook (FeynCalc, relativistic rules) without the front end:
   evaluate every Input cell that defines a V... function. *)
$FeynCalcStartupMessages = False;
If[! ValueQ[$FeynCalcVersion], Get["FeynCalc`"]];
(* the notebook is not part of the repository: pass its path, or set the environment variable KC_NB_FILE *)
KCnbDir = DirectoryName[$InputFileName];
KCnbFile := Replace[Environment["KC_NB_FILE"], $Failed -> FileNameJoin[{KCnbDir, "FeynmanRulesSU2.nb"}]];
KCnbLoad[file_ : Automatic] := Module[{f = If[file === Automatic, KCnbFile, file], nb, cells, n = 0},
   If[! FileExistsQ[f], Print["KCnbLoad: notebook not found: ", f, " (pass the path or set KC_NB_FILE)"]; Return[$Failed]];
   nb = Get[f];
   cells = Cases[nb, Cell[c_, "Input", ___] :> c, Infinity];
   Do[With[{held = Quiet@ToExpression[c, StandardForm, HoldComplete]},
      If[MatchQ[held, HoldComplete[(SetDelayed | Set)[_Symbol[___], _]]] &&
         StringStartsQ[SymbolName[held[[1, 1, 0]]], "V"], ReleaseHold[held]; n++]], {c, cells}];
   n];
