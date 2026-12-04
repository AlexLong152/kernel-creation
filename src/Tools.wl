(* ::Package:: *)
(* Tools.wl  -  the external programs (Fortran compiler, pdflatex) and how they are started.
   Names or full paths are taken from environment variables:
     KC_FC             Fortran compiler (else FC, else gfortran)
     KC_FFLAGS         flags for the self-test of a kernel (default -O0: large kernels compile slowly otherwise)
     KC_FFLAGS_RSPACE  flags for the coordinate-space test (default -O2 -fopenmp)
     KC_PDFLATEX       pdflatex
   generate.py reads the same variables, and KC_WOLFRAMSCRIPT for wolframscript itself. *)
KCenv[names_List, default_String] := Module[{v = SelectFirst[Environment /@ names, StringQ[#] && StringTrim[#] =!= "" &]},
   If[MissingQ[v], default, StringTrim[v]]];
KCfc[] := KCenv[{"KC_FC", "FC"}, "gfortran"];
KCfflags[] := StringSplit[KCenv[{"KC_FFLAGS"}, "-O0"]];
KCfflagsRspace[] := StringSplit[KCenv[{"KC_FFLAGS_RSPACE"}, "-O2 -fopenmp"]];
KCpdflatex[] := KCenv[{"KC_PDFLATEX"}, "pdflatex"];
KCexe[name_String] := name <> If[$OperatingSystem === "Windows", ".exe", ""];

(* Run cmd (a list: program, arguments) in the directory dir with stdout and stderr in dir/log; returns the exit
   code (127 if the program could not be started). The arguments are passed as they are, so paths may contain
   spaces or quotes. On Linux and macOS a shell does the redirection, so the log can be read while a long run is
   in progress; elsewhere the log is written when the program has ended. *)
KCrun[cmd_List, dir_String, log_String] := Module[{r, file = FileNameJoin[{dir, log}]},
   If[$OperatingSystem === "Windows",
    r = Quiet[RunProcess[cmd, ProcessDirectory -> dir]];
    Export[file, If[AssociationQ[r], r["StandardOutput"] <> r["StandardError"], "could not start " <> First[cmd]], "Text"],
    r = Quiet[RunProcess[Join[{"sh", "-c", "log=$1; shift; exec \"$@\" > \"$log\" 2>&1", "sh", file}, cmd], ProcessDirectory -> dir]]];
   If[AssociationQ[r], r["ExitCode"], 127]];
