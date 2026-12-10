#!/usr/bin/env python3
"""Generate all contributions to the few-nucleon kernel of a process in chiral EFT with static nucleons, order by order.

Example:
    python generate.py --n=2 --order=4 --in=photon --out=pion0 --kin=threshold
    python generate.py --n=2 --order=4 --in=photon --out=photon
    python generate.py --n=1 --order=3 --in=pion --out=pion          (order 2n+1: with one-loop diagrams)

Probes: photon, pion (open Cartesian isospin indices), pion+, pion-, pion0.
Order: Weinberg order nu, a term of order nu is O(q^nu); the lowest order is 2n - 1.
What is generated at each order, without further options:
    tree     Feynman diagrams with one vertex on every nucleon
    pole     several vertices on a nucleon, static propagators +-1/omega         (off: --no-poles)
    delta    the same with a Delta(1232) between two vertices                   (off: --no-delta)
    recoil   1/m corrections of the energy denominators, from order 2n          (off: --no-recoil)
    loop     one-loop diagrams as integrands, from order 2n + 1                 (off: --no-loops)
    rho      rho-meson exchange, from order 2n + 1                              (on:  --rho)
The run prints what each class is and how many terms it has at each order, and names the sets of diagrams that
have to be taken together (gauge invariance, pion-field parametrization, orders of the vertices on a nucleon).

Output in out/<name>/, files named after the reaction (pion, Compton, photoproduction, radiativecapture):
<reaction>-diagrams.tex and .pdf (table of all contributions, one section per order, sections for recoil, boost and
loops, checks; appendix with constants, Lagrangians and Feynman rules), <reaction>-diagrams.txt (plain text),
<reaction>-diagrams.m, -recoil.m, -loops.m (Mathematica), kernel_<name>.f90 with kc_support.f90 and a self-test
against Mathematica. The work is done by run/generate.wls (wolframscript + FeynCalc).

External programs are looked up on the PATH. To use others, set KC_WOLFRAMSCRIPT, KC_FC (or FC), KC_PDFLATEX to a
name or full path, and KC_FFLAGS to the compiler flags of the self-test (default -O0).
"""
import argparse
import os
import shutil
import subprocess
import sys

PROBES = ["photon", "pion", "pion+", "pion-", "pion0"]
TEX_PACKAGES = ["tikz.sty", "amsmath.sty", "mathtools.sty", "amssymb.sty", "bm.sty", "hyperref.sty", "cleveref.sty",
                "lmodern.sty", "microtype.sty", "geometry.sty", "array.sty"]
# programs: environment variable, else the usual name (src/Tools.wl reads the same variables)
WOLFRAMSCRIPT = os.environ.get("KC_WOLFRAMSCRIPT", "").strip() or "wolframscript"
FC = os.environ.get("KC_FC", "").strip() or os.environ.get("FC", "").strip() or "gfortran"
PDFLATEX = os.environ.get("KC_PDFLATEX", "").strip() or "pdflatex"
TESTED = "tested with Wolfram Language 14.2 (wolframscript 1.13), FeynCalc 10.2, TeX Live 2023, gfortran 13"


def check_environment(full):
    """Return (ok, pdf, fortran): wolframscript is required; pdflatex and a Fortran compiler are optional.
    full=True also starts a kernel and loads FeynCalc (takes ~20 s)."""
    ok = True
    def report(name, good, note):
        print(f"  {'ok     ' if good else 'MISSING'}  {name:14s} {note}")
    ws = shutil.which(WOLFRAMSCRIPT)
    report("wolframscript", ws is not None,
           ws or f"required ({WOLFRAMSCRIPT} not found): Mathematica or the free Wolfram Engine "
                 "(https://www.wolfram.com/engine/); set KC_WOLFRAMSCRIPT if it is not on the PATH")
    ok &= ws is not None
    if ws and full:
        code = ('$FeynCalcStartupMessages=False; Quiet[Get["FeynCalc`"]]; '
                'Print["KCCHECK ", $VersionNumber, " ", If[StringQ[FeynCalc`$FeynCalcVersion], FeynCalc`$FeynCalcVersion, "none"]];')
        try:
            r = subprocess.run([ws, "-code", code], capture_output=True, text=True, timeout=300)
            line = next((l for l in r.stdout.splitlines() if l.startswith("KCCHECK ")), "")
            words = line.split()
            wl, fc = (words[1], words[2]) if len(words) == 3 else ("?", "none")
        except (subprocess.TimeoutExpired, OSError) as err:
            wl, fc = "?", "none"
            print(f"           (kernel did not start: {err})")
        report("Wolfram kernel", wl != "?", f"version {wl}" if wl != "?" else "no kernel (licence/activation?)")
        report("FeynCalc", fc != "none", f"version {fc}" if fc != "none" else
               'required: Import["https://raw.githubusercontent.com/FeynCalc/feyncalc/master/install.m"]; InstallFeynCalc[]')
        ok &= wl != "?" and fc != "none"
    pdf = shutil.which(PDFLATEX) is not None
    missing = []
    if pdf and shutil.which("kpsewhich"):
        missing = [p for p in TEX_PACKAGES if not subprocess.run(["kpsewhich", p], capture_output=True, text=True).stdout.strip()]
    report("pdflatex", pdf and not missing,
           ("optional (PDF report); " + ("missing packages: " + ", ".join(missing) if missing else "")) if not pdf or missing
           else shutil.which(PDFLATEX))
    pdf = pdf and not missing
    fc = shutil.which(FC) is not None
    report("Fortran", fc, shutil.which(FC) or f"optional (self-test of the Fortran kernel); {FC} not found, set KC_FC")
    return ok, pdf, fc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, required=True, help="number of active nucleons")
    ap.add_argument("--order", type=int, required=True, help="maximal Weinberg order nu")
    ap.add_argument("--in", dest="pin", required=True, choices=PROBES, help="incoming probe")
    ap.add_argument("--out", dest="pout", required=True, choices=PROBES, help="outgoing probe")
    ap.add_argument("--kin", choices=["general", "threshold"], default="general",
                    help="threshold: pion probes at rest, probe energy = pion mass")
    ap.add_argument("--name", help="output folder name (default n<n>_o<order>_<in>_<out>[_thr][_chain][_nopoles]...)")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"))
    ap.add_argument("--no-fortran", action="store_true")
    ap.add_argument("--topology", choices=["all", "chain"], default="all",
                    help="chain: only nucleons joined in a line by pion exchange, probes at the two ends (e.g. Liebig Fig. 4)")
    ap.add_argument("--photon-gauge", choices=["coulomb", "general"], default="coulomb",
                    help="coulomb: transverse real photons, eps_0 = 0, eps.k = 0, k^2 = omega^2 (default); general: keep eps_0, eps.k")
    ap.add_argument("--no-poles", action="store_true",
                    help="one vertex per nucleon only: no nucleon-pole terms (and no Delta terms)")
    ap.add_argument("--nucleon-poles", action="store_true", help=argparse.SUPPRESS)   # the default now; accepted for old scripts
    ap.add_argument("--no-delta", action="store_true", help="no terms with a Delta(1232)")
    ap.add_argument("--rho", action="store_true", help="add rho-meson exchange (two orders above the pion exchange)")
    ap.add_argument("--no-recoil", action="store_true", help="no recoil corrections")
    ap.add_argument("--recoil-reference", default="1/2",
                    help="x in T_ref = (1-x) T_initial + x T_final of the recoil corrections (default 1/2)")
    ap.add_argument("--no-loops", action="store_true", help="no one-loop diagrams (they are generated from order 2n+1)")
    ap.add_argument("--no-sets", action="store_true", help="do not search for the sets of diagrams that belong together")
    ap.add_argument("--drop-reducible", action="store_true",
                    help="remove the time orders with an intermediate state of nucleons only "
                         "(what is left is not a Feynman amplitude)")
    ap.add_argument("--verbose", action="store_true", help="print every topology tried, with its timing")
    ap.add_argument("--check", action="store_true", help="check the installation (incl. Wolfram kernel and FeynCalc) and exit")
    if "--check" in sys.argv:
        print("environment (" + TESTED + "):")
        ok, _, _ = check_environment(full=True)
        sys.exit(0 if ok else 1)
    a = ap.parse_args()
    print("environment:")
    ok, pdf, fort = check_environment(full=False)
    if not ok:
        sys.exit(f"{WOLFRAMSCRIPT} is required; run with --check for details")
    name = a.name or (f"n{a.n}_o{a.order}_{a.pin}_{a.pout}" + ("_thr" if a.kin == "threshold" else "")
                      + ("_chain" if a.topology == "chain" else "") + ("_nopoles" if a.no_poles else "")
                      + ("_nodelta" if a.no_delta and not a.no_poles else "") + ("_rho" if a.rho else "")
                      + ("_norecoil" if a.no_recoil else "") + ("_irr" if a.drop_reducible else ""))
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "run", "generate.wls")
    b = lambda x: 1 if x else 0
    cmd = [WOLFRAMSCRIPT, "-file", script, f"n={a.n}", f"order={a.order}", f"in={a.pin}", f"out={a.pout}",
           f"kin={a.kin}", f"name={name}", f"outdir={a.outdir}", f"fortran={b(not a.no_fortran)}", f"verbose={b(a.verbose)}",
           f"dropreducible={b(a.drop_reducible)}", f"poles={b(not a.no_poles)}", f"delta={b(not a.no_delta)}",
           f"rho={b(a.rho)}", f"recoil={b(not a.no_recoil)}", f"recoilref={a.recoil_reference}", f"loops={b(not a.no_loops)}",
           f"sets={b(not a.no_sets)}", f"gauge={a.photon_gauge}", f"topology={a.topology}",
           f"pdf={b(pdf)}", f"fortrantest={b(fort)}"]
    sys.exit(subprocess.call(cmd))


if __name__ == "__main__":
    main()
