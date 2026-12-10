# Shortcuts. The work is done by generate.py (see README.md).
#   make check      test the installation (Wolfram kernel, FeynCalc, pdflatex, Fortran compiler)
#   make test       physics checks against published formulas (about 2 minutes), then one small run with its
#                   Fortran self-test
#   make examples   regenerate the reports in examples/ (about 10 minutes, half of it gfortran)
#   make beyond     checks of what is not a Feynman tree of nucleons and pions: static terms of pion
#                   photoproduction, recoil, boost, loops, Delta and rho (about 5 minutes)
#   make compton2n DS=/path/to/DensityScattering   compare the Compton kernel with the density code (generates the kernel)
#   make piphoto2n DS=/path/to/DensityScattering   the same for pi0 photoproduction at threshold (generates the kernel)
#   make clean      remove out/ and the build folder of the checks
# Programs: KC_WOLFRAMSCRIPT, KC_FC (or FC), KC_PDFLATEX; flags: KC_FFLAGS (README.md, Requirements).
PYTHON ?= python3
WOLFRAMSCRIPT := $(or $(KC_WOLFRAMSCRIPT),wolframscript)

.PHONY: check test beyond examples compton2n piphoto2n clean

check:
	$(PYTHON) generate.py --check

test:
	$(WOLFRAMSCRIPT) -file checks/check_piA_paper.wls
	$(WOLFRAMSCRIPT) -file checks/check_compton_poles.wls
	$(PYTHON) generate.py --n=2 --order=3 --in=pion --out=pion --kin=threshold

examples:
	$(PYTHON) generate.py --n=2 --order=3 --in=pion --out=pion --kin=threshold
	$(PYTHON) generate.py --n=2 --order=4 --in=photon --out=photon
	$(PYTHON) generate.py --n=2 --order=4 --in=photon --out=pion0 --kin=threshold
	$(PYTHON) generate.py --n=1 --order=3 --in=pion --out=pion
	mkdir -p examples
	cp out/n2_o3_pion_pion_thr/pion-diagrams.pdf examples/pion-2N-threshold.pdf
	cp out/n2_o3_pion_pion_thr/pion-diagrams.txt examples/pion-2N-threshold.txt
	cp out/n2_o4_photon_photon/Compton-diagrams.pdf examples/Compton-2N-order4.pdf
	cp out/n2_o4_photon_photon/Compton-diagrams.txt examples/Compton-2N-order4.txt
	cp out/n2_o4_photon_pion0_thr/photoproduction-diagrams.pdf examples/pi0-photoproduction-2N-threshold-order4.pdf
	cp out/n2_o4_photon_pion0_thr/photoproduction-diagrams.txt examples/pi0-photoproduction-2N-threshold-order4.txt
	cp out/n1_o3_pion_pion/pion-diagrams.pdf examples/pion-1N-order3-loops.pdf
	cp out/n1_o3_pion_pion/pion-diagrams.txt examples/pion-1N-order3-loops.txt

beyond:
	$(WOLFRAMSCRIPT) -file checks/check_piphoto_static.wls
	$(WOLFRAMSCRIPT) -file checks/check_recoil.wls
	$(WOLFRAMSCRIPT) -file checks/check_boost.wls
	$(WOLFRAMSCRIPT) -file checks/check_loops.wls
	$(WOLFRAMSCRIPT) -file checks/check_resonances.wls

compton2n:
	$(PYTHON) generate.py --n=2 --order=4 --in=photon --out=photon
	checks/compton2n/run.sh "$(or $(DS),$(KC_DENSITYSCATTERING))"

piphoto2n:
	$(PYTHON) generate.py --n=2 --order=4 --in=photon --out=pion0 --kin=threshold
	checks/piphoto2n/run.sh "$(or $(DS),$(KC_DENSITYSCATTERING))"

clean:
	rm -rf out checks/compton2n/build checks/piphoto2n/build
