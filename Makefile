# Shortcuts. The work is done by generate.py (see README.md).
#   make check      test the installation (Wolfram kernel, FeynCalc, pdflatex, Fortran compiler)
#   make test       physics checks against published formulas (about 2 minutes), then one small run with its
#                   Fortran self-test
#   make examples   regenerate the reports in examples/ (about 6 minutes, most of it gfortran)
#   make compton2n DS=/path/to/DensityScattering   compare the Compton kernel with the density code
#   make clean      remove out/ and the build folder of the checks
# Programs: KC_WOLFRAMSCRIPT, KC_FC (or FC), KC_PDFLATEX; flags: KC_FFLAGS (README.md, Requirements).
PYTHON ?= python3
WOLFRAMSCRIPT := $(or $(KC_WOLFRAMSCRIPT),wolframscript)

.PHONY: check test examples compton2n clean

check:
	$(PYTHON) generate.py --check

test:
	$(WOLFRAMSCRIPT) -file checks/check_piA_paper.wls
	$(WOLFRAMSCRIPT) -file checks/check_compton_poles.wls
	$(PYTHON) generate.py --n=2 --order=3 --in=pion --out=pion --kin=threshold

examples:
	$(PYTHON) generate.py --n=2 --order=3 --in=pion --out=pion --kin=threshold
	$(PYTHON) generate.py --n=2 --order=4 --in=photon --out=photon --nucleon-poles
	mkdir -p examples
	cp out/n2_o3_pion_pion_thr/pion-diagrams.pdf examples/pion-2N-threshold.pdf
	cp out/n2_o3_pion_pion_thr/pion-diagrams.txt examples/pion-2N-threshold.txt
	cp out/n2_o4_photon_photon_poles/Compton-diagrams.pdf examples/Compton-2N-order4-poles.pdf
	cp out/n2_o4_photon_photon_poles/Compton-diagrams.txt examples/Compton-2N-order4-poles.txt

compton2n:
	checks/compton2n/run.sh "$(or $(DS),$(KC_DENSITYSCATTERING))"

clean:
	rm -rf out checks/compton2n/build
