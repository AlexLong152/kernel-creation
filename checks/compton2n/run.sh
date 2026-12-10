#!/bin/sh
# Two-nucleon Compton kernel of kernel-creation against CalcCompton2B of the density code
# (DensityScattering, https://github.com/AlexLong152/DensityScattering, folder Compton.2n).
#
#   checks/compton2n/run.sh /path/to/DensityScattering [number of points]
#
# The path can also be given as KC_DENSITYSCATTERING. Needs the kernel
#   python generate.py --n=2 --order=4 --in=photon --out=photon
# of which the terms of the classes tree and pole are compared (the density code has no Delta terms and no recoil
# corrections in this kernel).
# Compiler: KC_FC, else FC, else gfortran. The build goes to checks/compton2n/build.
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
ds=${1:-$KC_DENSITYSCATTERING}
npts=${2:-5}
fc=${KC_FC:-${FC:-gfortran}}
kdir=${KC_KERNEL_DIR:-$root/out/n2_o4_photon_photon}
kernel=$kdir/kernel_n2_o4_photon_photon.f90
if [ -z "$ds" ] || [ ! -f "$ds/Compton.2n/2Bspinisospintrans.f" ]; then
  echo "usage: $0 /path/to/DensityScattering [points]   (no Compton.2n/2Bspinisospintrans.f in '$ds')" >&2; exit 2
fi
if [ ! -f "$kernel" ]; then
  echo "missing $kernel: run  python generate.py --n=2 --order=4 --in=photon --out=photon" >&2; exit 2
fi
ds=$(cd "$ds" && pwd)
mkdir -p "$here/build"
cd "$here/build"
# the kernel is several MB of source: -O0, and only when it has changed
if [ ! -f kernel.o ] || [ "$kernel" -nt kernel.o ]; then
  echo "compiling the generated kernel (a few minutes) ..."
  "$fc" -O0 -c "$root/src/kc_support.f90" -o kc_support.o
  "$fc" -O0 -c "$kernel" -o kernel.o
fi
# the fixed-form sources of the density code include ../common-densities/*.def relative to their own folder
for f in 2Bspinisospintrans spintrick spintrickasy spinstructures calculateqs.Compton; do
  "$fc" -O1 -w -ffixed-line-length-none -fallow-argument-mismatch -c "$ds/Compton.2n/$f.f" -o "ds_$f.o"
done
"$fc" -O1 -ffree-line-length-none -c "$here/cmp_compton2n.f90" -o cmp_compton2n.o
"$fc" -o cmp_compton2n cmp_compton2n.o kernel.o kc_support.o ds_*.o
./cmp_compton2n "$npts"
