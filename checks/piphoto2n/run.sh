#!/bin/sh
# Two-nucleon kernel of threshold pi0 photoproduction of kernel-creation against the routines of the density code
# (DensityScattering, https://github.com/AlexLong152/DensityScattering, folder varsub-PiPhotoThresh.2n).
#
#   checks/piphoto2n/run.sh /path/to/DensityScattering [number of points]
#
# The path can also be given as KC_DENSITYSCATTERING. Needs the kernel
#   python generate.py --n=2 --order=4 --in=photon --out=pion0 --kin=threshold
# of which the terms of the classes tree and pole are compared (the density code has no Delta terms; its recoil
# terms are compared in checks/check_recoil.wls).
# Compiler: KC_FC, else FC, else gfortran. The build goes to checks/piphoto2n/build.
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
ds=${1:-$KC_DENSITYSCATTERING}
npts=${2:-4}
fc=${KC_FC:-${FC:-gfortran}}
name=n2_o4_photon_pion0_thr
kdir=${KC_KERNEL_DIR:-$root/out/$name}
kernel=$kdir/kernel_$name.f90
if [ -z "$ds" ] || [ ! -f "$ds/varsub-PiPhotoThresh.2n/varsub-2Bkernel.PionPhotoProdThresh.f" ]; then
  echo "usage: $0 /path/to/DensityScattering [points]   (no varsub-PiPhotoThresh.2n in '$ds')" >&2; exit 2
fi
if [ ! -f "$kernel" ]; then
  echo "missing $kernel: run  python generate.py --n=2 --order=4 --in=photon --out=pion0 --kin=threshold" >&2; exit 2
fi
ds=$(cd "$ds" && pwd)
mkdir -p "$here/build"
cd "$here/build"
if [ ! -f kernel.o ] || [ "$kernel" -nt kernel.o ]; then
  "$fc" -O0 -c "$root/src/kc_support.f90" -o kc_support.o
  "$fc" -O0 -c "$kernel" -o kernel.o
fi
# the fixed-form sources of the density code include ../common-densities/*.def relative to their own folder
for f in varsub-PiPhotoThresh.2n/varsub-2Bkernel.PionPhotoProdThresh varsub-PiPhotoThresh.2n/varsub-2Bspinsym.PionPhotoProdThresh \
         varsub-PiPhotoThresh.2n/varsub-2Bspinasy.PionPhotoProdThresh varsub-PiPhotoThresh.2n/varsub-calculateQs.PionPhotoProdThresh \
         varsub-2n-core/varsub-spinstructures; do
  "$fc" -O1 -w -cpp -ffixed-line-length-none -fallow-argument-mismatch -c "$ds/$f.f" -o "ds_$(basename "$f").o"
done
"$fc" -O1 -ffree-line-length-none -fallow-argument-mismatch -c "$here/cmp_piphoto2n.f90" -o cmp_piphoto2n.o
"$fc" -o cmp_piphoto2n cmp_piphoto2n.o kernel.o kc_support.o ds_*.o
./cmp_piphoto2n "$npts"
