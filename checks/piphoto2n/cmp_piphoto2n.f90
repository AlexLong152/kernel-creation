!> Two-nucleon kernel of neutral-pion photoproduction at threshold, with its pole terms (the default), against the
!> kernel of the density code: varsub-PiPhotoThresh.2n of DensityScattering
!> (https://github.com/AlexLong152/DensityScattering), which codes Lenkewitz et al., Eur. Phys. J. A 49 (2013) 20:
!> the order-q^3 diagrams (a), (b) and the "static" order-q^4 corrections a1 ... a4, b1 (Eqs. (24), (25) there).
!>
!> Both are evaluated at random momenta, for all pair spins and both pair isospins (M_T = 0) and the two transverse
!> polarisations. No integration is involved.
!>
!> What is compared. The density code has every term for one assignment of the two nucleons (the photon, or for
!> diagram (b) the pion without the pi0, on nucleon 1). For S' = S it uses the part of the spin operator that is
!> symmetric under sigma_1 <-> sigma_2, for S' /= S the antisymmetric part, both with the same function of the
!> momenta: together this is twice the term as written, which stands for the second assignment between
!> antisymmetric states. The generated diagrams come in both assignments; those of the first one are summed here.
!> The formulas of the paper hold in the frame in which the pair is at rest after the reaction; that frame is used.
!>
!> Normalisation: D = c * i M with one constant c for the whole kernel, fixed by the order-q^3 part with S' = S (D the
!> kernel of the density code, i M the sum of the generated diagrams). Printed per group of terms and for the blocks
!> S' = S, (S' = 1, S = 0) and (S' = 0, S = 1): the best factor r in D = r * c * i M and the part of D that is not
!> proportional to i M.
!>
!> Result (DensityScattering as of 2026-12; log in cmp_piphoto2n.log):
!>   q^3, S' = S and (S' = 1, S = 0)      r = 1
!>   a1, b1, same blocks                  r = -1: the sign of the paper, opposite to the generated terms
!>                                        (checks/check_piphoto_static.wls)
!>   a3, a4                               r = -1 for S' = S, +1 for (S' = 1, S = 0): the antisymmetric part of these
!>                                        two has the other sign relative to the symmetric part
!>   a2                                   not proportional for S' = S: the term eps.(q' x k)(1 + kappa_v) has no spin
!>                                        operator in the paper and in the generated kernel, the density code has
!>                                        (sigma_1 + sigma_2).(eps x k)
!>   every term, (S' = 0, S = 1)          not proportional, except a1 with r = +1: singlesigmaasy of
!>                                        varsub-2n-core/varsub-spinstructures.f has the elements <0 0| |1 +-1> with
!>                                        the sign that makes the operator non-Hermitian (corrected in
!>                                        Compton.2n/spinstructures.f, not in this copy)
!>
!> Usage: cmp_piphoto2n [number of points]
program cmp_piphoto2n
  use kc_support
  use kernel_n2_o4_photon_pion0_thr
  implicit none
  real(dp), parameter :: pi_ = 3.141592653589793_dp, hc = 197.327_dp
  integer, parameter :: ngrp = 7
  character(len=22), parameter :: gname(ngrp) = [character(len=22) :: 'q^3  (a)+(b)', 'q^4  a1', 'q^4  a2', 'q^4  a3', &
    'q^4  a4', 'q^4  b1', 'q^4  all']
  real(dp) :: pv(3), uv(3), ppv(3), kv3(3), kpv(3), qv(3), qpv(3), r(6), mpi0, fac, units, mnuc, st
  real(dp) :: fA, fB, fC, fD, fE
  complex(dp) :: G(ngrp,2,0:1,-1:1,0:1,-1:1), D(ngrp,2,0:1,-1:1,0:1,-1:1), K3(3,0:1,-1:1,0:1,-1:1), c0
  complex(dp) :: num(ngrp,3), rr
  real(dp) :: den(ngrp,3), dn(ngrp,3), res
  integer :: grp(ndiag), npts, ip, t, s, sp, n, ig, id, ie, blk
  logical :: second(ndiag)
  character(len=32) :: arg
  real(dp) :: ppA(3)

  npts = 4
  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg); read (arg, *) npts
  end if
  ! constants of the density code (common-densities/constants.def)
  mpi0 = 134.97_dp; mnuc = (938.27231_dp + 939.56563_dp) / 2
  M = mpi0; F = 92.42; gA = 1.267_dp; mN = mnuc
  e = sqrt(4 * pi_ / 137.03599_dp)
  kv = real(1.79285, dp) - real(-1.91304, dp); ks = real(1.79285, dp) + real(-1.91304, dp)
  call classify()
  call random_seed(size=n)
  call random_seed(put=[(1234 + ip, ip = 1, n)])
  kv3 = [0.0_dp, 0.0_dp, mpi0]; kpv = 0
  units = (2 * pi_)**3 / hc
  write (*, '(a)') ' D = r * c * i M per group of terms; c from the q^3 part with S'' = S.'
  write (*, '(a)') ' columns: Re r, Im r, and |D - r c i M| / |D|, for the blocks S'' = S;  S'' = 1, S = 0;  S'' = 0, S = 1'
  do ip = 1, npts
    call random_number(r)
    pv = 300 * (r(1:3) - 0.5_dp); uv = 300 * (r(4:6) - 0.5_dp)
    ppv = pv - uv + kv3 / 2; qv = uv; qpv = pv - ppv - kv3 / 2
    num = 0; den = 0; dn = 0
    do t = 0, 1
      do s = 0, 1
        do sp = 0, 1
          blk = merge(1, merge(2, 3, sp == 1), s == sp)
          call ours(G(:,:,:,:,:,:))
          call theirs(D(:,:,:,:,:,:))
          do ig = 1, ngrp
            num(ig,blk) = num(ig,blk) + sum(conjg(G(ig,:,sp,-sp:sp,s,-s:s)) * D(ig,:,sp,-sp:sp,s,-s:s))
            den(ig,blk) = den(ig,blk) + sum(abs(G(ig,:,sp,-sp:sp,s,-s:s))**2)
            dn(ig,blk) = dn(ig,blk) + sum(abs(D(ig,:,sp,-sp:sp,s,-s:s))**2)
          end do
        end do
      end do
    end do
    c0 = num(1,1) / den(1,1)
    write (*, '(a, i2, a, 3f8.1, a, 3f8.1, a, 2es13.5)') ' point', ip, ': p =', pv, '  q =', uv, '   c =', c0
    do ig = 1, ngrp
      write (*, '(3x, a)', advance='no') gname(ig)
      do blk = 1, 3
        if (den(ig,blk) > 0) then
          rr = num(ig,blk) / den(ig,blk)
          res = sqrt(max(dn(ig,blk) - abs(rr)**2 * den(ig,blk), 0.0_dp) / max(dn(ig,blk), tiny(1.0_dp)))
          write (*, '(2f10.5, es10.2, 4x)', advance='no') rr / c0, res
        else
          write (*, '(a34)', advance='no') 'generated part vanishes'
        end if
      end do
      write (*, *)
    end do
  end do
contains
  !> group and assignment of every generated diagram, from its name
  subroutine classify()
    integer :: i1, i2, iv
    character(len=80) :: nm, n1, n2
    logical :: in1, in2, out1, out2
    do id = 1, ndiag
      nm = diagname(id)
      i1 = index(nm, 'N1('); i2 = index(nm, 'N2('); iv = index(nm, 'V1(')
      n1 = nm(i1:i2 - 1)
      if (iv > 0) then
        n2 = nm(i2:iv - 1)
      else
        n2 = nm(i2:)
      end if
      in1 = index(n1, 'in') > 0; in2 = index(n2, 'in') > 0; out1 = index(n1, 'out') > 0; out2 = index(n2, 'out') > 0
      second(id) = in2 .or. (iv > 0 .and. out1)
      if (index(nm, '*') == 0) then
        grp(id) = 1
      else if (iv > 0) then
        grp(id) = 6                                   ! b1
      else if ((in1 .and. out1) .or. (in2 .and. out2)) then
        ! photon and pi0 on one nucleon: a4 if the photon vertex is the leading one (with the exchanged pion), else a3
        if (index(merge(n1, n2, in1), 'out*') > 0) then
          grp(id) = 5
        else
          grp(id) = 4
        end if
        if (index(merge(n1, n2, in1), 'in,out*') > 0) grp(id) = 4      ! single vertex of L^(2) with all three legs
      else
        ! photon on one nucleon, pi0 on the other: a2 if the photon side carries the L^(2) vertex, else a1
        if (index(merge(n1, n2, in1), '*') > 0) then
          grp(id) = 3
        else
          grp(id) = 2
        end if
      end if
    end do
    write (*, '(a)') ' groups of the generated diagrams (2 = a1, 3 = a2, 4 = a3, 5 = a4, 6 = b1; s = second assignment):'
    do id = 1, ndiag
      write (*, '(3x, i2, a, l2, 2x, a)') grp(id), ' ', second(id), trim(diagname(id))
    end do
  end subroutine classify

  subroutine ours(G)
    complex(dp), intent(out) :: G(ngrp,2,0:1,-1:1,0:1,-1:1)
    complex(dp) :: C(0:15,0:15), Cg(ngrp,0:15,0:15), op(4,4,4,4), K(0:1,-1:1,0:1,-1:1), ea(3)
    complex(dp), parameter :: z3(3) = (0.0_dp, 0.0_dp)
    real(dp) :: Q(3,2), P(3,2)
    ! q = momentum received by nucleon 2; the pair is at rest after the reaction: p1' = p', p2' = -p'
    Q(:,2) = qv; Q(:,1) = kv3 - qv
    P(:,1) = ppv - Q(:,1); P(:,2) = -ppv - Q(:,2)
    G = 0
    do ie = 1, 2
      ea = 0; ea(ie) = 1
      Cg = 0
      do id = 1, ndiag
        if (second(id)) cycle
        ! the density code has the static Feynman diagrams: no Delta terms, no recoil corrections
        if (diagkind(id) /= 'tree' .and. diagkind(id) /= 'pole') cycle
        call amplitude(id, Q, P, kv3, kpv, mpi0, ea, (0.0_dp, 0.0_dp), z3, (0.0_dp, 0.0_dp), z3, z3, C)
        Cg(grp(id),:,:) = Cg(grp(id),:,:) + C
        if (grp(id) > 1) Cg(ngrp,:,:) = Cg(ngrp,:,:) + C
      end do
      do ig = 1, ngrp
        call kc_operator(2, Cg(ig,:,:), op); call kc_couple2(op, t, 0, t, 0, K)
        G(ig,ie,:,:,:,:) = K
      end do
    end do
  end subroutine ours

  subroutine theirs(D)
    complex(dp), intent(out) :: D(ngrp,2,0:1,-1:1,0:1,-1:1)
    integer :: j
    D = 0
    ! order q^3: getDiagAB, which includes the factor (2 pi)^3 / hbar c and the "Jacobian" -1
    K3 = 0; ppA = 0
    call getDiagAB(K3, pv, uv, ppA, kv3, kpv, t, t, 0, 0, 0, 0, sp, s, 3, 0)
    D(1,:,:,:,:,:) = K3(1:2,:,:,:,:)
    ! order q^4: the routines of getStaticDiags one by one, with its factors
    fac = -1 * (-1)**t * units
    st = -1 / (4 * mnuc * mpi0) * (-1)             ! factor of Calc2Bspinisospintrans, and the "Jacobian" -1
    fA = fac * (1 - 2 * gA**2) * (1 + 2 * dot_product(qv, ppv) / dot_product(qv, qv))
    fB = 2 * fac / dot_product(qv, qv)
    fC = 2 * fac / (dot_product(qv, qv) + mpi0**2)
    fD = fac * 2 * gA**2 / (dot_product(qv, qv) + mpi0**2)
    fE = fac * (-1 + 2 * gA**2) * (1 + 2 * dot_product(qv, ppv) / dot_product(qv, qv)) / (dot_product(qpv, qpv) + mpi0**2)
    do j = 2, 6
      K3 = 0
      if (s == sp) then
        select case (j)
        case (2); call StaticKernelAsym(K3, fA, sp, s, 3, 0)
        case (3); call StaticKernelBsym(K3, fB, qv, ppv, kv3, sp, s, 3, 0)
        case (4); call StaticKernelCsym(K3, fC, qv, ppv, kv3, sp, s, 3, 0)
        case (5); call StaticKernelDsym(K3, fD, qv, ppv, kv3, sp, s, 3, 0)
        case (6); call StaticKernelEsym(K3, fE, qv, qpv, sp, s, 3, 0)
        end select
      else
        select case (j)
        case (2); call StaticKernelAasym(K3, fA, sp, s, 3, 0)
        case (3); call StaticKernelBasym(K3, fB, qv, ppv, kv3, sp, s, 3, 0)
        case (4); call StaticKernelCasym(K3, fC, qv, ppv, kv3, sp, s, 3, 0)
        case (5); call StaticKernelDasym(K3, fD, qv, ppv, kv3, sp, s, 3, 0)
        case (6); call StaticKernelEasym(K3, fE, qv, qpv, sp, s, 3, 0)
        end select
      end if
      D(j,:,:,:,:,:) = st * K3(1:2,:,:,:,:)
      D(ngrp,:,:,:,:,:) = D(ngrp,:,:,:,:,:) + st * K3(1:2,:,:,:,:)
    end do
  end subroutine theirs
end program cmp_piphoto2n
