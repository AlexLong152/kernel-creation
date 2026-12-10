!> Two-nucleon Compton kernel of kernel-creation, with its pole terms (the default), against the kernel of the density
!> code: CalcCompton2B of DensityScattering/Compton.2n (https://github.com/AlexLong152/DensityScattering).
!>
!> Both are evaluated at random momenta for all pair spins S, S' and isospins T, T' with M_T = 0 and the four linear
!> photon polarisations. Compared are
!>   order 3            (diagrams without a vertex of L_piN^(2))   with  Odelta2,
!>   order 3 + 4        (all diagrams)                             with  Odelta4, for T' = T and for T' /= T.
!> Relation: i M = i e^2 K, where K is the kernel of the density code (it leaves out e^2). Its matrix elements
!> between S' /= S have the opposite sign (KERNEL.md there, spinstructures.f).
!>
!> T' = T is the operator tau1.tau2 - tau1_z tau2_z and decides the exit status. T' /= T is (tau1 x tau2)_z, which
!> occurs at order 4 only: the pole terms with the isoscalar charge and magnetic moment, and the 1/m correction of
!> the pi-gamma-NN vertex. There the two codes differ (kernel revision 2026-12 of the density code); the column is
!> printed for information. checks/check_compton_poles.wls has the formula that the generated pole terms satisfy.
!>
!> Usage: cmp_compton2n [number of points]      exit status 1 if a block with T' = T differs by more than 1e-9
program cmp_compton2n
  use kc_support
  use kernel_n2_o4_photon_photon
  implicit none
  integer, parameter :: odelta2 = 3, odelta4 = 6          ! common-densities/calctype.def
  real(dp), parameter :: tol = 1.0e-9_dp
  real(dp) :: pv(3), ppv(3), kin(3), kout(3), th, w, Anucl, r(9), ea(3), eb(3), Pp(3)
  complex(dp) :: Kall(0:1,-1:1,0:1,-1:1), Klo(0:1,-1:1,0:1,-1:1)
  complex(dp) :: D2(0:1,-1:1,0:1,-1:1,4), D4(0:1,-1:1,0:1,-1:1,4), dum(0:1,-1:1,0:1,-1:1,4)
  complex(dp) :: fac
  real(dp) :: dev(3), big(3), worst(3), d
  integer :: npts, ip, t, tp, s, sp, ipol, n
  character(len=32) :: arg
  logical :: fail

  npts = 5
  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg); read (arg, *) npts
  end if
  ! constants of the density code (common-densities/constants.def; fpi and the kappas are single-precision there)
  M = 139.5675_dp; F = 92.42; gA = 1.267_dp; mN = (938.27231_dp + 939.56563_dp) / 2
  e = sqrt(4 * 3.141592653589793_dp / 137.03599_dp)
  kv = real(1.79285, dp) - real(-1.91304, dp); ks = real(1.79285, dp) + real(-1.91304, dp)
  call random_seed(size=n)
  call random_seed(put=[(4711 + ip, ip = 1, n)])
  worst = 0; fail = .false.
  write (*, '(a)') ' largest |i M - i e^2 K| / largest |i M| of the block, over S, S'', M_S, M_S'' and polarisations'
  write (*, '(a)') '   omega   theta    A    T  T''    order 3 : Odelta2    order 3+4 : Odelta4    order 3+4 : Odelta4 (T''/=T)'
  do ip = 1, npts
    call random_number(r)
    pv = 300 * (r(1:3) - 0.5_dp); ppv = 300 * (r(4:6) - 0.5_dp)
    th = 3.141592653589793_dp * r(7); w = 40 + 140 * r(8); Anucl = real(2 + mod(ip, 5), dp)
    kin = [0.0_dp, 0.0_dp, w]; kout = w * [sin(th), 0.0_dp, cos(th)]
    do t = 0, 1
      do tp = 0, 1
        dev = 0; big = 0
        do s = 0, 1
          do sp = 0, 1
            ! Calc2Bspinisospintrans passes l12 = l12p = 0; CalcCompton2B uses them only in an unused variable
            call CalcCompton2B(D2(:,:,:,:,1), D2(:,:,:,:,2), D2(:,:,:,:,3), D2(:,:,:,:,4), dum(:,:,:,:,1), dum(:,:,:,:,2), &
              dum(:,:,:,:,3), dum(:,:,:,:,4), t, 0, tp, 0, 0, s, 0, sp, th, w, pv(1), pv(2), pv(3), ppv(1), ppv(2), ppv(3), &
              Anucl, odelta2, 0)
            call CalcCompton2B(D4(:,:,:,:,1), D4(:,:,:,:,2), D4(:,:,:,:,3), D4(:,:,:,:,4), dum(:,:,:,:,1), dum(:,:,:,:,2), &
              dum(:,:,:,:,3), dum(:,:,:,:,4), t, 0, tp, 0, 0, s, 0, sp, th, w, pv(1), pv(2), pv(3), ppv(1), ppv(2), ppv(3), &
              Anucl, odelta4, 0)
            fac = ci * e**2 * merge(1, -1, s == sp)
            do ipol = 1, 4      ! xx, xy, yx, yy: incoming -> outgoing
              ea = merge([1.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp, 0.0_dp], ipol <= 2)
              eb = merge([cos(th), 0.0_dp, -sin(th)], [0.0_dp, 1.0_dp, 0.0_dp], mod(ipol, 2) == 1)
              call ours(Klo, Kall)
              dev(1) = max(dev(1), maxval(abs(Klo(sp,-sp:sp,s,-s:s) - fac * D2(sp,-sp:sp,s,-s:s,ipol))))
              big(1) = max(big(1), maxval(abs(Klo(sp,-sp:sp,s,-s:s))))
              if (t == tp) then
                dev(2) = max(dev(2), maxval(abs(Kall(sp,-sp:sp,s,-s:s) - fac * D4(sp,-sp:sp,s,-s:s,ipol))))
                big(2) = max(big(2), maxval(abs(Kall(sp,-sp:sp,s,-s:s))))
              else
                dev(3) = max(dev(3), maxval(abs(Kall(sp,-sp:sp,s,-s:s) - fac * D4(sp,-sp:sp,s,-s:s,ipol))))
                big(3) = max(big(3), maxval(abs(Kall(sp,-sp:sp,s,-s:s))), maxval(abs(D4(sp,-sp:sp,s,-s:s,ipol))) * e**2)
              end if
            end do
          end do
        end do
        write (*, '(f8.1, f8.3, f5.0, 2i4, 3(a, es10.3, a, es9.2, a))') w, th, Anucl, t, tp, &
          ('   ', merge(dev(n) / max(big(n), tiny(1.0_dp)), 0.0_dp, big(n) > 0), ' (', big(n), ')', n = 1, 3)
        do n = 1, 3
          if (big(n) > 0) then
            d = dev(n) / big(n); worst(n) = max(worst(n), d)
          end if
        end do
      end do
    end do
  end do
  write (*, '(a, 2es10.3)') ' largest deviation for T'' = T (order 3, order 3+4):', worst(1:2)
  write (*, '(a, es10.3, a)') ' largest deviation for T'' /= T (order 4):         ', worst(3), '   (not part of the test)'
  if (any(worst(1:2) > tol)) then
    write (*, '(a)') ' FAILED'
    stop 1
  end if
  write (*, '(a)') ' passed'
contains
  !> kernel-creation: sums of diagrams as K(S', M_S', S, M_S) for the current t, tp, polarisations and momenta
  subroutine ours(Klo, Kall)
    complex(dp), intent(out) :: Klo(0:1,-1:1,0:1,-1:1), Kall(0:1,-1:1,0:1,-1:1)
    complex(dp) :: C(0:15,0:15), Clo(0:15,0:15), Call(0:15,0:15), op(4,4,4,4)
    complex(dp), parameter :: z3(3) = (0.0_dp, 0.0_dp)
    real(dp) :: Q(3,2), P(3,2)
    integer :: id
    ! relative momenta pv (in), ppv (out); pair momentum of the density code: (P + P')/2 = -(k + k')/A
    Pp = -(kin + kout) / Anucl - (kin - kout) / 2
    P(:,1) = pv + Pp / 2; P(:,2) = -pv + Pp / 2
    Q(:,1) = ppv - pv + (kin - kout) / 2; Q(:,2) = pv - ppv + (kin - kout) / 2
    Clo = 0; Call = 0
    do id = 1, ndiag
      ! the density code has the static Feynman diagrams: no Delta terms, no recoil corrections
      if (diagkind(id) /= 'tree' .and. diagkind(id) /= 'pole') cycle
      call amplitude(id, Q, P, kin, kout, w, cmplx(ea, 0, dp), (0.0_dp, 0.0_dp), cmplx(eb, 0, dp), (0.0_dp, 0.0_dp), z3, z3, C)
      Call = Call + C
      if (index(diagname(id), '*') == 0) Clo = Clo + C
    end do
    call kc_operator(2, Clo, op); call kc_couple2(op, tp, 0, t, 0, Klo)
    call kc_operator(2, Call, op); call kc_couple2(op, tp, 0, t, 0, Kall)
  end subroutine ours
end program cmp_compton2n
