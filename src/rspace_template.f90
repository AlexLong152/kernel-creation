@HEADER@
!>
!> Coordinate-space form of the kernel: Fourier transform of i*M in the momentum transfers.
!>   s_i = r_i - r_2:  2N: r(:,1) = r1 - r2;  3N: r(:,1) = r1 - r2, r(:,2) = r3 - r2  (MeV^-1)
!>   F(r) = Int prod_{i /= 2} d^3Q_i/(2pi)^3 exp(i sum_i Q_i.s_i) iM(Q),  Q_2 = k - kp - sum_{i /= 2} Q_i,
!>   operator = exp(i (k - kp).r_2) F(r)   (the centre-of-mass phase exp(i q.r_2) is NOT included).
!> operator_r returns F for d_b /= 0 (all branch vectors non-zero); contact_r the coefficients of delta^3(d_b)
!> terms (none unless has_contact).  C(ia, ib): same sigma/tau layout as amplitude() of the kernel module.
!> Feynman-parameter integrals: Gauss-Legendre of order rs_nfeyn (default 12) per parameter (rs_init(n) changes it,
!> and before the first call from a parallel region).  Requires all pion masses^2 c_j = M^2 - w^2 or M^2 > 0.
module @MODNAME@
  use kc_support
  implicit none
  private
@DECLS@
  integer, parameter :: rs_maxdeg = 8, rs_maxmono = (rs_maxdeg + 1) * (rs_maxdeg + 2) * (rs_maxdeg + 3) / 6
  integer, public, protected :: rs_nfeyn = 0
  real(dp), allocatable :: rs_xg(:), rs_wg(:)
  integer :: rs_me(3, rs_maxmono)
  real(dp) :: rs_fact(0:2 * rs_maxdeg + 2)
  ! term tables (rs_init): derivative terms of monomial beta: sum_t rd_c(t) d^rd_e(:,t) G(rd_g(t)),
  ! shift terms of monomial alpha: sum_t sh_c(t) (-A)^sh_e(:,t) R(sh_b(t))
  integer, parameter :: rs_maxt = 20000
  integer :: rd_s(rs_maxmono + 1), rd_e(3, rs_maxt), rd_g(rs_maxt), sh_s(rs_maxmono + 1), sh_e(3, rs_maxt), sh_b(rs_maxt)
  real(dp) :: rd_c(rs_maxt), sh_c(rs_maxt)
  public :: operator_r, contact_r, rs_init, rs_branch, rs_contact, rs_mono

contains

  !> regular part of F (all d_b /= 0)
  subroutine operator_r(idiag, r, k, kp, w, epsin, epsout, C)
    integer, intent(in) :: idiag
    real(dp), intent(in) :: r(3, nnucl - 1), k(3), kp(3), w
    complex(dp), intent(in) :: epsin(3), epsout(3)
    complex(dp), intent(out) :: C(0:nsp, 0:nsp)
    call rs_dispatch(idiag, 0, r, k, kp, w, epsin, epsout, C)
  end subroutine operator_r

  !> contact terms: mask = sum over branches b of 2^(b-1); the result is the coefficient of prod_{b in mask}
  !> delta^3(d_b) (d_b = r_end_nucleon(b) - r_mid_nucleon), the other branches evaluated at their d_b from r.
  !> r must satisfy d_b = 0 for the branches in mask.  Zero unless has_contact(b, idiag) for all b in mask.
  subroutine contact_r(idiag, mask, r, k, kp, w, epsin, epsout, C)
    integer, intent(in) :: idiag, mask
    real(dp), intent(in) :: r(3, nnucl - 1), k(3), kp(3), w
    complex(dp), intent(in) :: epsin(3), epsout(3)
    complex(dp), intent(out) :: C(0:nsp, 0:nsp)
    integer :: b
    C = 0
    if (mask <= 0) return
    do b = 1, nnucl - 1
      if (btest(mask, b - 1) .and. .not. has_contact(b, idiag)) return
    end do
    call rs_dispatch(idiag, mask, r, k, kp, w, epsin, epsout, C)
  end subroutine contact_r

  subroutine rs_dispatch(idiag, mode, r, k, kp, w, epsin, epsout, C)
    integer, intent(in) :: idiag, mode
    real(dp), intent(in) :: r(3, nnucl - 1), k(3), kp(3), w
    complex(dp), intent(in) :: epsin(3), epsout(3)
    complex(dp), intent(out) :: C(0:nsp, 0:nsp)
    if (rs_nfeyn == 0) call rs_init(12)
    C = (0.0_dp, 0.0_dp)
    select case (idiag)
@DISPATCH@
    end select
  end subroutine rs_dispatch

  !> Gauss-Legendre order nq for the Feynman parameters; tables of monomials
  subroutine rs_init(nq)
    integer, intent(in) :: nq
    integer :: s, e1, e2, i
    if (allocated(rs_xg)) deallocate(rs_xg, rs_wg)
    allocate(rs_xg(nq), rs_wg(nq))
    call rs_gauleg(nq, rs_xg, rs_wg)
    do s = 0, rs_maxdeg
      do e1 = s, 0, -1
        do e2 = s - e1, 0, -1
          i = rs_mono(e1, e2, s - e1 - e2)
          rs_me(:, i) = [e1, e2, s - e1 - e2]
        end do
      end do
    end do
    rs_fact(0) = 1
    do i = 1, ubound(rs_fact, 1)
      rs_fact(i) = rs_fact(i - 1) * i
    end do
    call rs_tables()
    rs_nfeyn = nq
  end subroutine rs_init

  !> index of the monomial l1^e1 l2^e2 l3^e3 (by degree, then e1 and e2 descending)
  pure integer function rs_mono(e1, e2, e3)
    integer, intent(in) :: e1, e2, e3
    integer :: s
    s = e1 + e2 + e3
    rs_mono = s * (s + 1) * (s + 2) / 6 + (s - e1) * (s - e1 + 1) / 2 + (s - e1 - e2) + 1
  end function rs_mono

  !> Gauss-Legendre nodes and weights on [0, 1]
  subroutine rs_gauleg(n, x, wt)
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), wt(n)
    integer :: i, j
    real(dp) :: z, z1, p1, p2, p3, pp
    do i = 1, (n + 1) / 2
      z = cos(pi * (i - 0.25_dp) / (n + 0.5_dp))
      do
        p1 = 1; p2 = 0
        do j = 1, n
          p3 = p2; p2 = p1
          p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
        end do
        pp = n * (z * p1 - p2) / (z * z - 1)
        z1 = z; z = z1 - p1 / pp
        if (abs(z - z1) < 1.0e-15_dp) exit
      end do
      x(i) = 0.5_dp * (1 - z); x(n + 1 - i) = 0.5_dp * (1 + z)
      wt(i) = 1 / ((1 - z * z) * pp * pp); wt(n + 1 - i) = wt(i)
    end do
  end subroutine rs_gauleg

  !> G(j) = (1/r d/dr)^j f_n(r), j = 0..jmax, with f_n(r) = Int d^3l/(2pi)^3 exp(i l.r) / (l^2 + lam^2)^n
  !>   = (r/lam)^nu K_nu(lam r) / ((2pi)^(3/2) 2^(n-1) (n-1)!), nu = n - 3/2;  (1/r d/dr) maps nu -> nu - 1 with a sign.
  !> (r/lam)^nu K_nu(z) = sqrt(pi/2) exp(-z) lam^(-2 nu) P(z),  z = lam r, nu = +-(m + 1/2):
  !>   P = sum_j c_mj z^(m-j)  (nu > 0),  P = sum_j c_mj z^(-m-1-j)  (nu < 0),  c_mj = (m+j)!/(j! (m-j)! 2^j)
  subroutine rs_radial(n, lam, r, jmax, G)
    integer, intent(in) :: n, jmax
    real(dp), intent(in) :: lam, r
    real(dp), intent(out) :: G(0:jmax)
    integer :: j, nu2, m, i
    real(dp) :: z, ez, pz, norm
    z = lam * r
    ez = sqrt(0.5_dp * pi) * exp(-z)
    norm = 1 / ((2 * pi)**1.5_dp * 2**(n - 1) * rs_fact(n - 1))
    do j = 0, jmax
      nu2 = 2 * n - 3 - 2 * j                 ! 2 nu
      m = (abs(nu2) - 1) / 2
      pz = 0
      if (nu2 > 0) then
        do i = 0, m
          pz = pz + rs_fact(m + i) / (rs_fact(i) * rs_fact(m - i) * 2**i) * z**(m - i)
        end do
      else
        do i = m, 0, -1                     ! Horner in 1/z
          pz = pz / z + rs_fact(m + i) / (rs_fact(i) * rs_fact(m - i) * 2**i)
        end do
        pz = pz / z**(m + 1)
      end if
      G(j) = (-1)**j * norm * ez * lam**(-nu2) * pz
    end do
  end subroutine rs_radial

  !> tables of the derivative and shift terms (see rs_branch)
  subroutine rs_tables()
    integer :: ib, jj, j1, j2, j3, t, e(3), ja(3), i
    real(dp) :: f
    t = 0
    do ib = 1, rs_maxmono
      rd_s(ib) = t + 1
      e = rs_me(:, ib)
      do j1 = 0, e(1) / 2
        do j2 = 0, e(2) / 2
          do j3 = 0, e(3) / 2
            ja = [j1, j2, j3]
            f = 1
            do i = 1, 3
              f = f * rs_fact(e(i)) / (rs_fact(ja(i)) * rs_fact(e(i) - 2 * ja(i)) * 2**ja(i))
            end do
            t = t + 1
            rd_c(t) = f; rd_e(:, t) = e - 2 * ja; rd_g(t) = sum(e) - sum(ja)
          end do
        end do
      end do
    end do
    rd_s(rs_maxmono + 1) = t + 1
    t = 0
    do jj = 1, rs_maxmono
      sh_s(jj) = t + 1
      e = rs_me(:, jj)
      do j1 = 0, e(1)
        do j2 = 0, e(2)
          do j3 = 0, e(3)
            ja = [j1, j2, j3]
            f = 1
            do i = 1, 3
              f = f * rs_fact(e(i)) / (rs_fact(ja(i)) * rs_fact(e(i) - ja(i)))
            end do
            t = t + 1
            sh_c(t) = f; sh_e(:, t) = e - ja; sh_b(t) = rs_mono(j1, j2, j3)
          end do
        end do
      end do
    end do
    sh_s(rs_maxmono + 1) = t + 1
  end subroutine rs_tables

  !> T(i) = Int d^3l/(2pi)^3 exp(i l.d) l^mono(i) / prod_{j=1..n} ((l + a_j)^2 + c_j), all monomials of degree
  !> <= maxdeg (regular part for d /= 0).  Feynman parameters (simplex, stick-breaking map, Gauss-Legendre):
  !>   1/prod D_j = (n-1)! Int dx  1/((l + A)^2 + lam^2)^n,  A = sum x_j a_j,  lam^2 = sum x_j (c_j + a_j^2) - A^2;
  !>   l = l' - A:  T(alpha) = (n-1)! Int dx exp(-i A.d) sum_beta binom(alpha, beta) (-A)^(alpha - beta) R(beta),
  !>   R(beta) = (-i grad)^beta f_n(|d|; lam) = (-i)^|beta| sum_j prod_i beta_i!/(j_i! (beta_i-2j_i)! 2^j_i)
  !>             d_i^(beta_i-2j_i) G(|beta|-|j|),   G(j) = (1/r d/dr)^j f_n.
  subroutine rs_branch(n, a, c, d, maxdeg, T)
    integer, intent(in) :: n, maxdeg
    real(dp), intent(in) :: a(3, *), c(*), d(3)
    complex(dp), intent(out) :: T(:)
    integer :: nq, npt, ipt, i, j, idx, ib, nm, it
    real(dp) :: x(n), wt, u, rest, av(3), lam2, lam, r, G(0:maxdeg), dpow(3, 0:maxdeg), apow(3, 0:maxdeg), dv, a2(n)
    complex(dp) :: rsR(rs_maxmono), ph, s
    complex(dp), parameter :: mi(0:3) = [(1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp), (-1.0_dp, 0.0_dp), (0.0_dp, 1.0_dp)]
    nm = rs_nmono_f(maxdeg)
    T(1:nm) = 0
    nq = rs_nfeyn
    npt = nq**(n - 1)
    r = sqrt(sum(d**2))
    do i = 1, 3
      dpow(i, 0) = 1
      do j = 1, maxdeg
        dpow(i, j) = dpow(i, j - 1) * d(i)
      end do
    end do
    do j = 1, n
      a2(j) = c(j) + sum(a(:, j)**2)
    end do
    do ipt = 0, npt - 1
      ! Feynman parameters x(1..n) on the simplex, weight including (n-1)!
      wt = rs_fact(n - 1); rest = 1; idx = ipt
      do j = 1, n - 1
        i = mod(idx, nq) + 1; idx = idx / nq
        u = rs_xg(i)
        x(j) = rest * u
        wt = wt * rs_wg(i) * rest              ! Jacobian of the stick-breaking map
        rest = rest * (1 - u)
      end do
      x(n) = rest
      av = 0; lam2 = 0
      do j = 1, n
        av = av + x(j) * a(:, j)
        lam2 = lam2 + x(j) * a2(j)
      end do
      lam2 = lam2 - sum(av**2)
      if (lam2 <= 0) error stop 'rs_branch: non-positive mass^2 (w >= M?)'
      lam = sqrt(lam2)
      call rs_radial(n, lam, r, maxdeg, G)
      ph = wt * exp(cmplx(0.0_dp, -dot_product(av, d), dp))
      if (maxdeg == 0) then
        T(1) = T(1) + ph * G(0)
        cycle
      end if
      do ib = 1, nm
        dv = 0
        do it = rd_s(ib), rd_s(ib + 1) - 1
          dv = dv + rd_c(it) * dpow(1, rd_e(1, it)) * dpow(2, rd_e(2, it)) * dpow(3, rd_e(3, it)) * G(rd_g(it))
        end do
        rsR(ib) = mi(mod(sum(rs_me(:, ib)), 4)) * dv
      end do
      do i = 1, 3
        apow(i, 0) = 1
        do j = 1, maxdeg
          apow(i, j) = -apow(i, j - 1) * av(i)
        end do
      end do
      do ib = 1, nm
        s = 0
        do it = sh_s(ib), sh_s(ib + 1) - 1
          s = s + sh_c(it) * apow(1, sh_e(1, it)) * apow(2, sh_e(2, it)) * apow(3, sh_e(3, it)) * rsR(sh_b(it))
        end do
        T(ib) = T(ib) + ph * s
      end do
    end do
  end subroutine rs_branch

  pure integer function rs_nmono_f(m)
    integer, intent(in) :: m
    rs_nmono_f = (m + 1) * (m + 2) * (m + 3) / 6
  end function rs_nmono_f

  !> coefficient of delta^3(d) in the transform of l^alpha / prod_{j=1..n} D_j: <lhat^alpha> for |alpha| = 2n
  subroutine rs_contact(n, maxdeg, T)
    integer, intent(in) :: n, maxdeg
    complex(dp), intent(out) :: T(:)
    integer :: i, e(3)
    if (rs_nfeyn == 0) call rs_init(12)
    T(1:rs_nmono_f(maxdeg)) = 0
    do i = 1, rs_nmono_f(maxdeg)
      e = rs_me(:, i)
      if (sum(e) /= 2 * n .or. any(mod(e, 2) /= 0)) cycle
      T(i) = dfact(e(1) - 1) * dfact(e(2) - 1) * dfact(e(3) - 1) / dfact(sum(e) + 1)
    end do
  contains
    pure real(dp) function dfact(m)
      integer, intent(in) :: m
      integer :: j
      dfact = 1
      do j = m, 2, -2
        dfact = dfact * j
      end do
    end function dfact
  end subroutine rs_contact

@DIAGRAMS@
end module @MODNAME@
