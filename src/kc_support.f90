!> Support for the generated kernels (../out/<process>/kernel_*.f90).
!>
!> A generated subroutine amplitude(idiag, ...) returns i*M of one diagram as coefficients C(ia, ib) of
!>   S_ia (x) T_ib,   S_ia = prod_i sigma_i^(alpha_i),  T_ib = prod_i tau_i^(beta_i),
!>   ia = sum_i alpha_i 4^(i-1),  ib = sum_i beta_i 4^(i-1),  alpha, beta = 0 (unit), 1, 2, 3 (x, y, z).
!> Basis of A nucleons (spin or isospin): index 1 + sum_i b_i 2^(i-1), b_i = 0 for spin up / proton
!> (as in 3n-core/tb_operator.f90 of DensityScattering, https://github.com/AlexLong152/DensityScattering).
!> Units: MeV.  Parameters below are module variables; set them before calling a kernel.
module kc_support
  implicit none
  private
  integer, parameter, public :: dp = kind(1.0d0)
  complex(dp), parameter, public :: ci = (0.0_dp, 1.0_dp)
  real(dp), parameter, public :: pi = 3.141592653589793238_dp
  ! low-energy constants and masses (MeV, MeV^-1 for c_i); defaults: PDG / Liebig et al.
  real(dp), public :: M = 139.57039_dp, F = 92.4_dp, gA = 1.27_dp, mN = 938.918_dp
  real(dp), public :: e = 0.302822120872_dp           ! sqrt(4 pi alpha_em)
  real(dp), public :: c1 = -0.81e-3_dp, c2 = 3.28e-3_dp, c3 = -4.69e-3_dp, c4 = 3.40e-3_dp
  real(dp), public :: kv = 3.706_dp, ks = -0.120_dp
  real(dp), public :: alpha = 0.0_dp, alpha2 = 0.0_dp ! pion-field parametrization (observables independent)
  ! Delta(1232): pi N Delta coupling h_A/2, gamma N Delta coupling, m_Delta - m_N (values of DensityScattering)
  real(dp), public :: gpiND = 1.425_dp, b1 = 5.0_dp, DeltaM = 293.0_dp
  ! rho(770): mass, rho pi pi coupling (from the width), rho N N vector coupling (universality: = grpp),
  ! tensor-to-vector ratio, coupling to the photon (from the width to e+ e-)
  real(dp), public :: mrho = 775.26_dp, grpp = 5.94_dp, grNN = 5.94_dp, krho = 6.0_dp, Frho = 154.0_dp
  public :: pauli, structure, kc_operator, cg2, kc_couple2, pion_state

contains

  !> 2x2 Pauli matrix k (0 = unit)
  function pauli(k) result(s)
    integer, intent(in) :: k
    complex(dp) :: s(2, 2)
    s = (0.0_dp, 0.0_dp)
    select case (k)
    case (0); s(1, 1) = 1; s(2, 2) = 1
    case (1); s(1, 2) = 1; s(2, 1) = 1
    case (2); s(1, 2) = -ci; s(2, 1) = ci
    case (3); s(1, 1) = 1; s(2, 2) = -1
    end select
  end function pauli

  !> matrix of structure index ia for A nucleons (2^A x 2^A)
  function structure(ia, A) result(m)
    integer, intent(in) :: ia, A
    complex(dp) :: m(2**A, 2**A)
    integer :: col, row, i, bc, br, al
    complex(dp) :: f, s(2, 2)
    do col = 0, 2**A - 1
      do row = 0, 2**A - 1
        f = 1
        do i = 1, A
          al = mod(ia / 4**(i - 1), 4)
          s = pauli(al)
          bc = ibits(col, i - 1, 1); br = ibits(row, i - 1, 1)
          f = f * s(br + 1, bc + 1)
        end do
        m(row + 1, col + 1) = f
      end do
    end do
  end function structure

  !> full operator op(s', s, t', t) = sum C(ia, ib) S_ia(s', s) T_ib(t', t)
  subroutine kc_operator(A, C, op)
    integer, intent(in) :: A
    complex(dp), intent(in) :: C(0:, 0:)
    complex(dp), intent(out) :: op(2**A, 2**A, 2**A, 2**A)
    complex(dp) :: S(2**A, 2**A), T(2**A, 2**A)
    integer :: ia, ib, sp, sx
    op = 0
    do ia = 0, 4**A - 1
      if (all(C(ia, :) == 0)) cycle
      S = structure(ia, A)
      do ib = 0, 4**A - 1
        if (C(ia, ib) == 0) cycle
        T = structure(ib, A)
        do sx = 1, 2**A
          do sp = 1, 2**A
            op(sp, sx, :, :) = op(sp, sx, :, :) + C(ia, ib) * S(sp, sx) * T
          end do
        end do
      end do
    end do
  end subroutine kc_operator

  !> Clebsch-Gordan <1/2 m1 1/2 m2 | s ms> for the uncoupled index b = 0 (+1/2), 1 (-1/2)
  real(dp) function cg2(b1, b2, s, ms)
    integer, intent(in) :: b1, b2, s, ms
    integer :: m1, m2
    m1 = 1 - 2 * b1; m2 = 1 - 2 * b2          ! twice the projections
    cg2 = 0
    if (m1 + m2 /= 2 * ms) return
    if (s == 1) then
      if (abs(ms) == 1) then
        cg2 = 1
      else
        cg2 = sqrt(0.5_dp)
      end if
    else if (s == 0 .and. ms == 0) then
      cg2 = sign(sqrt(0.5_dp), real(m1, dp))
    end if
  end function cg2

  !> Two nucleons: matrix elements in the coupled bases |(1/2 1/2) S MS> (x) |(1/2 1/2) T MT>,
  !> K(S', MS', S, MS) for given T', MT', T, MT (MT = +1: two protons), the layout of Kernel2B in
  !> varsub-2n-core of DensityScattering.
  subroutine kc_couple2(op, tp, mtp, t, mt, K)
    complex(dp), intent(in) :: op(4, 4, 4, 4)
    integer, intent(in) :: tp, mtp, t, mt
    complex(dp), intent(out) :: K(0:1, -1:1, 0:1, -1:1)
    integer :: s, ms, sp, msp, i1, i2, j1, j2, a1, a2, b1, b2
    complex(dp) :: tiso(4, 4), x
    ! isospin reduced to the given T', MT', T, MT: sum over uncoupled indices
    tiso = 0
    K = 0
    do sp = 0, 1
      do msp = -sp, sp
        do s = 0, 1
          do ms = -s, s
            x = 0
            do i1 = 0, 1; do i2 = 0, 1; do j1 = 0, 1; do j2 = 0, 1
              if (cg2(i1, i2, sp, msp) == 0 .or. cg2(j1, j2, s, ms) == 0) cycle
              do a1 = 0, 1; do a2 = 0, 1; do b1 = 0, 1; do b2 = 0, 1
                if (cg2(a1, a2, tp, mtp) == 0 .or. cg2(b1, b2, t, mt) == 0) cycle
                x = x + cg2(i1, i2, sp, msp) * cg2(j1, j2, s, ms) * cg2(a1, a2, tp, mtp) * cg2(b1, b2, t, mt) * &
                  op(1 + i1 + 2 * i2, 1 + j1 + 2 * j2, 1 + a1 + 2 * a2, 1 + b1 + 2 * b2)
              end do; end do; end do; end do
            end do; end do; end do; end do
            K(sp, msp, s, ms) = x
          end do
        end do
      end do
    end do
  end subroutine kc_couple2

  !> Cartesian isospin vector of a pion of charge q (-1, 0, 1) (Condon-Shortley); for an outgoing pion pass
  !> conjg(pion_state(q)) as eout.
  function pion_state(q) result(v)
    integer, intent(in) :: q
    complex(dp) :: v(3)
    select case (q)
    case (1);  v = [(-1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp), (0.0_dp, 0.0_dp)] / sqrt(2.0_dp)
    case (-1); v = [(1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp), (0.0_dp, 0.0_dp)] / sqrt(2.0_dp)
    case default; v = [(0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp), (1.0_dp, 0.0_dp)]
    end select
  end function pion_state
end module kc_support
