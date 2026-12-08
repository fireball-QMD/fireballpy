! This module calculates the Ewald potential, field and field gradient of periodic point charges at any point.
module M_ewald_pbc
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: pi, bc_near
  implicit none
  real(dp), parameter :: ewk_xcut = 5.8_dp        ! erfc(xcut) ~ 1e-16
  integer, parameter :: ewk_omax = 12             ! maximum B-spline order
  real(dp) :: ewk_rcut0 = 8.0_dp                  ! real-space cutoff (Angstrom)
  real(dp) :: ewk_hgrid = 0.2_dp                  ! grid spacing (Angstrom)
  integer :: ewk_order = 8                        ! B-spline order (grid charges)
  integer :: ewk_otab = 6                         ! B-spline order (kernel table)
  real(dp) :: ewk_kappa
  real(dp) :: ewk_volcel
  real(dp) :: ewk_rcut
  real(dp) :: ewk_background
  real(dp), dimension (3, 3) :: ewk_avec
  real(dp), dimension (3, 3) :: ewk_bvec
  integer :: ewk_nl
  real(dp), dimension (:, :), allocatable :: ewk_lvec
  integer, dimension (3) :: ewk_kg
  real(dp), dimension (:, :, :), allocatable :: ewk_theta
  real(dp), dimension (:, :, :), allocatable :: ewk_ftab
  complex(dp), dimension (:, :), allocatable :: ewk_e1, ewk_e2, ewk_e3
  integer, dimension (:), allocatable :: ewk_s0
  integer, dimension (:), allocatable :: ewk_sa
  real(dp), dimension (:, :), allocatable :: ewk_sr
  integer, dimension (:), allocatable :: ewk_b0
  integer, dimension (:), allocatable :: ewk_ba
  real(dp), dimension (:, :), allocatable :: ewk_bk

contains

  ! Set kappa, the lattice vectors, the grid, the reciprocal-space kernel and the real-space sources
  subroutine ewald_pbc_init (a1, a2, a3, nsites, rsite, rext)
    real(dp), dimension (3), intent(in) :: a1, a2, a3
    integer, intent(in) :: nsites
    real(dp), dimension (3, nsites), intent(in) :: rsite
    real(dp), intent(in) :: rext
    integer :: ig1, ig2, ig3, ig1mx, ig2mx, ig3mx, ipass, n, i, k
    real(dp) :: gsq, lmax, halfdiag, c
    real(dp), dimension (3) :: cvec, g, vecl
    real(dp), dimension (0:ewk_omax-1) :: m0, m1, m2
    complex(dp), dimension (:), allocatable :: b1, b2, b3, t1, t2, t3
    complex(dp), dimension (:, :, :), allocatable :: x
    ewk_avec(:,1) = a1
    ewk_avec(:,2) = a2
    ewk_avec(:,3) = a3
    call cross (a2, a3, cvec)
    ewk_volcel = a1(1)*cvec(1) + a1(2)*cvec(2) + a1(3)*cvec(3)
    ewk_bvec(:,1) = cvec(:)/ewk_volcel
    call cross (a3, a1, cvec)
    ewk_bvec(:,2) = cvec(:)/ewk_volcel
    call cross (a1, a2, cvec)
    ewk_bvec(:,3) = cvec(:)/ewk_volcel
    ewk_volcel = abs(ewk_volcel)
    ewk_rcut = ewk_rcut0
    ewk_kappa = ewk_xcut/ewk_rcut
    ewk_background = -pi/(ewk_volcel*ewk_kappa**2)

    ! Real space
    halfdiag = 0.5_dp*(norm2(a1) + norm2(a2) + norm2(a3))
    lmax = ewk_rcut + rext + halfdiag
    ig1mx = int(lmax*norm2(ewk_bvec(:,1))) + 1
    ig2mx = int(lmax*norm2(ewk_bvec(:,2))) + 1
    ig3mx = int(lmax*norm2(ewk_bvec(:,3))) + 1
    do ipass = 1, 2
      n = 0
      do ig1 = -ig1mx, ig1mx
        do ig2 = -ig2mx, ig2mx
          do ig3 = -ig3mx, ig3mx
            vecl(:) = ig1*a1(:) + ig2*a2(:) + ig3*a3(:)
            if (vecl(1)**2 + vecl(2)**2 + vecl(3)**2 .gt. lmax**2) cycle
            n = n + 1
            if (ipass .eq. 2) ewk_lvec(:,n) = vecl(:)
          end do
        end do
      end do
      if (ipass .eq. 1) then
        ewk_nl = n
        if (allocated(ewk_lvec)) deallocate(ewk_lvec)
        allocate (ewk_lvec(3,ewk_nl))
      end if
    end do
    call ewald_pbc_sources (nsites, rsite, ewk_rcut + rext)

    ! Grid
    do i = 1, 3
      ewk_kg(i) = max(2*max(ewk_order, ewk_otab), ceiling(norm2(ewk_avec(:,i))/ewk_hgrid))
      ewk_kg(i) = ewk_kg(i) + mod(ewk_kg(i), 2)
    end do
    call ewk_dft_matrix (ewk_kg(1), ewk_e1)
    call ewk_dft_matrix (ewk_kg(2), ewk_e2)
    call ewk_dft_matrix (ewk_kg(3), ewk_e3)
    allocate (b1(0:ewk_kg(1)-1), b2(0:ewk_kg(2)-1), b3(0:ewk_kg(3)-1))
    allocate (t1(0:ewk_kg(1)-1), t2(0:ewk_kg(2)-1), t3(0:ewk_kg(3)-1))
    call ewk_bspline (ewk_order, 0.0_dp, k, m0, m1, m2)
    call ewk_bmod (ewk_order, ewk_kg(1), m0, b1)
    call ewk_bmod (ewk_order, ewk_kg(2), m0, b2)
    call ewk_bmod (ewk_order, ewk_kg(3), m0, b3)
    call ewk_bspline (ewk_otab, 0.0_dp, k, m0, m1, m2)
    call ewk_bmod (ewk_otab, ewk_kg(1), m0, t1)
    call ewk_bmod (ewk_otab, ewk_kg(2), m0, t2)
    call ewk_bmod (ewk_otab, ewk_kg(3), m0, t3)

    ! Reciprocal space
    if (allocated(ewk_theta)) deallocate(ewk_theta)
    if (allocated(ewk_ftab)) deallocate(ewk_ftab)
    allocate (ewk_theta(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
    allocate (ewk_ftab(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
    allocate (x(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
    do ig3 = 0, ewk_kg(3) - 1
      do ig2 = 0, ewk_kg(2) - 1
        do ig1 = 0, ewk_kg(1) - 1
          g(:) = 2.0_dp*pi*(ewk_mvalue(ig1,ewk_kg(1))*ewk_bvec(:,1) + ewk_mvalue(ig2,ewk_kg(2))*ewk_bvec(:,2) &
            &  + ewk_mvalue(ig3,ewk_kg(3))*ewk_bvec(:,3))
          gsq = g(1)**2 + g(2)**2 + g(3)**2
          c = 0.0_dp
          if (gsq .gt. 1.0e-12_dp .and. 2*ig1 .ne. ewk_kg(1) .and. 2*ig2 .ne. ewk_kg(2) .and. 2*ig3 .ne. ewk_kg(3)) &
            & c = 4.0_dp*pi*exp(-gsq/(4.0_dp*ewk_kappa**2))/(gsq*ewk_volcel)
          ewk_theta(ig1,ig2,ig3) = c*abs(b1(ig1)*b2(ig2)*b3(ig3))**2
          x(ig1,ig2,ig3) = c*t1(ig1)*t2(ig2)*t3(ig3)
        end do
      end do
    end do
    call ewk_dft (x, .false.)
    ewk_ftab = real(x, dp)
    deallocate (x, b1, b2, b3, t1, t2, t3)
  end subroutine ewald_pbc_init

  ! Sources (site and lattice image) within rmax of each site
  subroutine ewald_pbc_sources (nsites, rsite, rmax)
    integer, intent(in) :: nsites
    real(dp), dimension (3, nsites), intent(in) :: rsite
    real(dp), intent(in) :: rmax
    integer :: i, ia, il, ipass, n
    real(dp), dimension (3) :: d0, d
    if (allocated(ewk_s0)) deallocate(ewk_s0)
    allocate (ewk_s0(nsites+1))
    do ipass = 1, 2
      n = 0
      do i = 1, nsites
        ewk_s0(i) = n + 1
        do ia = 1, nsites
          d0(:) = rsite(:,i) - rsite(:,ia)
          d0(:) = d0(:) - ewk_avec(:,1)*nint(dot_product(ewk_bvec(:,1), d0)) &
                        - ewk_avec(:,2)*nint(dot_product(ewk_bvec(:,2), d0)) &
                        - ewk_avec(:,3)*nint(dot_product(ewk_bvec(:,3), d0))
          do il = 1, ewk_nl
            d(:) = d0(:) - ewk_lvec(:,il)
            if (d(1)**2 + d(2)**2 + d(3)**2 .gt. rmax**2) cycle
            n = n + 1
            if (ipass .eq. 2) then
              ewk_sa(n) = ia
              ewk_sr(:,n) = rsite(:,i) - d(:)
            end if
          end do
        end do
      end do
      ewk_s0(nsites+1) = n + 1
      if (ipass .eq. 1) then
        if (allocated(ewk_sa)) deallocate(ewk_sa)
        if (allocated(ewk_sr)) deallocate(ewk_sr)
        allocate (ewk_sa(n), ewk_sr(3,n))
      end if
    end do
  end subroutine ewald_pbc_sources

  ! Real-space kernel and its first two derivatives
  subroutine ewald_pbc_kernel (d, iexcl, psi, grad, hess)
    real(dp), dimension (3), intent(in) :: d
    logical, intent(in) :: iexcl
    real(dp), intent(out) :: psi
    real(dp), dimension (3), intent(out) :: grad
    real(dp), dimension (3, 3), intent(out) :: hess
    integer :: ix
    real(dp) :: x, kx, y, c, gx, e, fpx, fpp, chh
    x = sqrt(d(1)**2 + d(2)**2 + d(3)**2)
    kx = ewk_kappa*x
    c = 2.0_dp*ewk_kappa/sqrt(pi)
    if (iexcl .and. kx .lt. 0.05_dp) then
      y = kx*kx
      psi = -c*(1.0_dp - y/3.0_dp + y*y/10.0_dp - y*y*y/42.0_dp)
      fpx = -2.0_dp*c*ewk_kappa**2*(-1.0_dp/3.0_dp + y/5.0_dp - y*y/14.0_dp)
      chh = -4.0_dp*c*ewk_kappa**4*(1.0_dp/5.0_dp - y/7.0_dp)
    else
      gx = c*exp(-kx*kx)
      if (iexcl) then
        e = erf(kx)
        psi = -e/x
        fpx = (e/(x*x) - gx/x)/x
        fpp = -2.0_dp*e/x**3 + 2.0_dp*gx/(x*x) + 2.0_dp*ewk_kappa**2*gx
      else
        e = erfc(kx)
        psi = e/x
        fpx = (-e/(x*x) - gx/x)/x
        fpp = 2.0_dp*e/x**3 + 2.0_dp*gx/(x*x) + 2.0_dp*ewk_kappa**2*gx
      end if
      chh = (fpp - fpx)/(x*x)
    end if
    grad(:) = fpx*d(:)
    do ix = 1, 3
      hess(:,ix) = chh*d(:)*d(ix)
      hess(ix,ix) = hess(ix,ix) + fpx
    end do
  end subroutine ewald_pbc_kernel

  ! Value, gradient and hessian at r of a grid function interpolated with B-splines
  subroutine ewald_pbc_gather (grid, p, r, nder, v, grad, hess)
    real(dp), dimension (0:, 0:, 0:), intent(in) :: grid
    integer, intent(in) :: p
    real(dp), dimension (3), intent(in) :: r
    integer, intent(in) :: nder
    real(dp), intent(out) :: v
    real(dp), dimension (3), intent(out) :: grad
    real(dp), dimension (3, 3), intent(out) :: hess
    integer :: j1, j2, j3, d1, d2, d3
    integer, dimension (0:ewk_omax-1, 3) :: ix
    real(dp), dimension (0:ewk_omax-1, 0:2, 3) :: w
    real(dp), dimension (0:2, 0:ewk_omax-1, 0:ewk_omax-1) :: s3
    real(dp), dimension (0:2, 0:2, 0:ewk_omax-1) :: s2
    real(dp), dimension (0:2, 0:2, 0:2) :: s1
    real(dp), dimension (3) :: du
    real(dp), dimension (3, 3) :: d2u
    call ewk_weights (p, r, ix, w)
    s3 = 0.0_dp
    do j2 = 0, p - 1
      do j1 = 0, p - 1
        do j3 = 0, p - 1
          do d3 = 0, nder
            s3(d3,j1,j2) = s3(d3,j1,j2) + grid(ix(j1,1),ix(j2,2),ix(j3,3))*w(j3,d3,3)
          end do
        end do
      end do
    end do
    s2 = 0.0_dp
    do j1 = 0, p - 1
      do j2 = 0, p - 1
        do d2 = 0, nder
          do d3 = 0, nder - d2
            s2(d3,d2,j1) = s2(d3,d2,j1) + s3(d3,j1,j2)*w(j2,d2,2)
          end do
        end do
      end do
    end do
    s1 = 0.0_dp
    do j1 = 0, p - 1
      do d1 = 0, nder
        do d2 = 0, nder - d1
          do d3 = 0, nder - d1 - d2
            s1(d1,d2,d3) = s1(d1,d2,d3) + s2(d3,d2,j1)*w(j1,d1,1)
          end do
        end do
      end do
    end do
    v = s1(0,0,0)
    du = (/s1(1,0,0), s1(0,1,0), s1(0,0,1)/)
    grad = matmul(ewk_bvec, du)
    hess = 0.0_dp
    if (nder .ge. 2) then
      d2u(1,:) = (/s1(2,0,0), s1(1,1,0), s1(1,0,1)/)
      d2u(2,:) = (/s1(1,1,0), s1(0,2,0), s1(0,1,1)/)
      d2u(3,:) = (/s1(1,0,1), s1(0,1,1), s1(0,0,2)/)
      hess = matmul(ewk_bvec, matmul(d2u, transpose(ewk_bvec)))
    end if
  end subroutine ewald_pbc_gather

  ! Add a point charge q and dipole p at r to a grid
  subroutine ewald_pbc_spread (grid, r, q, p)
    real(dp), dimension (0:, 0:, 0:), intent(inout) :: grid
    real(dp), dimension (3), intent(in) :: r
    real(dp), intent(in) :: q
    real(dp), dimension (3), intent(in) :: p
    integer :: j1, j2, j3
    integer, dimension (0:ewk_omax-1, 3) :: ix
    real(dp), dimension (0:ewk_omax-1, 0:2, 3) :: w
    real(dp), dimension (3) :: pu
    pu = matmul(transpose(ewk_bvec), p)
    call ewk_weights (ewk_order, r, ix, w)
    do j3 = 0, ewk_order - 1
      do j2 = 0, ewk_order - 1
        do j1 = 0, ewk_order - 1
          grid(ix(j1,1),ix(j2,2),ix(j3,3)) = grid(ix(j1,1),ix(j2,2),ix(j3,3)) &
            & + q*w(j1,0,1)*w(j2,0,2)*w(j3,0,3) + pu(1)*w(j1,1,1)*w(j2,0,2)*w(j3,0,3) &
            & + pu(2)*w(j1,0,1)*w(j2,1,2)*w(j3,0,3) + pu(3)*w(j1,0,1)*w(j2,0,2)*w(j3,1,3)
        end do
      end do
    end do
  end subroutine ewald_pbc_spread

  ! Reciprocal-space potential on the grid of the charges spread on it
  subroutine ewald_pbc_solve (grid)
    real(dp), dimension (0:, 0:, 0:), intent(inout) :: grid
    complex(dp), dimension (:, :, :), allocatable :: x
    allocate (x(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
    x = grid
    call ewk_dft (x, .true.)
    x = x*ewk_theta
    call ewk_dft (x, .false.)
    grid = real(x, dp)
    deallocate (x)
  end subroutine ewald_pbc_solve

  ! B-spline weights and derivatives for the grid points around r
  subroutine ewk_weights (p, r, ix, w)
    integer, intent(in) :: p
    real(dp), dimension (3), intent(in) :: r
    integer, dimension (0:ewk_omax-1, 3), intent(out) :: ix
    real(dp), dimension (0:ewk_omax-1, 0:2, 3), intent(out) :: w
    integer :: i, j, k0
    real(dp) :: u
    do i = 1, 3
      u = ewk_kg(i)*dot_product(ewk_bvec(:,i), r)
      call ewk_bspline (p, u, k0, w(:,0,i), w(:,1,i), w(:,2,i))
      w(:,1,i) = w(:,1,i)*ewk_kg(i)
      w(:,2,i) = w(:,2,i)*ewk_kg(i)**2
      do j = 0, p - 1
        ix(j,i) = modulo(k0 - j, ewk_kg(i))
      end do
    end do
  end subroutine ewk_weights

  ! Cardinal B-spline M_p(w + j) and its first two derivatives, w = u - floor(u)
  subroutine ewk_bspline (p, u, k0, m0, m1, m2)
    integer, intent(in) :: p
    real(dp), intent(in) :: u
    integer, intent(out) :: k0
    real(dp), dimension (0:ewk_omax-1), intent(out) :: m0, m1, m2
    integer :: j, n
    real(dp) :: w
    real(dp), dimension (-2:ewk_omax-1, 2:ewk_omax) :: a
    k0 = floor(u)
    m0 = 0.0_dp
    m1 = 0.0_dp
    m2 = 0.0_dp
    w = u - k0
    a = 0.0_dp
    a(0,2) = w
    a(1,2) = 1.0_dp - w
    do n = 3, p
      do j = 0, p - 1
        a(j,n) = ((w + j)*a(j,n-1) + (n - w - j)*a(j-1,n-1))/(n - 1)
      end do
    end do
    do j = 0, p - 1
      m0(j) = a(j,p)
      m1(j) = a(j,p-1) - a(j-1,p-1)
      m2(j) = a(j,p-2) - 2.0_dp*a(j-1,p-2) + a(j-2,p-2)
    end do
  end subroutine ewk_bspline

  ! Euler exponential spline factors
  subroutine ewk_bmod (p, kg, mint, b)
    integer, intent(in) :: p
    integer, intent(in) :: kg
    real(dp), dimension (0:ewk_omax-1), intent(in) :: mint
    complex(dp), dimension (0:kg-1), intent(out) :: b
    integer :: m, k
    complex(dp) :: den
    do m = 0, kg - 1
      den = (0.0_dp, 0.0_dp)
      do k = 0, p - 2
        den = den + mint(k+1)*exp(cmplx(0.0_dp, 2.0_dp*pi*m*k/kg, dp))
      end do
      b(m) = exp(cmplx(0.0_dp, 2.0_dp*pi*(p - 1)*m/kg, dp))/den
    end do
  end subroutine ewk_bmod

  pure real(dp) function ewk_mvalue (k, kg)
    integer, intent(in) :: k, kg
    ewk_mvalue = real(k, dp)
    if (2*k .gt. kg) ewk_mvalue = real(k - kg, dp)
  end function ewk_mvalue

  subroutine ewk_dft_matrix (kg, e)
    integer, intent(in) :: kg
    complex(dp), dimension (:, :), allocatable, intent(inout) :: e
    integer :: m, k
    if (allocated(e)) deallocate(e)
    allocate (e(kg,kg))
    do k = 0, kg - 1
      do m = 0, kg - 1
        e(m+1,k+1) = exp(cmplx(0.0_dp, 2.0_dp*pi*modulo(m*k, kg)/kg, dp))
      end do
    end do
  end subroutine ewk_dft_matrix

  ! Unnormalized 3D discrete Fourier transform, exp(-i...) if forward
  subroutine ewk_dft (x, forward)
    complex(dp), dimension (0:ewk_kg(1)-1, 0:ewk_kg(2)-1, 0:ewk_kg(3)-1), intent(inout) :: x
    logical, intent(in) :: forward
    integer :: k1, k2, k3, i3
    complex(dp), dimension (:, :), allocatable :: e1, e2, e3
    complex(dp), dimension (:, :, :), allocatable :: y
    complex(dp), parameter :: one = (1.0_dp, 0.0_dp), zero = (0.0_dp, 0.0_dp)
    k1 = ewk_kg(1)
    k2 = ewk_kg(2)
    k3 = ewk_kg(3)
    if (forward) then
      e1 = conjg(ewk_e1)
      e2 = conjg(ewk_e2)
      e3 = conjg(ewk_e3)
    else
      e1 = ewk_e1
      e2 = ewk_e2
      e3 = ewk_e3
    end if
    allocate (y(0:k1-1,0:k2-1,0:k3-1))
    call zgemm ('N', 'N', k1, k2*k3, k1, one, e1, k1, x, k1, zero, y, k1)
    do i3 = 0, k3 - 1
      call zgemm ('N', 'N', k1, k2, k2, one, y(0,0,i3), k1, e2, k2, zero, x(0,0,i3), k1)
    end do
    call zgemm ('N', 'N', k1*k2, k3, k3, one, x, k1*k2, e3, k3, zero, y, k1*k2)
    x = y
    deallocate (y, e1, e2, e3)
  end subroutine ewk_dft

end module M_ewald_pbc
