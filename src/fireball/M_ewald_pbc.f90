! This module calculates the Ewald potential, field and field gradient of periodic point charges at any point.
module M_ewald_pbc
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: pi, bc_near
  implicit none
  real(dp), parameter :: ewk_xcut = 5.8_dp        ! erfc(xcut) ~ 1e-16
  real(dp), parameter :: ewk_rcut_min = 8.0_dp     ! minimum real-space cutoff (Angstrom)
  real(dp), parameter :: ewk_kappa_scale = 1.4_dp  ! kappa scale (real/reciprocal balance)
  real(dp) :: ewk_kappa
  real(dp) :: ewk_volcel
  real(dp) :: ewk_rcut
  real(dp) :: ewk_background
  real(dp), dimension (3, 3) :: ewk_avec
  real(dp), dimension (3, 3) :: ewk_bvec
  integer :: ewk_ng
  real(dp), dimension (:, :), allocatable :: ewk_gvec
  real(dp), dimension (:), allocatable :: ewk_gfac
  integer :: ewk_nl
  real(dp), dimension (:, :), allocatable :: ewk_lvec

contains

  ! Set kappa, the reciprocal vectors and the real-space lattice vectors
  subroutine ewald_pbc_init (a1, a2, a3, nsites)
    real(dp), dimension (3), intent(in) :: a1, a2, a3
    integer, intent(in) :: nsites
    integer :: ig1, ig2, ig3, ig1mx, ig2mx, ig3mx, ipass, n
    real(dp) :: gcut, gsq, lmax, halfdiag
    real(dp), dimension (3) :: cvec, g, vecl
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

    ewk_kappa = ewk_kappa_scale*(real(max(nsites,1), dp)*pi**3)**(1.0_dp/6.0_dp)/ewk_volcel**(1.0_dp/3.0_dp)
    ewk_kappa = min(ewk_kappa, ewk_xcut/ewk_rcut_min)
    ewk_rcut = ewk_xcut/ewk_kappa
    gcut = 2.0_dp*ewk_xcut*ewk_kappa
    ewk_background = -pi/(ewk_volcel*ewk_kappa**2)

    ! Reciprocal space
    ig1mx = int(gcut*norm2(a1)/(2.0_dp*pi)) + 1
    ig2mx = int(gcut*norm2(a2)/(2.0_dp*pi)) + 1
    ig3mx = int(gcut*norm2(a3)/(2.0_dp*pi)) + 1
    do ipass = 1, 2
      n = 0
      do ig1 = 0, ig1mx
        do ig2 = -ig2mx, ig2mx
          do ig3 = -ig3mx, ig3mx
            ! half of the G vectors
            if (ig1 .eq. 0 .and. ig2 .lt. 0) cycle
            if (ig1 .eq. 0 .and. ig2 .eq. 0 .and. ig3 .le. 0) cycle
            g(:) = 2.0_dp*pi*(ig1*ewk_bvec(:,1) + ig2*ewk_bvec(:,2) + ig3*ewk_bvec(:,3))
            gsq = g(1)**2 + g(2)**2 + g(3)**2
            if (gsq .gt. gcut**2) cycle
            n = n + 1
            if (ipass .eq. 2) then
              ewk_gvec(:,n) = g(:)
              ewk_gfac(n) = 2.0_dp*4.0_dp*pi*exp(-gsq/(4.0_dp*ewk_kappa**2))/(gsq*ewk_volcel)
            end if
          end do
        end do
      end do
      if (ipass .eq. 1) then
        ewk_ng = n
        if (allocated(ewk_gvec)) deallocate(ewk_gvec)
        if (allocated(ewk_gfac)) deallocate(ewk_gfac)
        allocate (ewk_gvec(3,ewk_ng))
        allocate (ewk_gfac(ewk_ng))
      end if
    end do

    ! Real space
    halfdiag = 0.5_dp*(norm2(a1) + norm2(a2) + norm2(a3))
    lmax = ewk_rcut + halfdiag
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
  end subroutine ewald_pbc_init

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

  ! Real-space potential, gradient and hessian at r of a unit charge at rs and its images
  subroutine ewald_pbc_real_site (r, rs, nexcl, rexcl, psi, grad, hess)
    real(dp), dimension (3), intent(in) :: r, rs
    integer, intent(in) :: nexcl
    real(dp), dimension (3, nexcl), intent(in) :: rexcl
    real(dp), intent(out) :: psi
    real(dp), dimension (3), intent(out) :: grad
    real(dp), dimension (3, 3), intent(out), optional :: hess
    integer :: il, iex
    logical :: iexcl
    real(dp) :: x2, rcut2, psil
    real(dp), dimension (3) :: d0, d, p, gradl
    real(dp), dimension (3, 3) :: hessl
    psi = 0.0_dp
    grad = 0.0_dp
    if (present(hess)) hess = 0.0_dp
    rcut2 = ewk_rcut**2
    d0(:) = r(:) - rs(:)
    d0(:) = d0(:) - ewk_avec(:,1)*nint(dot_product(ewk_bvec(:,1), d0)) &
                  - ewk_avec(:,2)*nint(dot_product(ewk_bvec(:,2), d0)) &
                  - ewk_avec(:,3)*nint(dot_product(ewk_bvec(:,3), d0))
    do il = 1, ewk_nl
      d(:) = d0(:) - ewk_lvec(:,il)
      x2 = d(1)**2 + d(2)**2 + d(3)**2
      if (x2 .gt. rcut2) cycle
      iexcl = x2 .lt. bc_near**2
      p(:) = r(:) - d(:)
      do iex = 1, nexcl
        if ((p(1) - rexcl(1,iex))**2 + (p(2) - rexcl(2,iex))**2 + (p(3) - rexcl(3,iex))**2 .lt. 1.0e-10_dp) iexcl = .true.
      end do
      call ewald_pbc_kernel (d, iexcl, psil, gradl, hessl)
      psi = psi + psil
      grad(:) = grad(:) + gradl(:)
      if (present(hess)) hess(:,:) = hess(:,:) + hessl(:,:)
    end do
  end subroutine ewald_pbc_real_site

  ! Reciprocal-space structure factors
  subroutine ewald_pbc_sfactor (nq, rq, q, sc, ss)
    integer, intent(in) :: nq
    real(dp), dimension (3, nq), intent(in) :: rq
    real(dp), dimension (nq), intent(in) :: q
    real(dp), dimension (ewk_ng), intent(out) :: sc, ss
    integer :: ig, iq
    real(dp) :: th
    sc = 0.0_dp
    ss = 0.0_dp
    do iq = 1, nq
      do ig = 1, ewk_ng
        th = ewk_gvec(1,ig)*rq(1,iq) + ewk_gvec(2,ig)*rq(2,iq) + ewk_gvec(3,ig)*rq(3,iq)
        sc(ig) = sc(ig) + q(iq)*cos(th)
        ss(ig) = ss(ig) + q(iq)*sin(th)
      end do
    end do
  end subroutine ewald_pbc_sfactor

  ! Reciprocal-space potential, gradient and hessian at r
  subroutine ewald_pbc_recip_point (r, sc, ss, phi, grad, hess)
    real(dp), dimension (3), intent(in) :: r
    real(dp), dimension (ewk_ng), intent(in) :: sc, ss
    real(dp), intent(out) :: phi
    real(dp), dimension (3), intent(out) :: grad
    real(dp), dimension (3, 3), intent(out), optional :: hess
    integer :: ig, ix
    real(dp) :: th, ct, st, a, b
    phi = 0.0_dp
    grad = 0.0_dp
    if (present(hess)) hess = 0.0_dp
    do ig = 1, ewk_ng
      th = ewk_gvec(1,ig)*r(1) + ewk_gvec(2,ig)*r(2) + ewk_gvec(3,ig)*r(3)
      ct = cos(th)
      st = sin(th)
      a = ewk_gfac(ig)*(ct*sc(ig) + st*ss(ig))
      b = ewk_gfac(ig)*(ct*ss(ig) - st*sc(ig))
      phi = phi + a
      grad(:) = grad(:) + b*ewk_gvec(:,ig)
      if (present(hess)) then
        do ix = 1, 3
          hess(:,ix) = hess(:,ix) - a*ewk_gvec(:,ig)*ewk_gvec(ix,ig)
        end do
      end if
    end do
  end subroutine ewald_pbc_recip_point

end module M_ewald_pbc
