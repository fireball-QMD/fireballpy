! This routine calculates the forces of the long-range (Ewald) interactions at the bond centres for periodic systems (idipole = 1).
subroutine Dassemble_lr_dip_pbc ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2
  use M_system, only: natoms, ratom, imass, neigh_b, neigh_j, neighn, Qin, rho, s_mat, sp_mat, dipc, dippc, xl, flrew
  use M_fdata, only: nssh, Qneutral, num_orb
  use M_ewald_pbc, only: ewk_ng, ewk_gvec, ewk_gfac, ewk_background, ewald_pbc_real_site, ewald_pbc_sfactor, &
    & ewald_pbc_recip_point
  implicit none
  integer iatom
  integer imu
  integer inu
  integer in1
  integer in2
  integer ineigh
  integer issh
  integer jatom
  integer ialp
  integer inalp
  integer ig
  integer ix
  integer mbeta
  real(dp) phi
  real(dp) psi
  real(dp) qtot
  real(dp) w
  real(dp) th
  real(dp) ct
  real(dp) st
  real(dp) gp
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: rc
  real(dp), dimension (3) :: p
  real(dp), dimension (3) :: gphi
  real(dp), dimension (3) :: grad
  real(dp), dimension (3) :: dterm
  real(dp), dimension (3) :: dcterm
  real(dp), dimension (3, 3) :: hphi
  real(dp), dimension (3, 3) :: hess
  real(dp), dimension (3, 2) :: rexcl
  real(dp), dimension (natoms) :: dq
  real(dp), dimension (:), allocatable :: sc
  real(dp), dimension (:), allocatable :: ss
  real(dp), dimension (:), allocatable :: cw
  real(dp), dimension (:), allocatable :: sw
  real(dp), dimension (:), allocatable :: cp
  real(dp), dimension (:), allocatable :: spp

  do ialp = 1, natoms
    inalp = imass(ialp)
    dq(ialp) = 0.0_dp
    do issh = 1, nssh(inalp)
      dq(ialp) = dq(ialp) + (Qin(issh,ialp) - Qneutral(issh,inalp))
    end do
  end do
  qtot = sum(dq)
  allocate (sc(ewk_ng), ss(ewk_ng), cw(ewk_ng), sw(ewk_ng), cp(ewk_ng), spp(ewk_ng))
  call ewald_pbc_sfactor (natoms, ratom, dq, sc, ss)
  cw = 0.0_dp
  sw = 0.0_dp
  cp = 0.0_dp
  spp = 0.0_dp

  flrew = 0.0_dp
  do iatom = 1, natoms
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      jatom = neigh_j(ineigh,iatom)
      mbeta = neigh_b(ineigh,iatom)
      r2(:) = ratom(:,jatom) + xl(:,mbeta)
      in2 = imass(jatom)
      rc(:) = 0.5_dp*(r1(:) + r2(:))
      rexcl(:,1) = r1(:)
      rexcl(:,2) = r2(:)

      ! Bond charge and dipole
      w = 0.0_dp
      p = 0.0_dp
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          w = w + rho(imu,inu,ineigh,iatom)*s_mat(imu,inu,ineigh,iatom)
          p(:) = p(:) + rho(imu,inu,ineigh,iatom)*dipc(:,imu,inu,ineigh,iatom)
        end do
      end do

      ! Potential, field and field gradient at the bond centre
      call ewald_pbc_recip_point (rc, sc, ss, phi, gphi, hphi)
      phi = phi + ewk_background*qtot
      do ialp = 1, natoms
        call ewald_pbc_real_site (rc, ratom(:,ialp), 2, rexcl, psi, grad, hess)
        phi = phi + dq(ialp)*psi
        gphi(:) = gphi(:) + dq(ialp)*grad(:)
        hphi(:,:) = hphi(:,:) + dq(ialp)*hess(:,:)
        flrew(:,ialp) = flrew(:,ialp) + eq2*dq(ialp)*(w*grad(:) + matmul(hess, p))
      end do

      ! Structure factors
      do ig = 1, ewk_ng
        th = ewk_gvec(1,ig)*rc(1) + ewk_gvec(2,ig)*rc(2) + ewk_gvec(3,ig)*rc(3)
        ct = cos(th)
        st = sin(th)
        gp = ewk_gvec(1,ig)*p(1) + ewk_gvec(2,ig)*p(2) + ewk_gvec(3,ig)*p(3)
        cw(ig) = cw(ig) + w*ct
        sw(ig) = sw(ig) + w*st
        cp(ig) = cp(ig) + gp*ct
        spp(ig) = spp(ig) + gp*st
      end do

      ! Derivatives of S and dipc
      dterm = 0.0_dp
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          do ix = 1, 3
            dterm(ix) = dterm(ix) + rho(imu,inu,ineigh,iatom)*(sp_mat(ix,imu,inu,ineigh,iatom)*phi &
              &       + dippc(ix,1,imu,inu,ineigh,iatom)*gphi(1) + dippc(ix,2,imu,inu,ineigh,iatom)*gphi(2) &
              &       + dippc(ix,3,imu,inu,ineigh,iatom)*gphi(3))
          end do
        end do
      end do
      ! Bond centre
      dcterm(:) = 0.5_dp*(w*gphi(:) + matmul(hphi, p))

      flrew(:,iatom) = flrew(:,iatom) - eq2*(dterm(:) + dcterm(:))
      flrew(:,jatom) = flrew(:,jatom) - eq2*(-dterm(:) + dcterm(:))
    end do
  end do

  ! Reciprocal-space forces
  do ialp = 1, natoms
    do ig = 1, ewk_ng
      th = ewk_gvec(1,ig)*ratom(1,ialp) + ewk_gvec(2,ig)*ratom(2,ialp) + ewk_gvec(3,ig)*ratom(3,ialp)
      ct = cos(th)
      st = sin(th)
      flrew(:,ialp) = flrew(:,ialp) - eq2*dq(ialp)*ewk_gfac(ig)*ewk_gvec(:,ig) &
        &           *(sw(ig)*ct - cw(ig)*st + cp(ig)*ct + spp(ig)*st)
    end do
  end do
  deallocate (sc, ss, cw, sw, cp, spp)
  return
end subroutine Dassemble_lr_dip_pbc
