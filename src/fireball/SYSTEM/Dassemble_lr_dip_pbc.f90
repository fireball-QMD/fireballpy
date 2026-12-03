! This routine calculates the forces of the long-range (Ewald) interactions at the bond centres for periodic systems (idipole = 1).
subroutine Dassemble_lr_dip_pbc ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2, bc_near
  use M_system, only: natoms, ratom, imass, neigh_b, neigh_j, neighn, Qin, rho, s_mat, sp_mat, dipc, dippc, xl, flrew
  use M_fdata, only: nssh, Qneutral, num_orb
  use M_ewald_pbc, only: ewk_background, ewk_rcut, ewk_kg, ewk_order, ewk_s0, ewk_sa, ewk_sr, ewald_pbc_kernel, &
    & ewald_pbc_gather, ewald_pbc_spread, ewald_pbc_solve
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
  integer is
  integer ix
  real(dp) phi
  real(dp) psi
  real(dp) qtot
  real(dp) w
  real(dp) x2
  logical iexcl
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: rc
  real(dp), dimension (3) :: d
  real(dp), dimension (3) :: p
  real(dp), dimension (3) :: gphi
  real(dp), dimension (3) :: grad
  real(dp), dimension (3) :: dterm
  real(dp), dimension (3) :: dcterm
  real(dp), dimension (3) :: zero3
  real(dp), dimension (3, 3) :: hphi
  real(dp), dimension (3, 3) :: hess
  real(dp), dimension (natoms) :: dq
  real(dp), dimension (:, :, :), allocatable :: qa
  real(dp), dimension (:, :, :), allocatable :: qb

  do ialp = 1, natoms
    inalp = imass(ialp)
    dq(ialp) = 0.0_dp
    do issh = 1, nssh(inalp)
      dq(ialp) = dq(ialp) + (Qin(issh,ialp) - Qneutral(issh,inalp))
    end do
  end do
  qtot = sum(dq)
  zero3 = 0.0_dp
  allocate (qa(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1), qb(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
  qa = 0.0_dp
  qb = 0.0_dp
  do ialp = 1, natoms
    call ewald_pbc_spread (qa, ratom(:,ialp), dq(ialp), zero3)
  end do
  call ewald_pbc_solve (qa)

  flrew = 0.0_dp
  do iatom = 1, natoms
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      jatom = neigh_j(ineigh,iatom)
      r2(:) = ratom(:,jatom) + xl(:,neigh_b(ineigh,iatom))
      in2 = imass(jatom)
      rc(:) = 0.5_dp*(r1(:) + r2(:))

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
      call ewald_pbc_gather (qa, ewk_order, rc, 2, phi, gphi, hphi)
      phi = phi + ewk_background*qtot
      do is = ewk_s0(iatom), ewk_s0(iatom+1) - 1
        d(:) = rc(:) - ewk_sr(:,is)
        x2 = d(1)**2 + d(2)**2 + d(3)**2
        if (x2 .gt. ewk_rcut**2) cycle
        iexcl = x2 .lt. bc_near**2 .or. sum((ewk_sr(:,is) - r1(:))**2) .lt. 1.0e-10_dp &
          &   .or. sum((ewk_sr(:,is) - r2(:))**2) .lt. 1.0e-10_dp
        call ewald_pbc_kernel (d, iexcl, psi, grad, hess)
        ialp = ewk_sa(is)
        phi = phi + dq(ialp)*psi
        gphi(:) = gphi(:) + dq(ialp)*grad(:)
        hphi(:,:) = hphi(:,:) + dq(ialp)*hess(:,:)
        flrew(:,ialp) = flrew(:,ialp) + eq2*dq(ialp)*(w*grad(:) + matmul(hess, p))
      end do
      call ewald_pbc_spread (qb, rc, w, p)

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
  call ewald_pbc_solve (qb)
  do ialp = 1, natoms
    call ewald_pbc_gather (qb, ewk_order, ratom(:,ialp), 1, psi, grad, hess)
    flrew(:,ialp) = flrew(:,ialp) - eq2*dq(ialp)*grad(:)
  end do
  deallocate (qa, qb)
  return
end subroutine Dassemble_lr_dip_pbc
