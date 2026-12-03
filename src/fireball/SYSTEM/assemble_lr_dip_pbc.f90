! This routine assembles the long-range (Ewald) interactions at the bond centres for periodic systems (idipole = 1).
subroutine assemble_lr_dip_pbc ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2, bc_near
  use M_system, only: natoms, ratom, imass, neigh_b, neigh_j, neighn, Qin, s_mat, ewaldlr, dipc, xl, &
    & a1vec, a2vec, a3vec, g_h, get_shell_ofatom_issh
  use M_fdata, only: nssh, Qneutral, num_orb
  use M_ewald_pbc, only: ewk_background, ewk_rcut, ewk_ftab, ewk_otab, ewk_s0, ewk_sa, ewk_sr, ewald_pbc_init, &
    & ewald_pbc_kernel, ewald_pbc_gather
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
  real(dp) rext
  real(dp) val
  real(dp) x2
  logical iexcl
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: rc
  real(dp), dimension (3) :: d
  real(dp), dimension (3) :: gphi
  real(dp), dimension (3) :: grad
  real(dp), dimension (3, 3) :: hess
  real(dp), dimension (natoms) :: dq
  real(dp), dimension (natoms, 4) :: kb

  rext = 0.0_dp
  do iatom = 1, natoms
    do ineigh = 1, neighn(iatom)
      r2(:) = ratom(:,neigh_j(ineigh,iatom)) + xl(:,neigh_b(ineigh,iatom))
      rext = max(rext, 0.5_dp*norm2(r2(:) - ratom(:,iatom)))
    end do
  end do
  call ewald_pbc_init (a1vec, a2vec, a3vec, natoms, ratom, rext)
  do ialp = 1, natoms
    inalp = imass(ialp)
    dq(ialp) = 0.0_dp
    do issh = 1, nssh(inalp)
      dq(ialp) = dq(ialp) + (Qin(issh,ialp) - Qneutral(issh,inalp))
    end do
  end do
  qtot = sum(dq)

  ewaldlr = 0.0_dp
  do iatom = 1, natoms
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      jatom = neigh_j(ineigh,iatom)
      in2 = imass(jatom)
      r2(:) = ratom(:,jatom) + xl(:,neigh_b(ineigh,iatom))
      rc(:) = 0.5_dp*(r1(:) + r2(:))
      kb = 0.0_dp

      ! Real space
      do is = ewk_s0(iatom), ewk_s0(iatom+1) - 1
        d(:) = rc(:) - ewk_sr(:,is)
        x2 = d(1)**2 + d(2)**2 + d(3)**2
        if (x2 .gt. ewk_rcut**2) cycle
        iexcl = x2 .lt. bc_near**2 .or. sum((ewk_sr(:,is) - r1(:))**2) .lt. 1.0e-10_dp &
          &   .or. sum((ewk_sr(:,is) - r2(:))**2) .lt. 1.0e-10_dp
        call ewald_pbc_kernel (d, iexcl, psi, grad, hess)
        ialp = ewk_sa(is)
        kb(ialp,1) = kb(ialp,1) + psi
        kb(ialp,2:4) = kb(ialp,2:4) + grad(:)
      end do

      ! Reciprocal space
      do ialp = 1, natoms
        call ewald_pbc_gather (ewk_ftab, ewk_otab, rc(:) - ratom(:,ialp), 1, psi, grad, hess)
        kb(ialp,1) = kb(ialp,1) + psi
        kb(ialp,2:4) = kb(ialp,2:4) + grad(:)
      end do

      ! Write ewaldlr and g_h
      phi = dot_product(kb(:,1), dq) + ewk_background*qtot
      do ix = 1, 3
        gphi(ix) = dot_product(kb(:,1+ix), dq)
      end do
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          ewaldlr(imu,inu,ineigh,iatom) = (s_mat(imu,inu,ineigh,iatom)*phi + dipc(1,imu,inu,ineigh,iatom)*gphi(1) &
            &   + dipc(2,imu,inu,ineigh,iatom)*gphi(2) + dipc(3,imu,inu,ineigh,iatom)*gphi(3))*eq2
          do ialp = 1, natoms
            val = (s_mat(imu,inu,ineigh,iatom)*(kb(ialp,1) + ewk_background) + dipc(1,imu,inu,ineigh,iatom)*kb(ialp,2) &
              & + dipc(2,imu,inu,ineigh,iatom)*kb(ialp,3) + dipc(3,imu,inu,ineigh,iatom)*kb(ialp,4))*eq2
            do issh = 1, nssh(imass(ialp))
              g_h(get_shell_ofatom_issh(ialp,issh),imu,inu,ineigh,iatom) = &
                & g_h(get_shell_ofatom_issh(ialp,issh),imu,inu,ineigh,iatom) + val
            end do
          end do
        end do
      end do
    end do
  end do
  return
end subroutine assemble_lr_dip_pbc
