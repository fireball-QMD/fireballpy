! This routine assembles the long-range (Ewald) interactions at the bond centres for periodic systems (idipole = 1).
subroutine assemble_lr_dip_pbc ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2, bc_near
  use M_system, only: natoms, ratom, imass, neigh_b, neigh_j, neighn, Qin, s_mat, ewaldlr, dipc, xl, &
    & a1vec, a2vec, a3vec, g_h, get_shell_ofatom_issh, Kscf
  use M_fdata, only: nssh, Qneutral, num_orb
  use M_ewald_pbc, only: ewk_background, ewk_rcut, ewk_ftab, ewk_otab, ewk_s0, ewk_sa, ewk_sr, ewald_pbc_init, &
    & ewald_pbc_kernel, ewald_pbc_gather, ewk_kg, ewk_order, ewald_pbc_spread, ewald_pbc_solve, &
    & ewk_b0, ewk_ba, ewk_bk
  use M_denslot, only: gh_local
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
  integer ib
  integer nb
  integer n
  integer ipass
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
  real(dp), dimension (3, 3) :: hess0
  real(dp), dimension (3) :: zero3
  real(dp), dimension (:, :, :), allocatable :: qa

  if (Kscf .eq. 1) then
    rext = 0.0_dp
    do iatom = 1, natoms
      do ineigh = 1, neighn(iatom)
        r2(:) = ratom(:,neigh_j(ineigh,iatom)) + xl(:,neigh_b(ineigh,iatom))
        rext = max(rext, 0.5_dp*norm2(r2(:) - ratom(:,iatom)))
      end do
    end do
    call ewald_pbc_init (a1vec, a2vec, a3vec, natoms, ratom, rext)
  end if
  do ialp = 1, natoms
    inalp = imass(ialp)
    dq(ialp) = 0.0_dp
    do issh = 1, nssh(inalp)
      dq(ialp) = dq(ialp) + (Qin(issh,ialp) - Qneutral(issh,inalp))
    end do
  end do
  qtot = sum(dq)

  ewaldlr = 0.0_dp
  if (gh_local) then
    if (Kscf .eq. 1) then
      nb = 0
      do iatom = 1, natoms
        nb = nb + neighn(iatom)
      end do
      if (allocated(ewk_b0)) deallocate(ewk_b0)
      allocate (ewk_b0(nb+1))
      do ipass = 1, 2
        ib = 0
        n = 0
        do iatom = 1, natoms
          r1(:) = ratom(:,iatom)
          do ineigh = 1, neighn(iatom)
            ib = ib + 1
            ewk_b0(ib) = n + 1
            r2(:) = ratom(:,neigh_j(ineigh,iatom)) + xl(:,neigh_b(ineigh,iatom))
            rc(:) = 0.5_dp*(r1(:) + r2(:))
            do is = ewk_s0(iatom), ewk_s0(iatom+1) - 1
              d(:) = rc(:) - ewk_sr(:,is)
              x2 = d(1)**2 + d(2)**2 + d(3)**2
              if (x2 .gt. ewk_rcut**2) cycle
              n = n + 1
              if (ipass .eq. 2) then
                iexcl = x2 .lt. bc_near**2 .or. sum((ewk_sr(:,is) - r1(:))**2) .lt. 1.0e-10_dp &
                  &   .or. sum((ewk_sr(:,is) - r2(:))**2) .lt. 1.0e-10_dp
                call ewald_pbc_kernel (d, iexcl, psi, grad, hess)
                ewk_ba(n) = ewk_sa(is)
                ewk_bk(1,n) = psi
                ewk_bk(2:4,n) = grad(:)
              end if
            end do
          end do
        end do
        ewk_b0(nb+1) = n + 1
        if (ipass .eq. 1) then
          if (allocated(ewk_ba)) deallocate(ewk_ba)
          if (allocated(ewk_bk)) deallocate(ewk_bk)
          allocate (ewk_ba(n), ewk_bk(4,n))
        end if
      end do
    end if
    zero3 = 0.0_dp
    allocate (qa(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
    qa = 0.0_dp
    do ialp = 1, natoms
      call ewald_pbc_spread (qa, ratom(:,ialp), dq(ialp), zero3)
    end do
    call ewald_pbc_solve (qa)
    ib = 0
    do iatom = 1, natoms
      r1(:) = ratom(:,iatom)
      in1 = imass(iatom)
      do ineigh = 1, neighn(iatom)
        ib = ib + 1
        jatom = neigh_j(ineigh,iatom)
        in2 = imass(jatom)
        r2(:) = ratom(:,jatom) + xl(:,neigh_b(ineigh,iatom))
        rc(:) = 0.5_dp*(r1(:) + r2(:))
        call ewald_pbc_gather (qa, ewk_order, rc, 1, phi, gphi, hess0)
        phi = phi + ewk_background*qtot
        do is = ewk_b0(ib), ewk_b0(ib+1) - 1
          ialp = ewk_ba(is)
          phi = phi + dq(ialp)*ewk_bk(1,is)
          gphi(:) = gphi(:) + dq(ialp)*ewk_bk(2:4,is)
        end do
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            ewaldlr(imu,inu,ineigh,iatom) = (s_mat(imu,inu,ineigh,iatom)*phi + dipc(1,imu,inu,ineigh,iatom)*gphi(1) &
              &   + dipc(2,imu,inu,ineigh,iatom)*gphi(2) + dipc(3,imu,inu,ineigh,iatom)*gphi(3))*eq2
          end do
        end do
      end do
    end do
    deallocate (qa)
    return
  end if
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
          if (Kscf .eq. 1) then
          do ialp = 1, natoms
            val = (s_mat(imu,inu,ineigh,iatom)*(kb(ialp,1) + ewk_background) + dipc(1,imu,inu,ineigh,iatom)*kb(ialp,2) &
              & + dipc(2,imu,inu,ineigh,iatom)*kb(ialp,3) + dipc(3,imu,inu,ineigh,iatom)*kb(ialp,4))*eq2
            do issh = 1, nssh(imass(ialp))
              g_h(get_shell_ofatom_issh(ialp,issh),imu,inu,ineigh,iatom) = &
                & g_h(get_shell_ofatom_issh(ialp,issh),imu,inu,ineigh,iatom) + val
            end do
          end do
          end if
        end do
      end do
    end do
  end do
  return
end subroutine assemble_lr_dip_pbc
