! This routine assembles the long-range (Ewald) interactions at the bond centres for periodic systems (idipole = 1).
subroutine assemble_lr_dip_pbc ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2
  use M_system, only: natoms, ratom, imass, neigh_b, neigh_j, neighn, Qin, s_mat, ewaldlr, dipc, xl, &
    & a1vec, a2vec, a3vec, g_h, get_shell_ofatom_issh
  use M_fdata, only: nssh, Qneutral, num_orb
  use M_ewald_pbc, only: ewk_ng, ewk_gvec, ewk_gfac, ewk_background, ewald_pbc_init, ewald_pbc_real_site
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
  integer ib
  integer ig
  integer ix
  integer j
  integer b0
  integer nb
  integer nbond
  integer nchunk
  real(dp) phi
  real(dp) psi
  real(dp) qtot
  real(dp) th
  real(dp) val
  real(dp), dimension (3) :: gphi
  real(dp), dimension (3) :: grad
  real(dp), dimension (3, 2) :: rexcl
  real(dp), dimension (natoms) :: dq
  integer, dimension (:), allocatable :: bia, bin
  real(dp), dimension (:, :), allocatable :: rcs
  real(dp), dimension (:, :), allocatable :: ca, sa, cb, sb, wb
  real(dp), dimension (:, :, :), allocatable :: kb

  call ewald_pbc_init (a1vec, a2vec, a3vec, natoms)
  do ialp = 1, natoms
    inalp = imass(ialp)
    dq(ialp) = 0.0_dp
    do issh = 1, nssh(inalp)
      dq(ialp) = dq(ialp) + (Qin(issh,ialp) - Qneutral(issh,inalp))
    end do
  end do
  qtot = sum(dq)

  ! Bond centres
  nbond = sum(neighn(1:natoms))
  allocate (bia(nbond), bin(nbond), rcs(3,nbond))
  ib = 0
  do iatom = 1, natoms
    do ineigh = 1, neighn(iatom)
      ib = ib + 1
      bia(ib) = iatom
      bin(ib) = ineigh
      rcs(:,ib) = 0.5_dp*(ratom(:,iatom) + ratom(:,neigh_j(ineigh,iatom)) + xl(:,neigh_b(ineigh,iatom)))
    end do
  end do

  allocate (ca(ewk_ng,natoms), sa(ewk_ng,natoms))
  do ialp = 1, natoms
    do ig = 1, ewk_ng
      th = ewk_gvec(1,ig)*ratom(1,ialp) + ewk_gvec(2,ig)*ratom(2,ialp) + ewk_gvec(3,ig)*ratom(3,ialp)
      ca(ig,ialp) = cos(th)
      sa(ig,ialp) = sin(th)
    end do
  end do
  nchunk = max(1, min(nbond, 4000000/max(ewk_ng,1)))
  allocate (cb(ewk_ng,nchunk), sb(ewk_ng,nchunk), wb(ewk_ng,nchunk), kb(natoms,nchunk,4))

  ewaldlr = 0.0_dp
  do b0 = 1, nbond, nchunk
    nb = min(nchunk, nbond - b0 + 1)

    ! Real space
    do j = 1, nb
      ib = b0 + j - 1
      iatom = bia(ib)
      rexcl(:,1) = ratom(:,iatom)
      rexcl(:,2) = ratom(:,neigh_j(bin(ib),iatom)) + xl(:,neigh_b(bin(ib),iatom))
      do ialp = 1, natoms
        call ewald_pbc_real_site (rcs(:,ib), ratom(:,ialp), 2, rexcl, psi, grad)
        kb(ialp,j,1) = psi
        kb(ialp,j,2:4) = grad(:)
      end do
    end do

    ! Reciprocal space
    do j = 1, nb
      ib = b0 + j - 1
      do ig = 1, ewk_ng
        th = ewk_gvec(1,ig)*rcs(1,ib) + ewk_gvec(2,ig)*rcs(2,ib) + ewk_gvec(3,ig)*rcs(3,ib)
        cb(ig,j) = cos(th)
        sb(ig,j) = sin(th)
      end do
    end do
    do j = 1, nb
      wb(:,j) = ewk_gfac(:)*cb(:,j)
    end do
    call dgemm ('T', 'N', natoms, nb, ewk_ng, 1.0_dp, ca, ewk_ng, wb, ewk_ng, 1.0_dp, kb(1,1,1), natoms)
    do j = 1, nb
      wb(:,j) = ewk_gfac(:)*sb(:,j)
    end do
    call dgemm ('T', 'N', natoms, nb, ewk_ng, 1.0_dp, sa, ewk_ng, wb, ewk_ng, 1.0_dp, kb(1,1,1), natoms)
    do ix = 1, 3
      do j = 1, nb
        wb(:,j) = -ewk_gfac(:)*ewk_gvec(ix,:)*sb(:,j)
      end do
      call dgemm ('T', 'N', natoms, nb, ewk_ng, 1.0_dp, ca, ewk_ng, wb, ewk_ng, 1.0_dp, kb(1,1,1+ix), natoms)
      do j = 1, nb
        wb(:,j) = ewk_gfac(:)*ewk_gvec(ix,:)*cb(:,j)
      end do
      call dgemm ('T', 'N', natoms, nb, ewk_ng, 1.0_dp, sa, ewk_ng, wb, ewk_ng, 1.0_dp, kb(1,1,1+ix), natoms)
    end do

    ! Write ewaldlr and g_h
    do j = 1, nb
      ib = b0 + j - 1
      iatom = bia(ib)
      ineigh = bin(ib)
      jatom = neigh_j(ineigh,iatom)
      in1 = imass(iatom)
      in2 = imass(jatom)
      phi = dot_product(kb(:,j,1), dq) + ewk_background*qtot
      do ix = 1, 3
        gphi(ix) = dot_product(kb(:,j,1+ix), dq)
      end do
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          ewaldlr(imu,inu,ineigh,iatom) = (s_mat(imu,inu,ineigh,iatom)*phi + dipc(1,imu,inu,ineigh,iatom)*gphi(1) &
            &   + dipc(2,imu,inu,ineigh,iatom)*gphi(2) + dipc(3,imu,inu,ineigh,iatom)*gphi(3))*eq2
          do ialp = 1, natoms
            val = (s_mat(imu,inu,ineigh,iatom)*(kb(ialp,j,1) + ewk_background) + dipc(1,imu,inu,ineigh,iatom)*kb(ialp,j,2) &
              & + dipc(2,imu,inu,ineigh,iatom)*kb(ialp,j,3) + dipc(3,imu,inu,ineigh,iatom)*kb(ialp,j,4))*eq2
            do issh = 1, nssh(imass(ialp))
              g_h(get_shell_ofatom_issh(ialp,issh),imu,inu,ineigh,iatom) = &
                & g_h(get_shell_ofatom_issh(ialp,issh),imu,inu,ineigh,iatom) + val
            end do
          end do
        end do
      end do
    end do
  end do
  deallocate (bia, bin, rcs, ca, sa, cb, sb, wb, kb)
  return
end subroutine assemble_lr_dip_pbc
