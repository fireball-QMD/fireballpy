subroutine assemble_drive()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_system, only: idipole, icluster, iqmmm, natoms, eqmmm, Kscf, neigh_b, neigh_j, neighn, neigh_self, neighPP_self, neighPPn, &
    & neighPP_b, neighPP_j, ewaldqmmm, errno
  use M_denslot, only: build_den_slots
  implicit none
  integer :: iatom, jatom, ineigh, mbeta, kforce
  if (Kscf .eq. 1) then

    call neighbors()
    if (errno .ne. 0) return
    call neighborsPP()
    if (errno .ne. 0) return
    call num_neigh_tot ()
    !call initneighbors ()
    call backnay ()
    if (errno .ne. 0) return
    call neighbors_pairs()
    call common_neighbors ()
    if (errno .ne. 0) return
    call common_neighborsPP ()
    if (errno .ne. 0) return
    call build_den_slots ()
    kforce = 0
    call get_ewald (kforce) 
  end if ! end if (Kscf .eq. 1)

  neigh_self = -999
  do iatom = 1, natoms
    do ineigh = 1, neighn(iatom)
      mbeta = neigh_b(ineigh,iatom)
      jatom = neigh_j(ineigh,iatom)
      if (iatom .eq. jatom .and. mbeta .eq. 0) neigh_self(iatom) = ineigh
    end do
  end do
  neighPP_self = -999
  do iatom = 1, natoms
    do ineigh = 1, neighPPn(iatom)
      mbeta = neighPP_b(ineigh,iatom)
      jatom = neighPP_j(ineigh,iatom)
      if (iatom .eq. jatom .and. mbeta .eq. 0)  neighPP_self(iatom) = ineigh
   end do
  end do

  call assemble_xc_1c ()
  if (Kscf .eq. 1) then
    call assemble_sVNL ()
    call assemble_2c ()
    call assemble_2c_PP ()
  end if
  
  call average_ca_rho (0)
  call assemble_olsxc_on ()

  
  ! Coulomb/Ewald (vca, ewaldsr) solo en Kscf=1: en Kscf>1 buildh usa g_h.dQ congelado
  if (Kscf .eq. 1) then
    if (idipole .eq. 0) call assemble_ca_2c ()
    if (idipole .eq. 1) call assemble_ca_2c_dip ()
  end if

  !call assemble_zw_on_na() !AQUI vxc = 0.0_dp
  !call assemble_zw_off_na() !AQUI
  !call assemble_zw_2c_ct() !AQUI
  call assemble_xc_2c()

  if (Kscf .eq. 1) then
    call assemble_3c ()
    call assemble_3c_PP ()
    if (iqmmm .eq.1 ) then
      if (idipole .eq. 0) call assemble_qmmm ()
      if (idipole .eq. 1) call assemble_qmmm_dip ()
    else
      eqmmm = 0.0_dp
      ewaldqmmm = 0.0_dp
    end if
  end if
  ! Coulomb 3c / Ewald LR (vca 3c, ewaldlr) solo en Kscf=1; en Kscf>1 via g_h.dQ congelado
  if (Kscf .eq. 1) then
    if (idipole .eq. 0) call assemble_ca_3c ()
    if (idipole .eq. 1) call assemble_ca_3c_dip ()
    if (idipole .eq. 0) call assemble_lr ()
    if (idipole .eq. 1 .and. icluster .eq. 1) call assemble_lr_dip ()
    if (idipole .eq. 1 .and. icluster .eq. 0) call assemble_lr_dip_pbc ()
  end if

  !call assemble_zw_3c_ct() !AQUI

  call buildh ()

end subroutine assemble_drive
