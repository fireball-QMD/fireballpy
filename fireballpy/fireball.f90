! Set int options
subroutine set_options(dipole_method, charges_method, &
  &                    ismolecule, isgamma, total_charge, mixer_method, &
  &                    electronic_temperature, max_iter, mix_order, beta, w0, tol)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: igamma, icluster, idipole, iqout, iqmmm, &
    & qstate, ialgmix, max_scf_iterations, tempfe, idmix, w02, bmix, sigmatol
  implicit none
  integer, intent(in) :: dipole_method, charges_method, &
    &                    ismolecule, isgamma, total_charge, mixer_method, max_iter, mix_order
  real(c_double), intent(in) :: electronic_temperature, beta, w0, tol
  iqmmm = 0 ! ensure this is off by default
  idipole = dipole_method
  iqout = charges_method
  icluster = ismolecule
  igamma = isgamma
  qstate = total_charge
  ialgmix = mixer_method
  max_scf_iterations = max_iter
  idmix = mix_order
  tempfe = electronic_temperature
  bmix = beta
  w02 = w0*w0
  sigmatol = tol
end subroutine set_options

! Set Ewald grid options
subroutine set_ewald(cutoff, grid_spacing, order, table_order)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_ewald_pbc, only: ewk_rcut0, ewk_hgrid, ewk_order, ewk_otab
  implicit none
  real(c_double), intent(in) :: cutoff, grid_spacing
  integer, intent(in) :: order, table_order
  ewk_rcut0 = cutoff
  ewk_hgrid = grid_spacing
  ewk_order = order
  ewk_otab = table_order
end subroutine set_ewald

! Set cell vectors
subroutine set_cell(a1, a2, a3)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: a1vec, a2vec, a3vec
  implicit none
  real(c_double), dimension(3), intent(in) :: a1, a2, a3
  a1vec = a1
  a2vec = a2
  a3vec = a3
end subroutine set_cell

! Set coordinates
subroutine set_coords(naux, z, xyz)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: natoms, ratom, imass
  use M_fdata, only : nspecies, nzx
  implicit none
  integer, intent(in) :: naux
  integer, dimension(naux), intent(in) :: z
  real(c_double), dimension(3, naux), intent(in) :: xyz
  integer :: iatom, ispec
  natoms = naux
  if (allocated(ratom)) deallocate(ratom)
  if (allocated(imass)) deallocate(imass)
  allocate (ratom (3, naux))
  allocate (imass (naux))
  do iatom = 1, naux
    ratom(:, iatom) = xyz(:, iatom)
    do ispec = 1, nspecies
      if (z(iatom) == nzx(ispec)) then
        imass(iatom) = ispec
        exit
      end if
    end do
  end do
end subroutine set_coords

! Provide input charges
subroutine set_initial_charges(natoms, nsh, qinput)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only : Qin
  implicit none
  integer, intent(in) :: nsh, natoms
  real(c_double), dimension(nsh, natoms), intent(in) :: qinput
  Qin = qinput
end subroutine set_initial_charges

! Selection of shells to be fixed to neutral charge in stationary_charges.
! mode: 0 = none, 1 = only d's, 2 = shells with Qneutral=0 (default),
!       3 = user mask (mask 0/1 per global shell: atom1-shells, atom2-shells, ...)
subroutine set_fix_shells(nsh, mode, mask)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only : ifix_shells, fix_shell_user
  implicit none
  integer, intent(in) :: nsh, mode
  integer, dimension(nsh), intent(in) :: mask
  ifix_shells = mode
  if (allocated(fix_shell_user)) deallocate(fix_shell_user)
  if (mode == 3) then
    allocate (fix_shell_user(nsh))
    fix_shell_user = mask
  end if
end subroutine set_fix_shells

! Faster set coordinates for simulations
subroutine update_coords(natoms, xyz)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: ratom
  implicit none
  integer, intent(in) :: natoms
  real(c_double), dimension(3, natoms), intent(in) :: xyz
  ratom = xyz
end subroutine update_coords

! Set kpoints as needed by Fireball
subroutine set_kpoints(nkpts, kpts, weights)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: nkpoints, special_k, weight_k
  implicit none
  integer, intent(in) :: nkpts
  real(c_double), dimension(3, nkpts), intent(in) :: kpts
  real(c_double), dimension(nkpts), intent(in) :: weights
  if (allocated(special_k)) deallocate(special_k)
  if (allocated(weight_k)) deallocate(weight_k)
  allocate (special_k(3, nkpts))
  allocate (weight_k(nkpts))
  nkpoints = nkpts
  weight_k = weights
  special_k = kpts
end subroutine set_kpoints

! Set MM positions and charges
! positions are in Angstroms and charges in |e| units
subroutine set_qmmm(n, pos, qs, rc1, rc2, width)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: iqmmm, qmmm_qm_natoms, qmmm_qm_xcrd, qmmm_dxyzcl, qmmm_rc1, qmmm_rc2, qmmm_width
  implicit none
  integer, intent(in) :: n
  real(c_double), dimension(3, n), intent(in) :: pos
  real(c_double), dimension(n), intent(in) :: qs
  real(c_double), intent(in) :: rc1, rc2, width
  if (allocated(qmmm_qm_xcrd)) deallocate(qmmm_qm_xcrd)
  allocate (qmmm_qm_xcrd(4, n))
  if (allocated(qmmm_dxyzcl)) deallocate(qmmm_dxyzcl)
  allocate (qmmm_dxyzcl(3, n))
  iqmmm = 1
  qmmm_qm_natoms = n
  qmmm_qm_xcrd(1:3, :) = pos
  qmmm_qm_xcrd(4, :) = qs
  qmmm_rc1 = rc1
  qmmm_rc2 = rc2
  qmmm_width = width
end subroutine set_qmmm

! Update MM positions
subroutine update_qmmm(n, pos)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only: iqmmm, qmmm_qm_xcrd
  implicit none
  integer, intent(in) :: n
  real(c_double), dimension(3, n), intent(in) :: pos
  iqmmm = 1
  qmmm_qm_xcrd(1:3, :) = pos
end subroutine update_qmmm

! Describe the FData: allocate and set everything 'fireball' needs before the
! integral tables can be read. It is what 'load_fdata' used to pull out of
! 'info.dat', now handed over by Python from 'info.json'.
!
! Shapes follow M_fdata: anything per shell comes in as (nsh_max, nspecies).
! 'rcutoff_in' is in bohr, like the file always had it; it is stored in
! angstrom, which is what the rest of the code expects. 'nshPP_max' is not an
! argument: it can only be max(nsshPP), so it is worked out here instead of
! being one more thing that can arrive inconsistent.
! 'xcnames' is a single string holding one 32 character slot per functional.
subroutine set_fdata_info(nspecies_in, nsh_max_in, nxc_in, &
  & znuc_in, nssh_in, nsshPP_in, lssh_in, lsshPP_in, rcutoff_in, &
  & qneutral_in, qrefxc_in, rcpp_in, cl_pp_in, exc_names_in, exc_weights_in)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_constants, only: abohr
  use M_fdata, only: nsh_max, nshPP_max, nspecies, nzx, nssh, lssh, nsshPP, lsshPP, &
    & rc_PP, rcutoff, Qneutral, Qref, cl_PP, exc_names, exc_weights
  implicit none
  integer, intent(in) :: nspecies_in, nsh_max_in, nxc_in
  integer, dimension(nspecies_in), intent(in) :: znuc_in, nssh_in, nsshPP_in
  integer, dimension(nsh_max_in, nspecies_in), intent(in) :: lssh_in, lsshPP_in
  real(c_double), dimension(nspecies_in), intent(in) :: rcPP_in
  real(c_double), dimension(nsh_max_in, nspecies_in), intent(in) :: qneutral_in, qrefxc_in, rcutoff_in, cl_pp_in
  character(len=32), dimension(nxc_in), intent(in) :: exc_names_in
  real(c_double), dimension(nxc_in), intent(in) :: exc_weights_in
  integer :: ispec, issh, ixc

  nspecies = nspecies_in
  nsh_max = nsh_max_in
  nshPP_max = maxval(nsshPP_in)

  if (allocated(nzx)) deallocate(nzx)
  if (allocated(nssh)) deallocate(nssh)
  if (allocated(nsshPP)) deallocate(nsshPP)
  if (allocated(lssh)) deallocate(lssh)
  if (allocated(lsshPP)) deallocate(lsshPP)
  if (allocated(rc_PP)) deallocate(rc_PP)
  if (allocated(rcutoff)) deallocate(rcutoff)
  if (allocated(Qneutral)) deallocate(Qneutral)
  if (allocated(Qref)) deallocate(Qref)
  if (allocated(cl_PP)) deallocate(cl_PP)
  if (allocated(exc_names)) deallocate(exc_names)
  if (allocated(exc_weights)) deallocate(exc_weights)
  allocate (nzx (nspecies))
  allocate (nssh (nspecies))
  allocate (nsshPP (nspecies))
  allocate (lssh (nsh_max, nspecies))
  allocate (lsshPP (nsh_max, nspecies))
  allocate (rc_PP (nspecies))
  allocate (rcutoff (nsh_max, nspecies))
  allocate (Qneutral (nsh_max, nspecies))
  allocate (Qref (nsh_max, nspecies))
  allocate (cl_PP (nsh_max, nspecies))
  allocate (exc_names (nxc_in))
  allocate (exc_weights (nxc_in))

  nzx = znuc_in
  nssh = nssh_in
  nsshPP = nsshPP_in
  lssh = lssh_in
  lsshPP = lsshPP_in
  rc_PP = rcPP_in
  Qneutral = qneutral_in
  Qref = qrefxc_in
  rcutoff = rcutoff_in*abohr
  cl_PP = cl_pp_in
  exc_names = exc_names_in
  exc_weights = exc_weights_in
end subroutine set_fdata_info

! Read the integral tables. 'set_fdata_info' must have been called first.
subroutine loadfdata_from_path(fdata_path)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_fdata, only: fdataLocation
  implicit none
  character(len=4096), intent(in) :: fdata_path
  fdatalocation = trim(fdata_path)
  call load_fdata_tables()
end subroutine loadfdata_from_path

! Allocate all needed arrays. Python gc handles deallocate after work
subroutine call_allocate_system()
  use, intrinsic :: iso_c_binding, only: c_double
  implicit none
  call allocate_system()
end subroutine call_allocate_system

! Return initial charges
subroutine get_initial_charges(natoms, nsh, qinitial)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_fdata, only : Qneutral, nssh
  use M_system, only : imass
  implicit none
  integer, intent(in) :: nsh, natoms
  real(c_double), dimension(nsh, natoms), intent(inout) :: qinitial
  integer :: iatom, issh, in1
  do iatom=1,natoms
    in1 = imass(iatom)
    do issh=1,nssh(in1)
      qinitial(issh, iatom) = Qneutral(issh, in1)
    end do
    do issh=nssh(in1)+1,nsh
      qinitial(issh, iatom) = 0.0_c_double
    end do
  end do
end subroutine get_initial_charges

! Compute the SCF loop
subroutine scf(natoms, nshell, nkpts, norbitals, &
  &            verbose, fix_charges, shell_charges, eigenvalues, eigenvectors, &
  &            converged, nbands, errno_out, energy, free_energy, fermi_level, charges)
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex
  use M_system, only: errno, scf_achieved, etot, efermi, eigen_k, Qin, imass, ifixcharge, icluster, &
    & igamma, bbnkre, bbnkim, norbitals_new, tempfe, entropy
  use M_fdata, only: Qneutral, nssh
  implicit none
  integer, intent(in) :: natoms, nshell, nkpts, norbitals
  logical, intent(in) :: verbose, fix_charges
  real(c_double), dimension(nshell, natoms), intent(inout) :: shell_charges
  real(c_double), dimension(norbitals, nkpts), intent(inout) :: eigenvalues
  complex(c_double_complex), dimension(norbitals, norbitals, nkpts), intent(inout) :: eigenvectors
  logical, intent(out) :: converged
  integer, intent(out) :: errno_out, nbands
  real(c_double), intent(out) :: energy, free_energy, fermi_level
  real(c_double), dimension(natoms), intent(out) :: charges
  integer :: iatom, issh, in1
  errno = 0
  if(fix_charges) then
    ifixcharge = 1
  else
    ifixcharge = 0
  end if
  call scf_loop (verbose)
  converged = scf_achieved
  errno_out = errno
  energy = etot
  free_energy = etot - tempfe*entropy
  fermi_level = efermi
  do iatom = 1, natoms
    in1 = imass(iatom)
    charges(iatom) = 0.0_c_double
    do issh = 1, nssh(in1)
      charges(iatom) = charges(iatom) + Qneutral(issh,in1) - Qin(issh,iatom)
    end do
  end do
  shell_charges = Qin
  eigenvalues = eigen_k(:, :)
  if (icluster == 0 .and. igamma == 0) then
    eigenvectors = cmplx(bbnkre, bbnkim, kind=c_double_complex)
  else
    eigenvectors = cmplx(bbnkre, kind=c_double_complex)
  end if
  nbands = norbitals_new
end subroutine scf

! Get the forces in each atom
subroutine calc_forces(natoms, forces, errno_out)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only : ftot, errno, iscf_fast
  implicit none
  integer, intent(in) :: natoms
  real(c_double), dimension(3, natoms), intent(inout) :: forces
  integer, intent(out) :: errno_out
  errno = 0
  ! Speed up SCF loop: la reconstruccion rapida de Kscf>1 no actualiza los arrays de
  ! derivadas (rhop_*, arhop_*); un ensamblado completo con las cargas convergidas
  ! los deja consistentes antes de ensamblar las fuerzas.
  if (iscf_fast == 1) call average_ca_rho (1)
  call getforces()
  errno_out = errno
  forces = ftot
end subroutine calc_forces

! Get the forces of the QM region on the MM region
subroutine get_qmmm_forces(natoms, forces)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only : qmmm_dxyzcl
  implicit none
  integer, intent(in) :: natoms
  real(c_double), dimension(3, natoms), intent(inout) :: forces
  forces = qmmm_dxyzcl
end subroutine get_qmmm_forces

! Get hamiltonian and overlap matrix
subroutine get_orbitals(natoms, orbitals)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only : imass
  use M_fdata, only : num_orb
  implicit none
  integer, intent(in) :: natoms
  integer, dimension(natoms), intent(inout) :: orbitals
  integer :: iatom
  do iatom = 1, natoms
    orbitals(iatom) = num_orb(imass(iatom))
  end do
end subroutine get_orbitals

! Get the full dipole sum Z r - Tr(rho r) (e*Angstrom), intraatomic part included.
! dipole_proyection stores it in dipTot with the opposite sign
subroutine get_dipole(dipole)
  use, intrinsic :: iso_c_binding, only: c_double
  use M_system, only : dipTot_x, dipTot_y, dipTot_z
  implicit none
  real(c_double), dimension(3), intent(out) :: dipole
  call dipole_proyection()
  dipole = -(/ dipTot_x, dipTot_y, dipTot_z /)
end subroutine get_dipole

! Get hamiltonian and overlap matrix
subroutine get_hs(norbitals, sdat, hdat)
  use, intrinsic :: iso_c_binding, only: c_double
  implicit none
  integer, intent(in) :: norbitals
  real(c_double), dimension(norbitals, norbitals), intent(inout) :: sdat, hdat
  call geth(sdat, hdat)
end subroutine get_hs
