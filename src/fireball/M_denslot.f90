module M_denslot
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: build_den_slots, den_off, den_nat, den_atoms, den_offs, den_len, den_kmax, gh_local, gh_off, ghs_lr, ghs_ok

  integer :: den_kmax = 0
  logical :: gh_local = .false.
  logical :: ghs_ok = .false.
  real(dp), allocatable :: ghs_lr(:,:)
  integer, allocatable :: den_nat(:,:)
  integer, allocatable :: den_atoms(:,:,:)
  integer, allocatable :: den_offs(:,:,:)
  integer, allocatable :: den_len(:,:)

contains

  subroutine build_den_slots()
    use M_system, only: natoms, neighn, neigh_j, neigh_b, neigh_max, numorb_max, imass, &
      & neigh_comn, neigh_comm, neigh_comj, neigh_back, den_or, den_sh, g_h, nssh_tot
    use M_fdata, only: nsh_max, nssh
    integer :: iatom, jatom, ineigh, ialp, ic, mneigh, jneigh, kub, kmax, n, k, m, key, lmax
    integer, allocatable :: nub(:,:), tmp(:,:,:)
    logical :: realloc

    allocate (nub(neigh_max,natoms))
    nub = 0
    do iatom = 1, natoms
      do ineigh = 1, neighn(iatom)
        jatom = neigh_j(ineigh,iatom)
        if (iatom .eq. jatom .and. neigh_b(ineigh,iatom) .eq. 0) then
          nub(ineigh,iatom) = nub(ineigh,iatom) + neighn(iatom)
        else
          nub(ineigh,iatom) = nub(ineigh,iatom) + 2
        end if
      end do
    end do
    do ialp = 1, natoms
      do ic = 1, neigh_comn(ialp)
        mneigh = neigh_comm(ic,ialp)
        if (mneigh .eq. 0) cycle
        iatom = neigh_comj(1,ic,ialp)
        jatom = neigh_comj(2,ic,ialp)
        jneigh = neigh_back(iatom,mneigh)
        nub(mneigh,iatom) = nub(mneigh,iatom) + 1
        nub(jneigh,jatom) = nub(jneigh,jatom) + 1
      end do
    end do
    kub = max(1, maxval(nub))
    deallocate (nub)

    if (allocated(den_nat)) deallocate (den_nat)
    allocate (den_nat(neigh_max,natoms))
    allocate (tmp(kub,neigh_max,natoms))
    den_nat = 0
    do iatom = 1, natoms
      do ineigh = 1, neighn(iatom)
        jatom = neigh_j(ineigh,iatom)
        if (iatom .eq. jatom .and. neigh_b(ineigh,iatom) .eq. 0) then
          do k = 1, neighn(iatom)
            call add(neigh_j(k,iatom), ineigh, iatom)
          end do
        else
          call add(iatom, ineigh, iatom)
          call add(jatom, ineigh, iatom)
        end if
      end do
    end do
    do ialp = 1, natoms
      do ic = 1, neigh_comn(ialp)
        mneigh = neigh_comm(ic,ialp)
        if (mneigh .eq. 0) cycle
        iatom = neigh_comj(1,ic,ialp)
        jatom = neigh_comj(2,ic,ialp)
        jneigh = neigh_back(iatom,mneigh)
        call add(ialp, mneigh, iatom)
        call add(ialp, jneigh, jatom)
      end do
    end do

    do iatom = 1, natoms
      do ineigh = 1, neighn(iatom)
        n = den_nat(ineigh,iatom)
        do k = 2, n
          key = tmp(k,ineigh,iatom)
          m = k - 1
          do while (m .ge. 1)
            if (tmp(m,ineigh,iatom) .le. key) exit
            tmp(m+1,ineigh,iatom) = tmp(m,ineigh,iatom)
            m = m - 1
          end do
          tmp(m+1,ineigh,iatom) = key
        end do
      end do
    end do

    kmax = max(1, maxval(den_nat))
    if (allocated(den_atoms)) deallocate (den_atoms)
    allocate (den_atoms(kmax,neigh_max,natoms))
    den_atoms = 0
    den_atoms(:,:,:) = tmp(1:kmax,:,:)
    deallocate (tmp)

    if (allocated(den_offs)) deallocate (den_offs)
    if (allocated(den_len)) deallocate (den_len)
    allocate (den_offs(kmax,neigh_max,natoms))
    allocate (den_len(neigh_max,natoms))
    den_offs = 0
    den_len = 0
    do iatom = 1, natoms
      do ineigh = 1, neighn(iatom)
        n = 0
        do k = 1, den_nat(ineigh,iatom)
          den_offs(k,ineigh,iatom) = n
          n = n + nssh(imass(den_atoms(k,ineigh,iatom)))
        end do
        den_len(ineigh,iatom) = n
      end do
    end do
    lmax = max(1, maxval(den_len))

    realloc = .not. allocated(den_or)
    if (.not. realloc) then
      realloc = size(den_or,1) .lt. lmax .or. size(den_or,2) .ne. numorb_max &
        & .or. size(den_or,4) .ne. neigh_max .or. size(den_or,5) .ne. natoms
    end if
    if (realloc) then
      if (allocated(den_or)) deallocate (den_or)
      if (allocated(den_sh)) deallocate (den_sh)
      allocate (den_or(lmax,numorb_max,numorb_max,neigh_max,natoms))
      allocate (den_sh(lmax,nsh_max,nsh_max,neigh_max,natoms))
      den_kmax = kmax
    end if

    gh_local = .true.
    ghs_ok = .false.
    if (gh_local) then
      n = lmax
    else
      n = nssh_tot
    end if
    realloc = .not. allocated(g_h)
    if (.not. realloc) then
      realloc = size(g_h,1) .ne. n .or. size(g_h,2) .ne. numorb_max &
        & .or. size(g_h,4) .ne. neigh_max .or. size(g_h,5) .ne. natoms
    end if
    if (realloc) then
      if (allocated(g_h)) deallocate (g_h)
      allocate (g_h(n,numorb_max,numorb_max,neigh_max,natoms))
    end if

  contains

    subroutine add(katom, jn, ia)
      integer, intent(in) :: katom, jn, ia
      integer :: q
      do q = 1, den_nat(jn,ia)
        if (tmp(q,jn,ia) .eq. katom) return
      end do
      den_nat(jn,ia) = den_nat(jn,ia) + 1
      tmp(den_nat(jn,ia),jn,ia) = katom
    end subroutine add

  end subroutine build_den_slots

  integer function den_off(katom, ineigh, iatom)
    integer, intent(in) :: katom, ineigh, iatom
    integer :: k
    den_off = -huge(1)/2
    do k = 1, den_nat(ineigh,iatom)
      if (den_atoms(k,ineigh,iatom) .eq. katom) then
        den_off = den_offs(k,ineigh,iatom)
        return
      end if
    end do
  end function den_off

  integer function gh_off(katom, ineigh, iatom)
    use M_system, only: get_shell_ofatom_issh
    integer, intent(in) :: katom, ineigh, iatom
    if (gh_local) then
      gh_off = den_off(katom, ineigh, iatom)
    else
      gh_off = get_shell_ofatom_issh(katom,1) - 1
    end if
  end function gh_off

end module M_denslot
