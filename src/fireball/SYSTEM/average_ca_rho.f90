! This routine calculates the average densities with charge transfer.
! imode = 0: normal. En Kscf=1 ensamblado completo + tabulacion de den_or/den_sh/denij/deni;
!            en Kscf>1 (si iscf_fast=1) reconstruccion por contraccion de las tablas con Qin,
!            sin llamadas a doscentros/trescentros (Speed up SCF loop, seccion 4 del tex).
!            La reconstruccion NO actualiza los arrays de derivadas (rhop_*, arhop_*), que solo
!            consumen las rutinas de fuerzas tras converger el SCF.
! imode = 1: fuerza el ensamblado completo (refresh de derivadas antes de getforces).
subroutine average_ca_rho (imode)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_system, only: iforce, xc_overtol, natoms, ratom, imass, neigh_max, Kscf, neigh_b, neigh_j, neighn, neigh_comb, neigh_comj, &
    & neigh_comm, neigh_comn, neigh_back, numorb_max, Qin, rho_off, rhoij_off, sm_mat, spm_mat, rho_on, arho_on, rhoi_on, &
    & arhoi_on, arhop_on, rhop_on, arhoij_off, arho_off, arhopij_off, arhop_off, rhop_off, rhopij_off, xl, &
    & den_or, den_sh, denij_or, denij_sh, deni_or, deni_sh, iscf_fast, &
    & neigh_self
  use M_fdata, only: nssh, num_orb, nsh_max, TWOCENTER_OVERLAPS, TWOCENTER_DEN_L, TWOCENTER_DEN_R, TWOCENTER_DEN_A, &
    & TWOCENTER_DENS_L, TWOCENTER_DENS_R, TWOCENTER_DENS_A
  use M_pairzero, only: zero_pair_orb, zero_pair_sh
  use M_denslot, only: den_off, den_nat, den_atoms, den_offs, den_len
  implicit none
  integer, intent(in) :: imode
  integer iatom
  integer ibeta
  integer imu
  integer in1
  integer in2
  integer in3
  integer indna
  integer ineigh
  integer interaction
  integer interaction0
  integer inu
  integer isorp, ialp
  integer issh
  integer jatom
  integer jneigh
  integer jbeta
  integer jssh
  integer mbeta
  integer mneigh
  integer gsh, gsh2
  integer jslot
  integer matom
  ! den_or/den_sh verification
  logical, parameter :: debug_den = .false.
  integer nloc
  real(dp) val, err_on, err_off, err_sh
  real(dp), allocatable :: qloc(:)
  real(dp) cost
  real(dp) x
  real(dp) y
  real(dp), dimension (3, 3, 3) :: deps
  real(dp), dimension (3, 3) :: eps
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: r21
  real(dp), dimension (3) :: rhat
  ! crystaline matrices
  real(dp), dimension (numorb_max, numorb_max) :: rho_2c
  real(dp), dimension (numorb_max, numorb_max) :: rhoi_2c
  ! molecular spehrical matrices
  real(dp), dimension (numorb_max, numorb_max) :: rhomx
  real(dp), dimension (3, numorb_max, numorb_max) :: rhompx
  real(dp), dimension (nsh_max, nsh_max) :: rhom_2c
  real(dp), dimension (nsh_max, nsh_max) :: rhomi_2c
  real(dp), dimension (3, nsh_max, nsh_max) :: rhomp_2c
  real(dp), dimension (:, :, :, :), allocatable :: rhom_3c
  real(dp), dimension (nsh_max, nsh_max) :: rhomm
  real(dp), dimension (3, nsh_max, nsh_max) :: rhompm
  real(dp), dimension (3) :: rnabc
  real(dp), dimension (3) :: rna
  real(dp), dimension (3) :: sighat
  real(dp), dimension (nsh_max, nsh_max) :: sm
  real(dp), dimension (3, nsh_max, nsh_max) :: spm
  real(dp) :: st, dst
  !
  real(dp) rho_modified

  ! Fast path: en Kscf>1 todas las integrales ya estan tabuladas (Kscf=1); las densidades
  ! son lineales en Q, asi que basta contraer las tablas con las cargas actuales.
  if (imode .eq. 0 .and. Kscf .gt. 1 .and. iscf_fast .eq. 1) then
    call rebuild_rho_from_tables ()
    return
  end if

  rhomx=0.0_dp
  rhompx=0.0_dp

  allocate (rhom_3c (nsh_max, nsh_max, neigh_max, natoms))

  if (Kscf .eq. 1) sm_mat = 0.0_dp
  if (Kscf .eq. 1 .and. iforce .eq. 1) spm_mat = 0.0_dp
  ! N^gamma_munu and M^gamma_alphabeta are charge-independent: fill only at Kscf=1
  if (Kscf .eq. 1) then
    call zero_pair_orb(den_or)
    call zero_pair_sh(den_sh)
    call zero_pair_orb(denij_or)
    call zero_pair_sh(denij_sh)
    deni_or = 0.0_dp
    deni_sh = 0.0_dp
  end if
  
  !   -----  ON SITE PART  ------
  ! We assemble on-site density matrices
  ! <mu i| rho_i^o | nu i>  ......  rhoi0_on; arhoi0_on
  ! <mu i| rho_j | nu i>    ......  rho_on; arho_on

  arho_on   = 0.0_dp
  arhoi_on  = 0.0_dp
  rho_on    = 0.0_dp
  rhoi_on   = 0.0_dp
  ! forces
  arhop_on = 0.0_dp
  rhop_on  = 0.0_dp

  do iatom = 1,natoms
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)

    rho_2c   = 0.0_dp
    rhoi_2c  = 0.0_dp
    rhom_2c   = 0.0_dp
    rhomi_2c  = 0.0_dp
    ! spherical overlap <i,mu| i,nu>
    y = 0.0_dp
    in2 = in1
    isorp = 0
    interaction0 = TWOCENTER_OVERLAPS
    in3 = in2
    sighat = 0.0_dp
    eps = 0.0_dp

    do issh = 1,3
      eps(issh,issh) = 1.0_dp
    enddo
    call doscentrosS (interaction0, isorp, iforce, in1, in2, in3, y, eps, sm, spm)
    ! store the raw on-site spherical overlap in the self-neighbor slot of sm_mat
    ! (used by stationary_charges to build dn_bar/dQ on-site)
    if (Kscf .eq. 1) then
      matom = neigh_self(iatom)
      do jssh = 1, nssh(in1)
        do issh = 1, nssh(in1)
          sm_mat(issh,jssh,matom,iatom) = sm(issh,jssh)
        end do
      end do
    end if

    do ineigh = 1, neighn(iatom)
      rhomp_2c  = 0.0_dp
      mbeta = neigh_b(ineigh,iatom)
      jatom = neigh_j(ineigh,iatom)
      r2(:) = ratom(:,jatom) + xl(:,mbeta)
      in2 = imass(jatom)
      r21(:) = r2(:) - r1(:)
      y = sqrt(r21(1)*r21(1) + r21(2)*r21(2) + r21(3)*r21(3))

      if (y .lt. 1.0e-05_dp) then
        sighat(1) = 0.0_dp
        sighat(2) = 0.0_dp
        sighat(3) = 1.0_dp
      else
        sighat(:) = r21(:)/y
      end if
 
      call epsilon (r2, sighat, eps)
      call deps2cent (r1, r2, eps, deps)

      ! CALL DOSCENTROS AND GET VXC FOR ATM CASE - AVERAGE DENSITY APPROXIMATION
      interaction = TWOCENTER_DEN_A
      interaction0 = TWOCENTER_DENS_A
      if (iatom .eq. jatom .and. mbeta .eq. 0) then
        in3 = in1
        do isorp = 1, nssh(in2)
          call doscentros (interaction, isorp, iforce, in1, in2, in3, y, eps, deps, rhomx, rhompx)
          call doscentrosS (interaction0, isorp, iforce, in1, in2, in3, y, eps, rhomm, rhompm)
          do inu = 1, num_orb(in1)
            do imu = 1, num_orb(in3)
              ! scf atomic density term
              rhoi_on(imu,inu,iatom) = rhoi_on(imu,inu,iatom) + rhomx(imu,inu)*Qin(isorp,jatom)
              rhoi_2c(imu,inu) = rhoi_2c(imu,inu) + rhomx(imu,inu)*Qin(isorp,jatom)
              ! scf onsite density term
              rho_on(imu,inu,iatom) = rho_on(imu,inu,iatom) + rhomx(imu,inu)*Qin(isorp,jatom)
              rho_2c(imu,inu) = rho_2c(imu,inu) + rhomx(imu,inu)*Qin(isorp,jatom)
            end do
          end do
          do inu = 1, nssh(in1)
            do imu = 1, nssh(in3)
              rhom_2c(imu,inu) = rhom_2c(imu,inu) + rhomm(imu,inu)*Qin(isorp,jatom)
              rhomi_2c(imu,inu) = rhomi_2c(imu,inu) + rhomm(imu,inu)*Qin(isorp,jatom)
            end do   ! endo imu
          end do   ! enddo inu
          if (Kscf .eq. 1) then
            gsh = den_off(jatom,matom,iatom) + isorp
            matom = neigh_self(iatom)
            do inu = 1, num_orb(in1)
              do imu = 1, num_orb(in3)
                den_or(gsh,imu,inu,matom,iatom) = den_or(gsh,imu,inu,matom,iatom) + rhomx(imu,inu)
                ! pieza self (jatom=iatom): indice de shell local isorp
                deni_or(isorp,imu,inu,iatom) = deni_or(isorp,imu,inu,iatom) + rhomx(imu,inu)
              end do
            end do
            do inu = 1, nssh(in1)
              do imu = 1, nssh(in3)
                den_sh(gsh,imu,inu,matom,iatom) = den_sh(gsh,imu,inu,matom,iatom) + rhomm(imu,inu)
                deni_sh(isorp,imu,inu,iatom) = deni_sh(isorp,imu,inu,iatom) + rhomm(imu,inu)
              end do
            end do
          end if
        end do   ! endo do isorp
      else
        in3 = in1
        do isorp = 1, nssh(in2)
          call doscentros (interaction, isorp, iforce, in1, in2, in3, y, eps, deps, rhomx, rhompx)
          call doscentrosS (interaction0, isorp, iforce, in1, in2, in3, y, eps, rhomm, rhompm)
          do inu = 1, num_orb(in1)
            do imu = 1, num_orb(in3)
              rho_on(imu,inu,iatom) = rho_on(imu,inu,iatom) + rhomx(imu,inu)*Qin(isorp,jatom)
              rho_2c(imu,inu) = rho_2c(imu,inu) + rhomx(imu,inu)*Qin(isorp,jatom)
              rhop_on(:,imu,inu,ineigh,iatom) = rhop_on(:,imu,inu,ineigh,iatom) + rhompx(:,imu,inu)*Qin(isorp,jatom)
            end do 
          end do 
          ! spherical symetric
          do inu = 1, nssh(in1)
            do imu = 1, nssh(in3)
              rhom_2c(imu,inu) = rhom_2c(imu,inu) + rhomm(imu,inu)*Qin(isorp,jatom)
              rhomp_2c(:,imu,inu) = rhomp_2c(:,imu,inu) +  rhompm(:,imu,inu)*Qin(isorp,jatom)
            end do
          end do
          if (Kscf .eq. 1) then
            gsh = den_off(jatom,matom,iatom) + isorp
            matom = neigh_self(iatom)
            do inu = 1, num_orb(in1)
              do imu = 1, num_orb(in3)
                den_or(gsh,imu,inu,matom,iatom) = den_or(gsh,imu,inu,matom,iatom) + rhomx(imu,inu)
              end do
            end do
            do inu = 1, nssh(in1)
              do imu = 1, nssh(in3)
                den_sh(gsh,imu,inu,matom,iatom) = den_sh(gsh,imu,inu,matom,iatom) + rhomm(imu,inu)
              end do
            end do
          end if
        end do   !isorp
      end if   ! end if (iatom.eq.jatom)
      ! Now assemble the derivative average density using the density pieces from above.
      do issh = 1,nssh(in1)
        do jssh = 1,nssh(in1)
          if(abs(sm(issh,jssh)) .lt. xc_overtol) then
            if (sm(issh,jssh) .gt. 0.0_dp) then
              sm(issh,jssh) =  xc_overtol
            else
              sm(issh,jssh) =  -1.0_dp*xc_overtol
            endif
          endif
          arhop_on(:,issh,jssh,ineigh,iatom) =  arhop_on(:,issh,jssh,ineigh,iatom) &
          &     + ( rhomp_2c(:,issh,jssh)*sm(issh,jssh) - rhom_2c(issh,jssh)*spm(:,issh,jssh) ) / ( sm(issh,jssh)*sm(issh,jssh) )
        enddo   ! do jssh
      enddo   ! do issh
    end do   ! end do ineigh

    ! We assemble the average density in molecular coordinates.  The average density is used later in the exchange-correlation energy, potential, corresponding derivatives.
    ! Now assemble the average density using the density pieces from above. Loop over shells.
    do issh = 1,nssh(in1)
      do jssh = 1,nssh(in1)
        if(abs(sm(issh,jssh)) .lt. xc_overtol) then
          if (sm(issh,jssh) .gt. 0.0_dp) then
            sm(issh,jssh) =  xc_overtol
          else
            sm(issh,jssh) =  -1.0_dp*xc_overtol
          endif
        endif
        arho_on(issh,jssh,iatom) = (arho_on(issh,jssh,iatom)  + rhom_2c(issh,jssh) / sm(issh,jssh))
        arhoi_on(issh,jssh,iatom) = (arhoi_on(issh,jssh,iatom) + rhomi_2c(issh,jssh) / sm(issh,jssh))
      enddo   ! do jssh
    enddo   ! do issh
  enddo   ! end do iatom
  !   -----  OFF SITE PART  ------
  ! We assemble off-site density matrices
  ! <mu i| (rho_i+rho_j) | nu j>  ......  rhoij_off; arhoij_off
  ! <mu i| rho_k | nu j>   ......  rho_off; arho_off
  ! Initialize arrays to zero.
  arhoij_off  = 0.0_dp
  arhopij_off = 0.0_dp
  arho_off   = 0.0_dp
  arhop_off  = 0.0_dp
  rho_off = 0.0_dp
  rhop_off = 0.0_dp
  rhoij_off = 0.0_dp
  rhopij_off = 0.0_dp
  rhom_3c = 0.0_dp

  !    T H R E E - C E N T E R   P A R T
  do ialp = 1, natoms
    rna(:) = ratom(:,ialp)
    indna = imass(ialp)
    do ineigh = 1, neigh_comn(ialp)
      mneigh = neigh_comm(ineigh,ialp)
      if (mneigh .ne. 0) then
        iatom = neigh_comj(1,ineigh,ialp)
        ibeta = neigh_comb(1,ineigh,ialp)
        r1(:) = ratom(:,iatom) + xl(:,ibeta)
        in1 = imass(iatom)
        jatom = neigh_comj(2,ineigh,ialp)
        jbeta = neigh_comb(2,ineigh,ialp)
        r2(:) = ratom(:,jatom) + xl(:,jbeta)
        in2 = imass(jatom)
        jneigh = neigh_back(iatom,mneigh)
        r21(:) = r2(:) - r1(:)
        y = sqrt(r21(1)*r21(1) + r21(2)*r21(2) + r21(3)*r21(3))
        if (y .lt. 1.0e-05_dp) then
          sighat(1) = 0.0_dp
          sighat(2) = 0.0_dp
          sighat(3) = 1.0_dp
        else
          sighat(:) = r21(:)/y
        end if
        rnabc(:) = rna(:) - (r1(:) + r21(:)/2.0_dp)
        x = sqrt(rnabc(1)**2 + rnabc(2)**2 + rnabc(3)**2)
        ! U17 causa 3 (J. Ortega): R = 0 -> limite desde una direccion fija
        ! perpendicular al enlace (el gradiente en el centro no depende de la
        ! direccion). Antes: rhat = 0 si x < 1e-5.
        if (x .lt. 1.0e-10_dp) then
          rhat = (/sighat(2), -sighat(1), 0.0_dp/)
          if (rhat(1)**2 + rhat(2)**2 .lt. 0.1_dp) rhat = (/0.0_dp, sighat(3), -sighat(2)/)
          rhat = rhat/sqrt(rhat(1)**2 + rhat(2)**2 + rhat(3)**2)
          x = 1.0e-10_dp
          rnabc = x*rhat
        else
          rhat(:) = rnabc(:)/x
        end if
        cost = sighat(1)*rhat(1) + sighat(2)*rhat(2) + sighat(3)*rhat(3)
        call epsilon (rhat, sighat, eps)
        interaction = 3
        do isorp = 1, nssh(indna)
          call trescentros (interaction, isorp, in1, in2, indna, x, y, cost, eps, rhomx)
          call trescentrosS (isorp, in1, in2, indna, x, y, cost, rhomm)
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              rho_off(imu,inu,mneigh,iatom) = rho_off(imu,inu,mneigh,iatom) + rhomx(imu,inu)*Qin(isorp,ialp)
              rho_off(inu,imu,jneigh,jatom) = rho_off(imu,inu,mneigh,iatom)
            end do
          end do
          do inu = 1, nssh(in2)
            do imu = 1, nssh(in1)
              rhom_3c(imu,inu,mneigh,iatom) = rhom_3c(imu,inu,mneigh,iatom) + rhomm(imu,inu)*Qin(isorp,ialp)
              rhom_3c(inu,imu,jneigh,jatom) = rhom_3c(imu,inu,mneigh,iatom)
            end do
          end do
          if (Kscf .eq. 1) then
            gsh = den_off(ialp,mneigh,iatom) + isorp
            gsh2 = den_off(ialp,jneigh,jatom) + isorp
            do inu = 1, num_orb(in2)
              do imu = 1, num_orb(in1)
                den_or(gsh,imu,inu,mneigh,iatom) = den_or(gsh,imu,inu,mneigh,iatom) + rhomx(imu,inu)
                den_or(gsh2,inu,imu,jneigh,jatom) = den_or(gsh,imu,inu,mneigh,iatom)
              end do
            end do
            do inu = 1, nssh(in2)
              do imu = 1, nssh(in1)
                den_sh(gsh,imu,inu,mneigh,iatom) = den_sh(gsh,imu,inu,mneigh,iatom) + rhomm(imu,inu)
                den_sh(gsh2,inu,imu,jneigh,jatom) = den_sh(gsh,imu,inu,mneigh,iatom)
              end do
            end do
          end if
        end do   ! do isorp
      end if
    end do   ! end do neigh_comn(ialp)
  end do    ! end do ialp
  !      T W O - C E N T E R   P A R T
  do iatom = 1, natoms
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      mbeta = neigh_b(ineigh,iatom)
      jatom = neigh_j(ineigh,iatom)
      r2(:) = ratom(:,jatom) + xl(:,mbeta)
      in2 = imass(jatom)
      jslot = nsh_max
      if (jatom .eq. iatom) jslot = 0
      if (iatom .eq. jatom .and. mbeta .eq. 0) then
         ! Do nothing here - special case. Interaction already calculated in on-site
         ! stuff, i.e. assemble_olsxc_on.f90 We calculate only off diagonal elements here.
      else
        r21(:) = r2(:) - r1(:)
        y = sqrt(r21(1)*r21(1) + r21(2)*r21(2) + r21(3)*r21(3))
        if (y .lt. 1.0e-05_dp) then
          sighat(1) = 0.0_dp
          sighat(2) = 0.0_dp
          sighat(3) = 1.0_dp
        else
          sighat(:) = r21(:)/y
        end if
        call epsilon (r2, sighat, eps)
        call deps2cent (r1, r2, eps, deps)
        interaction = TWOCENTER_DEN_L
        interaction0 = TWOCENTER_DENS_L
        in3 = in1
        rhom_2c = 0.0_dp
        rhomp_2c = 0.0_dp
        do isorp = 1, nssh(in3)
          call doscentros (interaction, isorp, iforce, in1, in3, in2, y, eps, deps, rhomx, rhompx)
          call doscentrosS (interaction0, isorp, iforce, in1, in3, in2, y, eps, rhomm, rhompm)
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              rhoij_off(imu,inu,ineigh,iatom) = rhoij_off(imu,inu,ineigh,iatom)        + rhomx(imu,inu)*Qin(isorp,iatom)
              rhopij_off(:,imu,inu,ineigh,iatom) =  rhopij_off(:,imu,inu,ineigh,iatom) + rhompx(:,imu,inu)*Qin(isorp,iatom)
              rho_off(imu,inu,ineigh,iatom)      = rho_off(imu,inu,ineigh,iatom)       + rhomx(imu,inu)*Qin(isorp,iatom)
              rhop_off(:,imu,inu,ineigh,iatom)   =  rhop_off(:,imu,inu,ineigh,iatom)   + rhompx(:,imu,inu)*Qin(isorp,iatom)
            end do
          end do
          do inu = 1, nssh(in2)
            do imu = 1, nssh(in1)
              rhom_2c(imu,inu) = rhom_2c(imu,inu) + rhomm(imu,inu)*Qin(isorp,iatom)
              rhomp_2c(:,imu,inu) = rhomp_2c(:,imu,inu) + rhompm(:,imu,inu)*Qin(isorp,iatom)
            end do
          end do
          if (Kscf .eq. 1) then
            gsh = den_off(iatom,ineigh,iatom) + isorp
            do inu = 1, num_orb(in2)
              do imu = 1, num_orb(in1)
                den_or(gsh,imu,inu,ineigh,iatom) = den_or(gsh,imu,inu,ineigh,iatom) + rhomx(imu,inu)
                denij_or(isorp,imu,inu,ineigh,iatom) = denij_or(isorp,imu,inu,ineigh,iatom) + rhomx(imu,inu)
              end do
            end do
            do inu = 1, nssh(in2)
              do imu = 1, nssh(in1)
                den_sh(gsh,imu,inu,ineigh,iatom) = den_sh(gsh,imu,inu,ineigh,iatom) + rhomm(imu,inu)
                denij_sh(isorp,imu,inu,ineigh,iatom) = denij_sh(isorp,imu,inu,ineigh,iatom) + rhomm(imu,inu)
              end do
            end do
          end if
        end do

        interaction = TWOCENTER_DEN_R
        interaction0 = TWOCENTER_DENS_R
        in3 = in2
        do isorp = 1, nssh(in3)
          call doscentros (interaction, isorp, iforce, in1, in3, in2, y, eps, deps, rhomx, rhompx)
          call doscentrosS (interaction0, isorp, iforce, in1, in3, in2, y, eps, rhomm, rhompm)
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              rhoij_off(imu,inu,ineigh,iatom) = rhoij_off(imu,inu,ineigh,iatom) + rhomx(imu,inu)*Qin(isorp,jatom)
              rhopij_off(:,imu,inu,ineigh,iatom) =  rhopij_off(:,imu,inu,ineigh,iatom)  + rhompx(:,imu,inu)*Qin(isorp,jatom)
              rho_off(imu,inu,ineigh,iatom) =  rho_off(imu,inu,ineigh,iatom) + rhomx(imu,inu)*Qin(isorp,jatom)
              rhop_off(:,imu,inu,ineigh,iatom) = rhop_off(:,imu,inu,ineigh,iatom) + rhompx(:,imu,inu)*Qin(isorp,jatom)
            end do
          end do
          do inu = 1, nssh(in2)
            do imu = 1, nssh(in1)
              rhom_2c(imu,inu) = rhom_2c(imu,inu) + rhomm(imu,inu)*Qin(isorp,jatom)
              rhomp_2c(:,imu,inu) =  rhomp_2c(:,imu,inu) + rhompm(:,imu,inu)*Qin(isorp,jatom)
            end do
          end do
          if (Kscf .eq. 1) then
            gsh = den_off(jatom,ineigh,iatom) + isorp
            do inu = 1, num_orb(in2)
              do imu = 1, num_orb(in1)
                den_or(gsh,imu,inu,ineigh,iatom) = den_or(gsh,imu,inu,ineigh,iatom) + rhomx(imu,inu)
                denij_or(jslot+isorp,imu,inu,ineigh,iatom) = denij_or(jslot+isorp,imu,inu,ineigh,iatom) + rhomx(imu,inu)
              end do
            end do
            do inu = 1, nssh(in2)
              do imu = 1, nssh(in1)
                den_sh(gsh,imu,inu,ineigh,iatom) = den_sh(gsh,imu,inu,ineigh,iatom) + rhomm(imu,inu)
                denij_sh(jslot+isorp,imu,inu,ineigh,iatom) = denij_sh(jslot+isorp,imu,inu,ineigh,iatom) + rhomm(imu,inu)
              end do
            end do
          end if
        end do
        if (Kscf .eq. 1) then
          isorp = 0
          interaction0 = 20
          in3 = in2
          call doscentrosS (interaction0, isorp, iforce, in1, in2, in3, y, eps, sm, spm)
          do inu = 1, nssh(in2)
            do imu = 1, nssh(in1)
              sm_mat(imu,inu,ineigh,iatom) = sm(imu,inu)
              if (iforce .eq. 1) spm_mat(:,imu,inu,ineigh,iatom) = spm(:,imu,inu)
            end do
          end do
        else
          do inu = 1, nssh(in2)
            do imu = 1, nssh(in1)
              sm(imu, inu) = sm_mat(imu, inu, ineigh, iatom)
              spm(:, imu, inu) = spm_mat(:, imu, inu, ineigh, iatom)
            end do
          end do
        end if
        rho_modified= 0.d0
     
        do issh = 1, nssh(in1)
          do jssh = 1, nssh(in2)
            st = sqrt(sm(issh,jssh)**2 + xc_overtol**2)
            dst = sm(issh,jssh)/st
            arhoij_off(issh,jssh,ineigh,iatom) =  arhoij_off(issh,jssh,ineigh,iatom) +  rhom_2c(issh,jssh)/st
            arhopij_off(:,issh,jssh,ineigh,iatom) = arhopij_off(:,issh,jssh,ineigh,iatom)  + (rhomp_2c(:,issh,jssh)*st - rhom_2c(issh,jssh)*dst*spm(:,issh,jssh)) /(st*st)
            rho_modified=rhom_3c(issh,jssh,ineigh,iatom)/st
            arho_off(issh,jssh,ineigh,iatom) =  arho_off(issh,jssh,ineigh,iatom)  + rhom_2c(issh,jssh)/st + rho_modified
            arhop_off(:,issh,jssh,ineigh,iatom) = arhop_off(:,issh,jssh,ineigh,iatom) + (rhomp_2c(:,issh,jssh)*st - rhom_2c(issh,jssh)*dst*spm(:,issh,jssh)) /(st*st)
          end do   
        end do   
      end if
    end do   ! do ineigh
  end do    ! do iatom

  ! Verification: contract den_or/den_sh with current Qin and compare with the
  ! densities assembled above. At Kscf>1 this also validates that the Kscf=1
  ! cached integrals are charge-independent.
  if (debug_den) then
    allocate (qloc(size(den_or,1)))
    err_on = 0.0_dp
    err_off = 0.0_dp
    err_sh = 0.0_dp
    do iatom = 1, natoms
      in1 = imass(iatom)
      matom = neigh_self(iatom)
      do ineigh = 1, neighn(iatom)
        jatom = neigh_j(ineigh,iatom)
        mbeta = neigh_b(ineigh,iatom)
        in2 = imass(jatom)
        if (iatom .eq. jatom .and. mbeta .eq. 0) then
          call load_qloc(matom, iatom, qloc, nloc)
          do inu = 1, num_orb(in1)
            do imu = 1, num_orb(in1)
              val = dot_product(den_or(1:nloc,imu,inu,matom,iatom), qloc(1:nloc))
              err_on = max(err_on, abs(val - rho_on(imu,inu,iatom)))
            end do
          end do
        else
          call load_qloc(ineigh, iatom, qloc, nloc)
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              val = dot_product(den_or(1:nloc,imu,inu,ineigh,iatom), qloc(1:nloc))
              err_off = max(err_off, abs(val - rho_off(imu,inu,ineigh,iatom)))
            end do
          end do
          do jssh = 1, nssh(in2)
            do issh = 1, nssh(in1)
              val = dot_product(den_sh(1:nloc,issh,jssh,ineigh,iatom), qloc(1:nloc))
              err_sh = max(err_sh, abs(val - arho_off(issh,jssh,ineigh,iatom)*sm_mat(issh,jssh,ineigh,iatom)))
            end do
          end do
        end if
      end do
    end do
    write (*,'(A,I3,3(A,ES12.4))') ' DEN_CHECK Kscf=', Kscf, '  max|N.Q-rho_on|=', err_on, &
      & '  max|N.Q-rho_off|=', err_off, '  max|M.Q-n_sh_off|=', err_sh
  end if

  deallocate (rhom_3c)
  return

contains

  ! Reconstruye todas las densidades de valor contrayendo las tablas Kscf=1 con Qin.
  ! Reproduce exactamente (salvo redondeo por orden de suma) el ensamblado completo:
  !   rho_on    = den_or(:, :, :, matom) . Qg          rhoi_on   = deni_or . Qin(:,iatom)
  !   arho_on   = (den_sh(matom) . Qg)/sm              arhoi_on  = (deni_sh . Qin)/sm
  !   rho_off   = den_or . Qg   (2c L+R + 3c)          rhoij_off = denij_or . Qg  (solo 2c)
  !   arho_off  = (den_sh . Qg)/sm                     arhoij_off= (denij_sh . Qg)/sm
  ! con el mismo clamp de sm por xc_overtol que el camino completo. Los arrays de
  ! derivadas (rhop_*, arhop_*) NO se tocan: se refrescan con imode=1 antes de las fuerzas.
  subroutine rebuild_rho_from_tables ()
    integer kiatom, kineigh, kjatom, kmbeta, kin1, kin2, kimu, kinu, kissh, kjssh, kmatom, kn
    real(dp), dimension (size(den_or,1)) :: Qg
    real(dp) smval, dsum

    rho_on = 0.0_dp
    rhoi_on = 0.0_dp
    arho_on = 0.0_dp
    arhoi_on = 0.0_dp
    rho_off = 0.0_dp
    rhoij_off = 0.0_dp
    arho_off = 0.0_dp
    arhoij_off = 0.0_dp

    do kiatom = 1, natoms
      kin1 = imass(kiatom)
      kmatom = neigh_self(kiatom)
      call load_qloc(kmatom, kiatom, Qg, kn)
      do kinu = 1, num_orb(kin1)
        do kimu = 1, num_orb(kin1)
          rho_on(kimu,kinu,kiatom) = dot_product(den_or(1:kn,kimu,kinu,kmatom,kiatom), Qg(1:kn))
          rhoi_on(kimu,kinu,kiatom) = dot_product(deni_or(1:nssh(kin1),kimu,kinu,kiatom), Qin(1:nssh(kin1),kiatom))
        end do
      end do
      do kjssh = 1, nssh(kin1)
        do kissh = 1, nssh(kin1)
          smval = sm_mat(kissh,kjssh,kmatom,kiatom)
          if (abs(smval) .lt. xc_overtol) then
            if (smval .gt. 0.0_dp) then
              smval = xc_overtol
            else
              smval = -xc_overtol
            end if
          end if
          arho_on(kissh,kjssh,kiatom) = dot_product(den_sh(1:kn,kissh,kjssh,kmatom,kiatom), Qg(1:kn))/smval
          arhoi_on(kissh,kjssh,kiatom) = dot_product(deni_sh(1:nssh(kin1),kissh,kjssh,kiatom), Qin(1:nssh(kin1),kiatom))/smval
        end do
      end do
      do kineigh = 1, neighn(kiatom)
        kmbeta = neigh_b(kineigh,kiatom)
        kjatom = neigh_j(kineigh,kiatom)
        if (kiatom .eq. kjatom .and. kmbeta .eq. 0) cycle
        kin2 = imass(kjatom)
        call load_qloc(kineigh, kiatom, Qg, kn)
        do kinu = 1, num_orb(kin2)
          do kimu = 1, num_orb(kin1)
            rho_off(kimu,kinu,kineigh,kiatom) = dot_product(den_or(1:kn,kimu,kinu,kineigh,kiatom), Qg(1:kn))
            rhoij_off(kimu,kinu,kineigh,kiatom) = dot_product(denij_or(1:nssh(kin1),kimu,kinu,kineigh,kiatom), &
              & Qin(1:nssh(kin1),kiatom))
            if (kjatom .ne. kiatom) rhoij_off(kimu,kinu,kineigh,kiatom) = rhoij_off(kimu,kinu,kineigh,kiatom) &
              & + dot_product(denij_or(nsh_max+1:nsh_max+nssh(kin2),kimu,kinu,kineigh,kiatom), Qin(1:nssh(kin2),kjatom))
          end do
        end do
        do kjssh = 1, nssh(kin2)
          do kissh = 1, nssh(kin1)
            smval = sm_mat(kissh,kjssh,kineigh,kiatom)
            smval = sqrt(smval**2 + xc_overtol**2)
            arho_off(kissh,kjssh,kineigh,kiatom) = dot_product(den_sh(1:kn,kissh,kjssh,kineigh,kiatom), Qg(1:kn))/smval
            dsum = dot_product(denij_sh(1:nssh(kin1),kissh,kjssh,kineigh,kiatom), Qin(1:nssh(kin1),kiatom))
            if (kjatom .ne. kiatom) dsum = dsum &
              & + dot_product(denij_sh(nsh_max+1:nsh_max+nssh(kin2),kissh,kjssh,kineigh,kiatom), Qin(1:nssh(kin2),kjatom))
            arhoij_off(kissh,kjssh,kineigh,kiatom) = dsum/smval
          end do
        end do
      end do
    end do
  end subroutine rebuild_rho_from_tables

  subroutine load_qloc (jn, ia, ql, nl)
    integer, intent(in) :: jn, ia
    real(dp), intent(out) :: ql(:)
    integer, intent(out) :: nl
    integer ks, ka, ko
    nl = den_len(jn,ia)
    do ks = 1, den_nat(jn,ia)
      ka = den_atoms(ks,jn,ia)
      ko = den_offs(ks,jn,ia)
      ql(ko+1:ko+nssh(imass(ka))) = Qin(1:nssh(imass(ka)),ka)
    end do
  end subroutine load_qloc

end subroutine average_ca_rho
