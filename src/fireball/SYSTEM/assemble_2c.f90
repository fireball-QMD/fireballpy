! This routine assembles all of the two-center and degenerate two-center interactions.
subroutine assemble_2c ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2
  use M_system, only: iforce, iqout, idipole, natoms, ratom, imass, dip, dipp, neigh_b, neigh_j, neighn, neigh_self, numorb_max, sp_mat, &
    & tp_mat, dipcm, dippcm, dippc, s_mat, t_mat, vna, dipc, xl, neigh_back
  use M_fdata, only: num_orb, TWOCENTER_OVERLAP, TWOCENTER_VNA_L, TWOCENTER_VNA_R, TWOCENTER_VNA_A, TWOCENTER_DIP_Z, &
    & TWOCENTER_DIP_X, TWOCENTER_DIP_Y, TWOCENTER_KINETIC
  implicit none
  integer iatom
  integer jneigh
  real(dp) :: ssym
  real(dp), dimension (3) :: dsym
  real(dp), dimension (3, 3) :: dpsym
  integer imu
  integer in1
  integer in2
  integer in3
  integer ineigh
  integer interaction
  integer inu
  integer isorp
  integer jatom
  integer kforce
  integer matom
  integer mbeta
  integer ix
  integer iy
  integer iz
 
  real(dp) y
  real(dp), dimension (numorb_max, numorb_max) :: bcna
  real(dp), dimension (3, numorb_max, numorb_max) :: bcnapx
  real(dp), dimension (numorb_max, numorb_max) :: bcnax
  real(dp), dimension (3, 3, 3) :: deps
  real(dp), dimension (3, 3) :: eps
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: r21
  real(dp), dimension (3) :: sighat
  real(dp), dimension (numorb_max, numorb_max) :: sx
  real(dp), dimension (3, numorb_max, numorb_max) :: spx
  real(dp), dimension (numorb_max, numorb_max) :: tx
  real(dp), dimension (3, numorb_max, numorb_max) :: tpx
  real(dp), dimension (numorb_max, numorb_max) :: dipx
  real(dp), dimension (3, numorb_max, numorb_max) :: dippx

  vna = 0.0_dp
  s_mat = 0.0_dp
  t_mat = 0.0_dp
  sp_mat = 0.0_dp
  tp_mat = 0.0_dp
  dipcm = 0.0_dp
  dipc = 0.0_dp
  dippcm = 0.0_dp
  dippc = 0.0_dp

  do iatom = 1, natoms
    matom = neigh_self(iatom)
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom) 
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
 
      ! CALL DOSCENTROS AND GET S AND T
      ! ****************************************************************************
      isorp = 0
      interaction = TWOCENTER_OVERLAP
      in3 = in2
      call doscentros (interaction, isorp, iforce, in1, in2, in3, y, eps, deps, sx, spx)
 
      isorp = 0
      interaction = TWOCENTER_KINETIC
      in3 = in2
      call doscentros (interaction, isorp, iforce, in1, in2, in3, y, eps, deps, tx, tpx)
 
      ! Write s and t to appropriate arrays
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          s_mat(imu,inu,ineigh,iatom) = sx(imu,inu)
          t_mat(imu,inu,ineigh,iatom) = tx(imu,inu)
          if (iforce .eq. 1) then
            sp_mat(:,imu,inu,ineigh,iatom) = spx(:,imu,inu)
            tp_mat(:,imu,inu,ineigh,iatom) = tpx(:,imu,inu)
          end if
        end do
      end do

      isorp = 0
      kforce = 0           ! don't calculate forces here
      interaction = TWOCENTER_VNA_A
      in3 = in1
      call doscentros (interaction, isorp, kforce, in1, in2, in3, y, eps, deps, bcnax, bcnapx)
      do inu = 1, num_orb(in3)
        do imu = 1, num_orb(in1)
          vna(imu,inu,matom,iatom) =  vna(imu,inu,matom,iatom) + bcnax(imu,inu)*eq2
        end do
      end do
      ! CALL DOSCENTROS AND GET VNA FOR ONTOP CASE
      ! ****************************************************************************
      if (iatom .eq. jatom .and. mbeta .eq. 0) then
        ! Do nothing here - special case. Interaction already calculated in atm case.
      else
        isorp = 0
        interaction = TWOCENTER_VNA_L
        in3 = in2
        call doscentros (interaction, isorp, kforce, in1, in1, in3, y, eps, deps, bcnax, bcnapx)
        do inu = 1, num_orb(in3)
          do imu = 1, num_orb(in1)
            bcna(imu,inu) = bcnax(imu,inu)
          end do
        end do
        ! For the vna_ontopr case, the potential is in the second atom (jatom): Neutral atom piece
        isorp = 0
        interaction = TWOCENTER_VNA_R
        in3 = in2
        call doscentros (interaction, isorp, kforce, in1, in2, in3, y, eps, deps, bcnax, bcnapx)
        do inu = 1, num_orb(in3)
          do imu = 1, num_orb(in1)
            bcna(imu,inu) = bcna(imu,inu) + bcnax(imu,inu)
          end do
        end do
        ! Now put into vna.
        do inu = 1, num_orb(in3)
          do imu = 1, num_orb(in1)
            vna(imu,inu,ineigh,iatom) =  vna(imu,inu,ineigh,iatom) + bcna(imu,inu)*eq2
          end do
        end do
      end if ! End if for r1 .ne. r2 case


      ! JIMM: we read here the Z,Y,X dipole matrix elements and derivatives for the dipole long-range theory
      ! CALL DOSCENTROS AND GET DIP Z
      isorp = 0
      interaction = TWOCENTER_DIP_Z
      in3 = in2
      call doscentros (interaction, isorp, iforce, in1, in2, in3, y, eps, deps, dipx, dippx)
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          dip(imu,inu,ineigh,iatom) = dipx(imu,inu)
          dipcm(3,imu,inu) = dipx(imu,inu)
          if (iforce .eq. 1) then 
            dippcm(:,3,imu,inu) = dippx(:,imu,inu)
            dipp(:,imu,inu,ineigh,iatom) = dippx(:,imu,inu)
          end if ! end if iforce = 1
        end do
      end do

      if (idipole .eq. 1 .or. iqout .eq. 7) then

      ! CALL DOSCENTROS AND GET DIP Y
        isorp = 0
        interaction = TWOCENTER_DIP_Y
        in3 = in2
        call doscentrosDipY (interaction, isorp, in1, in2, in3, y, eps, deps, dipx, dippx)
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            dipcm(2,imu,inu) = dipx(imu,inu)
            if (iforce .eq. 1) dippcm(:,2,imu,inu) = dippx(:,imu,inu)
          end do
        end do

        ! CALL DOSCENTROS AND GET DIP X
        isorp = 0
        interaction = TWOCENTER_DIP_X
        in3 = in2
        call doscentrosDipX (interaction, isorp, in1, in2, in3, y, eps, deps, dipx, dippx)
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            dipcm(1,imu,inu) = dipx(imu,inu)
            if (iforce .eq. 1) dippcm(:,1,imu,inu)  = dippx(:,imu,inu)
          end do
        end do
        do ix = 1, 3
          do iy = 1, 3
            dipc(ix,:,:,ineigh,iatom) = dipc(ix,:,:,ineigh,iatom) + eps(ix,iy) *dipcm(iy,:,:)
          enddo
        enddo
        do ix = 1,3
          do iy = 1,3
            do iz = 1,3
              dippc(ix,iy,:,:,ineigh,iatom) = dippc(ix,iy,:,:,ineigh,iatom)+deps(ix,iy,iz)*dipcm(iz,:,:) + eps(iy,iz)*dippcm(ix,iz,:,:)
            enddo
          enddo
        enddo
      end if ! idipole = 1
    end do
  end do

  ! Symmetrize S and dipc of the ij and ji blocks
  if (idipole .eq. 1) then
    do iatom = 1, natoms
      in1 = imass(iatom)
      do ineigh = 1, neighn(iatom)
        jatom = neigh_j(ineigh,iatom)
        jneigh = neigh_back(iatom,ineigh)
        if (jatom .lt. iatom .or. (jatom .eq. iatom .and. jneigh .lt. ineigh)) cycle
        in2 = imass(jatom)
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            ssym = 0.5_dp*(s_mat(imu,inu,ineigh,iatom) + s_mat(inu,imu,jneigh,jatom))
            s_mat(imu,inu,ineigh,iatom) = ssym
            s_mat(inu,imu,jneigh,jatom) = ssym
            dsym(:) = 0.5_dp*(dipc(:,imu,inu,ineigh,iatom) + dipc(:,inu,imu,jneigh,jatom))
            dipc(:,imu,inu,ineigh,iatom) = dsym(:)
            dipc(:,inu,imu,jneigh,jatom) = dsym(:)
            if (iforce .eq. 1) then
              dsym(:) = 0.5_dp*(sp_mat(:,imu,inu,ineigh,iatom) - sp_mat(:,inu,imu,jneigh,jatom))
              sp_mat(:,imu,inu,ineigh,iatom) = dsym(:)
              sp_mat(:,inu,imu,jneigh,jatom) = -dsym(:)
              dpsym(:,:) = 0.5_dp*(dippc(:,:,imu,inu,ineigh,iatom) - dippc(:,:,inu,imu,jneigh,jatom))
              dippc(:,:,imu,inu,ineigh,iatom) = dpsym(:,:)
              dippc(:,:,inu,imu,jneigh,jatom) = -dpsym(:,:)
            end if
          end do
        end do
      end do
    end do
  end if
return
end subroutine assemble_2c
