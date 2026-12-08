! This routine assembles all of the two-center and degenerate two-center interactions for DOGS.
subroutine assemble_ca_2c ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2
  use M_denslot, only: gh_off
  use M_system, only: smt_elect, natoms, ratom, imass, ewaldsr, dip, neigh_b, neigh_j, neighn, neigh_self, &
    & numorb_max, Qin, s_mat, vca, xl, g_h, get_shell_ofatom_issh, kscf, iqout
  use M_fdata, only: nssh, num_orb, rcutoff, Qneutral, lssh, TWOCENTER_VNA_L, TWOCENTER_VNA_R, TWOCENTER_VNA_A
  use M_pairzero, only: zero_pair_orb, zero_pair_sh
  implicit none
  integer iatom
  integer icount
  integer icount_sav
  integer imu
  integer in1
  integer in2
  integer in3
  integer ineigh
  integer interaction
  integer inu
  integer isorp
  integer issh
  integer jatom
  integer jcount
  integer jcount_sav
  integer jssh
  integer kforce
  integer matom
  integer mbeta
  integer alpha, beta
  real(dp) aux
  real(dp) dq1
  real(dp) dq2
  real(dp) dterm_1
  real(dp) dterm_2
  real(dp) dstn_temp
  real(dp) dxn
  real(dp) rcutoff_j
  real(dp) rend
  real(dp) sterm_1
  real(dp) sterm_2
  real(dp) stn_temp1
  real(dp) stn_temp2
  real(dp) y
  real(dp) rcutoff_i
  real(dp), dimension (numorb_max, numorb_max) :: bcca
  real(dp), dimension (3, numorb_max, numorb_max) :: bccapx
  real(dp), dimension (numorb_max, numorb_max) :: bccax
  real(dp), dimension (3, 3, 3) :: deps
  real(dp), dimension (numorb_max, numorb_max) :: emnpl
  real(dp), dimension (numorb_max, numorb_max) :: emnpl_noq
  real(dp), dimension (3, 3) :: eps
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: r21
  real(dp), dimension (3) :: sighat
  real(dp), dimension (numorb_max, numorb_max) :: stn1
  real(dp), dimension (numorb_max, numorb_max) :: stn2

  vca = 0.0_dp
  ewaldsr = 0.0_dp
  if (Kscf .eq. 1) then
    call zero_pair_orb(g_h)
  end if
  do iatom = 1, natoms
    matom = neigh_self(iatom)
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    rcutoff_i = 0
    do imu = 1, nssh(in1)
      if (rcutoff(imu,in1) .gt. rcutoff_i) rcutoff_i = rcutoff(imu,in1)
    end do
    dq1 = 0.0_dp
    do issh = 1, nssh(in1)
      dq1 = dq1 + (Qin(issh,iatom) - Qneutral(issh,in1))
    end do
    do ineigh = 1, neighn(iatom)
      mbeta = neigh_b(ineigh,iatom)
      jatom = neigh_j(ineigh,iatom)
      r2(:) = ratom(:,jatom) + xl(:,mbeta)
      in2 = imass(jatom)
      rcutoff_j = 0
      do imu = 1, nssh(in2)
       if (rcutoff(imu,in2) .gt. rcutoff_j) rcutoff_j = rcutoff(imu,in2)
      end do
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
 
      dq2 = 0.0_dp
      do issh = 1, nssh(in2)
        dq2 = dq2 + (Qin(issh,jatom) - Qneutral(issh,in2))
      end do
      stn1 = 1.0_dp
      stn2 = 0.0_dp
      emnpl = 0.0_dp
      emnpl_noq = 0.0_dp
      if (y .gt. 1.0e-4_dp) then
        icount_sav = 0
        do issh = 1, nssh(in1)
          jcount_sav = 0
          do jssh = 1, nssh(in1)
            rend = rcutoff_i + rcutoff_j
            call smoother (y, rend, smt_elect, stn_temp1, dstn_temp)
            stn_temp2 = 1.0_dp - stn_temp1
            do inu = 1, lssh(issh,in1)*2 + 1
              icount = icount_sav + inu
              do imu = 1, lssh(jssh,in1)*2 + 1
                jcount = jcount_sav + imu
                stn1(icount,jcount) = stn_temp1
                stn2(icount,jcount) = stn_temp2
              end do
            end do
            jcount_sav = jcount
          end do
          icount_sav = icount
        end do
        do inu = 1, num_orb(in1)
          do imu = 1, num_orb(in1)
            emnpl(imu,inu) = (s_mat(imu,inu,matom,iatom)/y)*dq2
            emnpl_noq(imu,inu) = (s_mat(imu,inu,matom,iatom)/y)
            ewaldsr(imu,inu,matom,iatom) =  ewaldsr(imu,inu,matom,iatom) + emnpl(imu,inu)*eq2
            if (Kscf .eq. 1) then
              do issh = 1, nssh(in2)
                g_h(gh_off(jatom,matom,iatom)+issh,imu,inu,matom,iatom)  =  g_h(gh_off(jatom,matom,iatom)+issh,imu,inu,matom,iatom) - emnpl_noq(imu,inu)*eq2
              end do 
            end if
          end do
        end do
      end if
      ! CALL DOSCENTROS AND GET VNA FOR ATOM CASE
      bcca = 0.0_dp
      kforce = 0
      interaction = TWOCENTER_VNA_A
      in3 = in1
      do isorp = 1, nssh(in2)
        call doscentros (interaction, isorp, kforce, in1, in2, in3, y, eps, deps, bccax, bccapx)
        dxn = (Qin(isorp,jatom) - Qneutral(isorp,in2))
        do inu = 1, num_orb(in3)
          do imu = 1, num_orb(in1)
            bcca(imu,inu) = bcca(imu,inu) + bccax(imu,inu)*dxn
            if (Kscf .eq. 1) then
              g_h(gh_off(jatom,matom,iatom)+isorp,imu,inu,matom,iatom)  =  g_h(gh_off(jatom,matom,iatom)+isorp,imu,inu,matom,iatom) + (stn1(imu,inu)*bccax(imu,inu) + stn2(imu,inu)*emnpl_noq(imu,inu))*eq2
            end if
          end do
        end do
      end do
      do inu = 1, num_orb(in3)
        do imu = 1, num_orb(in1)
          vca(imu,inu,matom,iatom) = vca(imu,inu,matom,iatom) + (stn1(imu,inu)*bcca(imu,inu) + stn2(imu,inu)*emnpl(imu,inu))*eq2
        end do
      end do
      ! ASSEMBLE EWALDSR FOR ONTOP CASE
      if (y .gt. 1.0e-4_dp) then
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            sterm_1 = eq2*s_mat(imu,inu,ineigh,iatom)/(2.0_dp*y)
            sterm_2 = eq2*s_mat(imu,inu,ineigh,iatom)/(2.0_dp*y)
            dterm_1 = eq2*dip(imu,inu,ineigh,iatom)/(y*y)
            dterm_2 = eq2*dip(imu,inu,ineigh,iatom)/(y*y)
            ewaldsr(imu,inu,ineigh,iatom) = ewaldsr(imu,inu,ineigh,iatom) + (dq1*sterm_1 + dq1*dterm_1) + (dq2*sterm_2 - dq2*dterm_2)
            if (Kscf .eq. 1) then
              do issh = 1, nssh(in2)
                emnpl_noq(imu,inu) = sterm_2-dterm_2  ! on top right
                g_h(gh_off(jatom,ineigh,iatom)+issh,imu,inu,ineigh,iatom)  =  g_h(gh_off(jatom,ineigh,iatom)+issh,imu,inu,ineigh,iatom) - emnpl_noq(imu,inu)
              end do
              do issh = 1, nssh(in1)
                emnpl_noq(imu,inu) = sterm_1+dterm_1  ! on top left
                g_h(gh_off(iatom,ineigh,iatom)+issh,imu,inu,ineigh,iatom)  =  g_h(gh_off(iatom,ineigh,iatom)+issh,imu,inu,ineigh,iatom) - emnpl_noq(imu,inu)
              end do
            end if
          end do
        end do
      end if
   
      ! CALL DOSCENTROS AND GET VNA FOR ONTOP CASE
      if (iatom .eq. jatom .and. mbeta .eq. 0) then
        ! Do nothing here - special case. Interaction already calculated in atm case.
      else
        bcca = 0.0_dp
        interaction = TWOCENTER_VNA_L
        in3 = in2
        do isorp = 1, nssh(in1)
          call doscentros (interaction, isorp, kforce, in1, in1, in3, y, eps, deps, bccax, bccapx)
          dxn = (Qin(isorp,iatom) - Qneutral(isorp,in1))
          do inu = 1, num_orb(in3)
            do imu = 1, num_orb(in1)
              bcca(imu,inu) = bcca(imu,inu) + dxn*bccax(imu,inu)
              if (Kscf .eq. 1) then
                g_h(gh_off(iatom,ineigh,iatom)+isorp,imu,inu,ineigh,iatom)  =  g_h(gh_off(iatom,ineigh,iatom)+isorp,imu,inu,ineigh,iatom) + bccax(imu,inu)*eq2
              end if
            end do
          end do
        end do
        interaction = TWOCENTER_VNA_R
        in3 = in2
        do isorp = 1, nssh(in2)
          call doscentros (interaction, isorp, kforce, in1, in2, in3, y, eps, deps, bccax, bccapx)
          dxn = (Qin(isorp,jatom) - Qneutral(isorp,in2))
          do inu = 1, num_orb(in3)
            do imu = 1, num_orb(in1)
              bcca(imu,inu) = bcca(imu,inu) + dxn*bccax(imu,inu)
              if (Kscf .eq. 1) then
                g_h(gh_off(jatom,ineigh,iatom)+isorp,imu,inu,ineigh,iatom)  =  g_h(gh_off(jatom,ineigh,iatom)+isorp,imu,inu,ineigh,iatom) + bccax(imu,inu)*eq2
              end if
            end do
          end do
        end do
        do inu = 1, num_orb(in3)
          do imu = 1, num_orb(in1)
            vca(imu,inu,ineigh,iatom) =  vca(imu,inu,ineigh,iatom) + bcca(imu,inu)*eq2
          end do
        end do
      end if
    end do   ! do ineigh
  end do   ! do iatom
  return
end subroutine assemble_ca_2c
