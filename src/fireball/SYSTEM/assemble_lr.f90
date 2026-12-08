subroutine assemble_lr () 
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2
  use M_system, only: natoms, ratom, imass, ewald, dip, neigh_b, neigh_j, neighn, Qin, s_mat, ewaldlr, xl, &
                    & g_h, get_shell_ofatom_issh, iqout, kscf
  use M_fdata, only: nssh,Qneutral,num_orb
  use M_denslot, only: gh_local
  implicit none
  integer iatom
  integer imu
  integer inu
  integer in1
  integer in2
  integer in3
  integer ineigh
  integer issh
  integer jatom
  integer mbeta
  integer katom
  real(dp) distance12
  real(dp) dq1
  real(dp) dterm
  real(dp) sterm
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (natoms) :: sub_ewald
  ewaldlr = 0.0_dp
  sub_ewald = 0.0_dp
  do iatom = 1, natoms
    do jatom = 1, natoms
      in2 = imass(jatom)
      dq1 = 0.0_dp
      do issh = 1, nssh(in2)
        dq1 = dq1 + (Qin(issh,jatom) - Qneutral(issh,in2))
      end do
      sub_ewald(iatom) = sub_ewald(iatom) + dq1*ewald(iatom,jatom)
    end do
  end do
  do iatom = 1, natoms
    r1(:) = ratom(:,iatom)
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      jatom = neigh_j(ineigh,iatom)
      mbeta = neigh_b(ineigh,iatom)
      r2(:) = ratom(:,jatom) + xl(:,mbeta)
      in2 = imass(jatom)
      distance12 = sqrt((r2(1) - r1(1))**2 + (r2(2) - r1(2))**2 + (r2(3) - r1(3))**2)
      do inu = 1, num_orb(in2)
        do imu = 1, num_orb(in1)
          sterm = s_mat(imu,inu,ineigh,iatom)/2.0_dp
          if (distance12 .gt. 1.0e-4_dp) then
            dterm = dip(imu,inu,ineigh,iatom)/distance12
          else
            dterm = 0.0_dp
          endif
          ewaldlr(imu,inu,ineigh,iatom) = ewaldlr(imu,inu,ineigh,iatom)  + (sterm - dterm)*sub_ewald(iatom)*eq2  + (sterm + dterm)*sub_ewald(jatom)*eq2
          if (Kscf .eq. 1 .and. .not. gh_local) then
            do katom = 1,natoms
              in3 = imass(katom)
              do issh = 1, nssh(in3)
                g_h(get_shell_ofatom_issh(katom,issh),imu,inu,ineigh,iatom) = g_h(get_shell_ofatom_issh(katom,issh),imu,inu,ineigh,iatom) + (sterm - dterm)*ewald(iatom,katom)*eq2 + (sterm + dterm)*ewald(jatom,katom)*eq2
              end do
            end do
          endif
       end do
      end do
    end do
  end do
  return
end subroutine assemble_lr
