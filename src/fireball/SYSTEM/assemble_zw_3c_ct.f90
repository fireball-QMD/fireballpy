subroutine assemble_zw_3c_ct ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use :: utils, only: utils_log, UTILS_LOG_ERROR
  use M_denslot, only: den_off
  use M_system, only: numorb_max, natoms, neigh_comn, neigh_comm, neigh_comj, neigh_comb, neigh_com_ng, neigh_back, imass, ratom, xl, Qin, orb2shell, s_mat, dip, vxc_ca, g_h, get_shell_ofatom_issh, iqout, Kscf, neigh_max
  use M_fdata, only: nssh, Qneutral, num_orb, nsh_max
  implicit none
  integer ialp
  integer iatom
  integer iatomstart
  integer ibeta
  integer icount
  integer icount_sav
  integer ierror
  integer imu
  integer in1
  integer in2
  integer indna
  integer ineigh
  integer interaction
  integer inu
  integer isorp
  integer issh
  integer jatom
  integer jneigh
  integer kneigh
  integer ineigh1
  integer ineigh2
  integer jbeta
  integer jcount
  integer jcount_sav
  integer jssh
  integer issh1
  integer issh2
  integer matom
  integer mbeta
  integer mneigh
  integer my_proc
  integer natomsp
  integer ix
  integer j
  
  real cost
  real distance_13
  real distance_23
  real dq3
  real dstn_temp
  real dterm
  real dxn
  real rcutoff_ialp
  real rend1
  real rend2
  real sterm
  real stn_temp1
  real stn_temp2
  real x
  real y
  real rcutoff_i
  real rcutoff_j
  real dot_product_dipc_x
  real :: A,B
   
  real, dimension (numorb_max, numorb_max) :: bcca
  real, dimension (numorb_max, numorb_max) :: bccax
  real, dimension (numorb_max, numorb_max) :: emnpl
  real, dimension (3, 3, 3) :: deps
  real, dimension (3, 3) :: eps
  real, dimension (3) :: r1
  real, dimension (3) :: r2
  real, dimension (3) :: r21
  real, dimension (3) :: rhat
  real, dimension (3) :: rna
  real, dimension (3) :: rnabc
  real, dimension (3) :: sighat
  
  real stn1
  real stn2
  
  real, dimension (:,:), allocatable :: smG
  real, dimension (:,:,:), allocatable :: spmG
  real, dimension (:, :, :, :), allocatable :: smatG
  real, dimension (:, :, :, :), allocatable :: spmatG
       

  real, dimension (nsh_max,nsh_max,neigh_max,natoms) :: g2nu
  real, dimension (3,nsh_max,nsh_max,neigh_max,natoms) :: g2nup
  g2nu=0.0
  g2nup=0.0
  
  do ialp = 1, natoms
    rna(:) = ratom(:,ialp)
    indna = imass(ialp)
    dq3 = 0.0_dp
    do issh = 1, nssh(indna)
      dq3 = dq3 + (Qin(issh,ialp) - Qneutral(issh,indna))
    end do
    do ineigh = 1, neigh_comn(ialp)
      mneigh = neigh_comm(ineigh,ialp)
      if (mneigh .ne. 0) then
        iatom = neigh_comj(1,ineigh,ialp)
        ibeta = neigh_comb(1,ineigh,ialp)
        ineigh1 = neigh_com_ng(1,ineigh,ialp)
        r1(:) = ratom(:,iatom) + xl(:,ibeta)
        in1 = imass(iatom)
        jatom = neigh_comj(2,ineigh,ialp)
        jbeta = neigh_comb(2,ineigh,ialp)
        ineigh2 = neigh_com_ng(2,ineigh,ialp)
        r2(:) = ratom(:,jatom) + xl(:,jbeta)
        in2 = imass(jatom)
        jneigh = neigh_back(iatom,mneigh)
        r21(:) = r2(:) - r1(:)
        y = sqrt(r21(1)*r21(1) + r21(2)*r21(2) + r21(3)*r21(3))
        if (y .lt. 1.0e-05_dp) then
          sighat(1) = 0.0_dp
          sighat(2) = 0.0_dp
          sighat(3) = 1.0_dp
          call utils_log(UTILS_LOG_ERROR, "r1 = r2 (assemble_zw_3c_ct.f90)")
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
        distance_13 = sqrt((rna(1) - r1(1))**2 + (rna(2) - r1(2))**2 + (rna(3) - r1(3))**2)
        distance_23 = sqrt((rna(1) - r2(1))**2 + (rna(2) - r2(2))**2 + (rna(3) - r2(3))**2)
        bcca = 0.0_dp
        bccax=0.0_dp
        do isorp = 1, nssh(indna)
          dxn = (Qin(isorp,ialp) - Qneutral(isorp,indna))
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              issh1=orb2shell(imu,in1)
              issh2=orb2shell(inu,in2)
              A=0.5*s_mat(imu,inu,mneigh,iatom)-dip(imu,inu,mneigh,iatom)/y
              B=0.5*s_mat(imu,inu,mneigh,iatom)+dip(imu,inu,mneigh,iatom)/y  
              bccax(imu,inu) = bccax(imu,inu)+ (A*g2nu(isorp,issh1,ineigh1,ialp)+B*g2nu(isorp,issh2,ineigh2,ialp))*dxn
              if (Kscf .eq. 1) then 
                g_h(den_off(ialp,mneigh,iatom)+isorp,imu,inu,mneigh,iatom) = g_h(den_off(ialp,mneigh,iatom)+isorp,imu,inu,mneigh,iatom) + A*g2nu(isorp,issh1,ineigh1,ialp)+B*g2nu(isorp,issh2,ineigh2,ialp)
                g_h(den_off(ialp,jneigh,jatom)+isorp,inu,imu,jneigh,jatom) = g_h(den_off(ialp,mneigh,iatom)+isorp,imu,inu,mneigh,iatom)
            end if 
            end do 
          end do 
        end do 
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            vxc_ca(imu,inu,mneigh,iatom) = vxc_ca(imu,inu,mneigh,iatom) +  bccax(imu,inu)
            vxc_ca(inu,imu,jneigh,jatom) = vxc_ca(imu,inu,mneigh,iatom)
          end do  
        end do  
      end if
    end do
  end do
  601 format (9(f8.4))
  602 format (9(f8.4))  
  return 
end
