subroutine assemble_3c ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: eq2
  use M_system, only: natoms, ratom, imass, neigh_comb, neigh_comj, neigh_comm, neigh_comn, neigh_back, numorb_max, vna, xl
  use M_fdata, only: num_orb
  implicit none

  integer ialp
  integer iatom
  integer ibeta
  integer imu
  integer in1
  integer in2
  integer indna
  integer ineigh
  integer interaction
  integer inu
  integer isorp
  integer jatom
  integer jbeta
  integer mneigh
  integer jneigh       

  real(dp) cost
  real(dp) distance_13
  real(dp) distance_23
  real(dp) x
  real(dp) y

  real(dp), dimension (numorb_max, numorb_max) :: bcnax
  real(dp), dimension (3, 3) :: eps
  real(dp), dimension (3) :: r1
  real(dp), dimension (3) :: r2
  real(dp), dimension (3) :: r21
  real(dp), dimension (3) :: r13
  real(dp), dimension (3) :: r23
  real(dp), dimension (3) :: rhat
  real(dp), dimension (3) :: rna
  real(dp), dimension (3) :: rnabc
  real(dp), dimension (3) :: sighat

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
        r13(:) = r1(:) - rna(:)
        r23(:) = r2(:) - rna(:)
        distance_13 = sqrt(r13(1)**2 + r13(2)**2 + r13(3)**2)
        distance_23 = sqrt(r23(1)**2 + r23(2)**2 + r23(3)**2)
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
        ! CALL TRESCENTROS FOR NEUTRAL ATOM PIECE
        isorp = 0
        interaction = 1
        call trescentros (interaction, isorp, in1, in2, indna, x, y, cost, eps, bcnax)
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            vna(imu,inu,mneigh,iatom) = vna(imu,inu,mneigh,iatom) + bcnax(imu,inu)*eq2
            vna(inu,imu,jneigh,jatom) = vna(imu,inu,mneigh,iatom)
          end do
        end do
      end if
    end do ! do ineigh
  end do ! do ialp
  return
end subroutine assemble_3c
