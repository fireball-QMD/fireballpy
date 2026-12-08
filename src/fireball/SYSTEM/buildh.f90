subroutine buildh ()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_system, only: natoms, imass, vxc_1c, ewaldsr, neigh_j, neighn, vxc, vca, ewaldlr, h_mat, t_mat, vna, ewaldqmmm, &
    & g_h, Qin, Kscf, nssh_tot, get_issh_ofshell, get_iatom_ofshell, get_shell_ofatom_issh
  use M_fdata, only: num_orb, Qneutral, nssh
  use M_denslot, only: gh_local, den_nat, den_atoms, den_offs, den_len
  implicit none
  integer :: iatom, jatom, imu, inu, ineigh, in1, in2
  integer :: alpha, issh_a, iatom_a, ks, ka, ksh, nl
  real(dp), dimension(nssh_tot) :: dQ
  real(dp), dimension(:), allocatable :: ql

  ! ---- Cargas estaticas: H_{mu nu} = h^0_{mu nu} + sum_alpha g_h^alpha_{mu nu} (Q_alpha - Q^0_alpha) ----
  ! Kscf=1 (dQ=0): reensamblado completo -> h^0 (en este paso vca=ewaldlr=ewaldsr=0).
  ! Kscf>1       : Coulomb/Ewald via g_h congelado (dot_product), XC reconstruido cada paso.
  if (Kscf .eq. 1) then
    h_mat = 0.0_dp
    do iatom = 1, natoms
      in1 = imass(iatom)
      do ineigh = 1, neighn(iatom)
        jatom = neigh_j(ineigh,iatom)
        in2 = imass(jatom)
        do inu = 1, num_orb(in2)
          do imu = 1, num_orb(in1)
            h_mat(imu,inu,ineigh,iatom) = t_mat(imu,inu,ineigh,iatom) + vna(imu,inu,ineigh,iatom) + &
              & vxc(imu,inu,ineigh,iatom) + vxc_1c(imu,inu,ineigh,iatom) + vca(imu,inu,ineigh,iatom) + &
              & ewaldlr(imu,inu,ineigh,iatom) - ewaldsr(imu,inu,ineigh,iatom) + &
              & ewaldqmmm(imu,inu,ineigh,iatom)
          end do
        end do
      end do
    end do
  else
    do alpha = 1, nssh_tot
      issh_a  = get_issh_ofshell(alpha)
      iatom_a = get_iatom_ofshell(alpha)
      dQ(alpha) = Qin(issh_a,iatom_a) - Qneutral(issh_a,imass(iatom_a))
    end do
    h_mat = 0.0_dp
    if (gh_local) then
      allocate (ql(size(g_h,1)))
      do iatom = 1, natoms
        in1 = imass(iatom)
        do ineigh = 1, neighn(iatom)
          jatom = neigh_j(ineigh,iatom)
          in2 = imass(jatom)
          nl = den_len(ineigh,iatom)
          do ks = 1, den_nat(ineigh,iatom)
            ka = den_atoms(ks,ineigh,iatom)
            do ksh = 1, nssh(imass(ka))
              ql(den_offs(ks,ineigh,iatom)+ksh) = dQ(get_shell_ofatom_issh(ka,ksh))
            end do
          end do
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              h_mat(imu,inu,ineigh,iatom) = t_mat(imu,inu,ineigh,iatom) + vna(imu,inu,ineigh,iatom) + &
                & vxc(imu,inu,ineigh,iatom) + vxc_1c(imu,inu,ineigh,iatom) + ewaldqmmm(imu,inu,ineigh,iatom) + &
                & dot_product(g_h(1:nl,imu,inu,ineigh,iatom), ql(1:nl)) + ewaldlr(imu,inu,ineigh,iatom)
            end do
          end do
        end do
      end do
      deallocate (ql)
    else
      do iatom = 1, natoms
        in1 = imass(iatom)
        do ineigh = 1, neighn(iatom)
          jatom = neigh_j(ineigh,iatom)
          in2 = imass(jatom)
          do inu = 1, num_orb(in2)
            do imu = 1, num_orb(in1)
              h_mat(imu,inu,ineigh,iatom) = t_mat(imu,inu,ineigh,iatom) + vna(imu,inu,ineigh,iatom) + &
                & vxc(imu,inu,ineigh,iatom) + vxc_1c(imu,inu,ineigh,iatom) + ewaldqmmm(imu,inu,ineigh,iatom) + &
                & dot_product(g_h(:,imu,inu,ineigh,iatom), dQ)
            end do
          end do
        end do
      end do
    end if
  end if
end subroutine buildh
