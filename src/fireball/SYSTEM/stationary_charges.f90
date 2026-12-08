subroutine stationary_charges()
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use xc, only: xc_calc
  use M_system, only: natoms, imass, neigh_j, neighn, numorb_max, Qin, Qout, &
  & rho, nssh_tot, neigh_self,neigh_b, fix_shell_charge, get_l_ofshell, &
  & get_orb_ofshell, get_issh_ofshell, g_h, g_xc, get_iatom_ofshell, ztot, &
  & g_h_shell, g_xc_shell,f_xc_shell,exc_aa_shell,vxc_aa_shell, qstate, &
  & get_shell_ofatom_issh, Kscf, ratom, ifix_shells, fix_shell_user, errno, &
  & s_mat, dip, ewald, xl, dipc, idipole, icluster, neigh_pair_a1, neigh_pair_a2, neigh_pair_n1, &
  & neigh_pair_n2, tot_pairs, get_shell_ofatom_imu
  use M_fdata, only: num_orb,nssh,lssh,Qneutral,nzx,nsh_max
  use M_constants, only: eq2
  use M_denslot, only: gh_local, den_nat, den_atoms, den_offs, ghs_lr, ghs_ok
  implicit none
  integer :: imu, inu
  integer :: in1, in2
  integer :: issh, jssh, beta_iatom
  integer :: ineigh ,jatom, katom
  integer :: i,j
  ! correcciones GSN del sistema completo linealizado (igsn=4), calculadas en load_M
  real(dp),dimension(:,:),allocatable :: gsnM
  real(dp),dimension(nssh_tot) :: gsnB
  real(dp) :: Ep2
  integer :: issh1, mu_min, mu_max, l, inumorb
  real(dp) :: aux, ztot_aux, rmunu
  integer :: beta, alpha, ina, matom, iatom
  integer :: alpha_iatom2, alpha2, nssh_tot2
  integer, dimension (:), allocatable :: mapindex, ipiv, freelist
  integer :: info, lwork
  real(dp), dimension (:), allocatable :: B, work
  real(dp), dimension (:,:), allocatable :: M
  ! isolver: 0 = dgesv directo; 1 = dgelsd (truncamiento SVD; OJO: saltos de rango entre
  ! geometrias -> PES discontinua, solo para diagnostico); 2 = Tikhonov suave en dQ=Q-Q0
  ! con ligadura exacta (recomendado con shells casi degeneradas: 2+ atomos O, L repetido).
  integer, parameter :: isolver = 0
  real(dp), parameter :: rcond_sc = 1.0e-3_dp   ! umbral relativo isolver=1
  real(dp), parameter :: ridge_sc = 3.0e-2_dp   ! lambda de Tikhonov isolver=2 (unidades de M ~ eV/e)
  integer :: rank_sc
  integer, dimension (:), allocatable :: iwork_lsd
  real(dp), dimension (:), allocatable :: Q0v, sing, bp, xv
  real(dp), dimension (:,:), allocatable :: Gm
  integer :: ks, ka, ksh, kof
  real(dp), dimension (:), allocatable :: alr
  alpha = 0
  allocate(gsnM(nssh_tot,nssh_tot))
  call load_M()
  !todos libres
  do issh=1,nssh_tot
    fix_shell_charge(issh)=0
  end do
  if (ifix_shells == 1) then
    do issh=1,nssh_tot
      if (get_l_ofshell(issh) == 2) fix_shell_charge(issh) = 1
    end do
  else if (ifix_shells == 2) then
    do issh=1,nssh_tot
      if (Qneutral(get_issh_ofshell(issh), imass(get_iatom_ofshell(issh))) < 1.0e-10_dp) fix_shell_charge(issh) = 1
    end do
  else if (ifix_shells == 3) then
    do issh=1,nssh_tot
      fix_shell_charge(issh) = fix_shell_user(issh)
    end do
  end if
  !fix_shell_charge(1)=1
  !lo usamos para H2O HsHsOsp
  !                   s s s p
  !fix_shell_charge = [1,0,1,0]
  !                   CC
  !fix_shell_charge = [1,0,1,1,0,1]
  !fix_shell_charge = [0,1,1,0,1,1]
  !fix_shell_charge = [1,0,1,1,0,1,0,1]
  !fix_shell_charge = [1,0,1,0]
  ! Restriccion de carga del sistema estacionario: las shells LIBRES deben cargar el total
  ! REAL de electrones (ztot = qstate + sum(Qneutral), incluye la carga extra en sistemas
  ! cargados) MENOS lo que se lleva a neutro en las shells fijas. Antes se sumaba Qin de las
  ! libres, que no impone ztot cuando qstate/=0: el sistema dejaba electrones sin colocar y el
  ! mixer los renormalizaba sobre TODAS las shells (incl. las fijas), rompiendo el fijado
  ! (p.ej. d de O/P "fija" salia a 0.2 en PO4^3-). Con esto, en sistemas neutros es identico
  ! (ztot_aux = sum(Qneutral libres) = sum(Qin libres) al no haber deriva).
  ztot_aux = ztot
  do alpha=1, nssh_tot
    if (fix_shell_charge(alpha) /= 0) then
      ztot_aux = ztot_aux - Qneutral(get_issh_ofshell(alpha), imass(get_iatom_ofshell(alpha)))
    end if
  end do

  nssh_tot2 = count(fix_shell_charge == 0)
  ! mapindex mapea shell global (1..nssh_tot) -> indice comprimido de shells libres
  allocate(mapindex(nssh_tot))
  allocate(M(nssh_tot2+1,nssh_tot2+1))
  allocate(B(nssh_tot2+1))
  M=0.0_dp
  B=0.0_dp
  !SOLVE SYSTEM Mx = B.  x are the charges
  M(:,nssh_tot2+1) = 1.0
  M(nssh_tot2+1,:) = 1.0
  M(nssh_tot2+1,nssh_tot2+1)= 0.0
  B(nssh_tot2+1) = ztot_aux

  alpha_iatom2 = 0

  do alpha = 1, nssh_tot
    if (fix_shell_charge(alpha) == 0) alpha_iatom2=alpha_iatom2+1
    mapindex(alpha)=alpha_iatom2
  end do


  do alpha = 1, nssh_tot
    if (fix_shell_charge(alpha) /= 0) cycle
    do beta = 1, nssh_tot
      if (fix_shell_charge(beta) == 0) then
        M(mapindex(alpha),mapindex(beta)) = M(mapindex(alpha),mapindex(beta)) &
        & +  g_h_shell(beta , alpha) + g_xc_shell(beta , alpha) + g_xc_shell(alpha, beta) &
        & - f_xc_shell(beta , alpha) - f_xc_shell(alpha, beta) + gsnM(alpha,beta)
      else
        ! (bug corregido: beta_iatom no estaba inicializado)
        B(mapindex(alpha)) = B(mapindex(alpha))- Qin(get_issh_ofshell(beta),get_iatom_ofshell(beta))*( &
        & +  g_h_shell(beta , alpha) + g_xc_shell(beta , alpha) + g_xc_shell(alpha, beta) &
        & - f_xc_shell(beta , alpha) - f_xc_shell(alpha, beta) + gsnM(alpha,beta))!&
      end if !fix_shell_charge(beta) = 1
    end do !beta
  end do !alpha
  allocate(freelist(nssh_tot2))
  do alpha = 1, nssh_tot
    if (fix_shell_charge(alpha) == 0) freelist(mapindex(alpha)) = alpha
  end do
  if (gh_local) then
  allocate(alr(natoms))
  do iatom = 1, natoms
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      jatom = neigh_j(ineigh,iatom)
      in2 = imass(jatom)
      do imu = 1, num_orb(in1)
        do inu = 1, num_orb(in2)
          rmunu = rho(imu,inu,ineigh,iatom)
          do ks = 1, den_nat(ineigh,iatom)
            ka = den_atoms(ks,ineigh,iatom)
            kof = den_offs(ks,ineigh,iatom)
            do ksh = 1, nssh(imass(ka))
              alpha = get_shell_ofatom_issh(ka,ksh)
              if (fix_shell_charge(alpha) /= 0) cycle
              if (ka .eq. iatom) then
                aux = g_h(kof+ksh,imu,inu,ineigh,iatom) + g_xc(ksh,imu,inu,ineigh,iatom)
              else if (ka .eq. jatom) then
                aux = g_h(kof+ksh,imu,inu,ineigh,iatom) + g_xc(nsh_max+ksh,imu,inu,ineigh,iatom)
              else
                aux = g_h(kof+ksh,imu,inu,ineigh,iatom)
              end if
              B(mapindex(alpha)) = B(mapindex(alpha)) + rmunu*aux
            end do
          end do
        end do
      end do
    end do
  end do
  call lr_rhs(alr)
  do alpha = 1, nssh_tot
    if (fix_shell_charge(alpha) /= 0) cycle
    katom = get_iatom_ofshell(alpha)
    B(mapindex(alpha)) = B(mapindex(alpha)) + alr(katom)
  end do
  deallocate(alr)
  else
  do iatom = 1, natoms
    in1 = imass(iatom)
    do ineigh = 1, neighn(iatom)
      jatom = neigh_j(ineigh,iatom)
      in2 = imass(jatom)
      do imu = 1, num_orb(in1)
        do inu = 1, num_orb(in2)
          rmunu = rho(imu,inu,ineigh,iatom)
          do i = 1, nssh_tot2
            alpha = freelist(i)
            katom = get_iatom_ofshell(alpha)
            if (katom .eq. iatom) then
              aux = g_h(alpha,imu,inu,ineigh,iatom) + g_xc(get_issh_ofshell(alpha),imu,inu,ineigh,iatom)
            else if (katom .eq. jatom) then
              aux = g_h(alpha,imu,inu,ineigh,iatom) + g_xc(nsh_max+get_issh_ofshell(alpha),imu,inu,ineigh,iatom)
            else
              aux = g_h(alpha,imu,inu,ineigh,iatom)
            end if
            B(i) = B(i) + rmunu*aux
          end do
        end do ! inu
      end do ! imu
    end do ! ineigh
  end do ! iatom
  end if
  deallocate(freelist)
  do alpha = 1, nssh_tot
    if (fix_shell_charge(alpha) /= 0) cycle
    B(mapindex(alpha)) = B(mapindex(alpha)) + exc_aa_shell(alpha) - vxc_aa_shell(alpha) + gsnB(alpha)
  end do !alpha


  if (isolver == 0) then
    ! solve directo (sin regularizar)
    allocate(ipiv(nssh_tot2+ 1))
    call dgesv(nssh_tot2+ 1, 1, M, nssh_tot2+ 1, ipiv, B, nssh_tot2+ 1, info)
    deallocate(ipiv)
    if (info /= 0) print *, "Error in dgesv, info =", info
  else if (isolver == 1) then
    ! solve regularizado SVD (dgelsd) en dQ = Q - Q0: las direcciones casi nulas
    ! (valor singular < rcond_sc * sigma_max) quedan con dQ = 0 (cargas neutras)
    allocate(Q0v(nssh_tot2+1))
    Q0v = 0.0_dp
    do alpha = 1, nssh_tot
      if (fix_shell_charge(alpha) == 0) then
        Q0v(mapindex(alpha)) = Qneutral(get_issh_ofshell(alpha), imass(get_iatom_ofshell(alpha)))
      end if
    end do
    B = B - matmul(M, Q0v)
    allocate(sing(nssh_tot2+1))
    allocate(work(1), iwork_lsd(1))
    call dgelsd(nssh_tot2+1, nssh_tot2+1, 1, M, nssh_tot2+1, B, nssh_tot2+1, sing, rcond_sc, rank_sc, work, -1, iwork_lsd, info)
    lwork = int(work(1))
    deallocate(work)
    allocate(work(lwork))
    deallocate(iwork_lsd)
    allocate(iwork_lsd(max(1, 30*(nssh_tot2+1))))
    call dgelsd(nssh_tot2+1, nssh_tot2+1, 1, M, nssh_tot2+1, B, nssh_tot2+1, sing, rcond_sc, rank_sc, work, lwork, iwork_lsd, info)
    deallocate(work, iwork_lsd)
    if (info /= 0) print *, "Error in dgelsd, info =", info
    deallocate(sing)
    B = B + Q0v   ! Q = Q0 + dQ  (la componente n+1 es mu, con Q0v(n+1)=0)
    deallocate(Q0v)
  end if

  if (isolver == 2) then
    ! Tikhonov suave en dQ = Q - Q0, ligadura exacta, mu sin penalizar:
    !   min ||M_fis dQ + mu*1 - b'||^2 + ridge_sc^2 ||dQ||^2   s.a.  sum(dQ) = qlibre
    ! (suave con la geometria: sin saltos de rango como el truncamiento SVD)
    allocate(Q0v(nssh_tot2+1))
    Q0v = 0.0_dp
    do alpha = 1, nssh_tot
      if (fix_shell_charge(alpha) == 0) then
        Q0v(mapindex(alpha)) = Qneutral(get_issh_ofshell(alpha), imass(get_iatom_ofshell(alpha)))
      end if
    end do
    allocate(bp(nssh_tot2), Gm(nssh_tot2+2,nssh_tot2+2), xv(nssh_tot2+2))
    bp = B(1:nssh_tot2) - matmul(M(1:nssh_tot2,1:nssh_tot2), Q0v(1:nssh_tot2))
    Gm = 0.0_dp
    ! A1 = [M_fis | 1] (n x n+1); G = A1^T A1 + ridge^2 (solo bloque dQ)
    Gm(1:nssh_tot2+1,1:nssh_tot2+1) = matmul(transpose(M(1:nssh_tot2,1:nssh_tot2+1)), M(1:nssh_tot2,1:nssh_tot2+1))
    do i = 1, nssh_tot2
      Gm(i,i) = Gm(i,i) + ridge_sc*ridge_sc
    end do
    Gm(1:nssh_tot2,nssh_tot2+2) = 1.0_dp
    Gm(nssh_tot2+2,1:nssh_tot2) = 1.0_dp
    xv(1:nssh_tot2+1) = matmul(transpose(M(1:nssh_tot2,1:nssh_tot2+1)), bp)
    xv(nssh_tot2+2) = B(nssh_tot2+1) - sum(Q0v(1:nssh_tot2))
    allocate(ipiv(nssh_tot2+2))
    call dgesv(nssh_tot2+2, 1, Gm, nssh_tot2+2, ipiv, xv, nssh_tot2+2, info)
    deallocate(ipiv)
    if (info /= 0) print *, "Error in dgesv (tikhonov), info =", info
    B(1:nssh_tot2) = Q0v(1:nssh_tot2) + xv(1:nssh_tot2)
    B(nssh_tot2+1) = xv(nssh_tot2+1)   ! mu
    deallocate(bp, Gm, xv, Q0v)
  end if

!    allocate(ipiv(nssh_tot + 1))
!    allocate(work(1))
!    call dsysv('U', nssh_tot + 1, 1, M, nssh_tot + 1, ipiv, B, nssh_tot + 1, work, -1, info)
!    lwork = int(work(1))
!    deallocate(work)
!    allocate(work(lwork))
!    call dsysv('U', nssh_tot + 1, 1, M, nssh_tot + 1, ipiv, B, nssh_tot + 1, work, lwork, info)
!    deallocate(work)
!    deallocate(ipiv)
!    if (info /= 0) then
!       print *, "Error in dsysv, info =", info
!    end if
!

    do alpha = 1, nssh_tot
       issh=get_issh_ofshell(alpha)
       iatom=get_iatom_ofshell(alpha)
       if (fix_shell_charge(alpha) == 0) then
          Qout(issh,iatom) = B(mapindex(alpha))
       else
          ! shell fija -> su carga neutra (no Qin, que el mixer puede haber desviado en
          ! sistemas cargados). En neutros Qin ya = Qneutral, asi que es identico.
          Qout(issh,iatom) = Qneutral(issh, imass(iatom))
       end if
    end do

  contains

    subroutine lr_rhs(blr)
      use M_constants, only: bc_near
      use M_ewald_pbc, only: ewk_background, ewk_kg, ewk_order, ewk_b0, ewk_ba, ewk_bk, &
        & ewald_pbc_gather, ewald_pbc_spread, ewald_pbc_solve
      real(dp), dimension(natoms), intent(out) :: blr
      real(dp), dimension(:), allocatable :: a
      real(dp), dimension(:,:,:), allocatable :: qb
      real(dp), dimension(3) :: r1, r2, rc, p, d, grad, rnabc
      real(dp), dimension(3,3) :: hess
      real(dp) :: d12, sterm, dterm, w, wsum, psi, x, x2, v, rmunu
      integer :: ia, ja, ni, nj, mu, nu, ip, k, is, ib
      blr = 0.0_dp
      if (idipole .eq. 0) then
        allocate(a(natoms))
        a = 0.0_dp
        do ia = 1, natoms
          do ni = 1, neighn(ia)
            ja = neigh_j(ni,ia)
            d12 = sqrt(sum((ratom(:,ja) + xl(:,neigh_b(ni,ia)) - ratom(:,ia))**2))
            do mu = 1, num_orb(imass(ia))
              do nu = 1, num_orb(imass(ja))
                sterm = s_mat(mu,nu,ni,ia)/2.0_dp
                if (d12 .gt. 1.0e-4_dp) then
                  dterm = dip(mu,nu,ni,ia)/d12
                else
                  dterm = 0.0_dp
                end if
                a(ia) = a(ia) + rho(mu,nu,ni,ia)*(sterm - dterm)*eq2
                a(ja) = a(ja) + rho(mu,nu,ni,ia)*(sterm + dterm)*eq2
              end do
            end do
          end do
        end do
        do k = 1, natoms
          blr(k) = dot_product(ewald(:,k), a)
        end do
        deallocate(a)
      else if (icluster .eq. 1) then
        do ip = 1, tot_pairs + natoms
          if (ip .le. tot_pairs) then
            ia = neigh_pair_a1(ip)
            ja = neigh_pair_a2(ip)
            ni = neigh_pair_n1(ip)
            nj = neigh_pair_n2(ip)
          else
            ia = ip - tot_pairs
            ja = ia
            ni = neigh_self(ia)
          end if
          r1(:) = ratom(:,ia)
          r2(:) = ratom(:,ja)
          rc(:) = r1(:) + (r2(:) - r1(:))/2.0_dp
          w = 0.0_dp
          p = 0.0_dp
          do nu = 1, num_orb(imass(ja))
            do mu = 1, num_orb(imass(ia))
              rmunu = rho(mu,nu,ni,ia)
              if (ip .le. tot_pairs) rmunu = rmunu + rho(nu,mu,nj,ja)
              w = w + rmunu*s_mat(mu,nu,ni,ia)
              p(:) = p(:) + rmunu*dipc(:,mu,nu,ni,ia)
            end do
          end do
          do k = 1, natoms
            if (sum((ratom(:,k) - r1(:))**2) .lt. 1.0e-10_dp .or. sum((ratom(:,k) - r2(:))**2) .lt. 1.0e-10_dp) cycle
            rnabc(:) = ratom(:,k) - rc(:)
            x = sqrt(rnabc(1)**2 + rnabc(2)**2 + rnabc(3)**2)
            if (x .lt. bc_near) cycle
            blr(k) = blr(k) + (w/x + dot_product(p, rnabc)/(x*x*x))*eq2
          end do
        end do
      else
        allocate (qb(0:ewk_kg(1)-1,0:ewk_kg(2)-1,0:ewk_kg(3)-1))
        qb = 0.0_dp
        wsum = 0.0_dp
        ib = 0
        do ia = 1, natoms
          r1(:) = ratom(:,ia)
          do ni = 1, neighn(ia)
            ja = neigh_j(ni,ia)
            r2(:) = ratom(:,ja) + xl(:,neigh_b(ni,ia))
            rc(:) = 0.5_dp*(r1(:) + r2(:))
            w = 0.0_dp
            p = 0.0_dp
            do nu = 1, num_orb(imass(ja))
              do mu = 1, num_orb(imass(ia))
                w = w + rho(mu,nu,ni,ia)*s_mat(mu,nu,ni,ia)
                p(:) = p(:) + rho(mu,nu,ni,ia)*dipc(:,mu,nu,ni,ia)
              end do
            end do
            wsum = wsum + w
            call ewald_pbc_spread (qb, rc, w, p)
            ib = ib + 1
            do is = ewk_b0(ib), ewk_b0(ib+1) - 1
              k = ewk_ba(is)
              blr(k) = blr(k) + w*ewk_bk(1,is) + dot_product(p, ewk_bk(2:4,is))
            end do
          end do
        end do
        call ewald_pbc_solve (qb)
        do k = 1, natoms
          call ewald_pbc_gather (qb, ewk_order, ratom(:,k), 1, v, grad, hess)
          blr(k) = blr(k) + v + ewk_background*wsum
        end do
        blr = blr*eq2
        deallocate (qb)
      end if
    end subroutine lr_rhs

    subroutine build_ghs_lr()
      use M_constants, only: bc_near
      use M_ewald_pbc, only: ewk_background, ewk_rcut, ewk_ftab, ewk_otab, ewk_s0, ewk_sa, ewk_sr, &
        & ewald_pbc_kernel, ewald_pbc_gather
      real(dp), dimension(:,:), allocatable :: kb
      real(dp), dimension(3) :: r1, d, grad, rnabc
      real(dp), dimension(3,3) :: hess
      real(dp) :: psi, x, x2, val
      integer :: ia, ns, mu, k, is, al
      logical :: iexcl
      if (allocated(ghs_lr)) deallocate(ghs_lr)
      allocate(ghs_lr(nssh_tot,natoms))
      ghs_lr = 0.0_dp
      allocate(kb(natoms,4))
      do ia = 1, natoms
        ns = neigh_self(ia)
        r1(:) = ratom(:,ia)
        kb = 0.0_dp
        if (idipole .eq. 0) then
          kb(:,1) = ewald(ia,:)
        else if (icluster .eq. 1) then
          do k = 1, natoms
            if (sum((ratom(:,k) - r1(:))**2) .lt. 1.0e-10_dp) cycle
            rnabc(:) = ratom(:,k) - r1(:)
            x = sqrt(rnabc(1)**2 + rnabc(2)**2 + rnabc(3)**2)
            if (x .lt. bc_near) cycle
            kb(k,1) = 1.0_dp/x
            kb(k,2:4) = rnabc(:)/(x*x*x)
          end do
        else
          do is = ewk_s0(ia), ewk_s0(ia+1) - 1
            d(:) = r1(:) - ewk_sr(:,is)
            x2 = d(1)**2 + d(2)**2 + d(3)**2
            if (x2 .gt. ewk_rcut**2) cycle
            iexcl = x2 .lt. bc_near**2 .or. sum((ewk_sr(:,is) - r1(:))**2) .lt. 1.0e-10_dp
            call ewald_pbc_kernel (d, iexcl, psi, grad, hess)
            k = ewk_sa(is)
            kb(k,1) = kb(k,1) + psi
            kb(k,2:4) = kb(k,2:4) + grad(:)
          end do
          do k = 1, natoms
            call ewald_pbc_gather (ewk_ftab, ewk_otab, r1(:) - ratom(:,k), 1, psi, grad, hess)
            kb(k,1) = kb(k,1) + psi + ewk_background
            kb(k,2:4) = kb(k,2:4) + grad(:)
          end do
        end if
        do mu = 1, num_orb(imass(ia))
          al = get_shell_ofatom_imu(ia,mu)
          do k = 1, natoms
            if (idipole .eq. 0) then
              val = s_mat(mu,mu,ns,ia)*kb(k,1)
            else
              val = s_mat(mu,mu,ns,ia)*kb(k,1) + dipc(1,mu,mu,ns,ia)*kb(k,2) &
                & + dipc(2,mu,mu,ns,ia)*kb(k,3) + dipc(3,mu,mu,ns,ia)*kb(k,4)
            end if
            ghs_lr(al,k) = ghs_lr(al,k) + val*eq2/(2*get_l_ofshell(al) + 1)
          end do
        end do
      end do
      deallocate(kb)
      ghs_ok = .true.
    end subroutine build_ghs_lr

    subroutine load_M() !Mx=B
      use M_system, only: g_xc_shell,f_xc_shell,imass,vxc_aa_shell,exc_aa_shell,nssh_tot, &
      & g_h_shell, natoms, get_shell_ofatom_imu, get_shell_ofatom_issh, den_sh, den_or, &
      & arho_on, arhoi_on, rho_on, rhoi_on, arho_off, arhoij_off, rho_off, rhoij_off, &
      & s_mat, sm_mat, xc_overtol, orb2shell, neighn, neigh_j, neigh_b
      use M_fdata, only: gxc_1c,fxc_1c,exc_1c_0,vxc_1c_0, nssh, Qneutral
      use M_denslot, only: den_nat, den_atoms, den_offs
      integer :: iatom,count ,issh,kssh,alpha,beta,imu, matom, katom
      integer :: ks, ka, ksh, ks2, ka2, ksh2
      integer :: kmatom, kalpha
      integer :: ineigh, jatom, in1, in2, jssh, inu
      logical :: onsite
      ! igsn: 0=sin GSN; 1=ec.117 (simplificado, congelado en Q^R); 2=ec.117+Delta_alpha (ec.119);
      !       3=ec.117-Delta_alpha (test de signo); 4=sistema COMPLETO linealizado (III.D, opcion (b):
      !       coeficientes vivos en Qin -> al converger resuelve la estacionariedad exacta de la energia viva)
      ! Medido en scan fino H2O (fdata_superspline), gap E-min vs F=0 / max|Fz+dE/dz|:
      ! igsn=0: 1.21 mA / 0.055 eV/A ; igsn=1: 3.22 mA / 0.35 ; igsn=2: 1.83 mA / 0.43 ; igsn=3: 5.16 mA / 0.30
      ! igsn=4: 0.22 mA / 0.012 eV/A  (mulliken_dipole como referencia: 3.02 mA / 0.15)
      integer, parameter :: igsn = 4
      real(dp) :: nR_aa, naR_aa, qk, exc_R, muxc_R, exc_aR, muxc_aR
      real(dp) :: dexc_dum, d2exc_dum, dmuxc_dum, d2muxc_dum
      real(dp) :: Mba, nR_bb, naR_bb, qg, dexc_b, dmuxc_b, exc_dum, muxc_dum, delta_a
      real(dp) :: dexc_b2, dmuxc_b2, Ssh, abar, abarL, dmu, d2mu, dmuL, d2muL
      real(dp) :: dn, dnL, Smunu, dv, pref, Mv, Nv
      g_h_shell = 0.0_dp
      g_xc_shell=0.0_dp
      vxc_aa_shell = 0.0_dp
      f_xc_shell=0.0_dp
      gsnM = 0.0_dp
      gsnB = 0.0_dp
      count=0
      do iatom=1,natoms
        do issh=1,nssh(imass(iatom))
          alpha = count + issh
          exc_aa_shell(alpha) = exc_1c_0(issh,imass(iatom))
          vxc_aa_shell(alpha) = vxc_1c_0(issh,issh,imass(iatom))
          do kssh=1, nssh(imass(iatom))
            beta = count + kssh
            f_xc_shell(alpha,beta) = fxc_1c(issh,kssh,imass(iatom))
            g_xc_shell(alpha,beta) = gxc_1c(issh,issh,kssh,imass(iatom))
            exc_aa_shell(alpha) = exc_aa_shell(alpha) - Qneutral(kssh, imass(iatom))*f_xc_shell(alpha,beta)
            vxc_aa_shell(alpha) = vxc_aa_shell(alpha) - Qneutral(kssh, imass(iatom))*g_xc_shell(alpha,beta)
          end do
        end do
        count = count + nssh(imass(iatom))
      end do
      if (gh_local) then
        if (.not. ghs_ok) call build_ghs_lr()
        do beta = 1, nssh_tot
          katom = get_iatom_ofshell(beta)
          do alpha = 1, nssh_tot
            g_h_shell(alpha,beta) = g_h_shell(alpha,beta) + ghs_lr(alpha,katom)
          end do
        end do
      end if
      do iatom = 1, natoms
        do imu=1,num_orb(imass(iatom))
          alpha = get_shell_ofatom_imu(iatom,imu)
          matom=neigh_self(iatom)
          if (gh_local) then
            do ks = 1, den_nat(matom,iatom)
              ka = den_atoms(ks,matom,iatom)
              do ksh = 1, nssh(imass(ka))
                beta = get_shell_ofatom_issh(ka,ksh)
                g_h_shell(alpha,beta) = g_h_shell(alpha,beta) +&
                & g_h(den_offs(ks,matom,iatom)+ksh,imu,imu, matom, iatom) / (2*get_l_ofshell(alpha) + 1)
              end do
            end do
          else
          do katom = 1, natoms
            do kssh = 1, nssh(imass(katom))
              beta = get_shell_ofatom_issh(katom,kssh)
              g_h_shell(alpha,beta) = g_h_shell(alpha,beta) +&
              & g_h(beta,imu,imu, matom, iatom) / (2*get_l_ofshell(alpha) + 1)
            end do
          end do
          end if
        end do
      end do
      ! GSN terms of the simplified stationary system (eq. 117, XC_basic doc):
      ! eps_xc(n^R_aa) - eps_xc(n^aR_aa) - V_xc(n^R_aa) + V_xc(n^aR_aa),
      ! frozen at the reference (neutral) charges. n^R_aa = sum_gamma Q0_gamma M^gamma_aa
      ! via den_sh; n^aR_aa restricts gamma to shells of the same atom.
      ! igsn = 1..3: version simplificada ec. 117 (congelada en Q^R), con/sin Delta_alpha (ec. 119)
      if (igsn >= 1 .and. igsn <= 3) then
      do alpha = 1, nssh_tot
        iatom = get_iatom_ofshell(alpha)
        issh = get_issh_ofshell(alpha)
        matom = neigh_self(iatom)
        nR_aa = 0.0_dp
        naR_aa = 0.0_dp
        do ks = 1, den_nat(matom,iatom)
          katom = den_atoms(ks,matom,iatom)
          do ksh = 1, nssh(imass(katom))
            qk = Qneutral(ksh, imass(katom))
            nR_aa = nR_aa + qk*den_sh(den_offs(ks,matom,iatom)+ksh,issh,issh,matom,iatom)
            if (katom == iatom) naR_aa = naR_aa + qk*den_sh(den_offs(ks,matom,iatom)+ksh,issh,issh,matom,iatom)
          end do
        end do
        call xc_calc(nR_aa, exc_R, muxc_R, dexc_dum, dmuxc_dum, d2exc_dum, d2muxc_dum)
        call xc_calc(naR_aa, exc_aR, muxc_aR, dexc_dum, dmuxc_dum, d2exc_dum, d2muxc_dum)
        exc_aa_shell(alpha) = exc_aa_shell(alpha) + exc_R - exc_aR
        vxc_aa_shell(alpha) = vxc_aa_shell(alpha) + muxc_R - muxc_aR
        ! Delta_alpha (eq. 119): GSN response surviving at Q=Q^R,
        ! Delta = sum_beta M^beta_aa (e'-V')(n^R_bb) Q^R_beta
        !       - sum_{beta in a} M^beta_aa (e'-V')(n^{a,R}_bb) Q^R_beta
        if (igsn >= 2) then
          delta_a = 0.0_dp
          do ks = 1, den_nat(matom,iatom)
          katom = den_atoms(ks,matom,iatom)
          do kssh = 1, nssh(imass(katom))
            qk = Qneutral(kssh, imass(katom))
            Mba = den_sh(den_offs(ks,matom,iatom)+kssh,issh,issh,matom,iatom)
            if (abs(Mba*qk) < 1.0e-12_dp) cycle
            kmatom = neigh_self(katom)
            nR_bb = 0.0_dp
            naR_bb = 0.0_dp
            do ks2 = 1, den_nat(kmatom,katom)
              ka2 = den_atoms(ks2,kmatom,katom)
              do ksh2 = 1, nssh(imass(ka2))
                qg = Qneutral(ksh2, imass(ka2))
                nR_bb = nR_bb + qg*den_sh(den_offs(ks2,kmatom,katom)+ksh2,kssh,kssh,kmatom,katom)
                if (ka2 == katom) naR_bb = naR_bb + qg*den_sh(den_offs(ks2,kmatom,katom)+ksh2,kssh,kssh,kmatom,katom)
              end do
            end do
            call xc_calc(nR_bb, exc_dum, muxc_dum, dexc_b, dmuxc_b, d2exc_dum, d2muxc_dum)
            delta_a = delta_a + Mba*(dexc_b - dmuxc_b)*qk
            if (katom == iatom) then
              call xc_calc(naR_bb, exc_dum, muxc_dum, dexc_b, dmuxc_b, d2exc_dum, d2muxc_dum)
              delta_a = delta_a - Mba*(dexc_b - dmuxc_b)*qk
            end if
          end do
          end do
          if (igsn == 2) exc_aa_shell(alpha) = exc_aa_shell(alpha) + delta_a
          if (igsn == 3) exc_aa_shell(alpha) = exc_aa_shell(alpha) - delta_a
        end if
      end do
      end if

      ! igsn = 4: sistema COMPLETO linealizado (seccion III.D del doc, opcion (b): los
      ! coeficientes epsilon'/V' se evaluan en las densidades vivas construidas con Qin;
      ! al converger el SCF se satisface la estacionariedad exacta de la energia viva).
      if (igsn == 4) then
        ! (i) constantes GSN vivas de (eps_aa - v_aa), ecs. 101-102 evaluadas en Qin:
        !     eps_xc(n_aa) - eps_xc(n^a_aa) - V_xc(n_aa) + V_xc(n^a_aa)
        do alpha = 1, nssh_tot
          iatom = get_iatom_ofshell(alpha)
          issh = get_issh_ofshell(alpha)
          call xc_calc(arho_on(issh,issh,iatom), exc_R, muxc_R, dexc_dum, dmuxc_dum, d2exc_dum, d2muxc_dum)
          call xc_calc(arhoi_on(issh,issh,iatom), exc_aR, muxc_aR, dexc_dum, dmuxc_dum, d2exc_dum, d2muxc_dum)
          exc_aa_shell(alpha) = exc_aa_shell(alpha) + exc_R - exc_aR
          vxc_aa_shell(alpha) = vxc_aa_shell(alpha) + muxc_R - muxc_aR
        end do
        ! (ii) respuesta GSN del doble conteo en la MATRIZ (ecs. 103-106):
        !     A(alpha,beta) += -(e'-V')(n_bb) dn_bb/dQ_alpha [+ (e'-V')(n^b_bb) dn^b_bb/dQ_alpha si alpha en b]
        !     con dn_bb/dQ_alpha = M^alpha_bb / S_bb (den_sh / solape esferico on-site)
        do beta = 1, nssh_tot
          katom = get_iatom_ofshell(beta)
          kssh = get_issh_ofshell(beta)
          kmatom = neigh_self(katom)
          Ssh = sm_mat(kssh,kssh,kmatom,katom)
          if (abs(Ssh) < xc_overtol) Ssh = sign(xc_overtol, Ssh)
          call xc_calc(arho_on(kssh,kssh,katom), exc_dum, muxc_dum, dexc_b, dmuxc_b, d2exc_dum, d2muxc_dum)
          call xc_calc(arhoi_on(kssh,kssh,katom), exc_dum, muxc_dum, dexc_b2, dmuxc_b2, d2exc_dum, d2muxc_dum)
          do ks = 1, den_nat(kmatom,katom)
            ka = den_atoms(ks,kmatom,katom)
            do ksh = 1, nssh(imass(ka))
              alpha = get_shell_ofatom_issh(ka,ksh)
              Mba = den_sh(den_offs(ks,kmatom,katom)+ksh,kssh,kssh,kmatom,katom)/Ssh
              if (abs(Mba) < 1.0e-14_dp) cycle
              gsnM(alpha,beta) = gsnM(alpha,beta) - (dexc_b - dmuxc_b)*Mba
              if (ka == katom) gsnM(alpha,beta) = gsnM(alpha,beta) + (dexc_b2 - dmuxc_b2)*Mba
            end do
          end do
        end do
        ! (iii) respuesta de banda (ec. 91): gsnB(alpha) = sum_{pares,munu} P_numu dv^olsxc_munu/dQ_alpha
        !     dv/dQ = V''(nbar)(M^a/S)(n_munu - S_munu nbar) + V'(nbar) N^a
        !           - [V''(nbarL)(M^a/S)(nL_munu - S_munu nbarL) + V'(nbarL) N^a]  (solo alpha en a,b)
        do iatom = 1, natoms
          in1 = imass(iatom)
          do ineigh = 1, neighn(iatom)
            jatom = neigh_j(ineigh,iatom)
            in2 = imass(jatom)
            onsite = (iatom == jatom .and. neigh_b(ineigh,iatom) == 0)
            do issh = 1, nssh(in1)
              do jssh = 1, nssh(in2)
                if (onsite) then
                  abar  = arho_on(issh,jssh,iatom)
                  abarL = arhoi_on(issh,jssh,iatom)
                else
                  abar  = arho_off(issh,jssh,ineigh,iatom)
                  abarL = arhoij_off(issh,jssh,ineigh,iatom)
                end if
                Ssh = sm_mat(issh,jssh,ineigh,iatom)
                if (.not. onsite) Ssh = sqrt(Ssh*Ssh + xc_overtol*xc_overtol)
                call xc_calc(abar, exc_dum, muxc_dum, dexc_dum, dmu, d2exc_dum, d2mu)
                call xc_calc(abarL, exc_dum, muxc_dum, dexc_dum, dmuL, d2exc_dum, d2muL)
                do imu = 1, num_orb(in1)
                  if (orb2shell(imu,in1) /= issh) cycle
                  do inu = 1, num_orb(in2)
                    if (orb2shell(inu,in2) /= jssh) cycle
                    if (onsite) then
                      dn  = rho_on(imu,inu,iatom)
                      dnL = rhoi_on(imu,inu,iatom)
                      Smunu = 0.0_dp
                      if (imu == inu) Smunu = 1.0_dp
                    else
                      dn  = rho_off(imu,inu,ineigh,iatom)
                      dnL = rhoij_off(imu,inu,ineigh,iatom)
                      Smunu = s_mat(imu,inu,ineigh,iatom)
                    end if
                    pref = rho(imu,inu,ineigh,iatom)
                    if (abs(pref) < 1.0e-14_dp) cycle
                    do ks = 1, den_nat(ineigh,iatom)
                      katom = den_atoms(ks,ineigh,iatom)
                      do ksh = 1, nssh(imass(katom))
                        alpha = get_shell_ofatom_issh(katom,ksh)
                        Mv = den_sh(den_offs(ks,ineigh,iatom)+ksh,issh,jssh,ineigh,iatom)/Ssh
                        Nv = den_or(den_offs(ks,ineigh,iatom)+ksh,imu,inu,ineigh,iatom)
                        if (abs(Mv) < 1.0e-14_dp .and. abs(Nv) < 1.0e-14_dp) cycle
                        dv = d2mu*Mv*(dn - Smunu*abar) + dmu*Nv
                        if (katom == iatom .or. katom == jatom) then
                          dv = dv - d2muL*Mv*(dnL - Smunu*abarL) - dmuL*Nv
                        end if
                        gsnB(alpha) = gsnB(alpha) + pref*dv
                      end do
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end if
    end subroutine  load_M

  end subroutine stationary_charges
