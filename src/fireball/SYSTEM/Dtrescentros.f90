subroutine Dtrescentros (interaction, isorp, in1, in2, indna, x, y, cost, eps, depsA, depsB, rhat, sighat, bcnax, f3naXa, f3naXb, f3naXc)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_system, only: numorb_max
  use M_fdata, only: hx_bcna, hy_bcna, hx_den3, hy_den3, numx3c_bcna, numy3c_bcna, &
    & numx3c_den3, numy3c_den3, x3cmax_bcna, y3cmax_bcna, x3cmax_den3, y3cmax_den3, &
    & bcna_01, bcna_02, bcna_03, bcna_04, bcna_05, &
    & den3_01, den3_02, den3_03, den3_04, den3_05, &
    & ntheta, ME3c_max, icon3c, index_max3c, mvalue, num_orb
  implicit none
  integer, external :: ipow_3c   ! U17 causa 3 (interpolate_3c.f90)
  integer, intent (in) :: in1
  integer, intent (in) :: in2
  integer, intent (in) :: indna
  integer, intent (in) :: interaction
  integer, intent (in) :: isorp
  real(dp), intent (in) :: cost
  real(dp), intent (in) :: x
  real(dp), intent (in) :: y
  real(dp), intent (in), dimension (3, 3) :: eps
  real(dp), intent (in), dimension (3, 3, 3) :: depsA
  real(dp), intent (in), dimension (3, 3, 3) :: depsB
  real(dp), intent (in), dimension (3) :: rhat
  real(dp), intent (in), dimension (3) :: sighat
  real(dp), intent (out), dimension (numorb_max, numorb_max) :: bcnax
  real(dp), intent (out), dimension (3, numorb_max, numorb_max) :: f3naXa
  real(dp), intent (out), dimension (3, numorb_max, numorb_max) :: f3naXb
  real(dp), intent (out), dimension (3, numorb_max, numorb_max) :: f3naXc
  integer imu
  integer iME
  integer index
  integer inu
  integer ix
  integer kforce
  integer nl
  real(dp) amt
  real(dp) argument
  real(dp) bmt
  real(dp) cost2
  real(dp) dQ_Ldx
  real(dp) dQ_Ldy
  real(dp) Q_L
  real(dp) sint
  real(dp) hx, hy
  integer nx, ny
  real(dp) xxmax, yymax, xinv
  real(dp), dimension (0:ntheta - 1, ME3c_max) :: bcnalist
  real(dp), dimension (numorb_max, numorb_max) :: bcnam
  real(dp), dimension (0:ntheta - 1) :: dpp
  real(dp), dimension (ME3c_max) :: dphlist
  real(dp), dimension (0:ntheta - 1, ME3c_max) :: dxbcnalist
  real(dp), dimension (ME3c_max) :: dxhlist
  real(dp), dimension (0:ntheta - 1, ME3c_max) :: dybcnalist
  real(dp), dimension (ME3c_max) :: dyhlist
  real(dp), dimension (3, numorb_max, numorb_max) :: f3naMa
  real(dp), dimension (3, numorb_max, numorb_max) :: f3naMb
  real(dp), dimension (ME3c_max) :: hlist
  real(dp), dimension (ME3c_max) :: g1list, gp1list
  integer jm
  real(dp) crossmag
  real(dp), dimension (3) :: crossv
  real(dp), dimension (ME3c_max) :: hglist
  real(dp), dimension (numorb_max, numorb_max) :: gmat
  real(dp), dimension (3, numorb_max, numorb_max) :: fzero, ftmp
  real(dp), dimension (3, 3, 3) :: twist3, twist1
  real(dp), dimension (0:ntheta - 1) :: p
  real(dp), dimension (numorb_max, numorb_max) :: temp
  kforce = 1
  index = icon3c(in1,in2,indna)
  if (interaction .eq. 1) then
   hx = hx_bcna(isorp,index)
   hy = hy_bcna(isorp,index)
   nx = numx3c_bcna(isorp,index)
   ny = numy3c_bcna(isorp,index)
   xxmax = x3cmax_bcna(isorp,index)
   yymax = y3cmax_bcna(isorp,index)
   do iME = 1, index_max3c(in1,in2)
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, bcna_01(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),0), Q_L, dQ_Ldx, dQ_Ldy)
    bcnalist(0,iME) = Q_L
    dxbcnalist(0,iME) = dQ_Ldx
    dybcnalist(0,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy,  bcna_02(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy) 
    bcnalist(1,iME) = Q_L
    dxbcnalist(1,iME) = dQ_Ldx
    dybcnalist(1,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy,  bcna_03(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy) 
    bcnalist(2,iME) = Q_L
    dxbcnalist(2,iME) = dQ_Ldx
    dybcnalist(2,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy,  bcna_04(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy) 
    bcnalist(3,iME) = Q_L
    dxbcnalist(3,iME) = dQ_Ldx
    dybcnalist(3,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy,  bcna_05(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy) 
    bcnalist(4,iME) = Q_L
    dxbcnalist(4,iME) = dQ_Ldx
    dybcnalist(4,iME) = dQ_Ldy
   end do
  !else if (interaction .eq. 2) then
  ! hx = hx_xc3c(isorp,index)
  ! hy = hy_xc3c(isorp,index)
  ! nx = numx3c_xc3c(isorp,index)
  ! ny = numy3c_xc3c(isorp,index)
  ! xxmax = x3cmax_xc3c(isorp,index)
  ! yymax = y3cmax_xc3c(isorp,index)
  ! do iME = 1, index_max3c(in1,in2)
  !  call interpolate_3c (x, y, kforce, nx, ny, hx, hy,  xc3c_01(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),0), Q_L, dQ_Ldx, dQ_Ldy) 
  !  bcnalist(0,iME) = Q_L
  !  dxbcnalist(0,iME) = dQ_Ldx
  !  dybcnalist(0,iME) = dQ_Ldy
  !  call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_02(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy) 
  !  bcnalist(1,iME) = Q_L
  !  dxbcnalist(1,iME) = dQ_Ldx
  !  dybcnalist(1,iME) = dQ_Ldy
  !  call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_03(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy) 
  !  bcnalist(2,iME) = Q_L
  !  dxbcnalist(2,iME) = dQ_Ldx
  !  dybcnalist(2,iME) = dQ_Ldy
  !  call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_04(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy) 
  !  bcnalist(3,iME) = Q_L
  !  dxbcnalist(3,iME) = dQ_Ldx
  !  dybcnalist(3,iME) = dQ_Ldy
  !  call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_05(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy) 
  !  bcnalist(4,iME) = Q_L
  !  dxbcnalist(4,iME) = dQ_Ldx
  !  dybcnalist(4,iME) = dQ_Ldy
  ! end do
  else if (interaction .eq. 3) then
   hx = hx_den3(isorp,index)
   hy = hy_den3(isorp,index)
   nx = numx3c_den3(isorp,index)
   ny = numy3c_den3(isorp,index)
   xxmax = x3cmax_den3(isorp,index)
   yymax = y3cmax_den3(isorp,index)
   do iME = 1, index_max3c(in1,in2)
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, &
     &       den3_01(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),0), Q_L, dQ_Ldx, dQ_Ldy)
    bcnalist(0,iME) = Q_L
    dxbcnalist(0,iME) = dQ_Ldx
    dybcnalist(0,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_02(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy)
    bcnalist(1,iME) = Q_L
    dxbcnalist(1,iME) = dQ_Ldx
    dybcnalist(1,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy,  den3_03(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy)
    bcnalist(2,iME) = Q_L
    dxbcnalist(2,iME) = dQ_Ldx
    dybcnalist(2,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_04(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy)
    bcnalist(3,iME) = Q_L
    dxbcnalist(3,iME) = dQ_Ldx
    dybcnalist(3,iME) = dQ_Ldy
    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_05(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy)
    bcnalist(4,iME) = Q_L
    dxbcnalist(4,iME) = dQ_Ldx
    dybcnalist(4,iME) = dQ_Ldy
   end do
  end if
  ! U17 cause 1, piece 1: exact sin(theta), as in trescentros.
  argument = (1.0_dp - cost)*(1.0_dp + cost)
  if (argument .lt. 0.0_dp) argument = 0.0_dp
  sint = sqrt(argument)
  p(0) = 1.0_dp
  p(1) = cost
  cost2 = cost*cost
  p(2) = (3.0_dp*cost2 - 1.0_dp)/2.0_dp
  p(3) = (5.0_dp*cost2*cost - 3.0_dp*cost)/2.0_dp
  p(4) = (35.0_dp*cost2*cost2 - 30.0_dp*cost2 + 3.0_dp)/8.0_dp
  dpp(0) = 0.0_dp
  dpp(1) = 1.0_dp
  dpp(2) = 3.0_dp*cost
  dpp(3) = (15.0_dp*cost2 - 3.0_dp)/2.0_dp
  dpp(4) = (35.0_dp*cost*cost2 - 15.0_dp*cost)/2.0_dp
  do iME = 1, index_max3c(in1,in2)
   hlist(iME) = 0.0_dp
   dphlist(iME) = 0.0_dp
   dxhlist(iME) = 0.0_dp
   dyhlist(iME) = 0.0_dp
   do nl = 0, ntheta - 1
    hlist(iME) = hlist(iME) + p(nl)*bcnalist(nl,iME)
    dphlist(iME) = dphlist(iME) + dpp(nl)*bcnalist(nl,iME)
    dxhlist(iME) = dxhlist(iME) + p(nl)*dxbcnalist(nl,iME)
    dyhlist(iME) = dyhlist(iME) + p(nl)*dybcnalist(nl,iME)
   end do
   ! U17 cause 1, piece 2: for mvalue = 1 (element = sint*g) keep g and g' and
   ! expand amt*dphlist and bmt*dphlist below without dividing by sint.
   if (mvalue(iME,in1,in2) .eq. 1) then
    g1list(iME) = hlist(iME)
    gp1list(iME) = dphlist(iME)
    dxhlist(iME) = dxhlist(iME)*sint
    dyhlist(iME) = dyhlist(iME)*sint
    dphlist(iME) = 0.0_dp
    hlist(iME) = hlist(iME)*sint
   else
    g1list(iME) = 0.0_dp
    gp1list(iME) = 0.0_dp
   end if
  end do
  call recover_3c (in1, in2, hlist, bcnam)
  call rotate_fb (in1, in2,  eps, bcnam, bcnax)
  do ix = 1, 3
   ! U17 causa 3 (J. Ortega): con interpolate_3c, g*xinv y amt*dphlist tienen
   ! limite finito en x -> 0; solo se protege x = 0 exacto.
   if (x .gt. 1.0e-12_dp) then
     xinv = 1.0_dp/x
   else
     xinv = 0.0_dp
   end if
   amt = (sighat(ix) - cost*rhat(ix))*xinv
   ! piece 2, atom 3: amt = -sint*thetahat*xinv, thetahat = cost*eps(:,1) - sint*sighat
   do iME = 1, index_max3c(in1,in2)
    if (mvalue(iME,in1,in2) .eq. 1) then
     hlist(iME) = rhat(ix)*dxhlist(iME) &
       & + g1list(iME)*cost*(cost*eps(ix,1) - sint*sighat(ix))*xinv &
       & + sint*gp1list(iME)*amt
    else
     hlist(iME) = rhat(ix)*dxhlist(iME) + amt*dphlist(iME)
    end if
   end do
   call recover_3c (in1, in2, hlist, temp)
   do inu = 1, num_orb(in2)
    do imu = 1, num_orb(in1)
     f3naMa(ix,imu,inu) = temp(imu,inu)
    end do
   end do
   bmt = (cost*sighat(ix) - rhat(ix))/y
   ! piece 2, atom 1: bmt = -sint*eps(:,1)/y
   do iME = 1, index_max3c(in1,in2)
    if (mvalue(iME,in1,in2) .eq. 1) then
     hlist(iME) = - sighat(ix)*dyhlist(iME) + g1list(iME)*cost*eps(ix,1)/y &
       & + sint*gp1list(iME)*bmt - hlist(iME)/2.0_dp
    else
     hlist(iME) = - sighat(ix)*dyhlist(iME) + bmt*dphlist(iME) - hlist(iME)/2.0_dp
    end if
   end do
   call recover_3c (in1, in2, hlist, temp)
   do inu = 1, num_orb(in2)
    do imu = 1, num_orb(in1)
     f3naMb(ix,imu,inu) = temp(imu,inu)
    end do
   end do
  end do
  call rotated (in1, in2, eps, depsA, bcnam, f3naMa, f3naXa)
  call rotated (in1, in2, eps, depsB, bcnam, f3naMb, f3naXb)
  ! U17 cause 1, piece 3: rotation of the local frame about the bond near the axis.
  ! Outside the zone, deps3center gives d(eps)/dr = twist/rho, and for mvalue = 1
  ! (element = sint*g = (rho/x)*g) rotated yields the finite twist*g/x. Inside the
  ! zone (|r21 x rnabc| < 1e-2, same criterion as deps3center) deps3center omits
  ! that rotation, so its limit is added here for the mvalue = 1 elements:
  ! d/dr3: twist3*(g/x), d/dr1: (z/y - 1/2)*twist3*(g/x), z = x*cost.
  ! The rotation of the M >= 2 parts is still omitted (zero on the axis only if
  ! the tables are regular, cause 2).
  crossv(1) = sighat(2)*rhat(3) - sighat(3)*rhat(2)
  crossv(2) = sighat(3)*rhat(1) - sighat(1)*rhat(3)
  crossv(3) = sighat(1)*rhat(2) - sighat(2)*rhat(1)
  ! U17 causa 3 (J. Ortega): zona del eje por el angulo, sin(theta) <= 1e-5,
  ! igual que sint_zone de deps3center (antes |r21 x rnabc| < 1e-2).
  crossmag = sqrt(crossv(1)**2 + crossv(2)**2 + crossv(3)**2)
  if ((crossmag .le. 1.0e-5_dp) .and. (x .gt. 1.0e-12_dp)) then
   xinv = 1.0_dp/x
   do iME = 1, index_max3c(in1,in2)
    hglist(iME) = g1list(iME)*xinv
   end do
   call recover_3c (in1, in2, hglist, gmat)
   do ix = 1, 3
    do jm = 1, 3
     twist3(ix,jm,1) = eps(jm,2)*eps(ix,2)
     twist3(ix,jm,2) = - eps(jm,1)*eps(ix,2)
     twist3(ix,jm,3) = 0.0_dp
    end do
   end do
   twist1 = (x*cost/y - 0.5_dp)*twist3
   fzero = 0.0_dp
   call rotated (in1, in2, eps, twist3, gmat, fzero, ftmp)
   do inu = 1, num_orb(in2)
    do imu = 1, num_orb(in1)
     f3naXa(:,imu,inu) = f3naXa(:,imu,inu) + ftmp(:,imu,inu)
    end do
   end do
   call rotated (in1, in2, eps, twist1, gmat, fzero, ftmp)
   do inu = 1, num_orb(in2)
    do imu = 1, num_orb(in1)
     f3naXb(:,imu,inu) = f3naXb(:,imu,inu) + ftmp(:,imu,inu)
    end do
   end do
  end if
  do inu = 1, num_orb(in2)
    do imu = 1, num_orb(in1)
     f3naXa(:,imu,inu) = - f3naXa(:,imu,inu)
     f3naXb(:,imu,inu) = - f3naXb(:,imu,inu)
     f3naXc(:,imu,inu) = - f3naXa(:,imu,inu) - f3naXb(:,imu,inu)
    end do
  end do
  return
end subroutine Dtrescentros
