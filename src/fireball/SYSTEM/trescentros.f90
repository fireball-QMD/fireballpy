subroutine trescentros (interaction, isorp, in1, in2, indna, x, y, cost, eps, bcnax)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_system, only: numorb_max
  use M_fdata, only: hx_bcna, hy_bcna, hx_den3, hy_den3, numx3c_bcna, numy3c_bcna, &
    & numx3c_den3, numy3c_den3, x3cmax_bcna, y3cmax_bcna, x3cmax_den3, y3cmax_den3, &
    & bcna_01, bcna_02, bcna_03, bcna_04, bcna_05, &
    & den3_01, den3_02, den3_03, den3_04, den3_05, &
    & ntheta, ME3c_max, icon3c, index_max3c, mvalue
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
  real(dp), intent (out), dimension (numorb_max, numorb_max) :: bcnax
  integer iME
  integer index
  integer kforce
  integer nl
  real(dp) argument
  real(dp) cost2
  real(dp) dQ_Ldx
  real(dp) dQ_Ldy
  real(dp) Q_L
  real(dp) sint
  integer nx, ny
  real(dp) xxmax, yymax
  real(dp) hx, hy
  real(dp), dimension (0:ntheta - 1, ME3c_max) :: bcnalist
  real(dp), dimension (numorb_max, numorb_max) :: bcnam
  real(dp), dimension (ME3c_max) :: hlist
  real(dp), dimension (0:ntheta - 1) :: p
  kforce = 0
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
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, bcna_02(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy) 
      bcnalist(1,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, bcna_03(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy) 
      bcnalist(2,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, bcna_04(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy) 
      bcnalist(3,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, bcna_05(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy) 
      bcnalist(4,iME) = Q_L
    end do
  !else if (interaction .eq. 2) then
  !  hx = hx_xc3c(isorp,index)
  !  hy = hy_xc3c(isorp,index)
  !  nx = numx3c_xc3c(isorp,index)
  !  ny = numy3c_xc3c(isorp,index)
  !  xxmax = x3cmax_xc3c(isorp,index)
  !  yymax = y3cmax_xc3c(isorp,index)
  !  do iME = 1, index_max3c(in1,in2)
  !    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_01(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),0), Q_L, dQ_Ldx, dQ_Ldy) 
  !    bcnalist(0,iME) = Q_L
  !    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_02(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy) 
  !    bcnalist(1,iME) = Q_L
  !    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_03(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy) 
  !    bcnalist(2,iME) = Q_L
  !    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_04(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy) 
  !    bcnalist(3,iME) = Q_L
  !    call interpolate_3c (x, y, kforce, nx, ny, hx, hy, xc3c_05(1,1,iME,isorp,index), &
  !      & ipow_3c(mvalue(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy) 
  !    bcnalist(4,iME) = Q_L
  !  end do
  else if (interaction .eq. 3) then
    hx = hx_den3(isorp,index)
    hy = hy_den3(isorp,index)
    nx = numx3c_den3(isorp,index)
    ny = numy3c_den3(isorp,index)
    xxmax = x3cmax_den3(isorp,index)
    yymax = y3cmax_den3(isorp,index)
    do iME = 1, index_max3c(in1,in2)
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_01(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),0), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(0,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_02(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(1,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_03(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(2,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_04(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(3,iME) = Q_L
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3_05(:,:,iME,isorp,index), &
      & ipow_3c(mvalue(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(4,iME) = Q_L
    end do
  end if
  cost2 = cost**2
  ! U17 cause 1, piece 1: exact sin(theta), zero on the bond axis (was clipped
  ! to 1e-5, sint >= 3.2e-3). Must match Dtrescentros.
  argument = (1.0_dp - cost)*(1.0_dp + cost)
  if (argument .lt. 0.0_dp) argument = 0.0_dp
  sint = sqrt(argument)
  p(0) = 1.0_dp
  p(1) = cost
  p(2) = (3.0_dp*cost2 - 1.0_dp)/2.0_dp
  p(3) = (5.0_dp*cost2*cost - 3.0_dp*cost)/2.0_dp
  p(4) = (35.0_dp*cost2*cost2 - 30.0_dp*cost2 + 3.0_dp)/8.0_dp
  do iME = 1, index_max3c(in1,in2)
    hlist(iME) = 0.0_dp
    do nl = 0, ntheta - 1
      hlist(iME) = hlist(iME) + p(nl)*bcnalist(nl,iME)
    end do
    if (mvalue(iME,in1,in2) .eq. 1) then
      hlist(iME) = hlist(iME)*sint
    end if
  end do
  call recover_3c (in1, in2, hlist, bcnam)
  call rotate_fb (in1, in2, eps, bcnam, bcnax)
  return
end subroutine trescentros
