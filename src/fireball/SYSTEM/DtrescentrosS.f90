subroutine DtrescentrosS (isorp, in1, in2, indna, x, y, cost, rhat, sighat, bcnax, f3naXa, f3naXb, f3naXc)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_system, only: ithetamax
  use M_fdata, only: hx_den3, hy_den3, numx3c_den3, numy3c_den3, x3cmax_den3, y3cmax_den3, &
    & den3S_01, den3S_02, den3S_03, den3S_04, den3S_05, &
    & ntheta, MES_max, icon3c, index_maxS, mvalueS, nssh, nsh_max
  implicit none
  integer, external :: ipow_3c   ! U17 causa 3 (interpolate_3c.f90)
  integer, intent (in) :: in1
  integer, intent (in) :: in2
  integer, intent (in) :: indna
  integer, intent (in) :: isorp
  real(dp), intent (in) :: cost
  real(dp), intent (in) :: x
  real(dp), intent (in) :: y
  real(dp), intent (in), dimension (3) :: rhat
  real(dp), intent (in), dimension (3) :: sighat
  real(dp), intent (out), dimension (nsh_max, nsh_max) :: bcnax
  real(dp), intent (out), dimension (3, nsh_max, nsh_max) :: f3naXa
  real(dp), intent (out), dimension (3, nsh_max, nsh_max) :: f3naXb
  real(dp), intent (out), dimension (3, nsh_max, nsh_max) :: f3naXc
  integer imu
  integer iME
  integer index
  integer inu
  integer ix
  integer kforce
  integer nl
  integer nx
  integer ny
  real(dp) amt
  real(dp) argument
  real(dp) bmt
  real(dp) cost2
  real(dp) dQ_Ldx
  real(dp) dQ_Ldy
  real(dp) Q_L
  real(dp) sint
  real(dp) xxmax
  real(dp) yymax
  real(dp) hx
  real(dp) hy
  real(dp) xinv
  real(dp), dimension (0:ithetamax - 1, MES_max) :: bcnalist
  real(dp), dimension (0:ithetamax - 1) :: dpp
  real(dp), dimension (MES_max) :: dphlist
  real(dp), dimension (0:ithetamax - 1, MES_max) :: dxbcnalist
  real(dp), dimension (MES_max) :: dxhlist
  real(dp), dimension (0:ithetamax - 1, MES_max) :: dybcnalist
  real(dp), dimension (MES_max) :: dyhlist
  real(dp), dimension (3, nsh_max, nsh_max) :: f3naMa
  real(dp), dimension (3, nsh_max, nsh_max) :: f3naMb
  real(dp), dimension (MES_max) :: hlist
  real(dp), dimension (0:ithetamax - 1) :: p
  real(dp), dimension (nsh_max, nsh_max) :: temp
  do inu = 1, nssh(in2)
    do imu = 1, nssh(in1)
      bcnax(imu,inu) = 0.0_dp
      do ix = 1,3
          f3naMa(:,imu,inu) = 0.0_dp
          f3naMb(:,imu,inu) = 0.0_dp
          f3naXa(:,imu,inu) = 0.0_dp
          f3naXb(:,imu,inu) = 0.0_dp
      enddo
    end do
  end do
  kforce = 1
  index = icon3c(in1,in2,indna)
  hx = hx_den3(isorp,index)
  hy = hy_den3(isorp,index)
  nx = numx3c_den3(isorp,index)
  ny = numy3c_den3(isorp,index)
  xxmax = x3cmax_den3(isorp,index)
  yymax = y3cmax_den3(isorp,index)
  do iME = 1, index_maxS(in1,in2)
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3S_01(:,:,iME,isorp,index), &
      & ipow_3c(mvalueS(iME,in1,in2),0), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(0,iME) = Q_L
      dxbcnalist(0,iME) = dQ_Ldx
      dybcnalist(0,iME) = dQ_Ldy
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3S_02(:,:,iME,isorp,index), &
      & ipow_3c(mvalueS(iME,in1,in2),1), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(1,iME) = Q_L
      dxbcnalist(1,iME) = dQ_Ldx
      dybcnalist(1,iME) = dQ_Ldy
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3S_03(:,:,iME,isorp,index), &
      & ipow_3c(mvalueS(iME,in1,in2),2), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(2,iME) = Q_L
      dxbcnalist(2,iME) = dQ_Ldx
      dybcnalist(2,iME) = dQ_Ldy
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3S_04(:,:,iME,isorp,index), &
      & ipow_3c(mvalueS(iME,in1,in2),3), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(3,iME) = Q_L
      dxbcnalist(3,iME) = dQ_Ldx
      dybcnalist(3,iME) = dQ_Ldy
      call interpolate_3c (x, y, kforce, nx, ny, hx, hy, den3S_05(:,:,iME,isorp,index), &
      & ipow_3c(mvalueS(iME,in1,in2),4), Q_L, dQ_Ldx, dQ_Ldy)
      bcnalist(4,iME) = Q_L
      dxbcnalist(4,iME) = dQ_Ldx
      dybcnalist(4,iME) = dQ_Ldy
  end do
  argument = 1.0_dp - cost**2
  if (argument .lt. 1.0e-5_dp) argument = 1.0e-5_dp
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
  do iME = 1, index_maxS(in1,in2)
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
    if (mvalueS(iME,in1,in2) .eq. 1) then
    dxhlist(iME) = dxhlist(iME)*sint
    dyhlist(iME) = dyhlist(iME)*sint
    dphlist(iME) = dphlist(iME)*sint - cost*hlist(iME)/sint
    hlist(iME) = hlist(iME)*sint
    end if
  end do
  call recover_S (in1, in2, hlist, bcnax)
  do ix = 1, 3
    ! U17 causa 3: con interpolate_3c, amt*dphlist tiene limite finito; solo x = 0.
    if (x .gt. 1.0e-12_dp) then
      xinv = 1.0_dp/x
    else
      xinv = 0.0_dp
    end if
    amt = (sighat(ix) - cost*rhat(ix))*xinv
    do iME = 1, index_maxS(in1,in2)
    hlist(iME) = rhat(ix)*dxhlist(iME) + amt*dphlist(iME)
    end do
    call recover_S (in1, in2, hlist, temp)
    do inu = 1, nssh(in2)
    do imu = 1, nssh(in1)
      f3naMa(ix,imu,inu) = temp(imu,inu)
    end do
    end do
    bmt = (cost*sighat(ix) - rhat(ix))/y
    do iME = 1, index_maxS(in1,in2)
      hlist(iME) = - sighat(ix)*dyhlist(iME) + bmt*dphlist(iME) - hlist(iME)/2.0_dp
    end do
    call recover_S (in1, in2, hlist, temp)
    do inu = 1, nssh(in2)
    do imu = 1, nssh(in1)
      f3naMb(ix,imu,inu) = temp(imu,inu)
    end do
    end do
  end do
  do inu = 1, nssh(in2)
      do imu = 1, nssh(in1)
        f3naXa(:,imu,inu) = - f3naMa(:,imu,inu)
        f3naXb(:,imu,inu) = - f3naMb(:,imu,inu)
        f3naXc(:,imu,inu) = - f3naXa(:,imu,inu) - f3naXb(:,imu,inu)
      end do
  end do
  return
end subroutine DtrescentrosS
