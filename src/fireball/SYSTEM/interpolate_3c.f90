! interpolate_3c.f90
! ===========================================================================
! U17, causa 3 (propuesta de J. Ortega, Causa3_resumen_practico): interpolacion
! de las tablas de tres centros en el primer intervalo de x (0 <= x < hx,
! x = R, distancia del tercer atomo al centro del enlace).
!
! Para x >= hx se llama a interpolate_2d sin cambios. Para x < hx:
!
!     c(x) = X**p * (alpha + beta*X**2),        X = x/hx,
!     beta = (v2/2**p - v1)/3,  alpha = v1 - beta,
!     v1 = c(hx), v2 = c(2*hx)   (interpolate_2d en los nodos x = hx, 2*hx),
!
! y, para ipow = 0 (l = 0 con mvalue = 0):
!
!     c(x) = c(0) + X**2*(alpha + beta*X**2),
!     beta = (w2 - 4*w1)/12,  alpha = w1 - beta,  w1,2 = v1,2 - c(0).
!
! Port a fireballpy: c(0) se toma de interpolate_2d en x = 0 (misma
! interpolacion en y que v1 y v2, Catmull-Rom), en lugar de la Lagrange
! cubica de interpolate_y0 del original.
!
! Exponente (ipow_3c):
!     mvalue = 0:  l = 0 -> 0;  l = 1, 3 -> 1;  l = 2, 4 -> 2
!     mvalue = 1:  l = 0, 2, 4 -> 1;  l = 1, 3 -> 2
! ===========================================================================
subroutine interpolate_3c (xin, yin, iforce, nx, ny, hx, hy, xintegral, ipow, Q_L, dQ_Ldx, dQ_Ldy)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_fdata, only: numXmax, numYmax
  implicit none
  integer, intent (in) :: iforce, nx, ny, ipow
  real(dp), intent (in) :: xin, yin, hx, hy
  real(dp), intent (in), dimension (numXmax, numYmax) :: xintegral
  real(dp), intent (out) :: Q_L, dQ_Ldx, dQ_Ldy

  real(dp) :: X, v1, v2, v1y, v2y, dum, c0, c0y, w1, w2, w1y, w2y
  real(dp) :: alpha, beta, alphay, betay, f2

  if (xin .ge. hx) then
    call interpolate_2d (xin, yin, iforce, nx, ny, hx, hy, xintegral, Q_L, dQ_Ldx, dQ_Ldy)
    return
  end if

  X = max(xin, 0.0_dp)/hx
  dQ_Ldx = 0.0_dp
  dQ_Ldy = 0.0_dp
  v1y = 0.0_dp
  v2y = 0.0_dp
  call interpolate_2d (hx, yin, iforce, nx, ny, hx, hy, xintegral, v1, dum, v1y)
  call interpolate_2d (2.0_dp*hx, yin, iforce, nx, ny, hx, hy, xintegral, v2, dum, v2y)

  if (ipow .eq. 0) then
    c0y = 0.0_dp
    call interpolate_2d (0.0_dp, yin, iforce, nx, ny, hx, hy, xintegral, c0, dum, c0y)
    w1 = v1 - c0
    w2 = v2 - c0
    beta = (w2 - 4.0_dp*w1)/12.0_dp
    alpha = w1 - beta
    Q_L = c0 + X*X*(alpha + beta*X*X)
    if (iforce .eq. 1) then
      w1y = v1y - c0y
      w2y = v2y - c0y
      betay = (w2y - 4.0_dp*w1y)/12.0_dp
      alphay = w1y - betay
      dQ_Ldx = (2.0_dp*X*alpha + 4.0_dp*X**3*beta)/hx
      dQ_Ldy = c0y + X*X*(alphay + betay*X*X)
    end if
  else
    f2 = 2.0_dp**ipow
    beta = (v2/f2 - v1)/3.0_dp
    alpha = v1 - beta
    Q_L = X**ipow*(alpha + beta*X*X)
    if (iforce .eq. 1) then
      betay = (v2y/f2 - v1y)/3.0_dp
      alphay = v1y - betay
      if (ipow .eq. 1) then
        dQ_Ldx = (alpha + 3.0_dp*X*X*beta)/hx
      else
        dQ_Ldx = (real(ipow, dp)*X**(ipow - 1)*alpha + real(ipow + 2, dp)*X**(ipow + 1)*beta)/hx
      end if
      dQ_Ldy = X**ipow*(alphay + betay*X*X)
    end if
  end if
end subroutine interpolate_3c

integer function ipow_3c (mval, l)
  implicit none
  integer, intent (in) :: mval, l
  if (mval .eq. 0) then
    if (l .eq. 0) then
      ipow_3c = 0
    else if (mod(l, 2) .eq. 1) then
      ipow_3c = 1
    else
      ipow_3c = 2
    end if
  else
    if (mod(l, 2) .eq. 0) then
      ipow_3c = 1
    else
      ipow_3c = 2
    end if
  end if
end function ipow_3c
