! deps3center.f90 (U17 causas 1-3; forma cerrada de J. Ortega, Dtrescentros_limits sec. 4)
! ===========================================================================
! deps/dratm y deps/dr1 del sistema molecular de tres centros,
! eps = (xhat, yhat, zhat), zhat = sighat = r21/d, xhat en el plano de los tres
! atomos hacia el tercero, yhat = zhat x xhat (epsilon(rhat, sighat)).
!
!   d eps/d ratm = T/rho
!   d eps/d r1   = P + (z/d - 1/2)*T/rho
!
!   T(ix,i,1) =  yhat(i)*yhat(ix),  T(ix,i,2) = -xhat(i)*yhat(ix),  T(ix,i,3) = 0
!   P(ix,i,1) = zhat(i)*xhat(ix)/d, P(ix,i,2) = zhat(i)*yhat(ix)/d,
!   P(ix,i,3) = (zhat(i)*zhat(ix) - delk(i,ix))/d
!   z = sighat . rnabc,  rho = |rnabc - z*sighat|
!
! Zona del eje (sin(theta) = rho/|rnabc| <= sint_zone = 1e-5, igual que en
! Dtrescentros): solo P; Dtrescentros anade el giro de los elementos mvalue = 1.
! r1, r2 y ratm ya no se usan; se mantienen en la interfaz.
! ===========================================================================
subroutine deps3center (r1, r2, r21, distance12, ratm, rnabc, eps3, dera3, der13)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: delk
  implicit none
  real(dp), intent(in) :: distance12
  real(dp), dimension(3, 3), intent(in) :: eps3
  real(dp), dimension(3), intent(in) :: r1, r2, r21, ratm, rnabc
  real(dp), dimension(3, 3, 3), intent(out) :: dera3
  real(dp), dimension(3, 3, 3), intent(out) :: der13
  real(dp), parameter :: sint_zone = 1.0e-5_dp   ! = umbral de inzone en Dtrescentros
  integer :: imu, ix
  real(dp) :: z, rho, zfac, xmag
  real(dp), dimension(3) :: sighat, rperp
  real(dp), dimension(3, 3, 3) :: twist

  sighat = r21/distance12
  z = sighat(1)*rnabc(1) + sighat(2)*rnabc(2) + sighat(3)*rnabc(3)
  rperp = rnabc - z*sighat
  rho = sqrt(rperp(1)**2 + rperp(2)**2 + rperp(3)**2)
  xmag = sqrt(rnabc(1)**2 + rnabc(2)**2 + rnabc(3)**2)

  ! Transporte paralelo
  do ix = 1, 3
    do imu = 1, 3
      der13(ix,imu,1) = eps3(imu,3)*eps3(ix,1)/distance12
      der13(ix,imu,2) = eps3(imu,3)*eps3(ix,2)/distance12
      der13(ix,imu,3) = (eps3(imu,3)*eps3(ix,3) - delk(imu,ix))/distance12
    end do
  end do
  dera3 = 0.0_dp
  if (rho .le. sint_zone*xmag) return

  ! Giro alrededor del enlace
  do ix = 1, 3
    do imu = 1, 3
      twist(ix,imu,1) = eps3(imu,2)*eps3(ix,2)
      twist(ix,imu,2) = - eps3(imu,1)*eps3(ix,2)
      twist(ix,imu,3) = 0.0_dp
    end do
  end do
  zfac = z/distance12 - 0.5_dp
  dera3 = twist/rho
  der13 = der13 + zfac*twist/rho
end subroutine deps3center
