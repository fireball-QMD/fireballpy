subroutine deps2cent(r1,r2,eps2,deps2)
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use M_constants, only: delk

  implicit none
  real(dp), dimension(3), intent(in) :: r1, r2
  real(dp), dimension(3, 3), intent(in) :: eps2
  real(dp), dimension (3, 3, 3), intent(out) :: deps2
  integer :: ii,ix
  real(dp) :: dd,ddinv
  deps2=0.e0
  dd=sqrt((r2(1)-r1(1))**2+(r2(2)-r1(2))**2+(r2(3)-r1(3))**2)
  if(dd.lt.1.0e-4_dp)return
  ddinv=1.0/dd
  do ii=1,3
   do ix=1,3
    deps2(ix,ii,1)=eps2(ii,3)*eps2(ix,1)*ddinv
    deps2(ix,ii,2)=eps2(ii,3)*eps2(ix,2)*ddinv
    deps2(ix,ii,3)=-(delk(ii,ix)-eps2(ii,3)*eps2(ix,3))*ddinv
   end do
  end do
  return
end subroutine deps2cent
