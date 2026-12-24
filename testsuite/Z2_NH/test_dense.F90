program test_dense
  use Dense_projector_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  integer, parameter :: dp=kind(0.d0)
  real(dp) :: k(3,3), b(3,3), c(3,3), expected(3,3), eye(3,3), dt
  integer :: status, i
  eye=0.d0
  do i=1,3
    eye(i,i)=1.d0
  end do
  k=0.d0
  call slice_exp(k,0.2d0,b,status)
  call check(status==0,'zero status')
  call close(b,eye,1.d-14,'zero exponential')
  k(1,1)=1.d0; k(2,2)=-2.d0; k(3,3)=3.d0
  expected=0.d0
  do i=1,3
    expected(i,i)=exp(-0.2d0*k(i,i))
  end do
  call slice_exp(k,0.2d0,b,status)
  call check(status==0,'diagonal status')
  call close(b,expected,1.d-13,'diagonal')
  k=0.d0; k(1,2)=2.d0; k(2,3)=-3.d0
  expected=eye-0.4d0*k+0.08d0*matmul(k,k)
  call slice_exp(k,0.4d0,b,status)
  call check(status==0,'nilpotent status')
  call close(b,expected,1.d-13,'nilpotent degree two')
  k=k+2.d0*eye
  expected=exp(-0.8d0)*expected
  call slice_exp(k,0.4d0,b,status)
  call check(status==0,'defective status')
  call close(b,expected,1.d-13,'defective Jordan exponential')
  k=0.d0; k(1,2)=0.8d0; k(2,1)=0.8d0
  expected=eye; expected(1,1)=cosh(0.2d0); expected(2,2)=cosh(0.2d0)
  expected(1,2)=-sinh(0.2d0); expected(2,1)=-sinh(0.2d0)
  call slice_exp(k,0.25d0,b,status)
  call check(status==0,'bond status')
  call close(b,expected,1.d-13,'equal signs hyperbolic bond')
  k(2,1)=-0.8d0
  expected=eye; expected(1,1)=cos(0.2d0); expected(2,2)=cos(0.2d0)
  expected(1,2)=-sin(0.2d0); expected(2,1)=sin(0.2d0)
  call slice_exp(k,0.25d0,b,status)
  call check(status==0,'rotation status')
  call close(b,expected,1.d-13,'opposite signs rotation')
  k=reshape([0.3d0,-0.8d0,0.2d0, 0.6d0,-0.2d0,0.7d0, -0.5d0,0.4d0,0.1d0],[3,3])
  call slice_exp(k,0.7d0,b,status)
  call check(status==0,'generic status')
  call slice_exp(k,-0.7d0,c,status)
  call check(status==0,'inverse status')
  call close(matmul(c,b),eye,1.d-12,'inverse')
  call slice_exp(transpose(k),0.7d0,c,status)
  call check(status==0,'transpose status')
  call close(c,transpose(b),1.d-13,'transpose')
  dt=1.d-6
  call slice_exp(k,dt,b,status)
  call check(status==0,'derivative status')
  call slice_exp(k,-dt,c,status)
  call check(status==0,'derivative negative status')
  call close((b-c)/(2.d0*dt),-k,1.d-9,'derivative')
  k=0.d0; k(1,1)=-100.d0; k(2,2)=100.d0
  expected=eye; expected(1,1)=exp(100.d0); expected(2,2)=exp(-100.d0)
  call slice_exp(k,1.d0,b,status)
  call check(status==0,'large norm status')
  call close(b,expected,1.d-11,'large norm')
  k(1,1)=ieee_value(0.d0,ieee_quiet_nan)
  call slice_exp(k,1.d0,b,status)
  call check(status==dense_bad_input,'reject NaN input')
  print *, 'dense projector checks passed'
contains
  subroutine check(ok,label)
    logical, intent(in) :: ok
    character(*), intent(in) :: label
    if (.not.ok) then
      print *, 'FAIL: ',label
      stop 1
    end if
  end subroutine check
  subroutine close(actual,want,tol,label)
    real(dp), intent(in) :: actual(:,:),want(:,:),tol
    character(*), intent(in) :: label
    call check(maxval(abs(actual-want))<=tol*max(1.d0,maxval(abs(want))),label)
  end subroutine close
end program test_dense
