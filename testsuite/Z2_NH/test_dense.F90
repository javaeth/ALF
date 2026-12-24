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
  call sparse_checks()
  call projector_checks()
  call large_products()
  print *, 'dense projector checks passed'
contains
  subroutine large_products()
    ! Above GNU's default external-BLAS threshold. Rotate p independent
    ! two-site pairs. Two slices give (cos(2*angle))**p at the boundary.
    integer, parameter :: p=40,n=2*p
    real(dp), parameter :: angle=0.6_dp
    real(dp) :: generator(n,n),slices(n,n,2),trial(n,p),green(n,n),logdet,ld
    integer :: j,code
    generator=0.d0
    trial=0.d0
    do j=1,p
      trial(j,j)=1.d0
      generator(j,j+p)=1.d0
      generator(j+p,j)=-1.d0
    enddo
    call slice_exp(generator,angle,slices(:,:,1),code)
    call check(code==0,'large exponential')
    slices(:,:,2)=slices(:,:,1)
    call project(slices,trial,1,logdet,green,code)
    call check(code==0,'large projector')
    call check(abs(logdet-p*log(cos(2*angle)))<1.d-11,'large overlap')
    call check(abs(green(1,1+p)-cos(angle)*sin(angle)/cos(2*angle))<1.d-12,'large bra orientation')
    call slice_logdet(trial,slices(:,:,1),trial,ld,code)
    call check(code==0.and.abs(ld-p*log(cos(angle)))<1.d-11,'large local product')
  end subroutine

  subroutine sparse_checks()
    ! Asymmetric periodic signs, both lattice degrees and dense fallback.
    integer, parameter :: n=16
    integer :: degree,j,r,order,code
    real(dp) :: generator(n,n),result(n,n),reference(n,n),power(n,n)
    do degree=4,7
      generator=0.d0
      do j=1,n
        do r=1,degree
          generator(1+mod(j-1+r,n),j)=merge(0.8d0,-0.8d0,mod(j+2*r,3)==0)
        enddo
      enddo
      generator(:,1)=0.d0
      generator(3,2)=1.d-15
      reference=0.d0
      do j=1,n
        reference(j,j)=1.d0
      enddo
      power=reference
      do order=1,36
        power=matmul(power,-0.25d0*generator)/real(order,dp)
        reference=reference+power
      enddo
      call slice_exp(generator,0.25d0,result,code)
      call check(code==0,'sparse slice status')
      call close(result,reference,2.d-14,'sparse or fallback vs direct dense Taylor sum')
    enddo
  end subroutine

  subroutine projector_checks()
    real(dp) :: slices(3,3,4),trial(3,2),green(3,3),density(3,3),logdet
    real(dp) :: left(3,2),right(3,2),overlap(2,2),inverse(2,2),want(3,3),det
    real(dp) :: one(3,1),two_slices(3,3,2),empty(3,0),full(3,3)
    real(dp), allocatable :: long_slices(:,:,:),reversed(:,:,:)
    real(dp) :: reverse_log,reverse_g(3,3)
    integer :: t,cut,j,code
    trial=eye(:,1:2)
    do t=1,4
      slices(:,:,t)=eye
    end do
    ! A deliberately asymmetric, noncommuting history, with p>1.
    slices(1,2,1)=0.3d0; slices(3,1,1)=-0.2d0
    slices(2,3,2)=0.4d0; slices(1,1,2)=1.2d0
    slices(3,2,3)=-0.6d0; slices(2,1,3)=0.1d0
    slices(1,3,4)=0.5d0; slices(2,2,4)=0.8d0
    do cut=1,3
      right=trial; left=trial
      do t=1,cut
        right=matmul(slices(:,:,t),right)
      end do
      do t=4,cut+1,-1
        left=matmul(transpose(slices(:,:,t)),left)
      end do
      overlap=matmul(transpose(left),right)
      det=overlap(1,1)*overlap(2,2)-overlap(1,2)*overlap(2,1)
      inverse(1,1)=overlap(2,2)/det; inverse(2,2)=overlap(1,1)/det
      inverse(1,2)=-overlap(1,2)/det; inverse(2,1)=-overlap(2,1)/det
      want=eye-matmul(matmul(right,inverse),transpose(left))
      call project(slices,trial,cut,logdet,green,code)
      call check(code==0,'short projector status')
      call check(abs(logdet-log(abs(det)))<1.d-12,'short determinant')
      call close(green,want,1.d-12,'direct product and left ordering')
      density=eye-green
      call close(matmul(density,density),density,1.d-12,'projector idempotence')
      call check(abs(sum([(density(j,j),j=1,3)])-2.d0)<1.d-12,'projector trace')
      call check(maxval(abs(density-transpose(density)))>1.d-3,'asymmetric density')
    end do
    allocate(reversed(3,3,4))
    do t=1,4
      reversed(:,:,t)=transpose(slices(:,:,5-t))
    end do
    call project(slices,trial,2,logdet,green,code)
    call check(code==0,'time reversal source status')
    call project(reversed,trial,2,reverse_log,reverse_g,code)
    call check(code==0,'time reversal status')
    call check(abs(reverse_log-logdet)<1.d-12,'time reversal determinant')
    call close(reverse_g,transpose(green),1.d-12,'time reversal green')
    one=eye(:,1:1)
    two_slices(:,:,1)=eye; two_slices(:,:,2)=eye
    call project(two_slices,one,1,logdet,green,code)
    call check(code==0 .and. abs(logdet)<1.d-14,'positive determinant')
    two_slices(1,1,1)=-1.d0
    call project(two_slices,one,1,logdet,green,code)
    call check(code==0 .and. abs(logdet)<1.d-14,'negative determinant magnitude')
    call close(green,eye-matmul(one,transpose(one)),1.d-13,'negative determinant green')
    two_slices(:,:,1)=eye
    two_slices(1,1,1)=0.d0; two_slices(2,2,1)=0.d0
    two_slices(1,2,1)=1.d0; two_slices(2,1,1)=1.d0
    call project(two_slices,one,1,logdet,green,code)
    call check(code==dense_zero_weight,'exact zero overlap')
    two_slices(:,:,1)=0.d0
    call project(two_slices,one,1,logdet,green,code)
    call check(code==dense_rank_loss,'propagation rank loss')
    call project(slices,empty,2,logdet,green,code)
    call check(code==0 .and. logdet==0.d0,'vacuum determinant')
    call close(green,eye,0.d0,'vacuum green')
    full=eye
    call project(slices,full,2,logdet,green,code)
    call check(code==0,'full occupancy status')
    call check(abs(logdet-log(0.96d0))<1.d-12,'full occupancy determinant')
    call close(green,0.d0*eye,1.d-12,'full occupancy green')
    allocate(long_slices(3,3,400))
    do t=1,400
      long_slices(:,:,t)=0.d0
      long_slices(1,1,t)=exp(5.d0)
      long_slices(2,2,t)=exp(-2.d0)
      long_slices(3,3,t)=exp(0.5d0)
    end do
    call project(long_slices,trial,200,logdet,green,code)
    call check(code==0,'long diagonal status')
    call project(long_slices,trial,200,reverse_log,reverse_g,code,3)
    call check(code==0.and.abs(logdet-reverse_log)<1.d-9,'long partial blocks')
    call close(green,reverse_g,1.d-12,'long grouped green')
    call check(abs(logdet-1200.d0)<1.d-9,'long log determinant exceeds direct range')
    want=eye; want(1,1)=0.d0; want(2,2)=0.d0
    call close(green,want,1.d-12,'long diagonal green')
    ! The propagated columns have unit norm, but the overlap is nearly
    ! singular. Grouping must keep its small, nonzero weight.
    do t=1,400
      long_slices(:,:,t)=eye
    enddo
    long_slices(1,1,1)=1.d-12
    long_slices(3,1,1)=1.d0
    long_slices(1,3,1)=-1.d0
    long_slices(3,3,1)=0.d0
    call project(long_slices,trial,200,logdet,green,code)
    call check(code==0.and.abs(logdet-log(1.d-12))<1.d-3,'small midpoint overlap')
    call project(long_slices,trial,200,reverse_log,reverse_g,code,8)
    call check(code==0.and.abs(reverse_log-logdet)<1.d-3,'small grouped overlap')
    call close(reverse_g,green,1.d-3,'small overlap relative green')
    call project(slices,trial,0,logdet,green,code)
    call check(code==dense_bad_input,'invalid cut')
    call project(slices,trial,4,logdet,green,code)
    call check(code==dense_bad_input,'invalid final cut')
    call project(slices,trial,2,logdet,green,code,0)
    call check(code==dense_bad_input,'invalid interval')
    ! Tiny finite weights must never be treated as zero by a cutoff.
    two_slices(:,:,1)=eye; two_slices(:,:,2)=eye
    two_slices(1,1,1)=1.d-200
    call project(two_slices,one,1,logdet,green,code)
    call check(code==0,'tiny nonzero determinant status')
    call check(abs(logdet-log(1.d-200))<1.d-12,'tiny nonzero log determinant')
    call close(green,eye-matmul(one,transpose(one)),1.d-12,'tiny weight green')
  end subroutine projector_checks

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
