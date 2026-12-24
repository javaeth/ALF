! Whole-line determinant via sparse exponential actions on occupied orbitals.
module Z2_NH_worldline_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Dense_projector_mod, only: thin_qr, overlap_logdet, dense_unstable
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: line_plan, prepare_lines, line_logdet

  type line_plan
    private
    integer :: degree,order=0,block
    real(dp) :: step
    integer, allocatable :: neighbor(:,:),field(:,:,:)
  end type
contains
  ! Called after evaluate_history has validated the graph and parameters.
  ! Unsupported geometries or steps use the existing dense calculation.
  subroutine prepare_lines(plan,bonds,n,coupling,dt,enabled)
    type(line_plan), intent(out) :: plan
    integer, intent(in) :: bonds(:,:),n
    real(dp), intent(in) :: coupling,dt
    logical, intent(out) :: enabled
    integer :: d,i,j,b,k,side,slot(n)
    real(dp) :: alpha,term
    enabled=.false.
    if (n<1.or.size(bonds,1)/=2) return
    if (any(bonds<1).or.any(bonds>n)) return
    d=2*size(bonds,2)/n
    if (d/=4.and.d/=6) return
    plan%step=-dt*coupling
    if (abs(plan%step)>1._dp/d.or.plan%step==0._dp) return
    allocate(plan%neighbor(d,n),plan%field(d,n,2))
    slot=0
    do b=1,size(bonds,2)
      do side=1,2
        i=bonds(side,b); j=bonds(3-side,b)
        slot(i)=slot(i)+1
        if (slot(i)>d) return
        plan%neighbor(slot(i),i)=j
        ! A row of K for the right half, a row of K^T for the left.
        plan%field(slot(i),i,:)=[2*b-2+side,2*b+1-side]
      enddo
    enddo
    if (any(slot/=d)) return
    plan%degree=d
    ! Both 1- and infinity-norms are bounded by alpha, hence so is
    ! the 2-norm. The Taylor tail after k terms is <= e^alpha times
    ! alpha^(k+1)/(k+1)!. Target less than one double-precision ulp.
    alpha=d*abs(plan%step)
    term=alpha
    do k=1,32
      term=term*alpha/(k+1)
      if (exp(alpha)*term<=epsilon(1._dp)/4) exit
    enddo
    if (k>32) return
    plan%order=k
    ! Starting with orthonormal columns, the condition number acquired
    ! between QR steps is bounded by exp(2 * block * alpha) <= exp(6).
    plan%block=int(3._dp/max(alpha,3._dp/16))
    enabled=.true.
  end subroutine

  subroutine line_logdet(plan,z,P,value,status)
    type(line_plan), intent(in) :: plan
    integer, intent(in) :: z(:,:)
    real(dp), intent(in) :: P(:,:)
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), allocatable :: q(:,:,:),base(:,:),work(:,:,:),signs(:,:)
    real(dp) :: scale(2),rcond
    integer :: n,np,m,side,s,t,k,src,i,j
    n=size(P,1); np=size(P,2); m=size(z,2)/2
    status=dense_unstable
    if (plan%order==0) return
    if (n/=size(plan%neighbor,2).or.np>n) return
    if (size(z,1)/=n*plan%degree.or.m<1.or.2*m/=size(z,2)) return
    status=0; value=0._dp
    if (np==0) return
    allocate(q(n,np,2),base(np,n),work(np,n,2),signs(plan%degree,n))
    scale=0._dp
    do side=1,2
      base=transpose(P)
      do s=1,m
        t=merge(s,2*m+1-s,side==1)
        do i=1,n
          do j=1,plan%degree
            signs(j,i)=real(z(plan%field(j,i,side),t),dp)
          enddo
        enddo
        ! Horner: X_k = Q + (-dt K / k) X_{k+1}. Store orbital
        ! coefficients contiguously for all particles at a given site.
        src=1
        work(:,:,src)=base
        do k=plan%order,1,-1
          call action(plan%neighbor,signs,plan%step/k,base,work(:,:,src),work(:,:,3-src))
          src=3-src
        enddo
        if (mod(s,plan%block)==0.or.s==m) then
          q(:,:,side)=transpose(work(:,:,src))
          call thin_qr(q(:,:,side),scale(side),status)
          if (status/=0) return
          if (s<m) base=transpose(q(:,:,side))
        else
          base=work(:,:,src)
        endif
      enddo
    enddo
    call overlap_logdet(q(:,:,2),q(:,:,1),value,rcond,status)
    if (status/=0) return
    value=value+sum(scale)
    if (.not.ieee_is_finite(value).or.rcond<sqrt(epsilon(1._dp))) status=dense_unstable
  end subroutine

  subroutine action(nb,w,f,base,x,y)
    integer, contiguous, intent(in) :: nb(:,:)
    real(dp), contiguous, intent(in) :: w(:,:),base(:,:),x(:,:)
    real(dp), intent(in) :: f
    real(dp), contiguous, intent(out) :: y(:,:)
    integer :: i
    if (size(nb,1)==4) then
      do i=1,size(nb,2)
        y(:,i)=base(:,i)+f*(w(1,i)*x(:,nb(1,i))+w(2,i)*x(:,nb(2,i)) &
                           +w(3,i)*x(:,nb(3,i))+w(4,i)*x(:,nb(4,i)))
      enddo
    else
      do i=1,size(nb,2)
        y(:,i)=base(:,i)+f*(w(1,i)*x(:,nb(1,i))+w(2,i)*x(:,nb(2,i)) &
                           +w(3,i)*x(:,nb(3,i))+w(4,i)*x(:,nb(4,i)) &
                           +w(5,i)*x(:,nb(5,i))+w(6,i)*x(:,nb(6,i)))
      enddo
    endif
  end subroutine
end module Z2_NH_worldline_mod
