! Finite-temperature products X = Q D T. The left product is stored transposed.
module real_stabilization_mod
  use iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: factor, identity, refactor, green, displaced

  type factor
    real(dp), allocatable :: q(:,:), d(:), t(:,:)
    integer :: orientation
  end type
contains
  subroutine identity(x,n)
    type(factor), intent(inout) :: x
    integer, intent(in) :: n
    integer i
    if (.not.allocated(x%q)) allocate(x%q(n,n),x%d(n),x%t(n,n))
    x%q=0
    do i=1,n
      x%q(i,i)=1
    enddo
    x%d=1
    x%t=x%q
    x%orientation=1
  end subroutine

  ! On entry the new time slices have already multiplied Q on the left.
  subroutine refactor(x)
    type(factor), intent(inout) :: x
    real(dp), allocatable :: tmp(:,:),work(:),tau(:)
    integer, allocatable :: piv(:)
    integer i,n,info
    n=size(x%d)
    allocate(tmp(n,n),work(128*(n+1)),tau(n),piv(n))
    do i=1,n
      x%q(:,i)=x%q(:,i)*x%d(i)
    enddo
    piv=0
    call dgeqp3(n,n,x%q,n,piv,tau,work,size(work),info)
    if (info/=0) error stop 'DGEQP3 failed in real stabilization'
    x%orientation=(-1)**count(tau/=0)
    do i=1,n
      x%d(i)=abs(x%q(i,i))
      if (x%d(i)==0) error stop 'Singular real product. Reduce Nwrap.'
      x%q(i,i:)=x%q(i,i:)/x%d(i)
      tmp(i,:)=x%t(piv(i),:)
    enddo
    call dtrmm('L','U','N','N',n,n,1.d0,x%q,n,tmp,n)
    call move_alloc(tmp,x%t)
    call dorgqr(n,n,n,x%q,n,tau,work,size(work),info)
    if (info/=0) error stop 'DORGQR failed in real stabilization'
  end subroutine

  ! Split D = B S with B >= 1 and S <= 1. Form the bounded factors
  ! A = Br^-1 Qr^T, C = Ql Bl^-1, U = Sr Tr, V = Tl^T Sl.
  subroutine split(r,l,a,c,u,v)
    type(factor), intent(in) :: r,l
    real(dp), intent(out) :: a(:,:),c(:,:),u(:,:),v(:,:)
    integer i
    do i=1,size(r%d)
      a(i,:)=r%q(:,i)/max(1.d0,r%d(i))
      c(:,i)=l%q(:,i)/max(1.d0,l%d(i))
      u(i,:)=r%t(i,:)*min(1.d0,r%d(i))
      v(:,i)=l%t(i,:)*min(1.d0,l%d(i))
    enddo
  end subroutine

  ! G = (I + R L)^-1 = C (A C + U V)^-1 A.
  subroutine green(r,l,g,sgn)
    type(factor), intent(in) :: r,l
    real(dp), intent(out) :: g(:,:)
    integer, intent(out) :: sgn
    real(dp), allocatable :: a(:,:),c(:,:),u(:,:),v(:,:),m(:,:)
    integer i,n,info,piv(size(g,1))
    n=size(g,1)
    allocate(a(n,n),c(n,n),u(n,n),v(n,n),m(n,n))
    call split(r,l,a,c,u,v)
    call dgemm('N','N',n,n,n,1.d0,a,n,c,n,0.d0,m,n)
    call dgemm('N','N',n,n,n,1.d0,u,n,v,n,1.d0,m,n)
    call dgesv(n,n,m,n,piv,a,n,info)
    if (info/=0) error stop 'Singular equal-time Green function'
    sgn=r%orientation*l%orientation
    do i=1,n
      if (piv(i)/=i) sgn=-sgn
      if (m(i,i)<0) sgn=-sgn
    enddo
    call dgemm('N','N',n,n,n,1.d0,c,n,a,n,0.d0,g,n)
  end subroutine

  ! Invert [I L; -R I] after scaling the lower block row by A and
  ! the right block column by C. The upper left block is G(0,0).
  subroutine displaced(r,l,gt0,g0t,gtt)
    type(factor), intent(in) :: r,l
    real(dp), intent(out) :: gt0(:,:),g0t(:,:),gtt(:,:)
    real(dp), allocatable :: a(:,:),c(:,:),u(:,:),v(:,:),m(:,:),rhs(:,:)
    integer n,i,info,piv(2*size(gt0,1))
    n=size(gt0,1)
    allocate(a(n,n),c(n,n),u(n,n),v(n,n),m(2*n,2*n),rhs(2*n,2*n))
    call split(r,l,a,c,u,v)
    rhs=0
    do i=1,n
      rhs(i,i)=1
    enddo
    m(:n,:n)=rhs(:n,:n)
    m(:n,n+1:)=v
    m(n+1:,:n)=-u
    call dgemm('N','N',n,n,n,1.d0,a,n,c,n,0.d0,m(n+1,n+1),2*n)
    rhs(n+1:,n+1:)=a
    call dgesv(2*n,2*n,m,2*n,piv,rhs,2*n,info)
    if (info/=0) error stop 'Singular time-displaced Green function'
    g0t=rhs(:n,n+1:)
    call dgemm('N','N',n,n,n,1.d0,c,n,rhs(n+1,1),2*n,0.d0,gt0,n)
    call dgemm('N','N',n,n,n,1.d0,c,n,rhs(n+1,n+1),2*n,0.d0,gtt,n)
  end subroutine
end module
