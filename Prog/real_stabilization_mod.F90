! Finite-temperature products X = Q D T. The left product is stored transposed.
module real_stabilization_mod
  use iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: factor, identity, refactor, green, displaced
  public :: trial, refactor_projector, green_projector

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
    enddo
    do i=1,n
      x%q(:i,i)=x%q(:i,i)/x%d(:i)
      tmp(:,i)=x%t(piv,i)
    enddo
    call dtrmm('L','U','N','N',n,n,1.d0,x%q,n,tmp,n)
    call move_alloc(tmp,x%t)
    call dorgqr(n,n,n,x%q,n,tau,work,size(work),info)
    if (info/=0) error stop 'DORGQR failed in real stabilization'
  end subroutine

  ! Projector: only the span of the propagated trial state enters the Green
  ! function. Keep an orthonormal basis Q and the accumulated sign of det(R).
  subroutine trial(x,p)
    type(factor), intent(inout) :: x
    real(dp), intent(in) :: p(:,:)
    x%q=p
    x%orientation=1
  end subroutine

  subroutine refactor_projector(x)
    type(factor), intent(inout) :: x
    real(dp) tau(size(x%q,2)),work(64*size(x%q,2))
    integer i,n,m,info
    n=size(x%q,1)
    m=size(x%q,2)
    call dgeqrf(n,m,x%q,n,tau,work,size(work),info)
    if (info/=0) error stop 'DGEQRF failed in real projector stabilization'
    do i=1,m
      if (x%q(i,i)==0) error stop 'Singular projected trial state. Reduce Nwrap.'
      if (x%q(i,i)<0) x%orientation=-x%orientation
    enddo
    call dorgqr(n,m,m,x%q,n,tau,work,size(work),info)
    if (info/=0) error stop 'DORGQR failed in real projector stabilization'
  end subroutine

  ! G = 1 - R (L^T R)^-1 L^T with orthonormal N x N_part factors.
  subroutine green_projector(r,l,g,sgn)
    type(factor), intent(in) :: r,l
    real(dp), intent(out) :: g(:,:)
    integer, intent(out) :: sgn
    real(dp) :: s(size(r%q,2),size(r%q,2)),b(size(r%q,2),size(r%q,1))
    integer i,n,m,info,piv(size(r%q,2))
    n=size(r%q,1)
    m=size(r%q,2)
    call dgemm('T','N',m,m,n,1.d0,l%q,n,r%q,n,0.d0,s,m)
    b=transpose(l%q)
    call dgesv(m,n,s,m,piv,b,m,info)
    if (info/=0) error stop 'Singular projector overlap'
    sgn=r%orientation*l%orientation
    do i=1,m
      if (piv(i)/=i) sgn=-sgn
      if (s(i,i)<0) sgn=-sgn
    enddo
    call dgemm('N','N',n,n,m,-1.d0,r%q,n,b,m,0.d0,g,n)
    do i=1,n
      g(i,i)=g(i,i)+1
    enddo
  end subroutine

  ! Split D = B S with B >= 1 and S <= 1. Form the bounded factors
  ! A = Br^-1 Qr^T, C = Ql Bl^-1, U = Sr Tr, V = Tl^T Sl.
  subroutine split(r,l,a,c,u,v)
    type(factor), intent(in) :: r,l
    real(dp), intent(out), contiguous :: a(:,:),c(:,:),u(:,:),v(:,:)
    real(dp) big(size(r%d)),small(size(r%d))
    integer i
    big=max(1.d0,r%d)
    small=min(1.d0,r%d)
    call flip(r%q,a)
    call flip(l%t,v)
    do i=1,size(r%d)
      a(:,i)=a(:,i)/big
      c(:,i)=l%q(:,i)/max(1.d0,l%d(i))
      u(:,i)=r%t(:,i)*small
      v(:,i)=v(:,i)*min(1.d0,l%d(i))
    enddo
  end subroutine

  ! Transpose in 8 x 8 tiles. Row access is slow, above all when N is a power of two.
  subroutine flip(x,y)
    real(dp), intent(in), contiguous :: x(:,:)
    real(dp), intent(out), contiguous :: y(:,:)
    integer i,j,p,q,n
    n=size(x,1)
    do q=1,n,8
      do p=1,n,8
        do j=q,min(q+7,n)
          do i=p,min(p+7,n)
            y(i,j)=x(j,i)
          enddo
        enddo
      enddo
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
