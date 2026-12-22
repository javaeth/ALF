! Real symmetric hopping factors for the two pi-flux altermagnets.
module real_hopping_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: Op_T, Ndim, N_FL_eff
  implicit none
  private
  public :: hopping_init,hopping_clear,hop
  type block
    integer, allocatable :: site(:)
    real(dp), allocatable :: h(:,:,:)
  end type
  type(block), allocatable :: blocks(:,:)
  real(dp), allocatable :: scratch(:,:)
  ! Checkerboard factors in contiguous storage, bonds padded to four sites.
  integer, allocatable :: site4(:,:,:)
  real(dp), allocatable :: h4(:,:,:,:,:)
  logical :: small
contains
  subroutine hopping_init()
    integer k,f,n,s,i,info
    real(dp), allocatable :: q(:,:),w(:),work(:),a(:,:)
    allocate(blocks(size(Op_T,1),N_FL_eff),scratch(Ndim,Ndim))
    do f=1,N_FL_eff
      do k=1,size(blocks,1)
        associate(b=>blocks(k,f),op=>Op_T(k,f))
          n=size(op%P)
          b%site=op%P
          allocate(b%h(n,n,-2:2),q(n,n),w(n),work(64*n),a(n,n))
          q=real(op%O,dp)
          call dsyev('V','U',n,q,n,w,work,size(work),info)
          if (info/=0) error stop 'DSYEV failed for real hopping'
          do s=-2,2
            if (s==0) cycle
            do i=1,n
              a(:,i)=q(:,i)*exp(real(op%g,dp)*w(i)*s/2)
            enddo
            call dgemm('N','T',n,n,n,1.d0,a(1,1),n,q(1,1),n,0.d0,b%h(1,1,s),n)
          enddo
          deallocate(q,w,work,a)
        end associate
      enddo
    enddo
    small=.true.
    do f=1,N_FL_eff
      do k=1,size(blocks,1)
        small=small.and.size(blocks(k,f)%site)==4
      enddo
    enddo
    if (small) then
      allocate(site4(4,size(blocks,1),N_FL_eff),h4(4,4,-2:2,size(blocks,1),N_FL_eff))
      do f=1,N_FL_eff
        do k=1,size(blocks,1)
          site4(:,k,f)=blocks(k,f)%site
          h4(:,:,:,k,f)=blocks(k,f)%h
        enddo
      enddo
    endif
    ! Real hopping only uses Op_make, so release its two input arrays
    ! after conversion. No complex eigensystem was allocated by Op_set.
    do f=1,size(Op_T,2)
      do k=1,size(Op_T,1)
        deallocate(Op_T(k,f)%O,Op_T(k,f)%P)
      enddo
    enddo
  end subroutine

  subroutine hopping_clear()
    deallocate(blocks,scratch)
    if (small) deallocate(site4,h4)
  end subroutine

  ! s counts signed half steps. Each block is symmetric, but reversing
  ! the multiplication side or taking the inverse reverses their order.
  subroutine hop(g,f,s,left)
    real(dp), intent(inout), contiguous :: g(:,:)
    integer, intent(in) :: f,s
    logical, intent(in) :: left
    integer k,start,step,last,m,n,i
    m=size(g,2)
    start=1
    last=size(blocks,1)
    step=1
    if (left .eqv. (s>0)) then
      start=last
      last=1
      step=-1
    endif
    if (small) then
      call plaquettes(g,size(g,1),m,site4(:,:,f),h4(:,:,s,:,f),start,last,step,left)
      return
    endif
    do k=start,last,step
      associate(b=>blocks(k,f))
        n=size(b%site)
        if (n>4) then
          ! Dense hopping of one spin on a contiguous range of sites.
          i=b%site(1)
          if (left) then
            call dgemm('N','N',n,m,n,1.d0,b%h(1,1,s),n,g(i,1),Ndim,0.d0,scratch(1,1),Ndim)
            g(i:i+n-1,:)=scratch(:n,:m)
          else
            call dgemm('N','N',Ndim,n,n,1.d0,g(1,i),Ndim,b%h(1,1,s),n,0.d0,scratch(1,1),Ndim)
            g(:,i:i+n-1)=scratch(:,:n)
          endif
        else
          call local_hop(g,b%h(:,:,s),b%site,left)
        endif
      end associate
    enddo
  end subroutine

  ! All plaquette factors on a strip of g before moving to the next strip, so each strip stays
  ! in cache. Left products work on eight columns at a time in a transposed buffer.
  subroutine plaquettes(g,n,m,p,h,start,last,step,left)
    integer, parameter :: nc=8,nr=32
    integer, intent(in) :: n,m,p(:,:),start,last,step
    real(dp), intent(inout) :: g(n,m)
    real(dp), intent(in) :: h(:,:,:)
    logical, intent(in) :: left
    real(dp) w(nc,n),x,y,z,q
    integer i,j,k,c,a1,a2,a3,a4,e
    if (left) then
      do j=1,m,nc
        c=min(nc,m-j+1)
        if (c<nc) w=0
        do i=1,n
          w(:c,i)=g(i,j:j+c-1)
        enddo
        do k=start,last,step
          a1=p(1,k)
          a2=p(2,k)
          a3=p(3,k)
          a4=p(4,k)
          !$omp simd private(x,y,z,q)
          do i=1,nc
            x=w(i,a1)
            y=w(i,a2)
            z=w(i,a3)
            q=w(i,a4)
            w(i,a1)=h(1,1,k)*x+h(1,2,k)*y+h(1,3,k)*z+h(1,4,k)*q
            w(i,a2)=h(2,1,k)*x+h(2,2,k)*y+h(2,3,k)*z+h(2,4,k)*q
            w(i,a3)=h(3,1,k)*x+h(3,2,k)*y+h(3,3,k)*z+h(3,4,k)*q
            w(i,a4)=h(4,1,k)*x+h(4,2,k)*y+h(4,3,k)*z+h(4,4,k)*q
          enddo
        enddo
        do i=1,n
          g(i,j:j+c-1)=w(:c,i)
        enddo
      enddo
    else
      do j=1,n,nr
        e=min(n,j+nr-1)
        do k=start,last,step
          a1=p(1,k)
          a2=p(2,k)
          a3=p(3,k)
          a4=p(4,k)
          !$omp simd private(x,y,z,q)
          do i=j,e
            x=g(i,a1)
            y=g(i,a2)
            z=g(i,a3)
            q=g(i,a4)
            g(i,a1)=h(1,1,k)*x+h(1,2,k)*y+h(1,3,k)*z+h(1,4,k)*q
            g(i,a2)=h(2,1,k)*x+h(2,2,k)*y+h(2,3,k)*z+h(2,4,k)*q
            g(i,a3)=h(3,1,k)*x+h(3,2,k)*y+h(3,3,k)*z+h(3,4,k)*q
            g(i,a4)=h(4,1,k)*x+h(4,2,k)*y+h(4,3,k)*z+h(4,4,k)*q
          enddo
        enddo
      enddo
    endif
  end subroutine

  ! Keep the two small kernels at fixed size so the compiler can unroll
  ! the dot products without invoking a general MATMUL for every site.
  subroutine local_hop(g,h,p,left)
    integer, intent(in) :: p(:)
    logical, intent(in) :: left
    real(dp), intent(in) :: h(:,:)
    real(dp), intent(inout), contiguous :: g(:,:)
    integer i,j,k,l
    i=p(1)
    j=p(2)
    if (size(p)==2) then
      if (left) then
        call pair(g(i,:),g(j,:),h)
      else
        call pair(g(:,i),g(:,j),h)
      endif
    else
      k=p(3)
      l=p(4)
      if (left) then
        call plaquette(g(i,:),g(j,:),g(k,:),g(l,:),h)
      else
        call plaquette(g(:,i),g(:,j),g(:,k),g(:,l),h)
      endif
    endif
  end subroutine

  subroutine pair(a,b,h)
    real(dp), intent(inout) :: a(:),b(:)
    real(dp), intent(in) :: h(2,2)
    integer i
    real(dp) x,y
    do i=1,size(a)
      x=a(i)
      y=b(i)
      a(i)=h(1,1)*x+h(1,2)*y
      b(i)=h(2,1)*x+h(2,2)*y
    enddo
  end subroutine

  subroutine plaquette(a,b,c,d,h)
    real(dp), intent(inout) :: a(:),b(:),c(:),d(:)
    real(dp), intent(in) :: h(4,4)
    integer i
    real(dp) x,y,z,w
    do i=1,size(a)
      x=a(i)
      y=b(i)
      z=c(i)
      w=d(i)
      a(i)=h(1,1)*x+h(1,2)*y+h(1,3)*z+h(1,4)*w
      b(i)=h(2,1)*x+h(2,2)*y+h(2,3)*z+h(2,4)*w
      c(i)=h(3,1)*x+h(3,2)*y+h(3,3)*z+h(3,4)*w
      d(i)=h(4,1)*x+h(4,2)*y+h(4,3)*z+h(4,4)*w
    enddo
  end subroutine
end module
