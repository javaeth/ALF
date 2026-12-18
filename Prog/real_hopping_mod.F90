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
            call dgemm('N','T',n,n,n,1.d0,a,n,q,n,0.d0,b%h(:,:,s),n)
          enddo
          deallocate(q,w,work,a)
        end associate
      enddo
    enddo
  end subroutine

  subroutine hopping_clear()
    deallocate(blocks,scratch)
  end subroutine

  ! s counts signed half steps. Each block is symmetric, but reversing
  ! the multiplication side or taking the inverse reverses their order.
  subroutine hop(g,f,s,left)
    real(dp), intent(inout) :: g(Ndim,Ndim)
    integer, intent(in) :: f,s
    logical, intent(in) :: left
    integer k,start,step,last
    start=1
    last=size(blocks,1)
    step=1
    if (left .eqv. (s>0)) then
      start=last
      last=1
      step=-1
    endif
    do k=start,last,step
      associate(b=>blocks(k,f))
        if (size(b%site)==Ndim) then
          if (left) then
            call dgemm('N','N',Ndim,Ndim,Ndim,1.d0,b%h(:,:,s),Ndim,g,Ndim,0.d0,scratch,Ndim)
          else
            call dgemm('N','N',Ndim,Ndim,Ndim,1.d0,g,Ndim,b%h(:,:,s),Ndim,0.d0,scratch,Ndim)
          endif
          g=scratch
        else if (size(b%site)==4) then
          call local_hop(g,b%h(:,:,s),b%site,4,left)
        else
          call local_hop(g,b%h(:,:,s),b%site,2,left)
        endif
      end associate
    enddo
  end subroutine

  subroutine local_hop(g,h,p,m,left)
    integer, intent(in) :: m,p(m)
    logical, intent(in) :: left
    real(dp), intent(in) :: h(m,m)
    real(dp), intent(inout) :: g(Ndim,Ndim)
    integer i
    if (left) then
      do i=1,Ndim
        g(p,i)=matmul(h,g(p,i))
      enddo
    else
      do i=1,Ndim
        g(i,p)=matmul(h,g(i,p))
      enddo
    endif
  end subroutine
end module
