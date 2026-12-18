! Type-2 onsite spin decoupling with one or two propagated flavors.
module real_updates_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: nsigma,Op_V,Ndim,N_FL_eff
  use Fields_mod, only: Fields
  use Random_wrap, only: ranf_wrap
  use Control, only: Control_upgrade,Control_upgrade_eff
  implicit none
  private
  public :: updates_init,updates_clear,scale_field,update_slice
  real(dp), allocatable :: u(:,:,:),v(:,:,:)
  real(dp) :: field(-2:2,2),delta(-2:2,-2:2,2),shift(-2:2,-2:2,2),weight(-2:2)
contains
  subroutine updates_init(batch)
    integer, intent(in) :: batch
    type(Fields) :: sample
    integer i,j,f
    real(dp) phi(-2:2),z
    allocate(u(Ndim,batch,N_FL_eff),v(Ndim,batch,N_FL_eff))
    if (size(Op_V,1)==0) return
    call sample%make(1,1)
    sample%t=2
    do i=-2,2
      if (i==0) cycle
      sample%f(1,1)=i
      phi(i)=real(sample%Phi(1,1),dp)
      weight(i)=real(sample%Gama(1,1),dp)
    enddo
    call sample%clear()
    do f=1,N_FL_eff
      do i=-2,2
        if (i==0) cycle
        field(i,f)=exp(real(Op_V(1,f)%g,dp)*phi(i))
        do j=-2,2
          if (j==0) cycle
          z=real(Op_V(1,f)%g,dp)*(phi(j)-phi(i))
          delta(i,j,f)=exp(z)-1
          shift(i,j,f)=exp(-0.5d0*z)
        enddo
      enddo
    enddo
  end subroutine

  subroutine updates_clear()
    deallocate(u,v)
  end subroutine

  ! Side = 0 for similarity transformation, -1 for left, +1 for right.
  subroutine scale_field(g,f,t,direction,side)
    real(dp), intent(inout) :: g(Ndim,Ndim)
    integer, intent(in) :: f,t,direction,side
    real(dp) d(Ndim)
    integer j
    if (size(Op_V,1)==0) return
    d=field(direction*nint(real(nsigma%f(:,t),dp)),f)
    do j=1,Ndim
      select case(side)
      case(-1)
        g(:,j)=g(:,j)*d
      case(1)
        g(:,j)=g(:,j)*(1.d0/d(j))
      case(0)
        g(:,j)=g(:,j)*d*(1.d0/d(j))
      end select
    enddo
  end subroutine

  subroutine update_slice(g,t,direction,phase)
    real(dp), intent(inout) :: g(Ndim,Ndim,N_FL_eff)
    integer, intent(in) :: t,direction
    integer, intent(inout) :: phase
    integer old,new,p,f,k,last
    real(dp) ratio,det(2),gpp,draw
    logical accepted
    last=size(Op_V,1)
    k=0
    do p=merge(1,last,direction==1),merge(last,1,direction==1),direction
      old=nint(real(nsigma%f(p,t),dp))
      new=nint(real(nsigma%flip(p,t),dp))
      ! The generic S0 proposal always passes for type 2. Keep its RNG draw.
      draw=ranf_wrap()
      ratio=1
      do f=1,N_FL_eff
        gpp=g(p,p,f)+dot_product(u(p,:k,f),v(p,:k,f))
        det(f)=1+delta(old,new,f)*(1-gpp)
        ratio=ratio*det(f)*shift(old,new,f)
      enddo
      if (N_FL_eff==1) ratio=ratio**2
      ratio=ratio*weight(new)/weight(old)
      accepted=abs(ratio)>ranf_wrap()
      call Control_upgrade(accepted)
      call Control_upgrade_eff(accepted)
      if (.not.accepted) cycle
      if (ratio<0) phase=-phase
      nsigma%f(p,t)=new
      ! Recover the current column and row from G + U V^T.
      do f=1,N_FL_eff
        u(:,k+1,f)=g(:,p,f)
        v(:,k+1,f)=g(p,:,f)
        if (k>0) then
          call dgemv('N',Ndim,k,1.d0,u(1,1,f),Ndim,v(p,1,f),Ndim,1.d0,u(1,k+1,f),1)
          call dgemv('N',Ndim,k,1.d0,v(1,1,f),Ndim,u(p,1,f),Ndim,1.d0,v(1,k+1,f),1)
        endif
        u(:,k+1,f)=(-delta(old,new,f)/det(f))*u(:,k+1,f)
        v(:,k+1,f)=-v(:,k+1,f)
        v(p,k+1,f)=v(p,k+1,f)+1
      enddo
      k=k+1
      if (k==size(u,2)) then
        call apply_batch(g,k)
        k=0
      endif
    enddo
    if (k>0) call apply_batch(g,k)
  end subroutine

  subroutine apply_batch(g,k)
    real(dp), intent(inout) :: g(Ndim,Ndim,N_FL_eff)
    integer, intent(in) :: k
    integer f
    do f=1,N_FL_eff
      if (k==1) then
        call dger(Ndim,Ndim,1.d0,u(1,1,f),1,v(1,1,f),1,g(1,1,f),Ndim)
      else
        call dgemm('N','T',Ndim,Ndim,k,1.d0,u(1,1,f),Ndim,v(1,1,f),Ndim,1.d0,g(1,1,f),Ndim)
      endif
    enddo
  end subroutine
end module
