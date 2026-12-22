! Type-2 onsite spin decoupling with one or two propagated flavors, along z or, with both
! spins in one flavor, along x. An optional last field is the type-1 sign of a point defect.
module real_updates_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: nsigma,Op_V,Ndim,N_FL_eff
  use Fields_mod, only: Fields
  use Random_wrap, only: ranf_wrap
  use real_measure_mod, only: mixed,defect_slice,defect_h
  use Control, only: Control_upgrade,Control_upgrade_eff
  implicit none
  private
  public :: updates_init,updates_clear,scale_field,update_slice
  real(dp), allocatable :: u(:,:,:),v(:,:,:)
  real(dp) :: field(-2:2,2),delta(-2:2,-2:2,2),shift(-2:2,-2:2,2),weight(-2:2)
  integer :: nhs,ns   ! Interaction fields per slice, lattice sites
contains
  subroutine updates_init(batch)
    integer, intent(in) :: batch
    type(Fields) :: sample
    integer i,j,f
    real(dp) phi(-2:2),z
    i=merge(max(2,batch),batch,mixed)
    allocate(u(Ndim,i,N_FL_eff),v(Ndim,i,N_FL_eff))
    ns=merge(Ndim/2,Ndim,mixed)
    nhs=size(Op_V,1)-merge(1,0,defect_h/=0)
    if (nhs==0) return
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
        ! Exponent of the field factor along the spin axis.
        field(i,f)=real(Op_V(1,f)%g,dp)*phi(i)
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
    real(dp), intent(inout), contiguous :: g(:,:)
    integer, intent(in) :: f,t,direction,side
    real(dp) d(ns),c(ns),x,y
    integer i,j
    if (size(Op_V,1)==0) return
    d=0
    if (nhs>0) d=field(nint(real(nsigma%f(:ns,t),dp)),f)
    if (defect_h/=0.and.t==defect_slice) d(1)=d(1)+merge(defect_h,-defect_h,f==1)*nint(real(nsigma%f(nhs+1,t),dp))
    d=direction*d
    if (mixed) then
      c=cosh(d)
      d=sinh(d)
      if (side<=0) then
        do j=1,size(g,2)
          do i=1,ns
            x=g(i,j)
            y=g(i+ns,j)
            g(i,j)=c(i)*x+d(i)*y
            g(i+ns,j)=d(i)*x+c(i)*y
          enddo
        enddo
      endif
      if (side>=0) then
        do j=1,ns
          do i=1,size(g,1)
            x=g(i,j)
            y=g(i,j+ns)
            g(i,j)=c(j)*x-d(j)*y
            g(i,j+ns)=c(j)*y-d(j)*x
          enddo
        enddo
      endif
      return
    endif
    d=exp(d)
    do j=1,size(g,2)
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
    integer old,new,n,p,q,f,k,last
    real(dp) ratio,det(2),gpp,draw,z,de(2),x(2,2),r(2,2)
    logical accepted
    last=size(Op_V,1)
    k=0
    do n=merge(1,last,direction==1),merge(last,1,direction==1),direction
      old=nint(real(nsigma%f(n,t),dp))
      new=nint(real(nsigma%flip(n,t),dp))
      ! The generic S0 proposal always passes for types 1 and 2. Keep its RNG draw.
      draw=ranf_wrap()
      p=n
      if (n>nhs) then
        ! The defect couples to its field on one slice only.
        p=1
        z=merge(defect_h*(new-old),0.d0,t==defect_slice)
      else
        z=field(new,1)-field(old,1)
      endif
      ratio=1
      if (mixed) then
        ! exp(z sigma_x) - 1 on the two spin states of the site.
        q=p+ns
        de=[cosh(z)-1,sinh(z)]
        x(1,1)=1-g(p,p,1)-dot_product(u(p,:k,1),v(p,:k,1))
        x(1,2)= -g(p,q,1)-dot_product(u(p,:k,1),v(q,:k,1))
        x(2,1)= -g(q,p,1)-dot_product(u(q,:k,1),v(p,:k,1))
        x(2,2)=1-g(q,q,1)-dot_product(u(q,:k,1),v(q,:k,1))
        r(1,:)=de(1)*x(1,:)+de(2)*x(2,:)
        r(2,:)=de(2)*x(1,:)+de(1)*x(2,:)
        r(1,1)=r(1,1)+1
        r(2,2)=r(2,2)+1
        ratio=r(1,1)*r(2,2)-r(1,2)*r(2,1)
      elseif (n>nhs) then
        do f=1,N_FL_eff
          gpp=g(p,p,f)+dot_product(u(p,:k,f),v(p,:k,f))
          de(f)=exp(merge(z,-z,f==1))-1
          det(f)=1+de(f)*(1-gpp)
          ratio=ratio*det(f)*exp(-0.5d0*merge(z,-z,f==1))
        enddo
      else
        do f=1,N_FL_eff
          gpp=g(p,p,f)+dot_product(u(p,:k,f),v(p,:k,f))
          de(f)=delta(old,new,f)
          det(f)=1+de(f)*(1-gpp)
          ratio=ratio*det(f)*shift(old,new,f)
        enddo
        if (N_FL_eff==1) ratio=ratio**2
      endif
      if (n<=nhs) ratio=ratio*weight(new)/weight(old)
      accepted=abs(ratio)>ranf_wrap()
      call Control_upgrade(accepted)
      call Control_upgrade_eff(accepted)
      if (.not.accepted) cycle
      if (ratio<0) phase=-phase
      nsigma%f(n,t)=new
      if (z==0) cycle
      if (mixed) then
        ! G -> G - G P r^-1 (e^{z sigma_x} - 1) P^T (1 - G)
        x(1,:)=[r(2,2)*de(1)-r(1,2)*de(2),r(2,2)*de(2)-r(1,2)*de(1)]/ratio
        x(2,:)=[r(1,1)*de(2)-r(2,1)*de(1),r(1,1)*de(1)-r(2,1)*de(2)]/ratio
        if (n<=nhs) x=x*(weight(new)/weight(old))
        call current(g(:,:,1),1,p,k,k+1)
        call current(g(:,:,1),1,q,k,k+2)
        do f=1,Ndim
          draw=u(f,k+1,1)
          u(f,k+1,1)=-draw*x(1,1)-u(f,k+2,1)*x(2,1)
          u(f,k+2,1)=-draw*x(1,2)-u(f,k+2,1)*x(2,2)
        enddo
        k=k+2
      else
        do f=1,N_FL_eff
          call current(g(:,:,f),f,p,k,k+1)
          u(:,k+1,f)=(-de(f)/det(f))*u(:,k+1,f)
        enddo
        k=k+1
      endif
      if (k+merge(2,1,mixed)>size(u,2)) then
        call apply_batch(g,k)
        k=0
      endif
    enddo
    if (k>0) call apply_batch(g,k)
  end subroutine

  ! Column p of G + U V^T into U(:,l) and row p of 1 - G - U V^T into V(:,l).
  subroutine current(g,f,p,k,l)
    real(dp), intent(in) :: g(Ndim,Ndim)
    integer, intent(in) :: f,p,k,l
    u(:,l,f)=g(:,p)
    v(:,l,f)=g(p,:)
    if (k>0) then
      call dgemv('N',Ndim,k,1.d0,u(1,1,f),Ndim,v(p,1,f),Ndim,1.d0,u(1,l,f),1)
      call dgemv('N',Ndim,k,1.d0,v(1,1,f),Ndim,u(p,1,f),Ndim,1.d0,v(1,l,f),1)
    endif
    v(:,l,f)=-v(:,l,f)
    v(p,l,f)=v(p,l,f)+1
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
