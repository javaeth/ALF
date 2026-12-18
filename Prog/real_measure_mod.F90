! Single-orbital square lattice, two spins. Only the ALF output buffers
! are complex. Use the original kinetic matrix also for split propagation.
module real_measure_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: Ndim,N_FL_eff,Symm,Obs_scal,Obs_eq,Obs_tau
  use Observables, only: Obser_Latt
  use real_hopping_mod, only: hop
  implicit none
  private
  public :: measure_init,measure_clear,measure_equal,measure_tau
  real(dp), allocatable :: kinetic(:,:,:),parity(:)
  real(dp) interaction
contains
  subroutine measure_init(h,u)
    real(dp), intent(in) :: h(:,:,:),u
    kinetic=h
    interaction=u
  end subroutine

  subroutine measure_clear()
    deallocate(kinetic)
    if (allocated(parity)) deallocate(parity)
  end subroutine

  subroutine transform(g)
    real(dp), intent(inout) :: g(:,:,:)
    integer f
    if (.not.Symm) return
    do f=1,N_FL_eff
      call hop(g(:,:,f),f,1,.true.)
      call hop(g(:,:,f),f,-1,.false.)
    enddo
  end subroutine

  subroutine reconstruct(g)
    real(dp), intent(inout) :: g(:,:,:)
    integer i
    if (N_FL_eff==2) return
    if (.not.allocated(parity)) then
      associate(l=>Obs_eq(1)%latt)
        parity=(-1.d0)**modulo(l%list(:,1)+l%list(:,2),2)
      end associate
    endif
    do i=1,Ndim
      g(:,i,2)=-parity*parity(i)*g(i,:,1)
      g(i,i,2)=g(i,i,2)+1
    enddo
  end subroutine

  subroutine measure_equal(g,phase)
    real(dp), intent(in) :: g(:,:,:)
    integer, intent(in) :: phase
    real(dp), allocatable :: a(:,:,:)
    real(dp) kin,pot,part,values(4)
    integer i
    allocate(a(Ndim,Ndim,2))
    a(:,:,:N_FL_eff)=g
    call transform(a)
    call reconstruct(a)
    ! Hopping is symmetric with zero diagonal.
    kin=-sum(kinetic*a)
    pot=0
    part=0
    do i=1,Ndim
      pot=pot+interaction*(0.5d0-a(i,i,1))*(0.5d0-a(i,i,2))
      part=part+2-a(i,i,1)-a(i,i,2)
    enddo
    values=[kin,pot,part,kin+pot]
    do i=1,4
      Obs_scal(i)%N=Obs_scal(i)%N+1
      Obs_scal(i)%Ave_sign=Obs_scal(i)%Ave_sign+phase
      Obs_scal(i)%Obs_vec(1)=Obs_scal(i)%Obs_vec(1)+phase*values(i)
    enddo
    call correlations(Obs_eq,0,phase,a,a,a,a,.true.)
  end subroutine

  subroutine measure_tau(t,phase,gt0,g0t,g00,gtt)
    integer, intent(in) :: t,phase
    real(dp), intent(in) :: gt0(:,:,:),g0t(:,:,:),g00(:,:,:),gtt(:,:,:)
    real(dp), allocatable :: a(:,:,:),b(:,:,:),c(:,:,:),d(:,:,:)
    integer i
    allocate(a(Ndim,Ndim,2),b(Ndim,Ndim,2),c(Ndim,Ndim,2),d(Ndim,Ndim,2))
    a(:,:,:N_FL_eff)=gt0
    b(:,:,:N_FL_eff)=g0t
    c(:,:,:N_FL_eff)=g00
    d(:,:,:N_FL_eff)=gtt
    call transform(a)
    call transform(b)
    call transform(c)
    call transform(d)
    call reconstruct(c)
    call reconstruct(d)
    if (N_FL_eff==1) then
      do i=1,Ndim
        a(:,i,2)=-parity*parity(i)*b(i,:,1)
        b(:,i,2)=-parity*parity(i)*a(i,:,1)
      enddo
    endif
    call correlations(Obs_tau,t,phase,a,b,c,d,.false.)
  end subroutine

  subroutine correlations(obs,t,phase,gt0,g0t,g00,gtt,equal)
    type(Obser_Latt), intent(inout) :: obs(:)
    integer, intent(in) :: t,phase
    real(dp), intent(in) :: gt0(:,:,:),g0t(:,:,:),g00(:,:,:),gtt(:,:,:)
    logical, intent(in) :: equal
    real(dp) bins(Ndim,5),c1,c2,z,zz,xy,den,gr,m,n,mag,total
    integer i,j,r,k
    bins=0
    total=0
    mag=0
    do j=1,Ndim
      m=g00(j,j,2)-g00(j,j,1)
      n=2-g00(j,j,1)-g00(j,j,2)
      mag=mag+gtt(j,j,2)-gtt(j,j,1)
      total=total+2-gtt(j,j,1)-gtt(j,j,2)
      do i=1,Ndim
        r=obs(1)%latt%imj(i,j)
        c1=-g0t(j,i,1)
        c2=-g0t(j,i,2)
        if (equal .and. i==j) then
          c1=c1+1
          c2=c2+1
        endif
        z=c1*gt0(i,j,1)+c2*gt0(i,j,2)
        zz=z+m*(gtt(i,i,2)-gtt(i,i,1))
        xy=c1*gt0(i,j,2)+c2*gt0(i,j,1)
        den=z+n*(2-gtt(i,i,1)-gtt(i,i,2))
        gr=merge(c1+c2,0.5d0*(gt0(i,j,1)+gt0(i,j,2)),equal)
        bins(r,:)=bins(r,:)+[gr,zz,xy,(2*xy+zz)/3,den]
      enddo
    enddo
    if (equal) mag=-mag
    obs(2)%Obs_Latt0(1)=obs(2)%Obs_Latt0(1)+phase*mag
    obs(4)%Obs_Latt0(1)=obs(4)%Obs_Latt0(1)+phase*mag/sqrt(3.d0)
    obs(5)%Obs_Latt0(1)=obs(5)%Obs_Latt0(1)+phase*total
    do k=1,5
      if (t==0) then
        obs(k)%N=obs(k)%N+1
        obs(k)%Ave_sign=obs(k)%Ave_sign+phase
      endif
      obs(k)%Obs_Latt(:,t+1,1,1)=obs(k)%Obs_Latt(:,t+1,1,1)+phase*bins(:,k)
    enddo
  end subroutine
end module
