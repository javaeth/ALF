! Single-orbital square lattice, two spins. Only the ALF output buffers
! are complex. Use the original kinetic matrix also for split propagation.
module real_measure_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: Ndim,N_FL_eff,Symm,Projector,Ltrot,nsigma,Obs_scal,Obs_eq,Obs_tau,Obs_local
  use Observables, only: Obser_Latt
  use real_hopping_mod, only: hop
  implicit none
  private
  public :: measure_init,measure_clear,measure_equal,measure_tau
  public :: measure_slice,measure_defect,correlations_mixed
  ! Fields along x: Ndim = 2 Ns, one flavor holding (up sites, down sites).
  logical, protected, public :: mixed=.false.
  integer, protected, public :: defect_slice=0
  real(dp), protected, public :: defect_h=0
  real(dp), allocatable :: kinetic(:,:,:),parity(:)
  real(dp), allocatable :: half(:,:,:),hopped(:,:,:)
  real(dp) interaction
contains
  subroutine measure_init(h,u,mix,slice,strength)
    real(dp), intent(in) :: h(:,:,:),u,strength
    logical, intent(in) :: mix
    integer, intent(in) :: slice
    mixed=mix
    defect_slice=slice
    defect_h=strength
    kinetic=h
    interaction=u
  end subroutine

  subroutine measure_clear()
    deallocate(kinetic)
    if (allocated(parity)) deallocate(parity)
    if (allocated(half)) deallocate(half,hopped)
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

  subroutine measure_equal(g,phase,t)
    real(dp), intent(in) :: g(:,:,:)
    integer, intent(in) :: phase,t
    real(dp), allocatable :: a(:,:,:)
    if (defect_h/=0) then
      call measure_local(g,phase,t)
      return
    endif
    allocate(a(Ndim,Ndim,merge(1,2,mixed)))
    a(:,:,:N_FL_eff)=g
    call transform(a)
    if (.not.mixed) call reconstruct(a)
    call measure_slice(a,phase,t)
  end subroutine

  ! Runs with a defect only need the hopping energy and the onsite elements of the transformed
  ! Green function E^-1 G E. One hopping step and element-wise products give both.
  subroutine measure_local(g,phase,t)
    real(dp), intent(in) :: g(:,:,:)
    integer, intent(in) :: phase,t
    real(dp) a(Ndim,Ndim,N_FL_eff),d(Ndim*N_FL_eff/2,2,2),kin
    integer f,p,q,j,n,ip,iq
    n=size(d,1)
    if (.not.allocated(half)) call half_step()
    a=g
    if (Symm) then
      do f=1,N_FL_eff
        call hop(a(:,:,f),f,1,.true.)
      enddo
    endif
    d=0
    kin=0
    do q=1,2
      f=merge(1,q,mixed)
      iq=merge((q-1)*n,0,mixed)
      do p=1,2
        if (p/=q.and..not.mixed) cycle
        ip=merge((p-1)*n,0,mixed)
        do j=1,n
          d(:,p,q)=d(:,p,q)+a(ip+1:ip+n,iq+j,f)*half(:,j,q)
          if (p==q) kin=kin-sum(a(ip+1:ip+n,iq+j,f)*hopped(:,j,q))
        enddo
      enddo
    enddo
    call measure_onsite(kin,d,phase,t)
  end subroutine

  ! half = transpose of the right half hopping step E of each spin, hopped = kinetic * half.
  subroutine half_step()
    real(dp) e(Ndim,Ndim)
    integer i,q,n,o
    n=size(kinetic,1)
    allocate(half(n,n,2))
    do q=1,2
      e=0
      do i=1,Ndim
        e(i,i)=1
      enddo
      if (Symm) call hop(e,merge(1,q,mixed),-1,.false.)
      o=merge((q-1)*n,0,mixed)
      half(:,:,q)=transpose(e(o+1:o+n,o+1:o+n))
    enddo
    allocate(hopped(n,n,2))
    do q=1,2
      hopped(:,:,q)=matmul(kinetic(:,:,q),half(:,:,q))
    enddo
  end subroutine

  ! Equal-time observables from the Green function in the middle of the hopping step.
  subroutine measure_slice(a,phase,t)
    real(dp), intent(in) :: a(:,:,:)
    integer, intent(in) :: phase,t
    real(dp) kin,d(size(a,1)*size(a,3)/2,2,2)
    integer i,n
    n=size(d,1)
    d=0
    ! Hopping is symmetric with zero diagonal.
    if (mixed) then
      kin=-sum(kinetic(:,:,1)*a(:n,:n,1))-sum(kinetic(:,:,2)*a(n+1:,n+1:,1))
      do i=1,n
        d(i,:,:)=a([i,i+n],[i,i+n],1)
      enddo
    else
      kin=-sum(kinetic*a)
      do i=1,n
        d(i,1,1)=a(i,i,1)
        d(i,2,2)=a(i,i,2)
      enddo
    endif
    call measure_onsite(kin,d,phase,t)
    if (.not.allocated(Obs_eq)) return
    if (mixed) then
      call correlations_mixed(Obs_eq,0,phase,a(:,:,1),a(:,:,1),a(:,:,1),a(:,:,1),.true.)
    else
      call correlations(Obs_eq,0,phase,a,a,a,a,.true.)
    endif
  end subroutine

  ! d(i,p,q) = <c_ip c^dag_iq> on site i for spins p and q.
  subroutine measure_onsite(kin,d,phase,t)
    real(dp), intent(in) :: kin,d(:,:,:)
    integer, intent(in) :: phase,t
    real(dp) values(4),pot,part
    integer i
    pot=interaction*sum((0.5d0-d(:,1,1))*(0.5d0-d(:,2,2))-d(:,1,2)*d(:,2,1))
    part=sum(2-d(:,1,1)-d(:,2,2))
    values=[kin,pot,part,kin+pot]
    do i=1,4
      Obs_scal(i)%N=Obs_scal(i)%N+1
      Obs_scal(i)%Ave_sign=Obs_scal(i)%Ave_sign+phase
      Obs_scal(i)%Obs_vec(1)=Obs_scal(i)%Obs_vec(1)+phase*values(i)
    enddo
    if (.not.allocated(Obs_local)) return
    if (mixed) then
      call measure_defect(-d(:,1,2)-d(:,2,1),phase,t)
    else
      call measure_defect(d(:,2,2)-d(:,1,1),phase,t)
    endif
  end subroutine

  ! s <m_i(tau)>_s with the sampled defect sign s. The defect sits in the interaction factor of its
  ! slice, half a step before the first measurement: column k is tau = (k-1/2) dtau.
  subroutine measure_defect(m,phase,t)
    real(dp), intent(in) :: m(:)
    integer, intent(in) :: phase,t
    integer k,w,n
    k=t-defect_slice+1
    n=size(Obs_local(1)%Obs_Latt,2)
    if (k<1.or.k>n) return
    ! At finite temperature the backward sweep starts on slice Ltrot without
    ! measuring it, so the identical forward value counts twice.
    w=merge(2,1,.not.Projector.and.t==Ltrot)
    if (k==1) Obs_local(1)%N=Obs_local(1)%N+1
    Obs_local(1)%Ave_sign=Obs_local(1)%Ave_sign+real(w*phase,dp)/n
    Obs_local(1)%Obs_Latt(:,k,1)=Obs_local(1)%Obs_Latt(:,k,1)+ &
      w*phase*nint(real(nsigma%f(size(nsigma%f,1),defect_slice),dp))*m
  end subroutine

  subroutine measure_tau(t,phase,gt0,g0t,g00,gtt)
    integer, intent(in) :: t,phase
    real(dp), intent(in) :: gt0(:,:,:),g0t(:,:,:),g00(:,:,:),gtt(:,:,:)
    real(dp), allocatable :: a(:,:,:),b(:,:,:),c(:,:,:),d(:,:,:)
    integer i
    if (mixed) then
      a=gt0
      b=g0t
      c=g00
      d=gtt
      call transform(a)
      call transform(b)
      call transform(c)
      call transform(d)
      call correlations_mixed(Obs_tau,t,phase,a(:,:,1),b(:,:,1),c(:,:,1),d(:,:,1),.false.)
      return
    endif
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
    if (.not.equal) call chi_sweep(obs(2),t,phase,bins(:,2:3)/Ndim)
    if (equal) mag=-mag
    obs(2)%Obs_Latt0(1)=obs(2)%Obs_Latt0(1)+phase*mag
    obs(4)%Obs_Latt0(1)=obs(4)%Obs_Latt0(1)+phase*mag/sqrt(3.d0)
    obs(5)%Obs_Latt0(1)=obs(5)%Obs_Latt0(1)+phase*total
    call store(obs,t,phase,bins,equal)
  end subroutine

  ! Without spin conservation both Wick channels mix the spins. The XY column is
  ! <O_i O_j> with O = 2 S^x. On average it equals <S+ S- + S- S+>.
  subroutine correlations_mixed(obs,t,phase,gt0,g0t,g00,gtt,equal)
    type(Obser_Latt), intent(inout) :: obs(:)
    integer, intent(in) :: t,phase
    real(dp), intent(in) :: gt0(:,:),g0t(:,:),g00(:,:),gtt(:,:)
    logical, intent(in) :: equal
    real(dp) bins(size(gt0,1)/2,5),x(size(bins,1)),z(size(bins,1)),n(size(bins,1)),x0,z0,n0,c(2,2),f(2,2),d,o,zz,xx
    integer i,j,r,k
    k=size(bins,1)
    do i=1,k
      x(i)=-gtt(i,i+k)-gtt(i+k,i)
      z(i)=gtt(i+k,i+k)-gtt(i,i)
      n(i)=2-gtt(i,i)-gtt(i+k,i+k)
    enddo
    bins=0
    do j=1,k
      x0=-g00(j,j+k)-g00(j+k,j)
      z0=g00(j+k,j+k)-g00(j,j)
      n0=2-g00(j,j)-g00(j+k,j+k)
      do i=1,k
        r=obs(1)%latt%imj(i,j)
        ! c(a,b) = <c^dag_ia(t) c_jb>, f(a,b) = <c_ia(t) c^dag_jb>
        c(1,1)=-g0t(j,i)
        c(1,2)=-g0t(j+k,i)
        c(2,1)=-g0t(j,i+k)
        c(2,2)=-g0t(j+k,i+k)
        if (equal.and.i==j) then
          c(1,1)=c(1,1)+1
          c(2,2)=c(2,2)+1
        endif
        f(1,1)=gt0(i,j)
        f(1,2)=gt0(i,j+k)
        f(2,1)=gt0(i+k,j)
        f(2,2)=gt0(i+k,j+k)
        d=c(1,1)*f(1,1)+c(2,2)*f(2,2)
        o=c(1,2)*f(1,2)+c(2,1)*f(2,1)
        zz=z(i)*z0+d-o
        xx=x(i)*x0+c(1,1)*f(2,2)+c(2,2)*f(1,1)+c(1,2)*f(2,1)+c(2,1)*f(1,2)
        bins(r,1)=bins(r,1)+merge(c(1,1)+c(2,2),0.5d0*(f(1,1)+f(2,2)),equal)
        bins(r,2)=bins(r,2)+zz
        bins(r,3)=bins(r,3)+xx
        bins(r,4)=bins(r,4)+(2*xx+zz)/3
        bins(r,5)=bins(r,5)+n(i)*n0+d+o
      enddo
    enddo
    if (.not.equal) call chi_sweep(obs(2),t,phase,bins(:,2:3)/k)
    obs(2)%Obs_Latt0(1)=obs(2)%Obs_Latt0(1)+phase*sum(z)
    obs(4)%Obs_Latt0(1)=obs(4)%Obs_Latt0(1)+phase*sum(z)/sqrt(3.d0)
    obs(5)%Obs_Latt0(1)=obs(5)%Obs_Latt0(1)+phase*sum(n)
    call store(obs,t,phase,bins,equal)
  end subroutine

  subroutine store(obs,t,phase,bins,equal)
    type(Obser_Latt), intent(inout) :: obs(:)
    integer, intent(in) :: t,phase
    real(dp), intent(in) :: bins(:,:)
    logical, intent(in) :: equal
    integer k
    do k=1,5
      if (t==0) then
        obs(k)%N=obs(k)%N+1
        obs(k)%Ave_sign=obs(k)%Ave_sign+phase
      endif
      obs(k)%Obs_Latt(:,t+1,1,1)=obs(k)%Obs_Latt(:,t+1,1,1)+phase*bins(:,k)
    enddo
  end subroutine

  ! Same file and columns as chi_sweep in altermagnet_common.inc.
  subroutine chi_sweep(o,t,phase,b)
    type(Obser_Latt), intent(in) :: o
    integer, intent(in) :: t,phase
    real(dp), intent(in) :: b(:,:)
    real(dp), save :: chi(2,2),eq(2)
    real(dp) c(2,2),e,dk
    integer r,u,last
    last=size(o%Obs_Latt,2)-1
    dk=2*acos(-1.d0)/nint(sqrt(real(size(b,1),dp)))
    c=0
    do r=1,size(b,1)
      e=merge(1.d0,-1.d0,modulo(sum(o%latt%list(r,:)),2)==0)
      c(:,1)=c(:,1)+e*b(r,:)
      c(:,2)=c(:,2)+e*b(r,:)*0.5d0*(cos(dk*o%latt%list(r,1))+cos(dk*o%latt%list(r,2)))
    enddo
    if (t==0) then
      chi=0
      eq=c(:,1)
    endif
    chi=chi+c*o%dtau*merge(0.5d0,1.d0,t==0 .or. t==last)
    if (t==last) then
      open(newunit=u,file='Chi_sweep',position='append')
      write(u,'(F5.1,6ES16.7)') real(phase,dp),chi(1,1),chi(2,1),chi(1,2),chi(2,2),eq
      close(u)
    endif
  end subroutine
end module
