! Finite-temperature sequential driver for the real pi-flux models.
module real_altermagnet_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: Ndim,N_FL_eff,Projector
  use QMC_runtime_var
  use Control, only: Control_precision_real,Control_precisionP
  use real_stabilization_mod
  use real_hopping_mod
  use real_updates_mod
  use real_measure_mod
  implicit none
  private
  public :: real_active,real_configure,real_init,real_sweep,real_finish
  logical, protected :: real_active=.false.
  type(factor), allocatable :: stack(:,:),cur(:)
  real(dp), allocatable :: g(:,:,:),tmp(:,:)
  integer phase
contains
  subroutine real_configure(requested,h,u)
    logical, intent(in) :: requested
    complex(dp), intent(in) :: h(:,:,:)
    real(dp), intent(in) :: u
    real_active=requested .and. .not.Projector .and. get_Sequential() .and. &
      .not.(get_Global_moves().or.get_Global_tau_moves().or.get_HMC().or.get_Langevin().or. &
            get_Sequential_MALA().or.get_Global_MALA_moves().or.get_Global_tau_MALA_moves())
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    real_active=.false.
#endif
    ! Only discard roundoff in the integer multiples of pi.
    if (maxval(abs(aimag(h)))>1.d-12*max(1.d0,maxval(abs(h)))) real_active=.false.
    if (real_active) call measure_init(real(h,dp),u)
  end subroutine

  subroutine real_init(stab)
    integer, intent(in) :: stab(0:)
    integer k,f,m,sgn
    m=ubound(stab,1)
    allocate(g(Ndim,Ndim,N_FL_eff),tmp(Ndim,Ndim),stack(0:m,N_FL_eff),cur(N_FL_eff))
    call hopping_init()
    call updates_init(merge(min(Ndim,get_N_delayed()),1,get_Delayed()))
    phase=1
    do f=1,N_FL_eff
      call identity(cur(f),Ndim)
      stack(m,f)=cur(f)
      do k=m,1,-1
        stack(k-1,f)=stack(k,f)
        call advance(stack(k-1,f),f,stab(k-1),stab(k),.false.)
      enddo
      call green(cur(f),stack(0,f),g(:,:,f),sgn)
      if (N_FL_eff==2) phase=phase*sgn
    enddo
  end subroutine

  subroutine real_finish()
    call hopping_clear()
    call updates_clear()
    call measure_clear()
    deallocate(g,tmp,stack,cur)
  end subroutine

  ! B = V H. Left products use B^T = H V because the checkerboard
  ! sequence is symmetric (the central layer has disjoint blocks).
  subroutine advance(x,f,lo,hi,forward)
    type(factor), intent(inout) :: x
    integer, intent(in) :: f,lo,hi
    logical, intent(in) :: forward
    integer t
    if (forward) then
      do t=lo+1,hi
        call hop(x%q,f,2,.true.)
        call scale_field(x%q,f,t,1,-1)
      enddo
    else
      do t=hi,lo+1,-1
        call scale_field(x%q,f,t,1,-1)
        call hop(x%q,f,2,.true.)
      enddo
    endif
    call refactor(x)
  end subroutine

  ! Consume the opposite stack at each boundary, replacing it with
  ! products for the return sweep once the Green function is rebuilt.
  subroutine stabilize(k,lo,hi,forward)
    integer, intent(in) :: k,lo,hi
    logical, intent(in) :: forward
    integer f,sgn,old
    old=phase
    phase=1
    do f=1,N_FL_eff
      call advance(cur(f),f,lo,hi,forward)
      if (forward) then
        call green(cur(f),stack(k,f),tmp,sgn)
      else
        call green(stack(k,f),cur(f),tmp,sgn)
      endif
      if (N_FL_eff==2) phase=phase*sgn
      call Control_precision_real(g(:,:,f),tmp,.false.)
      g(:,:,f)=tmp
      stack(k,f)=cur(f)
    enddo
    call Control_precisionP(cmplx(old,0,dp),cmplx(phase,0,dp))
  end subroutine

  subroutine real_sweep(stab)
    integer, intent(in) :: stab(0:)
    integer k,f,t,m,first,last
    m=ubound(stab,1)
    first=get_LOBS_ST()
    last=get_LOBS_EN()
    do f=1,N_FL_eff
      call identity(cur(f),Ndim)
      stack(0,f)=cur(f)
    enddo
    do k=1,m
      do t=stab(k-1)+1,stab(k)
        do f=1,N_FL_eff
          call hop(g(:,:,f),f,2,.true.)
          call hop(g(:,:,f),f,-2,.false.)
          call scale_field(g(:,:,f),f,t,1,0)
        enddo
        call update_slice(g,t,1,phase)
        if (t==stab(k)) call stabilize(k,stab(k-1),stab(k),.true.)
        if (t>=first.and.t<=last) call measure_equal(g,phase)
      enddo
    enddo
    do f=1,N_FL_eff
      call identity(cur(f),Ndim)
      stack(m,f)=cur(f)
    enddo
    do k=m,1,-1
      do t=stab(k),stab(k-1)+1,-1
        call update_slice(g,t,-1,phase)
        do f=1,N_FL_eff
          call scale_field(g(:,:,f),f,t,-1,0)
          call hop(g(:,:,f),f,-2,.true.)
          call hop(g(:,:,f),f,2,.false.)
        enddo
        if (t-1>=first.and.t-1<=last) call measure_equal(g,phase)
      enddo
      call stabilize(k-1,stab(k-1),stab(k),.false.)
    enddo
    if (get_Ltau()==1) call tau_sweep(stab)
  end subroutine

  subroutine tau_sweep(stab)
    integer, intent(in) :: stab(0:)
    real(dp), allocatable :: gt0(:,:,:),g0t(:,:,:),gtt(:,:,:),a(:,:),b(:,:)
    integer i,f,k,t
    gt0=g
    g0t=g
    gtt=g
    allocate(a(Ndim,Ndim),b(Ndim,Ndim))
    do i=1,Ndim
      g0t(i,i,:)=g0t(i,i,:)-1
    enddo
    do f=1,N_FL_eff
      call identity(cur(f),Ndim)
    enddo
    call measure_tau(0,phase,gt0,g0t,g,gtt)
    do k=1,ubound(stab,1)
      do t=stab(k-1)+1,stab(k)
        do f=1,N_FL_eff
          call hop(gt0(:,:,f),f,2,.true.)
          call scale_field(gt0(:,:,f),f,t,1,-1)
          call hop(g0t(:,:,f),f,-2,.false.)
          call scale_field(g0t(:,:,f),f,t,1,1)
          call hop(gtt(:,:,f),f,2,.true.)
          call hop(gtt(:,:,f),f,-2,.false.)
          call scale_field(gtt(:,:,f),f,t,1,0)
        enddo
        call measure_tau(t,phase,gt0,g0t,g,gtt)
      enddo
      do f=1,N_FL_eff
        call advance(cur(f),f,stab(k-1),stab(k),.true.)
        call displaced(cur(f),stack(k,f),a,b,tmp)
        call Control_precision_real(gt0(:,:,f),a,.true.)
        call Control_precision_real(g0t(:,:,f),b,.true.)
        call Control_precision_real(gtt(:,:,f),tmp,.true.)
        gt0(:,:,f)=a
        g0t(:,:,f)=b
        gtt(:,:,f)=tmp
      enddo
    enddo
  end subroutine
end module
