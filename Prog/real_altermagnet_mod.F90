! Finite-temperature and projector sequential driver for the real pi-flux models.
module real_altermagnet_mod
  use iso_fortran_env, only: dp => real64
  use Hamiltonian_main, only: Ndim,N_FL_eff,Projector,WF_L,WF_R,Calc_Fl_map,Ltrot,Thtrot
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
  subroutine real_configure(requested,h,u,mix,slice,strength)
    logical, intent(in) :: requested,mix
    integer, intent(in) :: slice
    real(dp), intent(in) :: strength
    complex(dp), intent(in) :: h(:,:,:)
    real(dp), intent(in) :: u
    real_active=requested .and. get_Sequential() .and. &
      .not.(get_Global_moves().or.get_Global_tau_moves().or.get_HMC().or.get_Langevin().or. &
            get_Sequential_MALA().or.get_Global_MALA_moves().or.get_Global_tau_MALA_moves())
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    real_active=.false.
#endif
    ! Only discard roundoff in the integer multiples of pi.
    if (maxval(abs(aimag(h)))>1.d-12*max(1.d0,maxval(abs(h)))) real_active=.false.
    ! The complex solver shares the defect and mixed-basis measurements.
    call measure_init(real(h,dp),u,mix,slice,strength)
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
      call start(cur(f),f,.false.)
      stack(m,f)=cur(f)
      do k=m,1,-1
        stack(k-1,f)=stack(k,f)
        call advance(stack(k-1,f),f,stab(k-1),stab(k),.false.)
      enddo
      call start(cur(f),f,.true.)
      call solve(cur(f),stack(0,f),g(:,:,f),sgn)
      if (N_FL_eff==2.or.mixed) phase=phase*sgn
    enddo
  end subroutine

  subroutine start(x,f,right)
    type(factor), intent(inout) :: x
    integer, intent(in) :: f
    logical, intent(in) :: right
    if (.not.Projector) then
      call identity(x,Ndim)
    elseif (right) then
      call trial(x,real(WF_R(Calc_Fl_map(f))%P,dp))
    else
      call trial(x,real(WF_L(Calc_Fl_map(f))%P,dp))
    endif
  end subroutine

  subroutine solve(r,l,green_function,sgn)
    type(factor), intent(in) :: r,l
    real(dp), intent(out) :: green_function(:,:)
    integer, intent(out) :: sgn
    if (Projector) then
      call green_projector(r,l,green_function,sgn)
    else
      call green(r,l,green_function,sgn)
    endif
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
    if (Projector) then
      call refactor_projector(x)
    else
      call refactor(x)
    endif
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
        call solve(cur(f),stack(k,f),tmp,sgn)
      else
        call solve(stack(k,f),cur(f),tmp,sgn)
      endif
      if (N_FL_eff==2.or.mixed) phase=phase*sgn
      call Control_precision_real(g(:,:,f),tmp,.false.)
      g(:,:,f)=tmp
      stack(k,f)=cur(f)
    enddo
    call Control_precisionP(cmplx(old,0,dp),cmplx(phase,0,dp))
  end subroutine

  subroutine real_sweep(stab)
    integer, intent(in) :: stab(0:)
    integer k,f,t,m,first,last
    type(factor), allocatable :: right(:)
    logical measure
    m=ubound(stab,1)
    first=get_LOBS_ST()
    last=get_LOBS_EN()
    do f=1,N_FL_eff
      call start(cur(f),f,.true.)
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
        if (t>=first.and.t<=last) call measure_equal(g,phase,t)
      enddo
    enddo
    do f=1,N_FL_eff
      call start(cur(f),f,.false.)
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
        if (t-1>=first.and.t-1<=last) call measure_equal(g,phase,t-1)
      enddo
      ! The projector measures from the last boundary before slice Thtrot+1. Keep its
      ! right factor, which stabilize replaces by the left one.
      measure=Projector.and.get_Ltau()==1.and.stab(k-1)<=Thtrot+1.and.stab(k)>Thtrot+1
      if (measure) right=stack(k-1,:)
      call stabilize(k-1,stab(k-1),stab(k),.false.)
      if (measure) call tau_projector(stab,k-1,right)
    enddo
    if (get_Ltau()==1.and..not.Projector) call tau_sweep(stab)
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
        call step(gt0,g0t,gtt,t)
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

  ! Propagate G(t-1,0), G(0,t-1) and G(t-1,t-1) to slice t.
  subroutine step(gt0,g0t,gtt,t)
    real(dp), intent(inout) :: gt0(:,:,:),g0t(:,:,:),gtt(:,:,:)
    integer, intent(in) :: t
    integer f
    do f=1,N_FL_eff
      call hop(gt0(:,:,f),f,2,.true.)
      call scale_field(gt0(:,:,f),f,t,1,-1)
      call hop(g0t(:,:,f),f,-2,.false.)
      call scale_field(g0t(:,:,f),f,t,1,1)
      call step_equal(gtt(:,:,f),f,t)
    enddo
  end subroutine

  subroutine step_equal(gtt,f,t)
    real(dp), intent(inout), contiguous :: gtt(:,:)
    integer, intent(in) :: f,t
    call hop(gtt,f,2,.true.)
    call hop(gtt,f,-2,.false.)
    call scale_field(gtt,f,t,1,0)
  end subroutine

  ! Projector version of tau_sweep, with tau = 0 on slice Thtrot+1 as in Tau_p. Equal-time
  ! Green functions are projectors, G(t,0) = G(t,t) G(t,0) and G(0,t) = G(0,t) (1-G(t,t)),
  ! which restores the accuracy of both at each boundary. x holds the right factors at stab(k0).
  subroutine tau_projector(stab,k0,x)
    integer, intent(in) :: stab(0:),k0
    type(factor), intent(inout) :: x(:)
    real(dp), allocatable :: gt0(:,:,:),g0t(:,:,:),gtt(:,:,:),g00(:,:,:),b(:,:)
    integer i,f,k,t,sgn
    gtt=g
    do t=stab(k0)+1,Thtrot+1
      do f=1,N_FL_eff
        call step_equal(gtt(:,:,f),f,t)
      enddo
    enddo
    g00=gtt
    gt0=gtt
    g0t=gtt
    do i=1,Ndim
      g0t(i,i,:)=g0t(i,i,:)-1
    enddo
    allocate(b(Ndim,Ndim))
    call measure_tau(0,phase,gt0,g0t,g00,gtt)
    k=k0
    do t=Thtrot+1,Ltrot-Thtrot
      if (t==stab(k+1)) then
        do f=1,N_FL_eff
          call advance(x(f),f,stab(k),stab(k+1),.true.)
          call green_projector(x(f),stack(k+1,f),tmp,sgn)
          call Control_precision_real(gtt(:,:,f),tmp,.true.)
          gtt(:,:,f)=tmp
          b=gt0(:,:,f)
          call dgemm('N','N',Ndim,Ndim,Ndim,1.d0,tmp,Ndim,b,Ndim,0.d0,gt0(1,1,f),Ndim)
          b=g0t(:,:,f)
          call dgemm('N','N',Ndim,Ndim,Ndim,-1.d0,b,Ndim,tmp,Ndim,1.d0,g0t(1,1,f),Ndim)
        enddo
        k=k+1
      endif
      call step(gt0,g0t,gtt,t+1)
      call measure_tau(t-Thtrot,phase,gt0,g0t,g00,gtt)
    enddo
  end subroutine
end module
