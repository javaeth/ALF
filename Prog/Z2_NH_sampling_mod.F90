! Dense open-time Z2 sampler. New reference implementation, GPL-3.0-or-later.
module Z2_NH_sampling_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_negative_inf
  use Dense_projector_mod, only: slice_exp, project, thin_qr, slice_logdet
  use Z2_NH_model_mod, only: assemble_kinetic
  use Z2_NH_worldline_mod, only: line_plan, prepare_lines, line_logdet
  use Random_Wrap, only: ranf_wrap
  use Control, only: Control_upgrade
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: gauge_log_weight,evaluate_history,metropolis_accept,sweep
  abstract interface
    function uniform_draw() result(u)
      import dp
      real(dp) :: u
    end function uniform_draw
  end interface
contains
  ! Requires positive h and dt. Their product can underflow.
  pure real(dp) function log_kink(h,dt) result(value)
    real(dp), intent(in) :: h,dt
    real(dp) :: x
    x=h*dt
    if (x<sqrt(epsilon(x))) then
      value=log(h)+log(dt)
    else
      value=log(tanh(x))
    endif
  end function log_kink

  ! Includes both normalized boundaries and every OPEN temporal link.
  subroutine gauge_log_weight(z,h,dt,logweight,status,relative)
    integer, intent(in) :: z(:,:)
    real(dp), intent(in) :: h,dt
    real(dp), intent(out) :: logweight
    real(dp), optional, intent(out) :: relative
    integer, intent(out) :: status
    integer :: nt,nf,t
    real(dp) :: x,logcosh,logtanh,kinks
    status=2; logweight=ieee_value(0._dp,ieee_negative_inf)
    nt=size(z,2); nf=size(z,1)
    if (nt<2 .or. mod(nt,2)/=0 .or. nf<1) return
    if (any(z/=1 .and. z/=-1)) return
    if (.not.ieee_is_finite(h) .or. .not.ieee_is_finite(dt)) return
    if (h<0._dp .or. dt<=0._dp) return
    x=h*dt
    if (.not.ieee_is_finite(x)) return
    kinks=0._dp
    do t=1,nt-1
      kinks=kinks+real(count(z(:,t)/=z(:,t+1)),dp)
    end do
    if (h==0._dp) then
      if (kinks>0._dp) then
        status=1
        return
      end if
      logweight=-real(nf,dp)*log(2._dp)
      if (present(relative)) relative=0._dp
    else
      ! Avoid cancellation in log(cosh x) at small x, overflow at large x.
      if (x<1._dp) then
        logcosh=log(1._dp+2._dp*sinh(0.5_dp*x)**2)
      else
        logcosh=x+log(1._dp+exp(-2._dp*x))-log(2._dp)
      end if
      logtanh=log_kink(h,dt)
      if (present(relative)) relative=kinks*logtanh
      logweight=real(nf,dp)*(x-log(2._dp))+real(nf,dp)*real(nt-1,dp)*logcosh+kinks*logtanh
    end if
    if (.not.ieee_is_finite(logweight)) return
    status=0
  end subroutine gauge_log_weight

  subroutine evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,relative,slices)
    integer, intent(in) :: z(:,:),bonds(:,:)
    real(dp), intent(in) :: coupling,h,dt,P(:,:)
    real(dp), intent(out) :: logW,G(:,:)
    real(dp), optional, intent(out) :: relative
    integer, intent(out) :: status
    real(dp), allocatable, optional, intent(out) :: slices(:,:,:)
    real(dp), allocatable :: K(:,:),B(:,:,:)
    real(dp) :: loggauge,logdet,loglinks
    integer :: n,nt,t
    G=0._dp; logW=ieee_value(0._dp,ieee_negative_inf); status=2
    n=size(P,1); nt=size(z,2)
    if (n<1 .or. size(P,2)>n) return
    if (size(G,1)/=n .or. size(G,2)/=n) return
    if (size(bonds,1)/=2 .or. size(z,1)/=2*size(bonds,2)) return
    if (.not.all(ieee_is_finite(P))) return
    call gauge_log_weight(z,h,dt,loggauge,status,loglinks)
    if (status/=0) return
    allocate(K(n,n),B(n,n,nt))
    do t=1,nt
      call assemble_kinetic(bonds,z(:,t),coupling,K,status)
      if (status/=0) return
      call slice_exp(K,dt,B(:,:,t),status)
      if (status/=0) return
    end do
    call project(B,P,nt/2,logdet,G,status)
    if (status/=0) return
    logW=loggauge+2._dp*logdet
    ! Remove the extensive field-independent term before subtracting log weights.
    if (present(relative)) relative=loglinks+2._dp*logdet
    if (.not.ieee_is_finite(logW) .or. .not.all(ieee_is_finite(G))) then
      status=2
      return
    end if
    if (present(slices)) call move_alloc(B,slices)
  end subroutine evaluate_history

  pure logical function metropolis_accept(logold,lognew,u) result(accept)
    real(dp), intent(in) :: logold,lognew,u
    accept=.false.
    if (.not.ieee_is_finite(logold) .or. .not.ieee_is_finite(lognew)) return
    if (.not.(u>0._dp .and. u<1._dp)) return
    accept=log(u)<min(0._dp,lognew-logold)
  end function metropolis_accept

  ! Optional injected open-unit draws make proposal sequences reproducible in tests.
  ! All sampler state is explicit; production RNG and counters remain owned by ALF.
  subroutine sweep(z,bonds,coupling,h,dt,P,logW,G,status,uniform,worldline,gauge_screen)
    integer, intent(inout) :: z(:,:)
    integer, intent(in) :: bonds(:,:)
    real(dp), intent(in) :: coupling,h,dt,P(:,:)
    real(dp), intent(inout) :: logW,G(:,:)
    integer, intent(out) :: status
    procedure(uniform_draw), optional :: uniform
    logical, optional, intent(in) :: worldline,gauge_screen
    integer, allocatable :: candidate(:,:)
    real(dp), allocatable :: candidateG(:,:),slices(:,:,:),left(:,:,:),right(:,:),K(:,:),proposed(:,:)
    integer :: a,t,nt,n,particles,code,delta_kinks
    real(dp) :: u,newlog,old_relative,new_relative
    real(dp) :: scale,current,trial,loggauge,links
    real(dp) :: logtanh,gate,logu
    logical :: accepted,screen,fast
    type(line_plan) :: plan
    real(dp), parameter :: close_call=1.e-7_dp
    screen=.true.
    if (present(gauge_screen)) screen=gauge_screen
    ! Recompute old state; reject malformed/zero-weight restarts before any move.
    call evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,old_relative,slices)
    if (status/=0) return
    allocate(candidate(size(z,1),size(z,2)),candidateG(size(G,1),size(G,2)))
    if (h>0._dp) then
      if (screen) logtanh=log_kink(h,dt)
      ! Sweep-local cache. The suffix contains only unvisited slices. The
      ! rolling prefix is advanced exactly once with the final accepted B_t.
      n=size(P,1); particles=size(P,2); nt=size(z,2)
      allocate(left(n,particles,nt),right(n,particles),K(n,n),proposed(n,n))
      left(:,:,nt)=P
      right=P
      scale=0._dp
      do t=nt-1,1,-1
        if (particles==0) exit
        left(:,:,t)=matmul(transpose(slices(:,:,t+1)),left(:,:,t+1))
        call thin_qr(left(:,:,t),scale,status)
        if (status/=0) return
      enddo
      scale=0._dp
      do t=1,nt
        call slice_logdet(left(:,:,t),slices(:,:,t),right,current,status)
        if (status/=0) return
        current=2._dp*current
        if (.not.screen) then
          call gauge_log_weight(z,h,dt,loggauge,status,links)
          if (status/=0) return
          current=links+current
        endif
        do a=1,size(z,1)
          call draw(u)
          if (status/=0) return
          if (u>=0.5_dp) cycle
          if (screen) then
            ! Each adjacent open-time link gains a kink for equal signs,
            ! loses one for opposite signs. Use the already updated prefix.
            delta_kinks=0
            if (t>1) delta_kinks=delta_kinks+z(a,t)*z(a,t-1)
            if (t<nt) delta_kinks=delta_kinks+z(a,t)*z(a,t+1)
            gate=min(0._dp,delta_kinks*logtanh)
            call draw(u)
            if (status/=0) return
            logu=log(u)
            if (logu>=gate) then
              call Control_upgrade(.false.)
              cycle
            endif
            candidate(:,t)=z(:,t)
          else
            candidate=z
          endif
          candidate(a,t)=-candidate(a,t)
          call assemble_kinetic(bonds,candidate(:,t),coupling,K,status)
          if (status/=0) return
          call slice_exp(K,dt,proposed,status)
          if (status/=0) return
          call slice_logdet(left(:,:,t),proposed,right,trial,code)
          if (code==1) then
            accepted=.false.
          else if (code/=0) then
            status=code
            return
          else if (screen) then
            ! Conditional on passing the gauge test, u/exp(gate) is uniform.
            ! Each Metropolis factor separately gives its forward/reverse ratio.
            trial=2._dp*trial
            accepted=logu-gate<min(0._dp,trial-current)
          else
            call gauge_log_weight(candidate,h,dt,loggauge,status,links)
            if (status/=0) return
            trial=links+2._dp*trial
            call draw(u)
            if (status/=0) return
            accepted=metropolis_accept(current,trial,u)
          endif
          call Control_upgrade(accepted)
          if (accepted) then
            z(a,t)=candidate(a,t)
            slices(:,:,t)=proposed
            current=trial
          endif
        enddo
        if (t==nt.or.particles==0) cycle
        right=matmul(slices(:,:,t),right)
        call thin_qr(right,scale,status)
        if (status/=0) return
      enddo
      ! Restore the reference midpoint arithmetic before global proposals
      ! and measurement. Whole-line and refresh moves change every slice.
      call project(slices,P,nt/2,trial,G,status)
      if (status/=0) return
      call gauge_log_weight(z,h,dt,loggauge,status,links)
      if (status/=0) return
      logW=loggauge+2._dp*trial
      old_relative=links+2._dp*trial
      deallocate(left,right,K,proposed)
    end if
    deallocate(slices)
    ! Both nonlocal proposals are disabled in sequential-only mode.
    if (present(worldline)) then
      if (.not.worldline) return
    endif
    ! Whole-line flips leave every gauge link unchanged. Compare only
    ! fermion determinants, using the same evaluator on both sides.
    call prepare_lines(plan,bonds,size(P,1),coupling,dt,fast)
    if (fast) then
      call line_logdet(plan,z,P,current,code)
      fast=code==0
    endif
    do a=1,size(z,1)
      call draw(u)
      if (status/=0) return
      if (u>=0.5_dp) cycle
      candidate=z; candidate(a,:)=-candidate(a,:)
      if (fast) then
        call line_logdet(plan,candidate,P,trial,code)
        if (code==0) then
          call draw(u)
          if (status/=0) return
          if (abs(log(u)-2._dp*(trial-current))>close_call) then
            accepted=metropolis_accept(2._dp*current,2._dp*trial,u)
            call Control_upgrade(accepted)
            if (accepted) then
              z(a,:)=candidate(a,:)
              current=trial
            endif
            cycle
          endif
        endif
        ! A suspect overlap or near tie switches the remaining scan to
        ! the reference path. Reuse an acceptance draw if already taken.
        fast=.false.
        call evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,old_relative)
        if (status/=0) return
        if (code==0) then
          call attempt(u)
        else
          call attempt()
        endif
      else
        call attempt()
      endif
      if (status/=0) return
    end do
    ! Restore reference arithmetic for refresh, measurement and restart.
    if (fast) then
      call evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,old_relative)
      if (status/=0) return
    endif
    ! Independent refresh is symmetric and connects around determinant-zero sets.
    call draw(u)
    if (status/=0 .or. u>=0.5_dp) return
    do a=1,size(z,1)
      if (h==0._dp) then
        call draw(u)
        if (status/=0) return
        candidate(a,:)=merge(1,-1,u<0.5_dp)
      else
        do t=1,size(z,2)
          call draw(u)
          if (status/=0) return
          candidate(a,t)=merge(1,-1,u<0.5_dp)
        end do
      end if
    end do
    call attempt()
  contains
    subroutine draw(value)
      real(dp), intent(out) :: value
      if (present(uniform)) then
        value=uniform()
        if (.not.ieee_is_finite(value) .or. value<=0._dp .or. value>=1._dp) status=2
      else
        ! RANDOM_NUMBER can return zero. Redraw it instead of taking log(0).
        do
          value=ranf_wrap(0)
          if (value>0._dp .and. value<1._dp) exit
        end do
      end if
    end subroutine draw

    subroutine attempt(previous_draw)
      real(dp), optional, intent(in) :: previous_draw
      real(dp) :: acceptance_draw
      integer :: candidate_status
      call evaluate_history(candidate,bonds,coupling,h,dt,P,newlog,candidateG,candidate_status,new_relative)
      if (candidate_status/=0 .and. candidate_status/=1) then
        status=candidate_status
        return
      end if
      accepted=.false.
      if (candidate_status==0) then
        if (present(previous_draw)) then
          acceptance_draw=previous_draw
        else
          call draw(acceptance_draw)
          if (status/=0) return
        endif
        accepted=metropolis_accept(old_relative,new_relative,acceptance_draw)
      end if
      call Control_upgrade(accepted)
      if (accepted) then
        z=candidate; logW=newlog; G=candidateG
        old_relative=new_relative
      end if
    end subroutine attempt
  end subroutine sweep
end module Z2_NH_sampling_mod
