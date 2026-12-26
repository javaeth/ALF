! Exhaustive one-bond Markov checks. This driver links the SERIAL ALF modules.
! Intended for remote execution; no local test runs are required to author it.
module test_draws
  implicit none
  integer, parameter :: dp=kind(0.d0)
  integer :: position,ndraws
  real(dp) :: draws(1024)
contains
  function injected_draw() result(value)
    real(dp) :: value
    position=position+1
    if (position>ndraws) error stop 'injected draws exhausted'
    value=draws(position)
  end function injected_draw

end module

program test_balance
  use test_draws
  use Z2_NH_model_mod, only: make_trial
  use Z2_NH_sampling_mod, only: evaluate_history,sweep
  use Control, only: Control_init
  implicit none
  integer, parameter :: maximum_states=16
  real(dp), parameter :: coupling=0.8_dp,dt=0.25_dp,tolerance=2.e-12_dp
  real(dp), parameter :: positive_h(2)=[0.55_dp,0.9_dp]   ! fields > (odd) and < (even)
  integer :: bonds(2,1),states(2,2,maximum_states),z(2,2),candidate(2,2)
  integer :: mode,nstates,i,j,a,t,bits,mask,status
  real(dp) :: P(2,1),green(2,2),oldgreen(2,2),newgreen(2,2),h(2),logweight,newlog,oldlog
  real(dp) :: logs(maximum_states),weights(maximum_states),kernel(maximum_states,maximum_states)
  real(dp) :: composed(maximum_states,maximum_states),acceptance
  bonds(:,1)=[1,2]
  call make_trial(P)
  call Control_init(0)
  ! Independently verify joint and screened local acceptance.
  h=positive_h; nstates=maximum_states
  do mode=1,2
    do i=1,nstates
      bits=i-1
      do t=1,2
        do a=1,2
          j=a-1+2*(t-1)
          states(a,t,i)=merge(-1,1,btest(bits,j))
        end do
      end do
      call evaluate_history(states(:,:,i),bonds,coupling,h,dt,P,logs(i),green,status)
      call check(status==0,'every enumerated history has positive finite weight')
    end do
    weights(1:nstates)=exp(logs(1:nstates)-maxval(logs(1:nstates)))
    weights(1:nstates)=weights(1:nstates)/sum(weights(1:nstates))
    composed=0._dp
    do i=1,nstates
      composed(i,i)=1._dp
    end do
    do t=1,2
      do a=1,2
        mask=ibset(0,a-1+2*(t-1))
        call flip_kernel(mask)
        call verify_kernel('local kernel')
        if (mode==2) call check_thresholds()
        call append_kernel()
      end do
    end do
    call check(maxval(abs(matmul(weights(1:nstates),composed(1:nstates,1:nstates)) &
                   -weights(1:nstates)))<tolerance,'full ordered sweep is stationary')
    call check(minval(composed(1:nstates,1:nstates))>0._dp,'scan connects all one-bond histories')

    ! Exercise the actual production sweep with exact injected draw sequences.
    ! Cold -> one flip is downhill; first reject, then accept the same proposal.
    z=1; candidate=z
    candidate(1,1)=-1
    call evaluate_history(z,bonds,coupling,h,dt,P,oldlog,oldgreen,status)
    call check(status==0,'cold starting state')
    call evaluate_history(candidate,bonds,coupling,h,dt,P,newlog,newgreen,status)
    call check(status==0,'candidate state')
    call check(newlog<oldlog-1.e-8_dp,'injected proposal is downhill')
    acceptance=exp(newlog-oldlog)
    draws=0.75_dp; draws(1)=0.1_dp; draws(2)=0.5_dp*(1._dp+acceptance)
    ndraws=5
    position=0; logweight=oldlog; green=oldgreen
    call sweep(z,bonds,coupling,h,dt,P,logweight,green,status,injected_draw,gauge_screen=mode==2)
    call check(status==0 .and. position==ndraws,'rejected sweep consumes expected draws')
    call check(all(z==1),'rejection preserves history')
    call check(abs(logweight-oldlog)<tolerance,'rejection preserves log weight')
    call check(maxval(abs(green-oldgreen))<tolerance,'rejection preserves Green function')
    draws(2)=0.5_dp*acceptance; position=0
    call sweep(z,bonds,coupling,h,dt,P,logweight,green,status,injected_draw,gauge_screen=mode==2)
    call check(status==0 .and. position==ndraws,'accepted sweep consumes expected draws')
    call check(all(z==candidate),'acceptance installs candidate history')
    call check(abs(logweight-newlog)<tolerance,'acceptance installs matching weight')
    call check(maxval(abs(green-newgreen))<tolerance,'acceptance installs matching Green function')
  end do
  z=1; position=0; ndraws=0
  do i=0,2
    h=positive_h
    if (i/=1) h(1)=0._dp
    if (i/=0) h(2)=0._dp
    call sweep(z,bonds,coupling,h,dt,P,logweight,green,status,injected_draw)
    call check(status==2.and.position==0.and.all(z==1),'reject h=0 before sampling')
  enddo
  do i=0,5
    do j=1,5   ! every screening mode, splitting and rebuild interval of four slices
      call check_cached_sweep(i>2,mod(i,3),j)
    enddo
  enddo
contains
  ! Independent full-history calculation of the factorized acceptance.
  real(dp) function screened_probability(old,new,logratio)
    integer, intent(in) :: old(:,:),new(:,:)
    real(dp), intent(in) :: logratio
    integer :: last,delta,s
    real(dp) :: gauge
    last=size(old,2)
    gauge=1._dp
    do s=1,2
      delta=count(new(s::2,2:)/=new(s::2,:last-1))-count(old(s::2,2:)/=old(s::2,:last-1))
      gauge=gauge*tanh(positive_h(s)*dt)**delta
    enddo
    screened_probability=min(1._dp,gauge)*min(1._dp,exp(logratio)/gauge)
  end function

  subroutine check_thresholds()
    ! Isolate each directed flip in the production scan and bracket the
    ! predicted threshold. Skip all other proposals.
    integer :: from,to,side,slot,rc,history(2,2)
    real(dp) :: prob,lw,gr(2,2)
    slot=a+2*(t-1)
    do from=1,nstates
      to=ieor(from-1,mask)+1
      prob=2._dp*kernel(from,to)
      do side=-1,1,2
        if (prob+side*1.e-8_dp>=1._dp) cycle
        draws=0.75_dp; ndraws=5; position=0
        draws(slot)=0.1_dp
        draws(slot+1)=prob+side*1.e-8_dp
        history=states(:,:,from)
        call sweep(history,bonds,coupling,h,dt,P,lw,gr,rc,injected_draw)
        call check(rc==0.and.position==ndraws,'screened single flip draws')
        call check(all(history==states(:,:,merge(to,from,side<0))),'screened acceptance threshold')
      enddo
    enddo
  end subroutine

  subroutine check_cached_sweep(screen,splitting,interval)
    ! Drive a noncommuting, two-particle history through every local proposal.
    ! Replay the same draws with the original full midpoint determinant.
    use Z2_NH_sampling_mod, only: metropolis_accept
    logical, intent(in) :: screen
    integer, intent(in) :: splitting,interval
    logical :: accepted
    integer :: edges(2,3),initial(6,4),ref(6,4),proposal(6,4),field,slice,rc,naccept
    real(dp) :: trial(3,2),gr(3,3),refgr(3,3),lw,lw2,oldrel,newrel
    edges=reshape([1,2,2,3,3,1],[2,3])
    initial=1
    initial(2,1)=-1; initial(3,3)=-1; initial(5,4)=-1
    ref=initial
    call make_trial(trial)
    draws=0.75_dp; ndraws=0; naccept=0
    do slice=1,4
      do field=1,6
        proposal=ref
        proposal(field,slice)=-proposal(field,slice)
        call evaluate_history(ref,edges,coupling,positive_h,dt,trial,lw,gr,rc,oldrel,splitting=splitting)
        call check(rc==0,'reference history')
        call evaluate_history(proposal,edges,coupling,positive_h,dt,trial,lw,gr,rc,newrel,splitting=splitting)
        call check(rc==0,'reference proposal')
        draws(ndraws+1)=0.1_dp
        draws(ndraws+2)=merge(0.001_dp,0.82_dp,mod(field+slice,3)==0)
        ndraws=ndraws+2
        if (screen) then
          accepted=draws(ndraws)<screened_probability(ref,proposal,newrel-oldrel)
        else
          accepted=metropolis_accept(oldrel,newrel,draws(ndraws))
        endif
        if (accepted) then
          ref=proposal
          naccept=naccept+1
        endif
      enddo
    enddo
    call check(naccept>0.and.naccept<24,'both outcomes exercised')
    position=0
    call sweep(initial,edges,coupling,positive_h,dt,trial,lw,gr,rc,injected_draw,gauge_screen=screen,splitting=splitting, &
               interval=interval)
    call check(rc==0.and.position==ndraws,'cached draw order')
    call check(all(initial==ref),'cached trajectory matches full rebuild')
    call evaluate_history(ref,edges,coupling,positive_h,dt,trial,lw2,refgr,rc,splitting=splitting,interval=interval)
    call check(rc==0.and.lw==lw2.and.all(gr==refgr),'identical midpoint after cached sweep')
  end subroutine

  subroutine flip_kernel(flipmask)
    integer, intent(in) :: flipmask
    integer :: from,to
    real(dp) :: accept
    kernel=0._dp
    do from=1,nstates
      to=ieor(from-1,flipmask)+1
      call check(to>=1 .and. to<=nstates,'proposal stays in allowed history space')
      accept=exp(min(0._dp,logs(to)-logs(from)))
      if (mode==2) &
        accept=screened_probability(states(:,:,from),states(:,:,to),logs(to)-logs(from))
      kernel(from,to)=kernel(from,to)+0.5_dp*accept
      kernel(from,from)=kernel(from,from)+1._dp-0.5_dp*accept
    end do
  end subroutine flip_kernel

  subroutine verify_kernel(label)
    character(*), intent(in) :: label
    integer :: from,to
    call check(minval(kernel(1:nstates,1:nstates))>=0._dp,label//' nonnegative transitions')
    call check(maxval(abs(sum(kernel(1:nstates,1:nstates),dim=2)-1._dp))<tolerance, &
               label//' row normalization including self transitions')
    do from=1,nstates
      do to=1,nstates
        call check(abs(weights(from)*kernel(from,to)-weights(to)*kernel(to,from))<tolerance, &
                   label//' detailed balance')
      end do
    end do
  end subroutine verify_kernel

  subroutine append_kernel()
    composed(1:nstates,1:nstates)=matmul(composed(1:nstates,1:nstates),kernel(1:nstates,1:nstates))
  end subroutine append_kernel

  subroutine check(ok,message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (.not.ok) then
      write(*,*) 'FAIL, mode ',mode,': ',message
      error stop 1
    end if
  end subroutine check
end program test_balance
