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
  real(dp), parameter :: coupling=0.8_dp,dt=0.25_dp,tolerance=2.e-12_dp,positive_h=0.55_dp
  integer :: bonds(2,1),states(2,2,maximum_states),z(2,2),candidate(2,2)
  integer :: mode,nstates,i,j,a,t,bits,mask,status
  real(dp) :: P(2,1),green(2,2),oldgreen(2,2),newgreen(2,2),h,logweight,newlog,oldlog
  real(dp) :: logs(maximum_states),weights(maximum_states),kernel(maximum_states,maximum_states)
  real(dp) :: composed(maximum_states,maximum_states),acceptance
  bonds(:,1)=[1,2]
  call make_trial(P)
  call Control_init(0)
  ! Joint local acceptance, static histories, then screened local acceptance.
  do mode=1,3
    h=positive_h; nstates=16
    if (mode==2) then
      h=0._dp; nstates=4
    end if
    do i=1,nstates
      bits=i-1
      do t=1,2
        do a=1,2
          j=a-1
          if (h>0._dp) j=j+2*(t-1)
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
    if (h>0._dp) then
      do t=1,2
        do a=1,2
          mask=ibset(0,a-1+2*(t-1))
          call flip_kernel(mask)
          call verify_kernel('local kernel')
          if (mode==3) call check_thresholds()
          call append_kernel()
        end do
      end do
    end if
    do a=1,2
      mask=ibset(0,a-1)
      if (h>0._dp) mask=ibset(mask,a+1)
      call flip_kernel(mask)
      call verify_kernel('whole-worldline kernel')
      call append_kernel()
    end do
    call refresh_kernel()
    call verify_kernel('independent refresh kernel')
    call append_kernel()
    call check(maxval(abs(matmul(weights(1:nstates),composed(1:nstates,1:nstates)) &
                   -weights(1:nstates)))<tolerance,'full ordered sweep is stationary')
    call check(minval(composed(1:nstates,1:nstates))>0._dp,'refresh connects every allowed pair')

    ! Exercise the actual production sweep with exact injected draw sequences.
    ! Cold -> one flip is downhill; first reject, then accept the same proposal.
    z=1; candidate=z
    candidate(1,1)=-1
    if (h==0._dp) candidate(1,:)=-1
    call evaluate_history(z,bonds,coupling,h,dt,P,oldlog,oldgreen,status)
    call check(status==0,'cold starting state')
    call evaluate_history(candidate,bonds,coupling,h,dt,P,newlog,newgreen,status)
    call check(status==0,'candidate state')
    call check(newlog<oldlog-1.e-8_dp,'injected proposal is downhill')
    acceptance=exp(newlog-oldlog)
    draws=0.75_dp; draws(1)=0.1_dp; draws(2)=0.5_dp*(1._dp+acceptance)
    ndraws=8
    if (h==0._dp) ndraws=4
    position=0; logweight=oldlog; green=oldgreen
    call sweep(z,bonds,coupling,h,dt,P,logweight,green,status,injected_draw,gauge_screen=mode==3)
    call check(status==0 .and. position==ndraws,'rejected sweep consumes expected draws')
    call check(all(z==1),'rejection preserves history')
    call check(abs(logweight-oldlog)<tolerance,'rejection preserves log weight')
    call check(maxval(abs(green-oldgreen))<tolerance,'rejection preserves Green function')
    draws(2)=0.5_dp*acceptance; position=0
    call sweep(z,bonds,coupling,h,dt,P,logweight,green,status,injected_draw,gauge_screen=mode==3)
    call check(status==0 .and. position==ndraws,'accepted sweep consumes expected draws')
    call check(all(z==candidate),'acceptance installs candidate history')
    call check(abs(logweight-newlog)<tolerance,'acceptance installs matching weight')
    call check(maxval(abs(green-newgreen))<tolerance,'acceptance installs matching Green function')
    if (h==0._dp) call check(all(z(:,1)==z(:,2)),'zero-h sweep stays static')
  end do
  call check_cached_sweep(.false.)
  call check_cached_sweep(.true.)
  call check_lines(2)
  call check_lines(3)
contains
  ! Independent full-history calculation of the factorized acceptance.
  real(dp) function screened_probability(old,new,logratio)
    integer, intent(in) :: old(:,:),new(:,:)
    real(dp), intent(in) :: logratio
    integer :: last,delta
    real(dp) :: gauge
    last=size(old,2)
    delta=count(new(:,2:)/=new(:,:last-1))-count(old(:,2:)/=old(:,:last-1))
    gauge=tanh(positive_h*dt)**delta
    screened_probability=min(1._dp,gauge)*min(1._dp,exp(logratio)/gauge)
  end function

  subroutine check_thresholds()
    ! Isolate each directed flip in the production scan and bracket the
    ! predicted threshold. Skip all other proposals, including global ones.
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
        call sweep(history,bonds,coupling,h,dt,P,lw,gr,rc,injected_draw,worldline=.false.)
        call check(rc==0.and.position==ndraws,'screened single flip draws')
        call check(all(history==states(:,:,merge(to,from,side<0))),'screened acceptance threshold')
      enddo
    enddo
  end subroutine

  subroutine check_cached_sweep(screen)
    ! Drive a noncommuting, two-particle history through every local proposal.
    ! Replay the same draws with the original full midpoint determinant.
    use Z2_NH_sampling_mod, only: metropolis_accept
    logical, intent(in) :: screen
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
        call evaluate_history(ref,edges,coupling,positive_h,dt,trial,lw,gr,rc,oldrel)
        call check(rc==0,'reference history')
        call evaluate_history(proposal,edges,coupling,positive_h,dt,trial,lw,gr,rc,newrel)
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
    ! Sequential mode must consume no worldline or refresh draws.
    position=0
    call sweep(initial,edges,coupling,positive_h,dt,trial,lw,gr,rc,injected_draw,worldline=.false.,gauge_screen=screen)
    call check(rc==0.and.position==ndraws,'cached draw order')
    call check(all(initial==ref),'cached trajectory matches full rebuild')
    call evaluate_history(ref,edges,coupling,positive_h,dt,trial,lw2,refgr,rc)
    call check(rc==0.and.lw==lw2.and.all(gr==refgr),'identical midpoint after cached sweep')
  end subroutine

  subroutine check_lines(directions)
    ! Replay complete scans on 2x2 tori, retaining parallel bonds.
    use Z2_NH_sampling_mod, only: metropolis_accept
    integer, intent(in) :: directions
    integer, parameter :: nt=34
    integer :: edges(2,4*directions),history(8*directions,nt),field,slice,rc,site,d,b,side
    integer :: proposed(8*directions,nt),initial(8*directions,nt),start(8*directions,nt)
    real(dp) :: trial(4,2),gr(4,4),refgr(4,4),lw,ref,oldrel,newrel,prob,oldf,newf
    real(dp), parameter :: step=0.125_dp
    integer :: offset,interval
    b=0
    do site=1,4
      do d=1,directions
        b=b+1
        edges(:,b)=[site,1+ieor(site-1,d)]
      enddo
    enddo
    call make_trial(trial)
    do slice=1,nt
      do field=1,size(history,1)
        history(field,slice)=merge(1,-1,mod(field*slice+3*field+slice**2,17)<8)
      enddo
    enddo
    start=history
    ! Skip all local proposals. Force every line proposal, then skip refresh.
    draws=0.75_dp; position=0; offset=size(history)
    call evaluate_history(history,edges,-coupling,positive_h,step,trial,ref,refgr,rc,logfermion=oldf)
    call check(rc==0,'initial full history')
    do field=1,size(history,1)
      proposed=history
      proposed(field,:)=-proposed(field,:)
      call evaluate_history(proposed,edges,-coupling,positive_h,step,trial,ref,refgr,rc,logfermion=newf)
      call check(rc==0,'proposed full history')
      draws(offset+1)=0.1_dp
      draws(offset+2)=merge(0.13_dp,0.93_dp,mod(field,2)==0)
      if (metropolis_accept(oldf,newf,draws(offset+2))) then
        history=proposed
        oldf=newf
      endif
      offset=offset+2
    enddo
    ndraws=offset+1
    do interval=1,8
      position=0
      initial=start
      call sweep(initial,edges,-coupling,positive_h,step,trial,lw,gr,rc,injected_draw,line_qr=interval)
      call check(rc==0.and.position==ndraws,'line scan draws')
      call check(all(initial==history),'line scan agrees with full histories')
      call evaluate_history(history,edges,-coupling,positive_h,step,trial,ref,refgr,rc)
      call check(rc==0.and.lw==ref.and.all(gr==refgr),'final line weight and midpoint')
    enddo
    ! At h=0 bracket the acceptance probability of a single downhill line.
    initial=1
    call evaluate_history(initial,edges,coupling,0._dp,step,trial,lw,gr,rc,oldrel)
    call check(rc==0,'static initial overlap')
    do field=1,size(history,1)
      proposed=initial
      proposed(field,:)=-1
      call evaluate_history(proposed,edges,coupling,0._dp,step,trial,ref,refgr,rc,newrel)
      call check(rc==0,'static proposed overlap')
      if (newrel<oldrel-1.e-5_dp) exit
    enddo
    call check(field<=size(history,1),'downhill whole line found')
    prob=exp(newrel-oldrel)
    do interval=1,8
      do side=-1,1,2
        history=initial; position=0; ndraws=size(history,1)+2
        draws=0.75_dp; draws(field)=0.1_dp
        draws(field+1)=prob*exp(side*1.e-9_dp)
        call sweep(history,edges,coupling,0._dp,step,trial,lw,gr,rc,injected_draw,line_qr=interval)
        call check(rc==0.and.position==ndraws,'whole-line draws')
        call check(all(history==merge(proposed,initial,side<0)),'whole-line acceptance threshold')
        call evaluate_history(history,edges,coupling,0._dp,step,trial,ref,refgr,rc)
        call check(rc==0.and.lw==ref.and.all(gr==refgr),'dense midpoint after whole-line decision')
      enddo
    enddo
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
      if (mode==3 .and. popcnt(flipmask)==1) &
        accept=screened_probability(states(:,:,from),states(:,:,to),logs(to)-logs(from))
      kernel(from,to)=kernel(from,to)+0.5_dp*accept
      kernel(from,from)=kernel(from,from)+1._dp-0.5_dp*accept
    end do
  end subroutine flip_kernel

  subroutine refresh_kernel()
    integer :: from,to
    real(dp) :: accept,proposal
    kernel=0._dp; proposal=0.5_dp/real(nstates,dp)
    do from=1,nstates
      kernel(from,from)=0.5_dp
      do to=1,nstates
        accept=exp(min(0._dp,logs(to)-logs(from)))
        kernel(from,to)=kernel(from,to)+proposal*accept
        kernel(from,from)=kernel(from,from)+proposal*(1._dp-accept)
      end do
    end do
  end subroutine refresh_kernel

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
