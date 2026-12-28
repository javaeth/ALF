! Dense open-time Z2 sampler. New reference implementation, GPL-3.0-or-later.
module Z2_NH_sampling_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_negative_inf
  use Dense_projector_mod, only: projector_threads, slice_exp, project, thin_qr, slice_logdet
  use Z2_NH_model_mod, only: assemble_kinetic
  use Z2_NH_split_mod, only: split_move,split_factors,times_slice,split_environment,split_propose, &
    split_commit,orthonormalize,split_project,split_wrap,full_exponential
  use Random_Wrap, only: ranf_wrap
  use Control, only: Control_upgrade,Control_PrecisionG,Control_Precision_tau
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: gauge_log_weight,evaluate_history,metropolis_accept,sweep,displaced_hops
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
  ! h holds the transverse fields of > (odd rows of z) and < (even rows).
  subroutine gauge_log_weight(z,h,dt,logweight,status,relative)
    integer, intent(in) :: z(:,:)
    real(dp), intent(in) :: h(2),dt
    real(dp), intent(out) :: logweight
    real(dp), optional, intent(out) :: relative
    integer, intent(out) :: status
    integer :: nt,nb,t,s
    real(dp) :: x,logcosh,links,constant,kinks
    status=2; logweight=ieee_value(0._dp,ieee_negative_inf)
    nt=size(z,2); nb=size(z,1)/2
    if (nt<2 .or. mod(nt,2)/=0 .or. nb<1 .or. size(z,1)/=2*nb) return
    if (any(z/=1 .and. z/=-1)) return
    if (.not.all(ieee_is_finite(h)) .or. .not.ieee_is_finite(dt)) return
    if (any(h<0._dp) .or. dt<=0._dp) return
    if (.not.all(ieee_is_finite(h*dt))) return
    links=0._dp; constant=0._dp
    do s=1,2
      kinks=0._dp
      do t=1,nt-1
        kinks=kinks+real(count(z(s::2,t)/=z(s::2,t+1)),dp)
      end do
      if (h(s)==0._dp) then
        if (kinks>0._dp) then
          status=1
          return
        end if
        constant=constant-real(nb,dp)*log(2._dp)
        cycle
      end if
      x=h(s)*dt
      ! Avoid cancellation in log(cosh x) at small x, overflow at large x.
      if (x<1._dp) then
        logcosh=log(1._dp+2._dp*sinh(0.5_dp*x)**2)
      else
        logcosh=x+log(1._dp+exp(-2._dp*x))-log(2._dp)
      end if
      links=links+kinks*log_kink(h(s),dt)
      constant=constant+real(nb,dp)*(x-log(2._dp))+real(nb,dp)*real(nt-1,dp)*logcosh
    end do
    if (present(relative)) relative=links
    logweight=constant+links
    if (.not.ieee_is_finite(logweight)) return
    status=0
  end subroutine gauge_log_weight

  subroutine evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,relative,slices,gauss_site,splitting,interval)
    integer, intent(in) :: z(:,:),bonds(:,:)
    real(dp), intent(in) :: coupling,h(2),dt,P(:,:)   ! h of > and <
    real(dp), intent(out) :: logW,G(:,:)
    real(dp), optional, intent(out) :: relative
    integer, intent(out) :: status
    integer, optional, intent(in) :: gauss_site
    integer, optional, intent(in) :: splitting   ! default full_exponential
    integer, optional, intent(in) :: interval    ! slices between QRs, default 1, bond product only
    real(dp), allocatable, optional, intent(out) :: slices(:,:,:)   ! full exponential only
    real(dp), allocatable :: K(:,:),B(:,:,:)
    real(dp) :: loggauge,logdet,loglinks
    integer :: scheme,n,nt,t,err(size(z,2)),edge,nwrap
    integer, allocatable :: ket(:,:)
    G=0._dp; logW=ieee_value(0._dp,ieee_negative_inf); status=2
    n=size(P,1); nt=size(z,2)
    if (n<1 .or. size(P,2)>n) return
    if (size(G,1)/=n .or. size(G,2)/=n) return
    if (size(bonds,1)/=2 .or. size(z,1)/=2*size(bonds,2)) return
    if (.not.all(ieee_is_finite(P))) return
    call gauge_log_weight(z,h,dt,loggauge,status,loglinks)
    if (status/=0) return
    ! In the Gauss numerator change variables on the ket half only.
    ! The inserted X star exactly cancels the seam in the temporal transfer,
    ! including at h=0. The +X boundary is unchanged. Use the original
    ! gauge weight above, and the transformed signs only in the hopping.
    status=2
    if (any(bonds<1) .or. any(bonds>n) .or. any(bonds(1,:)==bonds(2,:))) return
    if (present(gauss_site)) then
      if (gauss_site<1.or.gauss_site>n) return
    endif
    scheme=full_exponential
    if (present(splitting)) scheme=splitting
    if (scheme/=full_exponential) then
      nwrap=1
      if (present(interval)) nwrap=interval
      if (nwrap<1 .or. .not.ieee_is_finite(coupling)) return
      call split_project(z,bonds,dt*coupling/scheme,scheme,nwrap,P,logdet,G,status,gauss_site)
      call finish
      return
    endif
    if (present(gauss_site)) then
      allocate(ket(size(z,1),nt/2))
      ket=z(:,:nt/2)
      do edge=1,size(bonds,2)
        if (any(bonds(:,edge)==gauss_site)) ket(2*edge-1:2*edge,:)=-ket(2*edge-1:2*edge,:)
      enddo
    endif
    allocate(B(n,n,nt))
    !$omp parallel private(K) num_threads(projector_threads(nt))
    allocate(K(n,n))
    !$omp do schedule(static)
    do t=1,nt
      if (present(gauss_site).and.t<=nt/2) then
        call assemble_kinetic(bonds,ket(:,t),coupling,K,err(t))
      else
        call assemble_kinetic(bonds,z(:,t),coupling,K,err(t))
      endif
      if (err(t)==0) call slice_exp(K,dt,B(:,:,t),err(t))
    end do
    !$omp end do
    deallocate(K)
    !$omp end parallel
    do t=1,nt
      status=err(t)
      if (status/=0) return
    enddo
    ! Insert (-1)^n after the last ket hop for both identical spins.
    if (present(gauss_site)) B(gauss_site,:,nt/2)=-B(gauss_site,:,nt/2)
    call project(B,P,nt/2,logdet,G,status)
    call finish
    if (status==0 .and. present(slices)) call move_alloc(B,slices)
  contains
    subroutine finish
      if (status/=0) return
      logW=loggauge+2._dp*logdet
      ! Remove the extensive field-independent term before subtracting log weights.
      if (present(relative)) relative=loglinks+2._dp*logdet
      if (.not.ieee_is_finite(logW) .or. .not.all(ieee_is_finite(G))) status=2
    end subroutine
  end subroutine evaluate_history

  ! Time-displaced Green function between the two sites of every bond (i,j), and
  ! the local spin correlation.
  ! Time zero lies between the slices first and first+1, in the middle of their
  ! transverse transfer. For tau = 0..steps slices
  !   hops(1,b,tau) = <c_j(tau) c_i^dagger(0)>,  hops(2,b,tau) = <c_i(tau) c_j^dagger(0)>.
  ! G(tau,0) = B_(first+tau) .. B_(first+1) G(0) would pick up growing occupied
  ! components from rounding. Every equal-time G(t) is a projector and
  ! G(tau,0) = G(t) G(tau,0) holds exactly at the later time t. Applying it after
  ! each interval slices removes these components. The change is the rounding
  ! error and is reported as Precision tau. Bond products only.
  !   spin(tau) = 1/N sum_i <S^z_i(tau) S^z_i(0)>
  !             = 1/(2N) sum_i <c_i(tau) c_i^dagger(0)> <c_i^dagger(tau) c_i(0)>
  ! by Wick's theorem, with the same G for both spins. The second factor is the
  ! diagonal of (1-G(0)) B(tau,0)^-1 = R(0) [L(0)^T R(0)]^-1 L(0)^T B(tau,0)^-1.
  ! Only the rows after R(0) are propagated. They satisfy back (1-G(t)) = back,
  ! which removes the growing empty components in the same way.
  subroutine displaced_hops(z,bonds,coupling,dt,P,first,steps,splitting,interval,hops,spin,status)
    integer, intent(in) :: z(:,:),bonds(:,:),first,steps,splitting,interval
    real(dp), intent(in) :: coupling,dt,P(:,:)
    real(dp), intent(out) :: hops(:,:,0:),spin(0:)
    integer, intent(out) :: status
    ! Orbitals are stored as rows and Y = G(tau,0)^T, as in the split module.
    real(dp), allocatable :: bra(:,:,:),row(:,:),ket(:,:),Y(:,:),drifted(:,:),factor(:,:)
    real(dp), allocatable :: start(:,:),back(:,:),old_back(:,:)   ! R(0)^T, the rows above
    real(dp) :: theta,scale
    integer :: n,particles,nt,t,tau,b,last
    n=size(P,1); particles=size(P,2); nt=size(z,2)
    hops=0._dp; spin=0._dp; scale=0._dp; status=2
    if (splitting==full_exponential .or. interval<1 .or. steps<0) return
    if (first<1 .or. first+steps>=nt) return
    if (size(hops,1)/=2 .or. size(hops,2)/=size(bonds,2) .or. ubound(hops,3)/=steps) return
    if (ubound(spin,1)/=steps) return
    theta=dt*coupling/splitting
    last=steps/interval
    allocate(bra(particles,n,0:last),factor(3,size(bonds,2)),Y(n,n),back(particles,n))
    ! L at the times 0, interval, .. last*interval of the window.
    row=transpose(P)
    do t=nt,first,-1
      if (t<nt) then
        call split_factors(z(:,t+1),theta,factor)
        call times_slice(row,bonds,factor,splitting,'B')
      endif
      tau=t-first
      if (mod(tau,interval)/=0) cycle
      call orthonormalize(row,scale,status)
      if (status/=0) return
      if (tau<=steps) bra(:,:,tau/interval)=row
    enddo
    ket=transpose(P)
    do t=1,first
      call split_factors(z(:,t),theta,factor)
      call times_slice(ket,bonds,factor,splitting,'T')
      if (mod(first-t,interval)/=0) cycle
      call orthonormalize(ket,scale,status)
      if (status/=0) return
    enddo
    Y=0._dp
    do b=1,n
      Y(b,b)=1._dp
    enddo
    start=ket
    do tau=0,steps
      if (tau>0) then
        call split_factors(z(:,first+tau),theta,factor)
        call times_slice(ket,bonds,factor,splitting,'T')
        call times_slice(Y,bonds,factor,splitting,'T')
        call times_slice(back,bonds,factor,splitting,'I')
      endif
      if (mod(tau,interval)==0) then
        if (tau>0) then
          call orthonormalize(ket,scale,status)
          if (status/=0) return
          drifted=Y; old_back=back
        endif
        call remove_occupied(bra(:,:,tau/interval))
        if (status/=0) return
        if (tau>0) then
          call Control_Precision_tau(cmplx(Y,0._dp,dp),cmplx(drifted,0._dp,dp),n)
          ! The control routine takes square matrices only, so fill up with zeros.
          call Control_Precision_tau(reshape(cmplx(back,0._dp,dp),[n,n],[(0._dp,0._dp)]), &
                                     reshape(cmplx(old_back,0._dp,dp),[n,n],[(0._dp,0._dp)]),n)
        endif
      endif
      do b=1,size(bonds,2)
        hops(1,b,tau)=Y(bonds(1,b),bonds(2,b))
        hops(2,b,tau)=Y(bonds(2,b),bonds(1,b))
      enddo
      do b=1,n
        spin(tau)=spin(tau)+Y(b,b)*dot_product(start(:,b),back(:,b))
      enddo
    enddo
    spin=spin/(2*n)
    status=2
    if (all(ieee_is_finite(hops)).and.all(ieee_is_finite(spin))) status=0
  contains
    ! Y -> Y G(t)^T with G(t) = 1 - R (L^T R)^-1 L^T, and back -> back (1-G(t)).
    ! At tau=0 back starts as (L^T R)^-1 L^T.
    subroutine remove_occupied(bra_t)
      real(dp), intent(in) :: bra_t(:,:)
      real(dp) :: overlap(particles,particles),solved(particles,n),yl(n,particles)
      integer :: pivot(particles),info
      status=0
      if (particles==0) return
      call dgemm('N','T',particles,particles,n,1._dp,bra_t,particles,ket,particles,0._dp,overlap,particles)
      solved=bra_t
      call dgesv(particles,n,overlap,particles,pivot,solved,particles,info)
      status=2
      if (info/=0) return
      call dgemm('N','T',n,particles,n,1._dp,Y,n,solved,particles,0._dp,yl,n)
      call dgemm('N','N',n,n,particles,-1._dp,yl,n,ket,particles,1._dp,Y,n)
      if (tau==0) then
        back=solved
      else
        call dgemm('N','T',particles,particles,n,1._dp,old_back,particles,ket,particles,0._dp,overlap,particles)
        call dgemm('N','N',particles,n,particles,1._dp,overlap,particles,solved,particles,0._dp,back,particles)
      endif
      status=0
    end subroutine
  end subroutine displaced_hops

  pure logical function metropolis_accept(logold,lognew,u) result(accept)
    real(dp), intent(in) :: logold,lognew,u
    accept=.false.
    if (.not.ieee_is_finite(logold) .or. .not.ieee_is_finite(lognew)) return
    if (.not.(u>0._dp .and. u<1._dp)) return
    accept=log(u)<min(0._dp,lognew-logold)
  end function metropolis_accept

  ! Optional injected open-unit draws make proposal sequences reproducible in tests.
  ! All sampler state is explicit; production RNG and counters remain owned by ALF.
  subroutine sweep(z,bonds,coupling,h,dt,P,logW,G,status,uniform,gauge_screen,splitting,interval)
    integer, intent(inout) :: z(:,:)
    integer, intent(in) :: bonds(:,:)
    real(dp), intent(in) :: coupling,h(2),dt,P(:,:)   ! h of > and <
    real(dp), intent(inout) :: logW,G(:,:)
    integer, intent(out) :: status
    procedure(uniform_draw), optional :: uniform
    logical, optional, intent(in) :: gauge_screen
    integer, optional, intent(in) :: splitting   ! default full_exponential
    integer, optional, intent(in) :: interval    ! slices between rebuilds of W, default 1
    integer, allocatable :: candidate(:,:)
    real(dp), allocatable :: slices(:,:,:),left(:,:,:),right(:,:),K(:,:),proposed(:,:)
    ! Bond product: transposed orbitals, L^T at each rebuild and the rolling R^T.
    real(dp), allocatable :: bra(:,:,:),row(:,:),ket(:,:),W(:,:),previous(:,:)
    type(split_move) :: move
    integer :: a,t,nt,n,particles,code,delta_kinks,scheme,nwrap
    real(dp) :: u
    real(dp) :: scale,current,trial,loggauge,links
    real(dp) :: logtanh(2),gate,logu,theta,logdet,newdet
    logical :: accepted,screen,split
    status=2
    if (any(h<=0._dp)) return
    screen=.true.
    if (present(gauge_screen)) screen=gauge_screen
    scheme=full_exponential
    if (present(splitting)) scheme=splitting
    split=scheme/=full_exponential
    theta=dt*coupling/max(1,scheme)
    nwrap=1
    if (present(interval)) nwrap=interval
    if (nwrap<1) return
    ! Reject malformed or zero-weight histories before any move. The bond
    ! product needs no stored slices, and the first rebuild of W finds a zero
    ! weight. ALF has evaluated the starting history already.
    if (split) then
      call gauge_log_weight(z,h,dt,loggauge,status)
    else
      call evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,slices=slices)
    endif
    if (status/=0) return
    allocate(candidate(size(z,1),size(z,2)))
    if (screen) logtanh=[log_kink(h(1),dt),log_kink(h(2),dt)]
    ! Sweep-local cache. The suffix contains only unvisited slices. The
    ! rolling prefix advances with the accepted B_t only if another slice follows.
    n=size(P,1); particles=size(P,2); nt=size(z,2)
    scale=0._dp
    if (split) then
      allocate(move%factor(3,size(bonds,2)),W(n,n),bra(particles,n,(nt-1)/nwrap+1))
      ket=transpose(P)
      row=ket
      do t=nt,1,-1
        ! W is rebuilt at slices 1, 1+nwrap, 1+2*nwrap, ...
        if (mod(t-1,nwrap)==0) then
          call orthonormalize(row,scale,status)
          if (status/=0) return
          bra(:,:,(t-1)/nwrap+1)=row
        endif
        if (t>1) then
          call split_factors(z(:,t),theta,move%factor)
          call times_slice(row,bonds,move%factor,scheme,'B')
        endif
      enddo
    else
      allocate(left(n,particles,nt),right(n,particles),K(n,n),proposed(n,n))
      left(:,:,nt)=P
      right=P
      do t=nt-1,1,-1
        if (particles==0) exit
        left(:,:,t)=matmul(transpose(slices(:,:,t+1)),left(:,:,t+1))
        call thin_qr(left(:,:,t),scale,status)
        if (status/=0) return
      enddo
    endif
    scale=0._dp
    do t=1,nt
      if (split) then
        if (t>1) previous=move%factor
        call split_factors(z(:,t),theta,move%factor)
        if (t>1) call split_wrap(W,bonds,previous,move%factor,scheme)
        if (mod(t-1,nwrap)==0) then
          call orthonormalize(ket,scale,status)
          if (status==0) call rebuild(bra(:,:,(t-1)/nwrap+1),t>1)
        endif
      else
        call slice_logdet(left(:,:,t),slices(:,:,t),right,logdet,status)
      endif
      if (status/=0) return
      current=2._dp*logdet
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
          gate=min(0._dp,delta_kinks*logtanh(2-mod(a,2)))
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
        if (split) then
          ! O(N**2). The full exponential below costs O(N**3) per proposal.
          call split_propose(move,bonds,(a+1)/2,candidate(a-1+mod(a,2):a+mod(a,2),t),theta,W,trial,code,scheme)
          trial=logdet+trial
        else
          call assemble_kinetic(bonds,candidate(:,t),coupling,K,status)
          if (status/=0) return
          call slice_exp(K,dt,proposed,status)
          if (status/=0) return
          call slice_logdet(left(:,:,t),proposed,right,trial,code)
        endif
        newdet=trial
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
          if (split) then
            call split_commit(move,W,status)
            if (status/=0) return
          else
            slices(:,:,t)=proposed
          endif
          logdet=newdet
          current=trial
        endif
      enddo
      if (split) then
        if (t==nt) call rebuild(transpose(P),.true.)   ! check the last interval
        if (status/=0) return
        if (t<nt) call times_slice(ket,bonds,move%factor,scheme,'T')
      else
        if (t==nt.or.particles==0) cycle
        right=matmul(slices(:,:,t),right)
        call thin_qr(right,scale,status)
        if (status/=0) return
      endif
    enddo
    if (split) then
      call evaluate_history(z,bonds,coupling,h,dt,P,logW,G,status,splitting=scheme,interval=nwrap)
      return
    endif
    ! Recompute the midpoint from the final accepted slices.
    call project(slices,P,nt/2,trial,G,status)
    if (status/=0) return
    call gauge_log_weight(z,h,dt,loggauge,status)
    if (status/=0) return
    logW=loggauge+2._dp*trial
  contains
    ! Replace W by its value from scratch. Report the drift of the updated and
    ! wrapped W. logdet refers to the new orbitals. Only its changes matter.
    subroutine rebuild(bra_t,compare)
      real(dp), intent(in) :: bra_t(:,:)
      logical, intent(in) :: compare
      real(dp) :: drifted(n,n)
      if (compare) drifted=W
      call split_environment(bra_t,bonds,move%factor,scheme,ket,W,logdet,status)
      if (status==0.and.compare) call Control_PrecisionG(cmplx(W,0._dp,dp),cmplx(drifted,0._dp,dp),n)
    end subroutine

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
  end subroutine sweep
end module Z2_NH_sampling_mod
