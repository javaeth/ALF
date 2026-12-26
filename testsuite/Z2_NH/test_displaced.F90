! Time-displaced nearest-neighbor propagators and local spin correlation: exact enumeration against
! displaced_reference.py, and long times against quadruple precision.
program test_displaced
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Z2_NH_model_mod, only: make_trial
  use Z2_NH_sampling_mod, only: evaluate_history,displaced_hops
  use Z2_NH_split_mod, only: asymmetric_bonds,symmetric_bonds,split_factors,times_slice
  use Z2_observables_mod, only: record_displaced_obs
  use Observables, only: Obser_Vec,Obser_Vec_make,Obser_vec_Init
  implicit none
  integer, parameter :: dp=kind(0.d0),qp=selected_real_kind(30)
  integer, parameter :: chain(2,2)=reshape([1,2,2,3],[2,2]),loop(2,2)=reshape([1,2,2,1],[2,2])
  ! Order: GreenGtTau, GreenLtTau, PairTau. Each forward then backward, tau=0..2.
  ! The last line is SpinLocTau for tau=0..2.
  real(dp), parameter :: chain_symm(21)=[ &
    0.02308481772907_dp, 0.01797664320114_dp, 0.01401426771908_dp, &
    0.2184781637978_dp, 0.04379213478936_dp, -0.09884497841574_dp, &
    0.07926723443645_dp, 0.0003717170066219_dp, -0.04873176269147_dp, &
    0.06413258957676_dp, 0.03987157506709_dp, 0.01612667304796_dp, &
    0.01923535409676_dp, 0.03769972517135_dp, 0.08046207137747_dp, &
    0.1438833571046_dp, 0.0872973464456_dp, 0.0871736638448_dp, &
    0.004401879112936_dp, 0.001268235525754_dp, 0.0002686773715058_dp]
  real(dp), parameter :: chain_asym(21)=[ &
    0.02299398883845_dp, 0.01786312563196_dp, 0.01385915785117_dp, &
    0.2195420626674_dp, 0.04550400641203_dp, -0.09692956214064_dp, &
    0.07829513196401_dp, -0.00157987870529_dp, -0.05105129640047_dp, &
    0.06421091869182_dp, 0.04003643961982_dp, 0.01632812976259_dp, &
    0.01917536453683_dp, 0.03801968910375_dp, 0.0810160633871_dp, &
    0.1448373254681_dp, 0.08804063559799_dp, 0.08707937570275_dp, &
    0.004391570770699_dp, 0.001264973761627_dp, 0.0002681614717072_dp]
  real(dp), parameter :: loop_symm(21)=[ &
    0.1659555325047_dp, 0.1106082557378_dp, 0.06579253138091_dp, &
    0.2965187071149_dp, 0.1985451898782_dp, 0.1272236273407_dp, &
    0.2362423868701_dp, 0.1481864990675_dp, 0.09637495026899_dp, &
    0.1313756142678_dp, 0.08684790984182_dp, 0.05112652978839_dp, &
    0.2599969902448_dp, 0.1394176368201_dp, 0.06166170050294_dp, &
    0.2599969902448_dp, 0.1394176368201_dp, 0.06166170050294_dp, &
    0.02377609573255_dp, 0.007046992945067_dp, 0.001285737475865_dp]
  real(dp), parameter :: loop_asym(21)=[ &
    0.1818549388219_dp, 0.1219523492991_dp, 0.07282427688008_dp, &
    0.2950503051873_dp, 0.1977488267221_dp, 0.1263632680798_dp, &
    0.2342346665934_dp, 0.1461478375616_dp, 0.0949221853225_dp, &
    0.1172604048635_dp, 0.07718982478541_dp, 0.04504058779333_dp, &
    0.2565330504558_dp, 0.1373819597707_dp, 0.06068790157497_dp, &
    0.2565330504558_dp, 0.1373819597707_dp, 0.06068790157497_dp, &
    0.02383489659159_dp, 0.007151138919513_dp, 0.001316891304303_dp]
  integer :: particles
  call enumerate(3,chain,symmetric_bonds,chain_symm)
  call enumerate(3,chain,asymmetric_bonds,chain_asym)
  call enumerate(2,loop,symmetric_bonds,loop_symm)
  call enumerate(2,loop,asymmetric_bonds,loop_asym)
  do particles=0,6,3
    call long_time(particles,asymmetric_bonds)
    call long_time(particles,symmetric_bonds)
  enddo
  print *,'time-displaced checks passed'
contains
  ! All histories of four slices with time zero after the first one.
  subroutine enumerate(n,bonds,splitting,reference)
    integer, intent(in) :: n,bonds(:,:),splitting
    real(dp), intent(in) :: reference(21)
    real(dp), parameter :: coupling=0.8_dp,dt=0.25_dp,h(2)=[0.4_dp,0.9_dp]
    integer :: z(4,4),history,a,status,i,interval
    real(dp) :: trial(n,1),G(n,n),hops(2,2,0:2),spin(0:2),logw,norm,total(21)
    type(Obser_Vec) :: obs(4)
    character(64) :: name='x'
    call make_trial(trial)
    do i=1,4
      call Obser_Vec_make(obs(i),merge(6,3,i<4),name)
      call Obser_vec_Init(obs(i))
    enddo
    norm=0
    do history=0,2**16-1
      do a=0,15
        z(1+mod(a,4),1+a/4)=merge(1,-1,btest(history,a))
      enddo
      call evaluate_history(z,bonds,coupling,h,dt,trial,logw,G,status,splitting=splitting)
      call check(status==0,'history with zero weight')
      interval=1+mod(history,3)
      call displaced_hops(z,bonds,coupling,dt,trial,1,2,splitting,interval,hops,spin,status)
      call check(status==0,'propagator')
      call record_displaced_obs(obs,1,z(:,1:2),h*dt,hops,spin,(1._dp,0._dp),exp(logw),status)
      call check(status==0,'record')
      norm=norm+exp(logw)
    enddo
    do i=1,3
      total(6*i-5:6*i)=real(obs(i)%Obs_vec,dp)/norm
    enddo
    total(19:21)=real(obs(4)%Obs_vec,dp)/norm
    if (.not.all(abs(total-reference)<1.e-10_dp)) print '(3es24.15)',[(total(i),reference(i),total(i)-reference(i),i=1,21)]
    call check(all(abs(total-reference)<1.e-10_dp),'exact enumeration')
  end subroutine

  ! Compare with the plain product B .. B G(0) in quadruple precision.
  subroutine long_time(p,splitting)
    integer, intent(in) :: p,splitting
    integer, parameter :: n=6,nb=9,nt=90,first=10,steps=70
    integer, parameter :: bonds(2,nb)=reshape([1,2, 2,3, 3,4, 4,5, 5,6, 6,1, 1,3, 5,2, 2,1],[2,nb])
    real(dp), parameter :: coupling=0.9_dp,dt=0.2_dp
    integer, parameter :: intervals(0:3)=[1,3,10,100]
    integer :: z(2*nb,nt),t,i,b,interval,status
    real(dp) :: trial(n,p),factor(3,nb),one(n,n),r(2*nb,nt),errors(0:3),spin_errors(0:3)
    real(dp) :: hops(2,nb,0:steps),spin(0:steps),worst,worst_spin
    real(qp) :: slices(n,n,nt),left(p,n),right(n,p),G(n,n),exact(2,nb,0:steps)
    real(qp) :: inverse(n,n,nt),back(n,n),exact_spin(0:steps)
    r=reshape([(modulo(i*real(i,dp)*0.569840290998_dp,1._dp),i=1,2*nb*nt)],[2*nb,nt])
    ! Mostly constant signs let occupied components grow as fast as they can.
    z=1
    where (r>0.8_dp) z=-1
    call make_trial(trial)
    do t=1,nt
      one=0
      do i=1,n
        one(i,i)=1
      enddo
      call split_factors(z(:,t),dt*coupling/splitting,factor)
      call times_slice(one,bonds,factor,splitting,'B')
      slices(:,:,t)=real(one,qp)
      inverse(:,:,t)=0
      do i=1,n
        inverse(i,i,t)=1
      enddo
      call quad_solve(slices(:,:,t),inverse(:,:,t))
    enddo
    right=real(trial,qp); left=transpose(right)
    do t=1,first
      right=matmul(slices(:,:,t),right)
    enddo
    do t=nt,first+1,-1
      left=matmul(left,slices(:,:,t))
    enddo
    call quad_solve(matmul(left,right),left)
    G=-matmul(right,left)
    do i=1,n
      G(i,i)=G(i,i)+1
    enddo
    back=matmul(right,left)   ! 1-G(0), later (1-G(0)) B(t,0)^-1
    exact_spin=0
    do t=0,steps
      if (t>0) then
        G=matmul(slices(:,:,first+t),G)
        back=matmul(back,inverse(:,:,first+t))
      endif
      do i=1,n
        exact_spin(t)=exact_spin(t)+G(i,i)*back(i,i)/(2*n)
      enddo
      do b=1,nb
        exact(1,b,t)=G(bonds(2,b),bonds(1,b))
        exact(2,b,t)=G(bonds(1,b),bonds(2,b))
      enddo
    enddo
    if (p==n) then   ! every site filled, nothing can be added
      exact=0; exact_spin=0
    endif
    do i=0,3
      interval=intervals(i)
      call displaced_hops(z,bonds,coupling,dt,trial,first,steps,splitting,interval,hops,spin,status)
      call check(status==0,'long-time propagator')
      worst=0; worst_spin=0
      do t=0,steps
        worst=max(worst,real(maxval(abs(hops(:,:,t)-exact(:,:,t)))/max(1._qp,maxval(abs(exact(:,:,t)))),dp))
        worst_spin=max(worst_spin,real(abs(spin(t)-exact_spin(t))/max(1._qp,abs(exact_spin(t))),dp))
      enddo
      errors(i)=worst; spin_errors(i)=worst_spin
    enddo
    print '(a,i2,a,i2,a,4es10.2)',' particles',p,' splitting',splitting,' error for Nwrap 1,3,10 and none:',errors
    print '(a,4es10.2)','   spin correlation:',spin_errors
    call check(maxval(spin_errors(:2))<1.e-9_dp,'stabilized spin correlation')
    call check(maxval(errors(:2))<1.e-9_dp,'stabilized long times')
    ! Without the projection the same propagator must fail, or nothing is tested.
    if (p==3) call check(errors(3)>1.e-7_dp,'test is sensitive to the stabilization')
  end subroutine

  ! x -> a^-1 x by Gauss-Jordan elimination with partial pivoting.
  subroutine quad_solve(a,x)
    real(qp), intent(in) :: a(:,:)
    real(qp), intent(inout) :: x(:,:)
    real(qp) :: m(size(a,1),size(a,1)+size(x,2)),row(size(a,1)+size(x,2))
    integer :: k,i,p
    p=size(a,1)
    m(:,:p)=a; m(:,p+1:)=x
    do k=1,p
      i=k-1+maxloc(abs(m(k:,k)),1)
      row=m(i,:); m(i,:)=m(k,:); m(k,:)=row/row(k)
      do i=1,p
        if (i/=k) m(i,:)=m(i,:)-m(i,k)*m(k,:)
      enddo
    enddo
    x=m(:,p+1:)
  end subroutine

  subroutine check(ok,message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (ok) return
    write(*,*) 'FAIL: ',message
    error stop 1
  end subroutine
end program
