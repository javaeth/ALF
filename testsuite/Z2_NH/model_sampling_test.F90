! Deterministic unit checks. Run only on the authorized remote test host.
program model_sampling_test
  use Z2_NH_model_mod
  use Z2_NH_sampling_mod
  implicit none
  integer, parameter :: dp=kind(0.d0)
  integer :: bonds(2,3),z(6,2),status,a,i
  integer, allocatable :: stars(:,:),counts(:)
  real(dp) :: K(3,3),K2(3,3),P(3,1),green(3,3),energy(3),density,x_mean(2),kinetic(2),parts(2),logw,expected,relative
  bonds(:,1)=[1,2]; bonds(:,2)=[2,3]; bonds(:,3)=[3,1]
  z=1
  call make_trial(P)
  call check(all(P(:,1)==[1._dp,0._dp,0._dp]),'localized trial')
  call assemble_kinetic(bonds,z(:,1),0.8_dp,K,status)
  call check(status==0,'kinetic assembly status')
  call check(maxval(abs(sum(K,dim=2)-1.6_dp))<1.e-14_dp,'triangle row sums')
  do a=1,6
    z(a,1)=-1
    call assemble_kinetic(bonds,z(:,1),0.8_dp,K2,status)
    call check(count(abs(K2-K)>1.e-14_dp)==1,'one field changes one entry')
    z(a,1)=1
  end do
  z(:,1)=[1,-1,-1,1,1,1]
  call assemble_kinetic(bonds,z(:,1),0.8_dp,K,status)
  do a=1,6,2
    i=z(a,1); z(a,1)=z(a+1,1); z(a+1,1)=i
  end do
  call assemble_kinetic(bonds,z(:,1),0.8_dp,K2,status)
  call check(maxval(abs(K2-transpose(K)))<1.e-14_dp,'field swap transposes K')
  call incident_fields(bonds,3,stars,counts,status)
  call check(status==0 .and. all(counts==4),'triangle stars')
  do a=1,6
    call check(count(stars==a)==2,'two endpoints per field')
  end do
  z=1
  call gauge_log_weight(z,[0.55_dp,0.55_dp],0.25_dp,logw,status)
  expected=6._dp*(0.1375_dp-log(2._dp)+log(cosh(0.1375_dp)))
  call check(status==0 .and. abs(logw-expected)<1.e-14_dp,'absolute open gauge weight')
  z(1,1)=-1
  call gauge_log_weight(z,[0.55_dp,0.55_dp],0.25_dp,logw,status)
  call check(abs(logw-expected-log(tanh(0.1375_dp)))<1.e-14_dp,'one endpoint kink')
  call gauge_log_weight(z,[0._dp,0._dp],0.25_dp,logw,status)
  call check(status==1,'h=0 rejects kink')
  z=1
  call gauge_log_weight(z,[0._dp,0._dp],0.25_dp,logw,status)
  call check(status==0 .and. abs(logw+6._dp*log(2._dp))<1.e-14_dp,'h=0 boundary normalization')
  call check(metropolis_accept(0._dp,1._dp,0.9_dp),'uphill acceptance')
  call check(.not.metropolis_accept(0._dp,-1._dp,0.9_dp),'downhill rejection')
  call check(metropolis_accept(0._dp,-1._dp,0.1_dp),'downhill acceptance')
  call evaluate_history(z,bonds,0._dp,[0.55_dp,0.55_dp],0.25_dp,P,logw,green,status)
  call check(status==0,'zero coupling evaluator')
  expected=6._dp*(0.1375_dp-log(2._dp)+log(cosh(0.1375_dp)))
  call check(abs(logw-expected)<1.e-13_dp,'determinant square normalization')
  call measure_midpoint(z,bonds,0._dp,[0.55_dp,0.55_dp],0.25_dp,green,energy,density)
  call check(abs(density-2._dp/3._dp)<1.e-13_dp,'density')
  call check(abs(energy(2))<1.e-14_dp,'zero kinetic energy')
  call check(abs(energy(3)+3.3_dp*tanh(0.1375_dp))<1.e-13_dp,'equal-link midpoint transverse insertion')
  call check(abs(energy(1)-sum(energy(2:3)))<1.e-14_dp,'energy sum')
  ! At very large h the absolute log normalization can dwarf log(det^2).
  ! The log ratio used in Metropolis must still resolve the fermion term.
  call evaluate_history(z,bonds,0.8_dp,[1.e20_dp,1.e20_dp],0.25_dp,P,logw,green,status,relative)
  call check(status==0,'large transverse-field weight')
  expected=2._dp*log((exp(-0.8_dp)+2._dp*exp(0.4_dp))/3._dp)
  call check(abs(relative-expected)<1.e-12_dp,'relative log weight retains fermion factor')

  ! Separate transverse fields, 0.4 for > (odd fields) and 0.8 for <.
  z=1
  call gauge_log_weight(z,[0.4_dp,0.8_dp],0.25_dp,logw,status)
  expected=3._dp*(0.3_dp-2._dp*log(2._dp)+log(cosh(0.1_dp))+log(cosh(0.2_dp)))
  call check(status==0 .and. abs(logw-expected)<1.e-14_dp,'open weight for two fields')
  do a=1,6
    z(a,1)=-1
    call gauge_log_weight(z,[0.4_dp,0.8_dp],0.25_dp,logw,status,relative)
    call check(abs(relative-log(tanh(merge(0.1_dp,0.2_dp,mod(a,2)==1))))<1.e-14_dp,'kink of > and <')
    call check(abs(logw-expected-relative)<1.e-14_dp,'relative weight for two fields')
    call gauge_log_weight(z,[0._dp,0.8_dp],0.25_dp,logw,status)
    call check(status==mod(a,2),'only > is frozen')
    call gauge_log_weight(z,[0.4_dp,0._dp],0.25_dp,logw,status)
    call check(status==1-mod(a,2),'only < is frozen')
    z(a,1)=1
  end do
  z(1,1)=-1
  call evaluate_history(z,bonds,0.8_dp,[0.4_dp,0.8_dp],0.25_dp,P,logw,green,status)
  call check(status==0,'two fields evaluator')
  call measure_midpoint(z,bonds,0.8_dp,[0.4_dp,0.8_dp],0.25_dp,green,energy,density,x_mean,kinetic)
  expected=-0.4_dp*(2*tanh(0.1_dp)+1/tanh(0.1_dp))-2.4_dp*tanh(0.2_dp)
  call check(abs(energy(3)-expected)<1.e-13_dp,'transverse energy for two fields')
  call check(abs(x_mean(1)-(2*tanh(0.1_dp)+1/tanh(0.1_dp))/3)<1.e-13_dp,'mean X of >')
  call check(abs(x_mean(2)-tanh(0.2_dp))<1.e-13_dp,'mean X of <')
  parts=0._dp
  do a=1,3
    ! The kink removes the first > hop. All other signs are +1.
    if (a>1) parts(1)=parts(1)-1.6_dp*green(bonds(2,a),bonds(1,a))/cosh(0.1_dp)
    parts(2)=parts(2)-1.6_dp*green(bonds(1,a),bonds(2,a))/cosh(0.2_dp)
  end do
  call check(all(abs(kinetic-parts)<1.e-13_dp),'kinetic energies of > and <')
  call check(abs(energy(2)-sum(parts))<1.e-13_dp,'kinetic energy for two fields')

contains
  subroutine check(ok,message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (.not.ok) then
      write(*,*) 'FAIL: ',message
      error stop 1
    end if
  end subroutine check
end program model_sampling_test
