! Deterministic exhaustive check of the absolute two-slice projector measure.
! Run on Melmac after building the numerical and model/sampling modules.
program test_cycles
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Z2_NH_model_mod, only: make_trial, measure_midpoint
  use Z2_NH_sampling_mod, only: evaluate_history
  use Z2_NH_split_mod, only: full_exponential,asymmetric_bonds,symmetric_bonds
  implicit none
  integer, parameter :: dp=kind(0.d0)
  call enumerate_cycle(3,5.27919115126646d0,-0.109265081123687d0,-3.28876198171398d0,full_exponential,[0.55d0,0.55d0])
  call enumerate_cycle(4,9.14844558063012d0,-0.107045231145274d0,-4.38893694838047d0,full_exponential,[0.55d0,0.55d0])
  ! Bond splittings, see split_reference.py. The references apply the ordered bond
  ! factors to the many-body state on the full gauge-field space, no determinants.
  call enumerate_cycle(3,5.27944038467258d0,-0.109575645835007d0,-3.28868338785214d0,symmetric_bonds,[0.55d0,0.55d0])
  call enumerate_cycle(4,9.14849433110707d0,-0.107093196205894d0,-4.38892797096838d0,symmetric_bonds,[0.55d0,0.55d0])
  call enumerate_cycle(3,5.28243117073789d0,-0.112014009062838d0,-3.28793399086341d0,asymmetric_bonds,[0.55d0,0.55d0])
  call enumerate_cycle(4,9.1488946775988d0,-0.107375311925868d0,-4.38886441748852d0,asymmetric_bonds,[0.55d0,0.55d0])
  ! Different transverse fields for > and <. Exchanging them leaves the first two
  ! forms unchanged. Only the asymmetric product tells > from < in these sums.
  call enumerate_cycle(3,7.12299665419347d0,-0.105190619921669d0,-3.8879179894103d0,full_exponential,[0.4d0,0.9d0])
  call enumerate_cycle(3,7.12331602605455d0,-0.105483767555204d0,-3.88783961833782d0,symmetric_bonds,[0.4d0,0.9d0])
  call enumerate_cycle(3,7.12793491085379d0,-0.108475547734002d0,-3.88724718222094d0,asymmetric_bonds,[0.4d0,0.9d0])
  call enumerate_cycle(3,7.12645259249961d0,-0.107144624732676d0,-3.88693894378047d0,asymmetric_bonds,[0.9d0,0.4d0])
  call enumerate_cycle(4,13.6419611606458d0,-0.103093017851166d0,-5.18808966538401d0,symmetric_bonds,[0.4d0,0.9d0])
  print *, 'Z2_NH exhaustive cycle anchors passed'
contains
  subroutine enumerate_cycle(n,reference_den,reference_kin,reference_trans,splitting,h)
    integer, intent(in) :: n,splitting
    real(dp), intent(in) :: reference_den,reference_kin,reference_trans,h(2)
    integer :: bonds(2,n),z(2*n,2),history,t,a,bit,status,accepted,zeros
    real(dp) :: trial(n,1),green(n,n),energies(3),density,logweight,weight
    real(dp) :: sums(5),correction(5),values(5),averages(4)
    real(dp), parameter :: coupling=0.8d0,dt=0.25d0,tolerance=1.d-10
    do a=1,n
      bonds(1,a)=a
      bonds(2,a)=mod(a,n)+1
    end do
    call make_trial(trial)
    sums=0.d0; correction=0.d0
    accepted=0; zeros=0
    ! Each bit is one independent directed field on one of two slices.
    do history=0,2**(4*n)-1
      do t=1,2
        do a=1,2*n
          bit=(t-1)*2*n+a-1
          z(a,t)=-1
          if (btest(history,bit)) z(a,t)=1
        end do
      end do
      call evaluate_history(z,bonds,coupling,h,dt,trial,logweight,green,status,splitting=splitting)
      if (status==1) then
        zeros=zeros+1
        cycle
      end if
      if (status/=0) then
        print *, 'FAIL cycle, history, evaluator status:',n,history,status
        stop 1
      end if
      if (.not.ieee_is_finite(logweight) .or. .not.all(ieee_is_finite(green))) then
        print *, 'FAIL nonfinite evaluator output:',n,history
        stop 1
      end if
      call measure_midpoint(z,bonds,coupling,h,dt,green,energies,density)
      if (.not.all(ieee_is_finite(energies)) .or. .not.ieee_is_finite(density)) then
        print *, 'FAIL nonfinite midpoint output:',n,history
        stop 1
      end if
      if (abs(energies(1)-energies(2)-energies(3))>tolerance) then
        print *, 'FAIL midpoint energy decomposition:',n,history
        stop 1
      end if
      if (abs(density-2.d0/real(n,dp))>tolerance) then
        print *, 'FAIL fixed history particle density:',n,history,density
        stop 1
      end if
      ! These short histories have moderate absolute weights. Preserve the
      ! boundary constants returned by evaluate_history: no normalization here.
      weight=exp(logweight)
      values=weight*[1.d0,energies,density]
      call compensated_add(sums,correction,values)
      accepted=accepted+1
    end do
    if (accepted+zeros/=2**(4*n) .or. accepted==0) stop 1
    averages=sums(2:5)/sums(1)
    print '(a,i0,a,i0,a,i0)', 'cycle N=',n,': histories=',accepted+zeros,', zeros=',zeros
    print '(a,es24.16)', '  absolute denominator = ',sums(1)
    print '(a,es24.16)', '  kinetic energy       = ',averages(2)
    print '(a,es24.16)', '  transverse energy    = ',averages(3)
    call assert_near(sums(1),reference_den,tolerance,'absolute denominator')
    call assert_near(averages(2),reference_kin,tolerance,'kinetic energy')
    call assert_near(averages(3),reference_trans,tolerance,'transverse energy')
    call assert_near(averages(1),reference_kin+reference_trans,tolerance,'total energy')
    call assert_near(averages(4),2.d0/real(n,dp),tolerance,'density')
  end subroutine enumerate_cycle

  subroutine compensated_add(total,correction,value)
    real(dp), intent(inout) :: total(:),correction(:)
    real(dp), intent(in) :: value(:)
    real(dp) :: adjusted(size(total)),updated(size(total))
    adjusted=value-correction
    updated=total+adjusted
    correction=(updated-total)-adjusted
    total=updated
  end subroutine compensated_add

  subroutine assert_near(actual,want,tolerance,label)
    real(dp), intent(in) :: actual,want,tolerance
    character(*), intent(in) :: label
    if (.not.ieee_is_finite(actual) .or. abs(actual-want)>tolerance) then
      print *, 'FAIL ',label,': actual, reference = ',actual,want
      stop 1
    end if
  end subroutine assert_near
end program test_cycles
