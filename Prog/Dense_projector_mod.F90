! General real dense reference path; independent of Hamiltonian and ALF globals.
module Dense_projector_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter :: dp = kind(0.d0)
  ! A zero overlap is a normal zero-weight proposal; all other errors are fatal
  ! to the caller's evaluation, and outputs must not be used on an error.
  integer, parameter, public :: dense_success=0, dense_zero_weight=1
  integer, parameter, public :: dense_bad_input=2, dense_nonfinite=3
  integer, parameter, public :: dense_no_convergence=4, dense_lapack_error=5
  integer, parameter, public :: dense_rank_loss=6, dense_unstable=7
  public :: slice_exp
contains
  subroutine identity(a)
    real(dp), intent(out) :: a(:,:)
    integer :: i
    a=0.d0
    do i=1,min(size(a,1),size(a,2))
      a(i,i)=1.d0
    end do
  end subroutine identity

  subroutine slice_exp(K,dt,B,status)
    real(dp), intent(in) :: K(:,:), dt
    real(dp), intent(out) :: B(:,:)
    integer, intent(out) :: status
    real(dp), allocatable :: a(:,:), term(:,:), total(:,:), next(:,:)
    real(dp) :: anorm, tnorm, snorm
    integer :: n, scaling, iteration, j
    logical :: converged
    status=dense_bad_input
    B=0.d0
    n=size(K,1)
    if (n<1 .or. size(K,2)/=n) return
    if (size(B,1)/=n .or. size(B,2)/=n) return
    if (.not.ieee_is_finite(dt) .or. .not.all(ieee_is_finite(K))) return
    allocate(a(n,n),term(n,n),total(n,n),next(n,n))
    a=-dt*K
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(a))) return
    ! Scale using column maxima first to avoid overflowing the norm sum.
    scaling=0
    do while (maxval(abs(a))>0.5d0/real(n,dp))
      a=0.5d0*a
      scaling=scaling+1
    end do
    ! The conservative first scaling can exceed that needed for sparse K;
    ! recover powers of two until the actual one-norm reaches the target.
    anorm=maxval(sum(abs(a),dim=1))
    do while (scaling>0 .and. anorm<=0.25d0)
      a=2.d0*a
      anorm=2.d0*anorm
      scaling=scaling-1
    end do
    call identity(term)
    total=term
    converged=.false.
    do iteration=1,64
      next=matmul(term,a)/real(iteration,dp)
      term=next
      total=total+term
      if (.not.all(ieee_is_finite(total)) .or. .not.all(ieee_is_finite(term))) return
      tnorm=maxval(sum(abs(term),dim=1))
      snorm=maxval(sum(abs(total),dim=1))
      if (tnorm<=epsilon(1.d0)*snorm) then
        converged=.true.
        exit
      end if
    end do
    status=dense_no_convergence
    if (.not.converged) return
    status=dense_nonfinite
    do j=1,scaling
      next=matmul(total,total)
      if (.not.all(ieee_is_finite(next))) return
      total=next
    end do
    B=total
    status=dense_success
  end subroutine slice_exp
end module Dense_projector_mod
