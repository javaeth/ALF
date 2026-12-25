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
  public :: projector_threads
  public :: slice_exp, project, overlap_green, thin_qr, slice_logdet, overlap_logdet
  interface
    subroutine dgeqrf(m,n,a,lda,tau,work,lwork,info)
      import dp
      integer, intent(in) :: m,n,lda,lwork
      integer, intent(out) :: info
      real(dp), intent(inout) :: a(lda,*)
      real(dp), intent(out) :: tau(*),work(*)
    end subroutine dgeqrf
    subroutine dorgqr(m,n,k,a,lda,tau,work,lwork,info)
      import dp
      integer, intent(in) :: m,n,k,lda,lwork
      integer, intent(out) :: info
      real(dp), intent(inout) :: a(lda,*)
      real(dp), intent(in) :: tau(*)
      real(dp), intent(out) :: work(*)
    end subroutine dorgqr
    subroutine dgetrf(m,n,a,lda,ipiv,info)
      import dp
      integer, intent(in) :: m,n,lda
      integer, intent(out) :: ipiv(*),info
      real(dp), intent(inout) :: a(lda,*)
    end subroutine dgetrf
    subroutine dgetrs(trans,n,nrhs,a,lda,ipiv,b,ldb,info)
      import dp
      character, intent(in) :: trans
      integer, intent(in) :: n,nrhs,lda,ldb,ipiv(*)
      integer, intent(out) :: info
      real(dp), intent(in) :: a(lda,*)
      real(dp), intent(inout) :: b(ldb,*)
    end subroutine dgetrs
  end interface
contains
  ! Respect the OpenMP budget per rank, including OMP_NUM_THREADS=1.
  integer function projector_threads(tasks)
    !$ use omp_lib, only: omp_get_max_threads
    integer, intent(in) :: tasks
    projector_threads=1
    !$ projector_threads=min(tasks,omp_get_max_threads())
  end function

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
    integer, parameter :: max_neighbors=6
    integer :: n, scaling, iteration, j, i, r, krow
    integer, allocatable :: rows(:,:), degree(:)
    logical :: converged, sparse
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
    ! Compress the scaled generator once. Parallel links have already
    ! been summed in K. Skip only exact zeros, in ascending row order.
    ! More general generators still use the dense multiplication below.
    sparse=.true.
    allocate(rows(max_neighbors,n),degree(n))
    degree=0
    columns: do j=1,n
      do i=1,n
        if (a(i,j)==0.d0) cycle
        if (degree(j)==max_neighbors) then
          sparse=.false.
          exit columns
        endif
        degree(j)=degree(j)+1
        rows(degree(j),j)=i
      enddo
    enddo columns
    call identity(term)
    total=term
    converged=.false.
    do iteration=1,64
      if (sparse) then
        ! Dense term times sparse generator. Each nonzero contributes
        ! one contiguous scaled column, O(N * nnz) per Taylor order.
        do j=1,n
          next(:,j)=0.d0
          do r=1,degree(j)
            krow=rows(r,j)
            next(:,j)=next(:,j)+a(krow,j)*term(:,krow)
          enddo
        enddo
        next=next/real(iteration,dp)
      else
        next=matmul(term,a)/real(iteration,dp)
      endif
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
  ! QR factors are discarded only after recording |det R|. No small-diagonal
  ! threshold is used: a finite small determinant is still a valid weight.
  subroutine thin_qr(q,logscale,status)
    real(dp), intent(inout) :: q(:,:),logscale
    integer, intent(out) :: status
    real(dp), allocatable :: tau(:),work(:)
    real(dp) :: query(1)
    integer :: n,p,info,lwork,j
    n=size(q,1); p=size(q,2)
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(q))) return
    allocate(tau(p))
    status=dense_lapack_error
    call dgeqrf(n,p,q,n,tau,query,-1,info)
    if (info/=0) return
    if (.not.ieee_is_finite(query(1))) return
    if (query(1)<1.d0 .or. query(1)>real(huge(lwork)-1,dp)) return
    lwork=ceiling(query(1))
    allocate(work(lwork))
    call dgeqrf(n,p,q,n,tau,work,lwork,info)
    if (info/=0) return
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(q))) return
    do j=1,p
      status=dense_rank_loss
      if (q(j,j)==0.d0) return
      logscale=logscale+log(abs(q(j,j)))
    end do
    status=dense_nonfinite
    if (.not.ieee_is_finite(logscale)) return
    status=dense_lapack_error
    call dorgqr(n,p,p,q,n,tau,query,-1,info)
    if (info/=0) return
    if (.not.ieee_is_finite(query(1))) return
    if (query(1)<1.d0 .or. query(1)>real(huge(lwork)-1,dp)) return
    lwork=ceiling(query(1))
    deallocate(work)
    allocate(work(lwork))
    call dorgqr(n,p,p,q,n,tau,work,lwork,info)
    if (info/=0) return
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(q))) return
    status=dense_success
  end subroutine thin_qr

  ! The discarded triangular factors of the two environments are identical
  ! for the old and proposed slice, so only this small determinant enters ratios.
  subroutine slice_logdet(left,B,right,value,status)
    real(dp), intent(in) :: left(:,:),B(:,:),right(:,:)
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), allocatable :: propagated(:,:),overlap(:,:)
    integer, allocatable :: piv(:)
    integer :: p,j,info
    p=size(right,2)
    value=0.d0
    status=dense_success
    if (p==0) return
    allocate(propagated(size(right,1),p),overlap(p,p),piv(p))
    propagated=matmul(B,right)
    overlap=matmul(transpose(left),propagated)
    call dgetrf(p,p,overlap,p,piv,info)
    status=dense_lapack_error
    if (info<0) return
    status=dense_zero_weight
    if (info>0) return
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(overlap))) return
    do j=1,p
      value=value+log(abs(overlap(j,j)))
    enddo
    if (ieee_is_finite(value)) status=dense_success
  end subroutine slice_logdet

  ! Determinant only, for proposals which do not need a Green function.
  subroutine overlap_logdet(left,right,value,status)
    real(dp), intent(in) :: left(:,:),right(:,:)
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), allocatable :: c(:,:)
    integer, allocatable :: piv(:)
    integer :: p,j,info
    p=size(right,2)
    value=0.d0
    status=dense_bad_input
    if (any(shape(left)/=shape(right))) return
    status=dense_success
    if (p==0) return
    allocate(c(p,p),piv(p))
    c=matmul(transpose(left),right)
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(c))) return
    call dgetrf(p,p,c,p,piv,info)
    status=dense_lapack_error
    if (info<0) return
    status=dense_zero_weight
    if (info>0) return
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(c))) return
    do j=1,p
      value=value+log(abs(c(j,j)))
    enddo
    if (.not.ieee_is_finite(value)) return
    status=dense_success
  end subroutine overlap_logdet

  subroutine project(B,P,m,logabsdet,G,status)
    real(dp), intent(in) :: B(:,:,:),P(:,:)
    integer, intent(in) :: m
    real(dp), intent(out) :: logabsdet,G(:,:)
    integer, intent(out) :: status
    real(dp), allocatable :: qr(:,:),ql(:,:),next(:,:)
    real(dp) :: logr,logl
    integer :: n,particles,nt,t,err(2)
    G=0.d0
    logabsdet=-huge(1.d0)
    status=dense_bad_input
    n=size(B,1); nt=size(B,3); particles=size(P,2)
    if (n<1 .or. size(B,2)/=n .or. size(P,1)/=n) return
    if (particles>n .or. m<1 .or. m>=nt) return
    if (size(G,1)/=n .or. size(G,2)/=n) return
    if (.not.all(ieee_is_finite(B)) .or. .not.all(ieee_is_finite(P))) return
    if (particles==0) then
      call identity(G)
      logabsdet=0.d0
      status=dense_success
      return
    end if
    allocate(qr(n,particles),ql(n,particles))
    qr=P; ql=P
    logr=0.d0; logl=0.d0
    ! Use the same team size as slice construction to avoid respawning
    ! workers at each projection. Only the two active sections need scratch.
    !$omp parallel sections num_threads(projector_threads(nt)) private(t,next)
    !$omp section
    allocate(next(n,particles))
    do t=1,m
      next=matmul(B(:,:,t),qr)
      qr=next
      call thin_qr(qr,logr,err(1))
      if (err(1)/=dense_success) exit
    end do
    deallocate(next)
    !$omp section
    allocate(next(n,particles))
    ! Stored left columns: last physical slice first, each transposed.
    do t=nt,m+1,-1
      next=matmul(transpose(B(:,:,t)),ql)
      ql=next
      call thin_qr(ql,logl,err(2))
      if (err(2)/=dense_success) exit
    end do
    deallocate(next)
    !$omp end parallel sections
    status=maxval(err)
    if (status/=0) return
    call overlap_green(ql,qr,logabsdet,G,status)
    if (status==dense_success) logabsdet=logabsdet+logr+logl
  end subroutine project

  ! log|det(ql^T qr)| and G = 1 - qr (ql^T qr)^-1 ql^T for orthonormal columns.
  subroutine overlap_green(ql,qr,logabsdet,G,status)
    real(dp), intent(in) :: ql(:,:),qr(:,:)
    real(dp), intent(out) :: logabsdet,G(:,:)
    integer, intent(out) :: status
    real(dp), allocatable :: c(:,:),lu(:,:),y(:,:),residual(:,:)
    integer, allocatable :: pivot(:)
    real(dp) :: scale,resnorm
    integer :: n,particles,j,info
    n=size(qr,1); particles=size(qr,2)
    G=0.d0; logabsdet=0.d0
    if (particles==0) then
      call identity(G)
      status=dense_success
      return
    endif
    allocate(c(particles,particles),lu(particles,particles),pivot(particles),y(particles,n))
    c=matmul(transpose(ql),qr)
    lu=c
    call dgetrf(particles,particles,lu,particles,pivot,info)
    status=dense_lapack_error
    if (info<0) return
    status=dense_zero_weight
    if (info>0) return
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(lu))) return
    do j=1,particles
      logabsdet=logabsdet+log(abs(lu(j,j)))
    end do
    if (.not.ieee_is_finite(logabsdet)) return
    y=transpose(ql)
    call dgetrs('N',particles,n,lu,particles,pivot,y,particles,info)
    status=dense_lapack_error
    if (info/=0) return
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(y))) return
    ! Check a normwise backward residual. Ill-conditioned but accurately
    ! solved overlaps remain valid; no arbitrary determinant cutoff is used.
    residual=matmul(c,y)-transpose(ql)
    scale=max(1.d0,real(particles,dp)*maxval(abs(c))*maxval(abs(y)),maxval(abs(ql)))
    resnorm=maxval(abs(residual))
    if (.not.ieee_is_finite(scale) .or. .not.ieee_is_finite(resnorm)) return
    status=dense_unstable
    if (resnorm>256.d0*epsilon(1.d0)*real(n,dp)*scale) return
    call identity(G)
    G=G-matmul(qr,y)
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(G))) return
    status=dense_success
  end subroutine overlap_green
end module Dense_projector_mod
