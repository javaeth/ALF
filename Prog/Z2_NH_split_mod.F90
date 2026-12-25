! Bond splittings of the two-field Z2 slice exp(-dt K). GPL-3.0-or-later.
!
! symmetric_bonds:   B = F_1 F_2 ... F_nb F_nb ... F_2 F_1,  theta = dt*g/2
! asymmetric_bonds:  B = F_1 F_2 ... F_nb,                   theta = dt*g
!
! F_b = exp(-theta K_b) with K_b in units of g. K_b couples two sites, and its
! square is z(2b-1)*z(2b) times the identity. Hence F_b is hyperbolic for equal
! signs and a rotation for opposite signs.
!
! The symmetric product differs from exp(-dt K) at O(dt**3) per slice, i.e.
! O(dt**2) at fixed projection time, the order of the transverse-field
! splitting. The asymmetric product differs at O(dt**2) per slice, which leaves
! O(dt) in quantities that change sign when the two fields are exchanged.
!
! The value of the splitting counts how often a bond enters the slice. A flip
! in bond b changes B by a matrix U diag(D,..) V^T of rank at most r, twice this
! number, without any truncation. With W = R (L^T B R)^-1 L^T the determinant
! ratio is det(1 + diag(D,..) V^T W U), of size r.
module Z2_NH_split_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Dense_projector_mod, only: dense_success, dense_zero_weight, dense_nonfinite, dense_lapack_error
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  integer, parameter, public :: full_exponential=0, asymmetric_bonds=1, symmetric_bonds=2
  public :: split_move, split_factors, split_slice, split_environment, split_propose, split_commit

  ! Bond factors of the current slice and scratch space of the last proposal.
  type split_move
    real(dp), allocatable :: factor(:,:)          ! (diagonal, ij, ji) for each bond
    real(dp), allocatable :: ut(:,:),vt(:,:),wu(:,:),y(:,:)
    real(dp), allocatable :: lu(:,:)
    real(dp) :: new(3),jump(2,2)
    integer, allocatable :: pivot(:)
    integer :: bond
  end type
contains
  pure function bond_factor(z,theta) result(f)
    integer, intent(in) :: z(2)
    real(dp), intent(in) :: theta
    real(dp) :: f(3)
    if (z(1)==z(2)) then
      f=[cosh(theta),-z(1)*sinh(theta),-z(2)*sinh(theta)]
    else
      f=[cos(theta),-z(1)*sin(theta),-z(2)*sin(theta)]
    endif
  end function

  pure subroutine split_factors(z,theta,factor)
    integer, intent(in) :: z(:)
    real(dp), intent(in) :: theta
    real(dp), intent(out) :: factor(:,:)
    integer :: b
    do b=1,size(factor,2)
      factor(:,b)=bond_factor(z(2*b-1:2*b),theta)
    enddo
  end subroutine

  ! x -> x F_b, acting on columns i and j. Use swapped=.true. for x F_b^T.
  pure subroutine times_factor(x,i,j,f,swapped)
    real(dp), intent(inout) :: x(:,:)
    integer, intent(in) :: i,j
    real(dp), intent(in) :: f(3)
    logical, intent(in) :: swapped
    real(dp) :: old,ij,ji
    integer :: k
    ij=merge(f(3),f(2),swapped)
    ji=merge(f(2),f(3),swapped)
    do k=1,size(x,1)
      old=x(k,i)
      x(k,i)=f(1)*old+ji*x(k,j)
      x(k,j)=ij*old+f(1)*x(k,j)
    enddo
  end subroutine

  pure subroutine split_slice(bonds,factor,B,splitting)
    integer, intent(in) :: bonds(:,:),splitting
    real(dp), intent(in) :: factor(:,:)
    real(dp), intent(out) :: B(:,:)
    integer :: k
    B=0._dp
    do k=1,size(B,1)
      B(k,k)=1._dp
    enddo
    do k=1,size(bonds,2)
      call times_factor(B,bonds(1,k),bonds(2,k),factor(:,k),.false.)
    enddo
    if (splitting==asymmetric_bonds) return
    do k=size(bonds,2),1,-1
      call times_factor(B,bonds(1,k),bonds(2,k),factor(:,k),.false.)
    enddo
  end subroutine

  ! W = R (L^T B R)^-1 L^T and log|det(L^T B R)| from scratch.
  subroutine split_environment(left,B,right,W,logdet,status)
    real(dp), intent(in) :: left(:,:),B(:,:),right(:,:)
    real(dp), intent(out) :: W(:,:),logdet
    integer, intent(out) :: status
    real(dp), allocatable :: propagated(:,:),overlap(:,:),solved(:,:)
    integer, allocatable :: pivot(:)
    integer :: n,p,j,info
    n=size(right,1); p=size(right,2)
    W=0._dp; logdet=0._dp; status=dense_success
    if (p==0) return
    allocate(propagated(n,p),overlap(p,p),solved(p,n),pivot(p))
    call dgemm('N','N',n,p,n,1._dp,B,n,right,n,0._dp,propagated,n)
    call dgemm('T','N',p,p,n,1._dp,left,n,propagated,n,0._dp,overlap,p)
    call dgetrf(p,p,overlap,p,pivot,info)
    status=dense_lapack_error
    if (info<0) return
    status=dense_zero_weight
    if (info>0) return
    do j=1,p
      logdet=logdet+log(abs(overlap(j,j)))
    enddo
    solved=transpose(left)
    call dgetrs('N',p,n,overlap,p,pivot,solved,p,info)
    status=dense_lapack_error
    if (info/=0) return
    call dgemm('N','N',n,n,p,1._dp,right,n,solved,p,0._dp,W,n)
    status=dense_nonfinite
    if (ieee_is_finite(logdet) .and. all(ieee_is_finite(W))) status=dense_success
  end subroutine

  ! Log ratio |det(L^T B' R)/det(L^T B R)| after one flip in bond b.
  ! z holds the two proposed signs of that bond. The move is not applied.
  subroutine split_propose(move,bonds,b,z,theta,W,logratio,status,splitting)
    type(split_move), intent(inout) :: move
    integer, intent(in) :: bonds(:,:),b,z(2),splitting
    real(dp), intent(in) :: theta,W(:,:)
    real(dp), intent(out) :: logratio
    integer, intent(out) :: status
    integer :: n,nb,i,j,k,r,info
    n=size(W,1); nb=size(bonds,2); r=2*splitting
    if (.not.allocated(move%ut)) &
      allocate(move%ut(r,n),move%vt(r,n),move%wu(n,r),move%y(r,n),move%lu(r,r),move%pivot(r))
    move%bond=b
    move%new=bond_factor(z,theta)
    associate(f=>move%factor,ut=>move%ut,vt=>move%vt)
      move%jump(1,1)=move%new(1)-f(1,b)
      move%jump(2,2)=move%jump(1,1)
      move%jump(1,2)=move%new(2)-f(2,b)
      move%jump(2,1)=move%new(3)-f(3,b)
      ! E selects sites i,j. P = F_1..F_(b-1) is common to both splittings.
      i=bonds(1,b); j=bonds(2,b)
      ut=0._dp
      do k=1,r,2
        ut(k,i)=1._dp; ut(k+1,j)=1._dp
      enddo
      vt=ut
      if (splitting==asymmetric_bonds) then
        ! B = P F_b Q with Q = F_(b+1)..F_nb. Then B'-B = P (F_b'-F_b) Q.
        ! Rows of ut: (P E)^T. Rows of vt: E^T Q.
        do k=b+1,nb
          call times_factor(vt,bonds(1,k),bonds(2,k),f(:,k),.false.)
        enddo
        do k=b-1,1,-1
          call times_factor(ut,bonds(1,k),bonds(2,k),f(:,k),.true.)
        enddo
      else
        ! B = P F_b M F_b Q with Q = F_(b-1)..F_1. Then
        ! B'-B = P (F_b'-F_b) M F_b' Q + P F_b M (F_b'-F_b) Q.
        ! Rows of ut: (P E)^T, then (P F_b M E)^T.
        ! Rows of vt: E^T M F_b' Q, then E^T Q.
        do k=b+1,nb
          call times_factor(ut(3:4,:),bonds(1,k),bonds(2,k),f(:,k),.true.)
          call times_factor(vt(1:2,:),bonds(1,k),bonds(2,k),f(:,k),.false.)
        enddo
        do k=nb,b+1,-1
          call times_factor(ut(3:4,:),bonds(1,k),bonds(2,k),f(:,k),.true.)
          call times_factor(vt(1:2,:),bonds(1,k),bonds(2,k),f(:,k),.false.)
        enddo
        call times_factor(ut(3:4,:),i,j,f(:,b),.true.)
        call times_factor(vt(1:2,:),i,j,move%new,.false.)
        do k=b-1,1,-1
          call times_factor(ut,bonds(1,k),bonds(2,k),f(:,k),.true.)
          call times_factor(vt,bonds(1,k),bonds(2,k),f(:,k),.false.)
        enddo
      endif
      call dgemm('N','T',n,r,n,1._dp,W,n,ut,r,0._dp,move%wu,n)
      move%lu=jump_times(move%jump,matmul(vt,move%wu))
    end associate
    do k=1,r
      move%lu(k,k)=move%lu(k,k)+1._dp
    enddo
    logratio=0._dp
    status=dense_nonfinite
    if (.not.all(ieee_is_finite(move%lu))) return
    call dgetrf(r,r,move%lu,r,move%pivot,info)
    status=dense_lapack_error
    if (info<0) return
    status=dense_zero_weight
    if (info>0) return
    do k=1,r
      logratio=logratio+log(abs(move%lu(k,k)))
    enddo
    status=dense_success
  end subroutine

  ! Apply the last proposal to the bond factors and, by Woodbury, to W.
  subroutine split_commit(move,W,status)
    type(split_move), intent(inout) :: move
    real(dp), intent(inout) :: W(:,:)
    integer, intent(out) :: status
    integer :: n,r,info
    n=size(W,1); r=size(move%lu,1)
    call dgemm('N','N',r,n,n,1._dp,move%vt,r,W,n,0._dp,move%y,r)
    move%y=jump_times(move%jump,move%y)
    call dgetrs('N',r,n,move%lu,r,move%pivot,move%y,r,info)
    status=dense_lapack_error
    if (info/=0) return
    call dgemm('N','N',n,n,r,-1._dp,move%wu,n,move%y,r,1._dp,W,n)
    move%factor(:,move%bond)=move%new
    status=dense_success
  end subroutine

  pure function jump_times(jump,x) result(y)
    real(dp), intent(in) :: jump(2,2),x(:,:)
    real(dp) :: y(size(x,1),size(x,2))
    integer :: k
    do k=1,size(x,1),2
      y(k:k+1,:)=matmul(jump,x(k:k+1,:))
    enddo
  end function
end module Z2_NH_split_mod
