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
! O(dt) in quantities that change sign when the two fields are exchanged, and in
! all quantities if the transverse fields of > and < differ.
!
! The value of the splitting counts how often a bond enters the slice. A flip
! in bond b changes B by a matrix U diag(D,..) V^T of rank at most r, twice this
! number, without any truncation. With W = R (L^T B R)^-1 L^T the determinant
! ratio is det(1 + diag(D,..) V^T W U), of size r.
!
! No slice is ever stored as a matrix. Occupied orbitals are kept as rows, x of
! shape (particles, sites), so that a bond factor combines two contiguous columns.
module Z2_NH_split_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Dense_projector_mod, only: dense_success, dense_zero_weight, dense_nonfinite, dense_lapack_error, &
    projector_threads, thin_qr, overlap_green
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  integer, parameter, public :: full_exponential=0, asymmetric_bonds=1, symmetric_bonds=2
  public :: split_move, split_factors, times_slice, split_environment, split_propose, split_commit
  public :: orthonormalize, split_project, split_wrap

  ! Bond factors of the current slice and scratch space of the last proposal.
  type split_move
    real(dp), allocatable :: factor(:,:)          ! (diagonal, ij, ji) for each bond
    real(dp), allocatable :: ut(:,:),vt(:,:),wu(:,:),v(:,:),y(:,:)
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

  ! Multiply x from the right by one slice: B ('B'), its transpose ('T') or its
  ! inverse ('I'). Every bond factor has determinant one, so its inverse only
  ! changes the sign of theta.
  pure subroutine times_slice(x,bonds,factor,splitting,op)
    real(dp), intent(inout) :: x(:,:)
    integer, intent(in) :: bonds(:,:),splitting
    real(dp), intent(in) :: factor(:,:)
    character, intent(in) :: op
    integer :: k,nb,pass
    real(dp) :: s
    nb=size(bonds,2)
    s=merge(-1._dp,1._dp,op=='I')
    do pass=1,splitting
      ! B = F_1 .. F_nb (F_nb .. F_1). Transpose and inverse reverse the order,
      ! which only matters for the asymmetric product.
      if ((pass==1).eqv.(op=='B'.or.splitting==symmetric_bonds)) then
        do k=1,nb
          call times_factor(x,bonds(1,k),bonds(2,k),factor(:,k)*[1._dp,s,s],op=='T')
        enddo
      else
        do k=nb,1,-1
          call times_factor(x,bonds(1,k),bonds(2,k),factor(:,k)*[1._dp,s,s],op=='T')
        enddo
      endif
    enddo
  end subroutine

  ! Orthonormalize the rows of x and add log|det R| to logscale.
  subroutine orthonormalize(x,logscale,status)
    real(dp), intent(inout) :: x(:,:),logscale
    integer, intent(out) :: status
    real(dp), allocatable :: q(:,:)
    status=dense_success
    if (size(x,1)==0) return
    q=transpose(x)
    call thin_qr(q,logscale,status)
    x=transpose(q)
  end subroutine

  ! Midpoint Green function and log|det| of a complete history of an even
  ! number of slices, with a QR after every interval slices. With gauss_site the ket fields around this site are
  ! reversed and its row changes sign after the last ket slice.
  subroutine split_project(z,bonds,theta,splitting,interval,P,logdet,G,status,gauss_site)
    integer, intent(in) :: z(:,:),bonds(:,:),splitting,interval
    real(dp), intent(in) :: theta,P(:,:)
    real(dp), intent(out) :: logdet,G(:,:)
    integer, intent(out) :: status
    integer, optional, intent(in) :: gauss_site
    real(dp), allocatable :: x(:,:),factor(:,:),ket(:,:),bra(:,:)
    real(dp) :: scale(2)
    integer :: side,k,t,b,m,field(size(z,1)),err(2)
    m=size(z,2)/2
    scale=0._dp; err=dense_success
    !$omp parallel do num_threads(projector_threads(2)) private(x,factor,k,t,b,field)
    do side=1,2
      x=transpose(P)
      allocate(factor(3,size(bonds,2)))
      do k=1,m
        t=merge(k,2*m+1-k,side==1)
        field=z(:,t)
        if (side==1.and.present(gauss_site)) then
          do b=1,size(bonds,2)
            if (any(bonds(:,b)==gauss_site)) field(2*b-1:2*b)=-field(2*b-1:2*b)
          enddo
        endif
        call split_factors(field,theta,factor)
        call times_slice(x,bonds,factor,splitting,merge('T','B',side==1))
        if (mod(k,interval)==0.or.k==m) call orthonormalize(x,scale(side),err(side))
        if (err(side)/=dense_success) exit
      enddo
      if (side==1) then
        if (present(gauss_site)) x(:,gauss_site)=-x(:,gauss_site)
        ket=transpose(x)
      else
        bra=transpose(x)
      endif
      deallocate(factor)
    enddo
    !$omp end parallel do
    logdet=0._dp; G=0._dp
    status=maxval(err)
    if (status/=dense_success) return
    call overlap_green(bra,ket,logdet,G,status)
    logdet=logdet+sum(scale)
  end subroutine

  ! W of slice t becomes W of slice t+1, W -> B_t W B_(t+1)^-1, as ALF wraps its
  ! Green function. old and new hold the factors of B_t and B_(t+1).
  subroutine split_wrap(W,bonds,old,new,splitting)
    real(dp), intent(inout) :: W(:,:)
    integer, intent(in) :: bonds(:,:),splitting
    real(dp), intent(in) :: old(:,:),new(:,:)
    W=transpose(W)
    call times_slice(W,bonds,old,splitting,'T')
    W=transpose(W)
    call times_slice(W,bonds,new,splitting,'I')
  end subroutine

  ! W = R (L^T B R)^-1 L^T and log|det(L^T B R)| from scratch, bra=L^T, ket=R^T.
  subroutine split_environment(bra,bonds,factor,splitting,ket,W,logdet,status)
    real(dp), intent(in) :: bra(:,:),factor(:,:),ket(:,:)
    integer, intent(in) :: bonds(:,:),splitting
    real(dp), intent(out) :: W(:,:),logdet
    integer, intent(out) :: status
    real(dp), allocatable :: propagated(:,:),overlap(:,:),solved(:,:)
    integer, allocatable :: pivot(:)
    integer :: n,p,j,info
    p=size(ket,1); n=size(ket,2)
    W=0._dp; logdet=0._dp; status=dense_success
    if (p==0) return
    propagated=bra
    call times_slice(propagated,bonds,factor,splitting,'B')
    allocate(overlap(p,p),pivot(p))
    call dgemm('N','T',p,p,n,1._dp,propagated,p,ket,p,0._dp,overlap,p)
    call dgetrf(p,p,overlap,p,pivot,info)
    status=dense_lapack_error
    if (info<0) return
    status=dense_zero_weight
    if (info>0) return
    do j=1,p
      logdet=logdet+log(abs(overlap(j,j)))
    enddo
    solved=bra
    call dgetrs('N',p,n,overlap,p,pivot,solved,p,info)
    status=dense_lapack_error
    if (info/=0) return
    call dgemm('T','N',n,n,p,1._dp,ket,p,solved,p,0._dp,W,n)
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
      allocate(move%ut(r,n),move%vt(r,n),move%wu(n,r),move%v(n,r),move%y(n,r),move%lu(r,r),move%pivot(r))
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
    real(dp) :: x(size(move%lu,1),size(move%lu,1))
    integer :: n,r,info,i,k,l
    n=size(W,1); r=size(move%lu,1)
    ! W -> W - (W U) x V^T W with x = lu^-1 diag(D,..). The small solve for x
    ! comes first, so only the product (x V^T) W touches all of W.
    x=0._dp
    do k=1,r,2
      x(k:k+1,k:k+1)=move%jump
    enddo
    call dgetrs('N',r,r,move%lu,r,move%pivot,x,r,info)
    status=dense_lapack_error
    if (info/=0) return
    move%v=0._dp
    do i=1,n
      do l=1,r
        do k=1,r
          move%v(i,k)=move%v(i,k)+x(k,l)*move%vt(l,i)
        enddo
      enddo
    enddo
    call transposed_product(n,r,W,move%v,move%y)
    call dgemm('N','T',n,n,r,-1._dp,move%wu,n,move%y,n,1._dp,W,n)
    move%factor(:,move%bond)=move%new
    status=dense_success
  end subroutine

  ! y = W^T v for a few columns v, r even. dgemm is tuned for large products.
  ! MKL needs two to five times longer for this shape on AMD Zen 5. Two columns
  ! of v and four of W share one loop to keep the floating-point units busy.
  subroutine transposed_product(n,r,W,v,y)
    integer, intent(in) :: n,r
    real(dp), intent(in) :: W(n,n),v(n,r)
    real(dp), intent(out) :: y(n,r)
    real(dp) :: a1,a2,a3,a4,b1,b2,b3,b4
    integer :: i,j,k
    do j=1,n-3,4
      do k=1,r,2
        a1=0._dp; a2=0._dp; a3=0._dp; a4=0._dp
        b1=0._dp; b2=0._dp; b3=0._dp; b4=0._dp
        !$omp simd reduction(+:a1,a2,a3,a4,b1,b2,b3,b4)
        do i=1,n
          a1=a1+W(i,j)*v(i,k);     b1=b1+W(i,j)*v(i,k+1)
          a2=a2+W(i,j+1)*v(i,k);   b2=b2+W(i,j+1)*v(i,k+1)
          a3=a3+W(i,j+2)*v(i,k);   b3=b3+W(i,j+2)*v(i,k+1)
          a4=a4+W(i,j+3)*v(i,k);   b4=b4+W(i,j+3)*v(i,k+1)
        enddo
        y(j,k)=a1; y(j+1,k)=a2; y(j+2,k)=a3; y(j+3,k)=a4
        y(j,k+1)=b1; y(j+1,k+1)=b2; y(j+2,k+1)=b3; y(j+3,k+1)=b4
      enddo
    enddo
    do j=n-mod(n,4)+1,n
      do k=1,r
        y(j,k)=dot_product(W(:,j),v(:,k))
      enddo
    enddo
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
