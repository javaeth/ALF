! SPDX-License-Identifier: GPL-3.0-or-later
! Determinant of the same ordered two-site operators as ALF's Ising update.
module Z2_bond_mod
  use Dense_projector_mod, only: projector_threads, thin_qr,overlap_logdet,dense_nonfinite,dense_bad_input
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: bond_logdet, accept_line
contains
  ! The proposal is an involution. Both +X boundaries and all time-link
  ! products are invariant. Both colors give the same log |det|.
  pure logical function accept_line(current,proposed,u)
    real(dp), intent(in) :: current,proposed,u
    accept_line=log(u)<min(0._dp,2._dp*(proposed-current))
  end function

  subroutine bond_logdet(bonds,z,step,P,value,status,qr_interval,gauss_site)
    integer, intent(in) :: bonds(:,:),z(:,:)
    real(dp), intent(in) :: step,P(:,:)
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    integer, optional, intent(in) :: qr_interval,gauss_site
    real(dp), allocatable :: orbitals(:,:),q(:,:,:),tmp(:)
    real(dp) :: c,s,w,scale(2)
    integer :: m,n,np,side,k,t,b,i,j,first,last,stride,err(2),block_size
    block_size=1
    if (present(qr_interval)) block_size=qr_interval
    status=dense_bad_input
    if (block_size<1.or.size(z,2)<2.or.mod(size(z,2),2)/=0) return
    n=size(P,1); np=size(P,2); m=size(z,2)/2
    if (present(gauss_site)) then
      if (gauss_site<1.or.gauss_site>n) return
    endif
    ! On its endpoints the exchange matrix J obeys J**2=I, so
    ! exp(-step*z*J) = cosh(step)*I - z*sinh(step)*J exactly.
    c=cosh(step); s=-sinh(step)
    allocate(orbitals(np,n),tmp(np),q(n,np,2))
    scale=0._dp
    !$omp parallel do num_threads(projector_threads(2)) private(orbitals,tmp,first,last,stride,k,t,b,i,j,w)
    do side=1,2
      orbitals=transpose(P)
      ! B_t = V_last ... V_first. The bra reverses both loops, although
      ! each individual real symmetric bond factor is its own transpose.
      first=merge(1,size(z,1),side==1)
      last=merge(size(z,1),1,side==1)
      stride=merge(1,-1,side==1)
      do k=1,m
        t=merge(k,2*m+1-k,side==1)
        do b=first,last,stride
          i=bonds(1,b); j=bonds(2,b)
          w=s*z(b,t)
          ! Relabel the ket star for the X insertion at the midpoint.
          if (present(gauss_site)) then
            if (side==1.and.(i==gauss_site.or.j==gauss_site)) w=-w
          endif
          tmp=orbitals(:,i)
          orbitals(:,i)=c*tmp+w*orbitals(:,j)
          orbitals(:,j)=w*tmp+c*orbitals(:,j)
        enddo
        ! Flush any shorter final block before forming the overlap.
        if (k<m.and.mod(k,block_size)/=0) cycle
        ! No columns are discarded. Keep every triangular determinant.
        q(:,:,side)=transpose(orbitals)
        call thin_qr(q(:,:,side),scale(side),err(side))
        if (err(side)/=0) exit
        if (k<m) orbitals=transpose(q(:,:,side))
      enddo
    enddo
    !$omp end parallel do
    status=maxval(err)
    if (status/=0) return
    ! On-site fermion parity negates one row of the outgoing ket.
    if (present(gauss_site)) q(gauss_site,:,1)=-q(gauss_site,:,1)
    call overlap_logdet(q(:,:,2),q(:,:,1),value,status)
    if (status/=0) return
    value=value+sum(scale)
    if (.not.ieee_is_finite(value)) status=dense_nonfinite
  end subroutine
end module Z2_bond_mod
