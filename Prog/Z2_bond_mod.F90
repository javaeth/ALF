! SPDX-License-Identifier: GPL-3.0-or-later
! Determinant of the same ordered two-site operators as ALF's Ising update.
module Z2_bond_mod
  use Dense_projector_mod, only: thin_qr,overlap_logdet,dense_nonfinite
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: bond_logdet
contains
  subroutine bond_logdet(bonds,z,step,P,wrap,value,status)
    integer, intent(in) :: bonds(:,:),z(:,:),wrap
    real(dp), intent(in) :: step,P(:,:)
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), allocatable :: orbitals(:,:),q(:,:,:),tmp(:)
    real(dp) :: c,s,w,scale(2),rcond
    integer :: m,n,np,side,k,t,b,i,j,first,last,stride
    n=size(P,1); np=size(P,2); m=size(z,2)/2
    c=cosh(step); s=-sinh(step)
    allocate(orbitals(np,n),tmp(np),q(n,np,2))
    scale=0._dp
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
          tmp=orbitals(:,i)
          orbitals(:,i)=c*tmp+w*orbitals(:,j)
          orbitals(:,j)=w*tmp+c*orbitals(:,j)
        enddo
        if (mod(k,wrap)==0.or.k==m) then
          q(:,:,side)=transpose(orbitals)
          call thin_qr(q(:,:,side),scale(side),status)
          if (status/=0) return
          if (k<m) orbitals=transpose(q(:,:,side))
        endif
      enddo
    enddo
    call overlap_logdet(q(:,:,2),q(:,:,1),value,rcond,status)
    if (status/=0) return
    value=value+sum(scale)
    if (.not.ieee_is_finite(value)) status=dense_nonfinite
  end subroutine
end module Z2_bond_mod
