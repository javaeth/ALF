! Dense two-field Z2 model helpers. New reference implementation, GPL-3.0-or-later.
module Z2_NH_model_mod
  use Lattices_v3, only: Lattice
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter :: dp = kind(0.d0)
  public :: line_qr_interval
  public :: make_bonds, make_trial, assemble_kinetic, incident_fields, measure_midpoint
contains
  ! Choose a single interval before sampling. The condition-number bound
  ! uses only the geometry and |g dt|, never the history or acceptance draw.
  integer function line_qr_interval(bonds,n,step,directed,requested,half) result(interval)
    integer, intent(in) :: bonds(:,:),n,requested,half
    real(dp), intent(in) :: step
    logical, intent(in) :: directed
    real(dp), parameter :: limit=log(1.e5_dp)
    real(dp) :: growth,c,s,x,y,rows(n)
    integer :: b,i,j,side,stride,degree(n)
    interval=1
    if (requested<=1.or.half<=1.or.abs(step)>=limit) return
    if (directed) then
      ! Both row and column sums of |dt K| are at most degree*|step|.
      ! Bound the norms of the exponential and its inverse separately.
      degree=0
      do b=1,size(bonds,2)
        i=bonds(1,b); j=bonds(2,b)
        degree(i)=degree(i)+1
        degree(j)=degree(j)+1
      enddo
      growth=2._dp*abs(step)*real(maxval(degree),dp)
    else
      ! A product M of absolute two-site factors dominates |B| entrywise.
      ! Its transpose dominates |inv(B)|. Thus cond_2(B) <= ||M||_1 ||M||_inf.
      c=cosh(step); s=abs(sinh(step))
      growth=0._dp
      do side=1,2
        stride=merge(1,-1,side==1)
        rows=1._dp
        do b=merge(1,size(bonds,2),side==1),merge(size(bonds,2),1,side==1),stride
          i=bonds(1,b); j=bonds(2,b)
          x=rows(i); y=rows(j)
          rows(i)=c*x+s*y
          rows(j)=s*x+c*y
          if (max(rows(i),rows(j))>1.e5_dp) return
        enddo
        growth=growth+log(maxval(rows))
      enddo
    endif
    interval=min(requested,half)
    if (growth*real(interval,dp)>limit) interval=max(1,int(limit/growth))
  end function

  ! One orbital: ALF's matrix and cell indices coincide. Preserve parallel links.
  subroutine make_bonds(Latt, ndir, bonds, status, site_map)
    type(Lattice), intent(in) :: Latt
    integer, intent(in) :: ndir
    integer, allocatable, intent(out) :: bonds(:,:)
    integer, intent(out) :: status
    integer, optional, intent(in) :: site_map(:)
    integer, parameter :: dx(3)=[1,0,-1], dy(3)=[0,1,1]
    integer :: i,j,d,b,n
    integer, allocatable :: mapping(:)
    status=2
    if (ndir/=2 .and. ndir/=3) return
    n=Latt%N
    if (n<1) return
    if (.not.associated(Latt%nnlist)) return
    if (size(Latt%nnlist,1)/=n) return
    if (lbound(Latt%nnlist,2)>minval(dx(1:ndir)) .or. ubound(Latt%nnlist,2)<1) return
    if (lbound(Latt%nnlist,3)>0 .or. ubound(Latt%nnlist,3)<1) return
    allocate(mapping(n))
    mapping=[(i,i=1,n)]
    if (present(site_map)) then
      if (size(site_map)/=n) return
      if (any(site_map<1) .or. any(site_map>n)) return
      do i=1,n
        if (count(site_map==i)/=1) return
      end do
      mapping=site_map
    end if
    allocate(bonds(2,n*ndir))
    do i=1,n
      do d=1,ndir
        j=Latt%nnlist(i,dx(d),dy(d))
        if (j<1 .or. j>n .or. j==i) then
          deallocate(bonds)
          return
        end if
        b=(i-1)*ndir+d
        bonds(:,b)=[mapping(i),mapping(j)]
      end do
    end do
    status=0
  end subroutine make_bonds

  subroutine make_trial(P)
    real(dp), intent(out) :: P(:,:)
    integer :: j
    if (size(P,2)>size(P,1)) error stop 'Z2_NH make_trial: p exceeds N'
    P=0._dp
    do j=1,size(P,2)
      P(j,j)=1._dp
    end do
  end subroutine make_trial

  ! Explicit endpoints also support isolated cycles and other tiny test graphs.
  subroutine assemble_kinetic(bonds,z,coupling,K,status)
    integer, intent(in) :: bonds(:,:),z(:)
    real(dp), intent(in) :: coupling
    real(dp), intent(out) :: K(:,:)
    integer, intent(out) :: status
    integer :: b,i,j,n
    status=2
    K=0._dp
    n=size(K,1)
    if (size(K,2)/=n .or. size(bonds,1)/=2) return
    if (size(z)/=2*size(bonds,2)) return
    if (any(abs(z)/=1) .or. .not.ieee_is_finite(coupling)) return
    if (any(bonds<1) .or. any(bonds>n)) return
    do b=1,size(bonds,2)
      i=bonds(1,b); j=bonds(2,b)
      if (i==j) return
      K(i,j)=K(i,j)+coupling*real(z(2*b-1),dp)
      K(j,i)=K(j,i)+coupling*real(z(2*b),dp)
    end do
    if (.not.all(ieee_is_finite(K))) return
    status=0
  end subroutine assemble_kinetic

  ! Each field has both endpoints. Zero padding permits nonregular test graphs.
  subroutine incident_fields(bonds,n,stars,counts,status)
    integer, intent(in) :: bonds(:,:),n
    integer, allocatable, intent(out) :: stars(:,:),counts(:)
    integer, intent(out) :: status
    integer :: b,e,i,a
    status=2
    if (n<1 .or. size(bonds,1)/=2) return
    if (any(bonds<1) .or. any(bonds>n)) return
    if (any(bonds(1,:)==bonds(2,:))) return
    allocate(counts(n)); counts=0
    do b=1,size(bonds,2)
      do e=1,2
        i=bonds(e,b); counts(i)=counts(i)+2
      end do
    end do
    allocate(stars(maxval(counts),n)); stars=0; counts=0
    do b=1,size(bonds,2)
      do e=1,2
        i=bonds(e,b)
        do a=2*b-1,2*b
          counts(i)=counts(i)+1; stars(counts(i),i)=a
        end do
      end do
    end do
    status=0
  end subroutine incident_fields

  ! energies are TOTAL (not per-site) total, kinetic, transverse energies.
  subroutine measure_midpoint(z,bonds,coupling,h,dt,G,energies,density)
    integer, intent(in) :: z(:,:),bonds(:,:)
    real(dp), intent(in) :: coupling,h,dt,G(:,:)
    real(dp), intent(out) :: energies(3),density
    integer :: cut,b,i,j,a,n
    real(dp) :: x,sechx,tanhx,zi,zj,ekin,etrans,ratio
    n=size(G,1); cut=size(z,2)/2
    x=dt*h
    sechx=2._dp*exp(-x)/(1._dp+exp(-2._dp*x))
    tanhx=tanh(x)
    ekin=0._dp; etrans=0._dp
    do b=1,size(bonds,2)
      i=bonds(1,b); j=bonds(2,b)
      zi=0.5_dp*real(z(2*b-1,cut)+z(2*b-1,cut+1),dp)*sechx
      zj=0.5_dp*real(z(2*b,cut)+z(2*b,cut+1),dp)*sechx
      ! i /= j, so D_ji=-G_ji and D_ij=-G_ij.
      ekin=ekin-2._dp*coupling*(zi*G(j,i)+zj*G(i,j))
    end do
    if (h>0._dp) then
      ratio=1._dp
      if (x>sqrt(epsilon(x))) ratio=x/tanhx
      do a=1,size(z,1)
        if (z(a,cut)==z(a,cut+1)) then
          etrans=etrans-h*tanhx
        else
          etrans=etrans-ratio/dt
        end if
      end do
    end if
    density=0._dp
    do i=1,n
      density=density+1._dp-G(i,i)
    end do
    density=2._dp*density/real(n,dp)
    energies=[ekin+etrans,ekin,etrans]
  end subroutine measure_midpoint
end module Z2_NH_model_mod
