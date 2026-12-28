! Dense two-field Z2 model helpers. New reference implementation, GPL-3.0-or-later.
module Z2_NH_model_mod
  use Lattices_v3, only: Lattice
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter :: dp = kind(0.d0)
  public :: make_bonds, make_trial, assemble_kinetic, incident_fields, measure_midpoint
  public :: checkpoint_metadata
contains
  ! ALF's text configurations lack dimensions. record describes the lattice and
  ! the number of fields. Compare it with the record left by the run that wrote
  ! the configuration, then store it. The file stays in place on a restart,
  ! because out_to_in.sh renames only confout_<rank>. Earlier versions needed it
  ! as confin_z2.meta, which is still read if there is no confout_z2.meta.
  ! As the file is read and rewritten, call this on one MPI rank only. dir is
  ! the directory of the run, empty or with a trailing slash.
  subroutine checkpoint_metadata(dir,record,restart,found,matches)
    character(*), intent(in) :: dir,record
    logical, intent(out) :: restart,found,matches
    character(16), parameter :: names(2)=[character(16) :: 'confout_z2.meta','confin_z2.meta']
    character(160) :: stored
    integer :: unit,ios,i
    logical :: h5
    found=.false.; matches=.true.
    inquire(file=trim(dir)//'confin_0',exist=restart)
    inquire(file=trim(dir)//'confin_0.h5',exist=h5)
    restart=restart.or.h5
    do i=1,2
      if (found .or. .not.restart) exit
      inquire(file=trim(dir)//trim(names(i)),exist=found)
      if (.not.found) cycle
      stored=''
      open(newunit=unit,file=trim(dir)//trim(names(i)),status='old',action='read',iostat=ios)
      if (ios==0) then
        read(unit,'(A)',iostat=ios) stored
        close(unit)
      endif
      matches=ios==0 .and. stored==record
    enddo
    if (.not.matches) return
    open(newunit=unit,file=trim(dir)//'confout_z2.meta',status='replace',action='write')
    write(unit,'(A)') trim(record)
    close(unit)
  end subroutine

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
    if (present(site_map)) then
      if (size(site_map)/=n) return
      if (any(site_map<1) .or. any(site_map>n)) return
      do i=1,n
        if (count(site_map==i)/=1) return
      end do
      mapping=site_map
    else
      mapping=[(i,i=1,n)]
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
  ! h holds the transverse fields of > and <. x_mean holds the averages of X^> and
  ! X^< over the bonds, so the transverse energy is -Nb sum(h*x_mean). A field
  ! with h=0 has no estimator in a fixed history, its x_mean is set to zero.
  subroutine measure_midpoint(z,bonds,coupling,h,dt,G,energies,density,x_mean,kinetic)
    integer, intent(in) :: z(:,:),bonds(:,:)
    real(dp), intent(in) :: coupling,h(2),dt,G(:,:)
    real(dp), intent(out) :: energies(3),density
    real(dp), optional, intent(out) :: x_mean(2)    ! means of X^>, X^< over the bonds
    real(dp), optional, intent(out) :: kinetic(2)   ! hopping energies with Z^>, Z^<
    integer :: cut,b,i,j,a,n,s
    real(dp) :: x(2),sechx(2),tanhx,zi,zj,ekin(2),etrans,ratio
    n=size(G,1); cut=size(z,2)/2
    x=dt*h
    sechx=2._dp*exp(-x)/(1._dp+exp(-2._dp*x))
    ekin=0._dp; etrans=0._dp
    if (present(x_mean)) x_mean=0._dp
    do b=1,size(bonds,2)
      i=bonds(1,b); j=bonds(2,b)
      zi=0.5_dp*real(z(2*b-1,cut)+z(2*b-1,cut+1),dp)*sechx(1)
      zj=0.5_dp*real(z(2*b,cut)+z(2*b,cut+1),dp)*sechx(2)
      ! For i /= j, <c_i^dagger c_j> = -G(j,i) and <c_j^dagger c_i> = -G(i,j).
      ekin=ekin-2._dp*coupling*[zi*G(j,i),zj*G(i,j)]
    end do
    do s=1,2
      if (h(s)<=0._dp) cycle
      tanhx=tanh(x(s))
      ratio=1._dp
      if (x(s)>sqrt(epsilon(x))) ratio=x(s)/tanhx
      do a=s,size(z,1),2
        if (z(a,cut)==z(a,cut+1)) then
          etrans=etrans-h(s)*tanhx
        else
          etrans=etrans-ratio/dt
        end if
      end do
      if (present(x_mean)) then
        a=count(z(s::2,cut)/=z(s::2,cut+1))   ! links with a kink at the cut
        x_mean(s)=(real(size(bonds,2)-a,dp)*tanhx+real(a,dp)/tanhx)/real(size(bonds,2),dp)
      end if
    end do
    density=0._dp
    do i=1,n
      density=density+1._dp-G(i,i)
    end do
    density=2._dp*density/real(n,dp)
    energies=[sum(ekin)+etrans,sum(ekin),etrans]
    if (present(kinetic)) kinetic=ekin
  end subroutine measure_midpoint
end module Z2_NH_model_mod
