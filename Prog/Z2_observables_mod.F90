! SPDX-License-Identifier: GPL-3.0-or-later
! Real-space equal-time measurements shared by both Z2 projectors.
module Z2_observables_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Observables, only: Obser_Vec, Obser_Vec_make
  use Lattices_v3, only: Lattice
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: setup_z2_obs, record_z2_obs, z2_correlations, z2_flux
contains
  subroutine setup_z2_obs(obs,lat,l1,l2,ndir,bonds,directed,dr)
    type(Obser_Vec), allocatable, intent(out) :: obs(:)
    type(Lattice), intent(in) :: lat
    integer, intent(in) :: l1,l2,ndir,bonds(:,:)
    logical, intent(in) :: directed
    integer, allocatable, intent(out) :: dr(:,:)
    character(64), parameter :: names(10)=[character(64)::'Ener','Kin','Trans','Density', &
                                         'Spin','Pair','Flux','Gauss','DensityDensity','RelativeZ']
    character(64), allocatable :: label(:)
    character(64) :: loops(4)
    integer :: i,j,x,y,a,b,n
    n=lat%N
    allocate(obs(merge(10,9,directed)),dr(n,n),label(n))
    do i=1,4
      call Obser_Vec_make(obs(i),1,names(i))
    enddo
    ! Bond origins map cell indices to the actual orbital order in GR.
    do j=1,n
      b=bonds(1,(j-1)*ndir+1)
      do i=1,n
        a=bonds(1,(i-1)*ndir+1)
        x=modulo(lat%list(i,1)-lat%list(j,1),l1)
        y=modulo(lat%list(i,2)-lat%list(j,2),l2)
        dr(a,b)=1+x+l1*y
      enddo
      write(label(j),'(A,I0,A,I0)') 'dx=',mod(j-1,l1),' dy=',(j-1)/l1
    enddo
    call Obser_Vec_make(obs(5),n,names(5),description=label)
    call Obser_Vec_make(obs(6),n,names(6),description=label)
    loops=[character(64)::'square CW','square CCW','','']
    if (ndir==3) loops=[character(64)::'up CW','up CCW','down CW','down CCW']
    call Obser_Vec_make(obs(7),2*(ndir-1),names(7),description=loops(:2*(ndir-1)))
    call Obser_Vec_make(obs(8),1,names(8))
    call Obser_Vec_make(obs(9),n,names(9),description=label)
    if (directed) call Obser_Vec_make(obs(10),1,names(10))
  end subroutine

  subroutine z2_correlations(G,dr,spin,pair,nn)
    real(dp), intent(in) :: G(:,:)
    integer, intent(in) :: dr(:,:)
    real(dp), intent(out) :: spin(:),pair(:),nn(:)
    real(dp) :: dij,exchange
    integer :: i,j,r,n
    n=size(G,1)
    spin=0; pair=0; nn=0
    do j=1,n
      do i=1,n
        r=dr(i,j)
        ! D_ij = <c_i^dagger c_j>. Keep the order for nonsymmetric G.
        dij=merge(1._dp,0._dp,i==j)-G(j,i)
        exchange=dij*G(i,j)
        spin(r)=spin(r)+0.5_dp*exchange
        ! Full <n_i n_j>, including the equal-site anticommutator.
        nn(r)=nn(r)+4._dp*(1._dp-G(i,i))*(1._dp-G(j,j))+2._dp*exchange
        pair(r)=pair(r)+dij*dij
      enddo
    enddo
    spin=spin/n; pair=pair/n; nn=nn/n
  end subroutine

  subroutine z2_flux(lat,ndir,directed,links,x,flux,relative)
    type(Lattice), intent(in) :: lat
    integer, intent(in) :: ndir,links(:,:)
    logical, intent(in) :: directed
    real(dp), intent(in) :: x
    real(dp), intent(out) :: flux(:),relative
    real(dp) :: z(size(links,1)),ex
    integer :: i,a,b,c
    ! Each elementary loop uses distinct links, even on a two-cell torus.
    ! Insert Z at the cut between the two half transverse transfers.
    ex=exp(-x)
    z=(real(links(:,1),dp)+real(links(:,2),dp))*ex/(1._dp+ex*ex)
    relative=0
    if (directed) relative=dot_product(z(1::2),z(2::2))/(lat%N*ndir)
    flux=0
    do i=1,lat%N
      a=(i-1)*ndir
      b=(lat%nnlist(i,1,0)-1)*ndir
      c=(lat%nnlist(i,0,1)-1)*ndir
      ! Positive indices traverse origin -> neighbor. The CCW rhombus
      ! splits along direction 3 from i+a1 to i+a2.
      if (ndir==2) then
        call add_loop([a+1,b+2,-(c+1),-(a+2)],1)
      else
        call add_loop([a+1,b+3,-(a+2)],1)
        call add_loop([b+2,-(c+1),-(b+3)],3)
      endif
    enddo
    flux=flux/lat%N
  contains
    subroutine add_loop(edges,offset)
      integer, intent(in) :: edges(:),offset
      real(dp) :: cw,ccw
      integer :: e,k
      cw=1; ccw=1
      do e=1,size(edges)
        k=abs(edges(e))
        if (directed) then
          ! Odd field multiplies c_origin^dagger c_neighbor (reverse hop).
          cw=cw*z(2*k-merge(1,0,edges(e)>0))
          ccw=ccw*z(2*k-merge(0,1,edges(e)>0))
        else
          cw=cw*z(k); ccw=cw
        endif
      enddo
      flux(offset)=flux(offset)+cw
      flux(offset+1)=flux(offset+1)+ccw
    end subroutine
  end subroutine

  subroutine record_z2_obs(obs,lat,ndir,dr,links,x,G,energies,gauss,phase,weight,status)
    type(Obser_Vec), intent(inout) :: obs(:)
    type(Lattice), intent(in) :: lat
    integer, intent(in) :: ndir,dr(:,:),links(:,:)
    real(dp), intent(in) :: x,G(:,:),energies(4),gauss,weight
    complex(dp), intent(in) :: phase
    integer, intent(out) :: status
    real(dp) :: spin(lat%N),pair(lat%N),nn(lat%N),flux(2*(ndir-1)),relative
    integer :: i
    call z2_correlations(G,dr,spin,pair,nn)
    call z2_flux(lat,ndir,size(obs)==10,links,x,flux,relative)
    status=1
    if (.not.all(ieee_is_finite(energies)).or..not.ieee_is_finite(gauss)) return
    if (.not.all(ieee_is_finite(nn))) return
    if (.not.all(ieee_is_finite(spin)).or..not.all(ieee_is_finite(pair))) return
    if (.not.all(ieee_is_finite(flux)).or..not.ieee_is_finite(relative)) return
    do i=1,size(obs)
      obs(i)%N=obs(i)%N+1
      obs(i)%Ave_sign=obs(i)%Ave_sign+real(phase,dp)*weight
    enddo
    do i=1,4
      obs(i)%Obs_vec(1)=obs(i)%Obs_vec(1)+phase*energies(i)*weight
    enddo
    obs(5)%Obs_vec=obs(5)%Obs_vec+phase*spin*weight
    obs(6)%Obs_vec=obs(6)%Obs_vec+phase*pair*weight
    obs(7)%Obs_vec=obs(7)%Obs_vec+phase*flux*weight
    obs(8)%Obs_vec(1)=obs(8)%Obs_vec(1)+phase*gauss*weight
    obs(9)%Obs_vec=obs(9)%Obs_vec+phase*nn*weight
    if (size(obs)==10) obs(10)%Obs_vec(1)=obs(10)%Obs_vec(1)+phase*relative*weight
    status=0
  end subroutine
end module
