! Orientation matters even when an ensemble has equal CW and CCW means.
program test_measure
  use Lattices_v3, only: Lattice, Unit_cell, Clear_Lattice
  use Predefined_Lattices, only: Predefined_Latt
  use Z2_observables_mod, only: z2_flux,z2_correlations
  use Z2_bond_mod, only: bond_logdet
  use Z2_NH_sampling_mod, only: evaluate_history
  implicit none
  integer, parameter :: dp=kind(0.d0)
  real(dp), parameter :: tol=1.d-12
  type(Lattice) :: lat
  type(Unit_cell) :: cell
  character(64) :: geom
  integer, allocatable :: list(:,:),inv(:,:)
  integer :: z(54,2),n,d,i,j,dr(3,3),bonds(2,1),status
  real(dp) :: flux(4),rel,mat(3,3),pair(3),spin(3),nn(3),trial(2,1),green(2,2),w,wg
  do d=2,3
    geom='Square'
    if (d==3) geom='Triangular'
    call Predefined_Latt(geom,3,3,n,list,inv,lat,cell)
    z=1
    if (d==2) then
      ! Two negative forward hops on one CCW path cancel. They occur
      ! on different CW paths and each reverses one square.
      z(2,:)=-1
      z(4*lat%nnlist(1,1,0),:)=-1
      call z2_flux(lat,d,.true.,z(:36,:),0.d0,flux(:2),rel)
      if (maxval(abs(flux(:2)-[5.d0/9,1.d0]))>tol) error stop 'square CW/CCW'
      if (abs(rel-7.d0/9)>tol) error stop 'relative sign'
    else
      z(6,:)=-1
      call z2_flux(lat,d,.true.,z,0.d0,flux,rel)
      if (maxval(abs(flux-[1.d0,7.d0/9,7.d0/9,1.d0]))>tol) error stop 'triangle orientation'
    endif
    z=1
    z(1,2)=-1
    call z2_flux(lat,d,.true.,z(:18*d,:),0.4d0,flux(:2*(d-1)),rel)
    if (abs(rel-(1.d0-1.d0/(9*d))/cosh(0.4d0)**2)>tol) error stop 'relative kink insertion'
    deallocate(list,inv,cell%Orb_pos_p)
    call Clear_Lattice(lat)
  enddo
  do j=1,3
    do i=1,3
      dr(i,j)=1+modulo(i-j,3)
    enddo
  enddo
  mat=0.d0
  mat(1,2)=0.3d0
  mat(2,1)=-0.6d0
  call z2_correlations(mat,dr,spin,pair,nn)
  if (maxval(abs(pair-[1.d0,.03d0,.12d0]))>tol) error stop 'pair displacement'
  if (maxval(abs(spin-[0.d0,.03d0,.03d0]))>tol) error stop 'spin contraction'
  if (maxval(abs(nn-[4.d0,4.12d0,4.12d0]))>tol) error stop 'density contraction'

  ! Negative control for Gauss. With no hopping the delocalized trial
  ! has site-1 occupancy 1/4 per spin, so its parity is (1-2/4)^2.
  bonds(:,1)=[1,2]
  trial(:,1)=[.5d0,sqrt(.75d0)]
  z=1
  call evaluate_history(z(:2,:),bonds,0.d0,0.d0,.1d0,trial,w,green,status)
  if (status/=0) error stop 'NH norm'
  call evaluate_history(z(:2,:),bonds,0.d0,0.d0,.1d0,trial,wg,green,status,gauss_site=1)
  if (status/=0.or.abs(exp(wg-w)-.25d0)>tol) error stop 'NH Gauss'
  call bond_logdet(bonds,z(:1,:),0.d0,trial,w,status)
  if (status/=0) error stop 'H norm'
  call bond_logdet(bonds,z(:1,:),0.d0,trial,wg,status,gauss_site=1)
  if (status/=0.or.abs(exp(2*(wg-w))-.25d0)>tol) error stop 'H Gauss'
end program
