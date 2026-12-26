! Loops of Z^> and of Z^< are separate observables, also at temporal kinks.
program test_measure
  use Lattices_v3, only: Lattice, Unit_cell, Clear_Lattice
  use Predefined_Lattices, only: Predefined_Latt
  use Z2_observables_mod, only: z2_flux,z2_correlations,z2_bond_products
  use Z2_NH_model_mod, only: make_bonds
  use Z2_bond_mod, only: bond_logdet
  use Z2_NH_sampling_mod, only: evaluate_history
  implicit none
  integer, parameter :: dp=kind(0.d0)
  real(dp), parameter :: tol=1.d-12
  type(Lattice) :: lat
  type(Unit_cell) :: cell
  character(64) :: geom
  integer, allocatable :: list(:,:),inv(:,:),edges(:,:)
  integer :: z(54,2),n,d,i,j,dr(3,3),bonds(2,1),status
  real(dp) :: flux(4),rel,mat(3,3),pair(3),spin(3),nn(3),trial(2,1),green(2,2),w,wg
  integer :: delta(9,9),ring(2,3),nf
  real(dp) :: signs(54),ff(144),means(1),bb(3),c
  do d=2,3
    geom='Square'
    if (d==3) geom='Triangular'
    call Predefined_Latt(geom,3,3,n,list,inv,lat,cell)
    call make_bonds(lat,d,edges,status)
    if (status/=0) error stop 'geometry'
    nf=2*(d-1)
    do i=1,n
      do j=1,n
        delta(i,j)=1+modulo(lat%list(i,1)-lat%list(j,1),3)+3*modulo(lat%list(i,2)-lat%list(j,2),3)
      enddo
    enddo
    signs=1
    if (d==2) then
      ! Two negative Z^< on one square cancel. Each also reverses W^< of one
      ! other square. W^> does not see them.
      signs(2)=-1
      signs(4*lat%nnlist(1,1,0))=-1
      call z2_flux(lat,d,.true.,signs(:36),flux(:2),rel,edges,delta,ff(:36))
      if (maxval(abs(flux(:2)-[1.d0,5.d0/9]))>tol) error stop 'square W>, W<'
      if (abs(rel-7.d0/9)>tol) error stop 'relative sign'
    else
      signs(6)=-1
      call z2_flux(lat,d,.true.,signs,flux,rel,edges,delta,ff)
      if (maxval(abs(flux-[1.d0,7.d0/9,1.d0,7.d0/9]))>tol) error stop 'triangle W>, W<'
    endif
    c=1/cosh(0.4d0)
    signs=c
    signs(1)=0 ! kink of Z^> on the first bond
    call z2_flux(lat,d,.true.,signs(:18*d),flux(:nf),rel,edges,delta,ff(:9*nf**2))
    do i=0,nf-1
      if (abs(ff(1+9*(nf+1)*i)-1)>tol) error stop 'W squared'
    enddo
    if (d==2) then
      ! Neighboring W^> share one link. For one pair along a2 it is the kink,
      ! which cancels. The kink sets 2 of 9 pairs to zero along a2, 4 along a1.
      if (maxval(abs(ff([4,7])-7*c**6/9))>tol) error stop 'shared Z cancellation'
      if (maxval(abs(ff([2,3])-5*c**6/9))>tol) error stop 'unshared kink'
      if (maxval(abs(ff([5,6,8,9])-5*c**8/9))>tol) error stop 'distant loops'
      ! W^> and W^< share no field, whatever the displacement.
      if (maxval(abs(ff(10:27)-7*c**8/9))>tol) error stop 'W> W<'
      if (maxval(abs(ff(29:36)-c**[6,6,6,8,8,6,8,8]))>tol) error stop 'W< W<'
    endif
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

  ! One spin has ket |1> and bra <1|+0.4<3|. Only the hops on 1->2 and
  ! 2->3 have a nonzero field and connect them. Reversing their order
  ! kills the expectation. Average over three origins and two spins.
  ring=reshape([1,2,2,3,3,1],[2,3])
  mat=0
  mat(2,2)=1; mat(3,3)=1; mat(1,3)=-0.4d0
  call z2_bond_products(ring,1,dr,[1.d0,1.d0,0.d0],mat,means,bb)
  if (abs(bb(2))>tol.or.abs(bb(3)-0.8d0/3)>tol) error stop 'ordered bond contact'

  ! Negative control for Gauss. With no hopping the delocalized trial
  ! has site-1 occupancy 1/4 per spin, so its parity is (1-2/4)^2.
  bonds(:,1)=[1,2]
  trial(:,1)=[.5d0,sqrt(.75d0)]
  z=1
  call evaluate_history(z(:2,:),bonds,0.d0,[0.d0,0.d0],.1d0,trial,w,green,status)
  if (status/=0) error stop 'NH norm'
  call evaluate_history(z(:2,:),bonds,0.d0,[0.d0,0.d0],.1d0,trial,wg,green,status,gauss_site=1)
  if (status/=0.or.abs(exp(wg-w)-.25d0)>tol) error stop 'NH Gauss'
  call bond_logdet(bonds,z(:1,:),0.d0,trial,w,status)
  if (status/=0) error stop 'H norm'
  call bond_logdet(bonds,z(:1,:),0.d0,trial,wg,status,gauss_site=1)
  if (status/=0.or.abs(exp(2*(wg-w))-.25d0)>tol) error stop 'H Gauss'
end program
