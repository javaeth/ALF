! SPDX-License-Identifier: GPL-3.0-or-later
! Real-space equal-time measurements shared by both Z2 projectors, and the
! time-displaced nearest-neighbor propagators and local spin correlation of Z2_NH.
module Z2_observables_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Observables, only: Obser_Vec, Obser_Vec_make
  use Lattices_v3, only: Lattice
  implicit none
  private
  integer, parameter :: dp=kind(0.d0)
  public :: setup_z2_obs, record_z2_obs, z2_correlations, z2_flux, z2_bond_products
  public :: record_displaced_obs, z2_displaced
  character(64), parameter, public :: nh_equal(11)=[character(64)::'Ener','Kin','X','Density', &
       'Spin','Pair','W','Gauss','DensityDensity','RelativeZ','WW']
  character(64), parameter, public :: nh_tau(4)=[character(64)::'GreenGtTau','GreenLtTau','PairTau','SpinLocTau']
contains
  subroutine setup_z2_obs(obs,lat,l1,l2,ndir,bonds,directed,dr,steps)
    type(Obser_Vec), allocatable, intent(out) :: obs(:)
    type(Lattice), intent(in) :: lat
    integer, intent(in) :: l1,l2,ndir,bonds(:,:)
    logical, intent(in) :: directed
    integer, allocatable, intent(out) :: dr(:,:)
    integer, optional, intent(in) :: steps   ! adds the observables nh_tau for 0..steps slices
    character(64) :: names(12)
    character(64), allocatable :: label(:)
    character(64) :: loops(4)
    character(64), parameter :: directions(3)=[character(64)::'a1','a2','a2-a1']
    character(64) :: channels(2*ndir)
    integer :: i,j,x,y,a,b,n,equal
    n=lat%N
    if (directed) then
      ! Kin, X and W separately for the fields > and <. Only triangular lattices
      ! have WW: the pi-flux state is uniform in W on the square lattice, but
      ! staggered between up and down triangles.
      equal=size(nh_equal)
      if (ndir==2) equal=equal-1
      names(:equal)=nh_equal(:equal)
    else
      equal=size(names)
      names=[character(64)::'Ener','Kin','Trans','Density', &
             'Spin','Pair','Flux','Gauss','DensityDensity','Bond','BondBond','FluxFlux']
    endif
    allocate(obs(equal+merge(size(nh_tau),0,present(steps))),dr(n,n),label(n))
    call Obser_Vec_make(obs(1),1,names(1))
    call Obser_Vec_make(obs(4),1,names(4))
    if (directed) then
      call Obser_Vec_make(obs(2),2,names(2),description=[character(64)::'Kin>','Kin<'])
      call Obser_Vec_make(obs(3),2,names(3),description=[character(64)::'X>','X<'])
    else
      call Obser_Vec_make(obs(2),1,names(2))
      call Obser_Vec_make(obs(3),1,names(3))
    endif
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
    if (directed) then
      loops=[character(64)::'square W>','square W<','','']
      if (ndir==3) loops=[character(64)::'up W>','up W<','down W>','down W<']
    else
      loops=[character(64)::'square CW','square CCW','','']
      if (ndir==3) loops=[character(64)::'up CW','up CCW','down CW','down CCW']
    endif
    call Obser_Vec_make(obs(7),2*(ndir-1),names(7),description=loops(:2*(ndir-1)))
    call Obser_Vec_make(obs(8),1,names(8))
    call Obser_Vec_make(obs(9),n,names(9),description=label)
    if (directed) then
      call Obser_Vec_make(obs(10),1,names(10))
      if (ndir==3) call setup_products(obs(11),names(11),loops,n)
    else
      call Obser_Vec_make(obs(10),ndir,names(10),description=directions(:ndir))
      call setup_products(obs(11),names(11),directions(:ndir),n)
      call setup_products(obs(12),names(12),loops(:2*(ndir-1)),n)
    endif
    if (.not.present(steps)) return
    ! Blocks of steps+1 times: forward i -> j = i + direction, then backward.
    do a=1,2*ndir
      write(channels(a),'(I0,A,I0,4A,I0)') (a-1)*(steps+1)+1,'..',a*(steps+1),' ',trim(directions((a+1)/2)), &
          trim(merge(' forward ',' backward',mod(a,2)==1)),', tau/Dtau=0..',steps
    enddo
    do i=1,3
      call Obser_Vec_make(obs(equal+i),2*ndir*(steps+1),nh_tau(i),description=channels)
    enddo
    write(channels(1),'(A,I0)') 'site average, tau/Dtau=0..',steps
    call Obser_Vec_make(obs(equal+4),steps+1,nh_tau(4),description=channels(:1))
  end subroutine

  subroutine setup_products(obs,name,channels,n)
    type(Obser_Vec), intent(out) :: obs
    character(64), intent(in) :: name,channels(:)
    integer, intent(in) :: n
    character(64) :: blocks(size(channels)**2)
    integer :: a,b,k
    ! One label per displacement block keeps HDF5 attributes small.
    do a=1,size(channels)
      do b=1,size(channels)
        k=(a-1)*size(channels)+b
        write(blocks(k),'(I0,A,I0,5A)') (k-1)*n+1,'..',k*n,' ',trim(channels(a)), &
            ' / ',trim(channels(b)),', dx+L1*dy'
      enddo
    enddo
    call Obser_Vec_make(obs,n*size(blocks),name,description=blocks)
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

  ! One field per bond, which multiplies both directions of the hop.
  subroutine z2_bond_products(bonds,ndir,dr,z,G,means,bb)
    integer, intent(in) :: bonds(:,:),ndir,dr(:,:)
    real(dp), intent(in) :: z(:),G(:,:)
    real(dp), intent(out) :: means(:),bb(:)
    integer :: a,b,u,v,i,j,k,l,mu,nu,r,n
    real(dp) :: prod,zz,dil
    n=size(G,1)
    means=0; bb=0
    do a=1,size(bonds,2)
      mu=1+mod(a-1,ndir)
      do u=1,2
        i=bonds(u,a); j=bonds(3-u,a)
        means(mu)=means(mu)-2*z(a)*G(j,i)
      enddo
      do b=1,size(bonds,2)
        nu=1+mod(b-1,ndir)
        r=dr(bonds(1,b),bonds(1,a))+n*((mu-1)*ndir+nu-1)
        ! The same Pauli field cancels even across a temporal kink.
        zz=merge(1._dp,z(a)*z(b),a==b)
        prod=0
        do u=1,2
          i=bonds(u,a); j=bonds(3-u,a)
          do v=1,2
            k=bonds(v,b); l=bonds(3-v,b)
            ! Ordered spin sum for (c_i^dag c_j)(c_k^dag c_l):
            ! 4 D_ij D_kl + 2 D_il G_jk, including all contacts.
            dil=merge(1._dp,0._dp,i==l)-G(l,i)
            prod=prod+zz*(4*G(j,i)*G(l,k)+2*dil*G(j,k))
          enddo
        enddo
        bb(r)=bb(r)+prod
      enddo
    enddo
    means=means/n; bb=bb/n
  end subroutine

  ! Products of Z around the elementary loops and, if ff is present, their
  ! correlations. With two fields per bond the loops 1, 3 are products of Z^>
  ! only, the loops 2, 4 of Z^< only. With one field both entries of a pair coincide.
  subroutine z2_flux(lat,ndir,directed,z,flux,relative,bonds,dr,ff)
    type(Lattice), intent(in) :: lat
    integer, intent(in) :: ndir,bonds(:,:),dr(:,:)
    logical, intent(in) :: directed
    real(dp), intent(in) :: z(:)
    real(dp), intent(out) :: flux(:),relative
    real(dp), optional, intent(out) :: ff(:)
    integer :: edge(6-ndir,size(flux),lat%N),origin(lat%N)
    real(dp) :: local(size(flux),lat%N),prod
    logical :: marked(size(z))
    integer :: i,j,a,b,c,r,mu,nu,n,nf
    n=lat%N; nf=size(flux)
    relative=0
    if (directed) relative=dot_product(z(1::2),z(2::2))/(n*ndir)
    flux=0
    do i=1,n
      a=(i-1)*ndir
      b=(lat%nnlist(i,1,0)-1)*ndir
      c=(lat%nnlist(i,0,1)-1)*ndir
      origin(i)=bonds(1,a+1)
      ! The rhombus splits along direction 3 from i+a1 to i+a2.
      if (ndir==2) then
        call add_loop([a+1,b+2,c+1,a+2],1)
      else
        call add_loop([a+1,b+3,a+2],1)
        call add_loop([b+2,c+1,b+3],3)
      endif
      flux=flux+local(:,i)
    enddo
    flux=flux/n
    if (.not.present(ff)) return
    marked=.false.; ff=0
    do i=1,n
      do mu=1,nf
        marked(edge(:,mu,i))=.true.
        do j=1,n
          do nu=1,nf
            r=dr(origin(j),origin(i))+n*((mu-1)*nf+nu-1)
            prod=local(mu,i)*local(nu,j)
            ! Cancel common Pauli factors before taking the conditional
            ! expectation. Division by a single-link mean fails at kinks.
            if (any(marked(edge(:,nu,j)))) then
              prod=product(z(edge(:,nu,j)),mask=.not.marked(edge(:,nu,j)))
              prod=prod*product(z(edge(:,mu,i)),mask=.not.shared(edge(:,mu,i),edge(:,nu,j)))
            endif
            ff(r)=ff(r)+prod
          enddo
        enddo
        marked(edge(:,mu,i))=.false.
      enddo
    enddo
    ff=ff/n
  contains
    pure function shared(first,second) result(mask)
      integer, intent(in) :: first(:),second(:)
      logical :: mask(size(first))
      integer :: e
      do e=1,size(first)
        mask(e)=any(second==first(e))
      enddo
    end function

    subroutine add_loop(edges,offset)
      integer, intent(in) :: edges(:),offset
      if (directed) then
        edge(:,offset,i)=2*edges-1     ! Z^> of these bonds
        edge(:,offset+1,i)=2*edges     ! Z^<
      else
        edge(:,offset,i)=edges
        edge(:,offset+1,i)=edges
      endif
      local(offset,i)=product(z(edge(:,offset,i)))
      local(offset+1,i)=product(z(edge(:,offset+1,i)))
    end subroutine
  end subroutine

  ! Mean of each distinct Z between the two half transverse transfers of a link,
  ! at fixed signs before and after it. x is h*Dtau of each field on a bond.
  pure function inserted_fields(links,x) result(z)
    integer, intent(in) :: links(:,:)
    real(dp), intent(in) :: x(:)
    real(dp) :: z(size(links,1)),ex(size(x))
    integer :: i,k
    ex=exp(-x)
    do i=1,size(z)
      k=1+mod(i-1,size(x))
      z(i)=(real(links(i,1),dp)+real(links(i,2),dp))*ex(k)/(1._dp+ex(k)*ex(k))
    enddo
  end function

  ! Per spin and bond, j = i + direction. values(:,s) for s = >, < holds
  !   forward  <c_j(tau) Z^s_ij(0) c_i^dagger(0)>,
  !   backward <c_i(tau) Z^s_ij(0) c_j^dagger(0)>.
  ! values(:,3) holds <b_j(tau) b_i^dagger(0)> and <b_i(tau) b_j^dagger(0)> for
  ! the on-site pair b, the square of the undressed propagator of one spin.
  pure subroutine z2_displaced(ndir,z,hops,values)
    integer, intent(in) :: ndir
    real(dp), intent(in) :: z(:),hops(:,:,0:)
    real(dp), intent(out) :: values(:,:)
    integer :: b,u,tau,k,nt
    nt=size(hops,3)
    values=0._dp
    do tau=0,nt-1
      do b=1,size(hops,2)
        do u=1,2
          k=1+tau+nt*(2*mod(b-1,ndir)+u-1)
          values(k,1)=values(k,1)+z(2*b-1)*hops(u,b,tau)
          values(k,2)=values(k,2)+z(2*b)*hops(u,b,tau)
          values(k,3)=values(k,3)+hops(u,b,tau)**2
        enddo
      enddo
    enddo
    values=values*ndir/size(hops,2)
  end subroutine

  subroutine record_displaced_obs(obs,ndir,links,x,hops,spin,phase,weight,status)
    type(Obser_Vec), intent(inout) :: obs(4)
    integer, intent(in) :: ndir,links(:,:)   ! signs before and after time zero
    real(dp), intent(in) :: x(2),hops(:,:,0:),spin(:),weight
    complex(dp), intent(in) :: phase
    integer, intent(out) :: status
    real(dp) :: values(2*ndir*size(hops,3),3)
    integer :: i
    call z2_displaced(ndir,inserted_fields(links,x),hops,values)
    status=1
    if (.not.all(ieee_is_finite(values)).or..not.all(ieee_is_finite(spin))) return
    do i=1,4
      obs(i)%N=obs(i)%N+1
      obs(i)%Ave_sign=obs(i)%Ave_sign+real(phase,dp)*weight
      if (i<4) obs(i)%Obs_vec=obs(i)%Obs_vec+phase*values(:,i)*weight
    enddo
    obs(4)%Obs_vec=obs(4)%Obs_vec+phase*spin*weight
    status=0
  end subroutine

  ! kin and transverse hold the total hopping and transverse energy for one field
  ! per bond. For two they hold the hopping energies of > and <, and X^> and X^<.
  subroutine record_z2_obs(obs,lat,ndir,bonds,dr,links,x,G,ener,kin,transverse,density,gauss,phase,weight,status)
    type(Obser_Vec), intent(inout) :: obs(:)
    type(Lattice), intent(in) :: lat
    integer, intent(in) :: ndir,bonds(:,:),dr(:,:),links(:,:)
    real(dp), intent(in) :: x(:)   ! h*Dtau of each field on a bond
    real(dp), intent(in) :: G(:,:),ener,kin(:),transverse(:),density,gauss,weight
    complex(dp), intent(in) :: phase
    integer, intent(out) :: status
    real(dp) :: spin(lat%N),pair(lat%N),nn(lat%N),flux(2*(ndir-1)),relative
    real(dp) :: z(size(links,1)),means(ndir),bb(lat%N*ndir**2),ff(lat%N*(2*(ndir-1))**2)
    integer :: i
    logical :: directed
    directed=size(links,1)==2*size(bonds,2)
    z=inserted_fields(links,x)
    call z2_correlations(G,dr,spin,pair,nn)
    means=0; bb=0; ff=0
    if (directed .and. ndir==2) then
      ! No WW, see setup_z2_obs.
      call z2_flux(lat,ndir,directed,z,flux,relative,bonds,dr)
    else
      call z2_flux(lat,ndir,directed,z,flux,relative,bonds,dr,ff)
    endif
    if (.not.directed) call z2_bond_products(bonds,ndir,dr,z,G,means,bb)
    status=1
    if (.not.all(ieee_is_finite([ener,kin,transverse,density,gauss]))) return
    if (.not.all(ieee_is_finite(nn))) return
    if (.not.all(ieee_is_finite(spin)).or..not.all(ieee_is_finite(pair))) return
    if (.not.all(ieee_is_finite(flux)).or..not.ieee_is_finite(relative)) return
    if (.not.all(ieee_is_finite(means)).or..not.all(ieee_is_finite(bb)).or..not.all(ieee_is_finite(ff))) return
    do i=1,size(obs)
      obs(i)%N=obs(i)%N+1
      obs(i)%Ave_sign=obs(i)%Ave_sign+real(phase,dp)*weight
    enddo
    obs(1)%Obs_vec(1)=obs(1)%Obs_vec(1)+phase*ener*weight
    obs(2)%Obs_vec=obs(2)%Obs_vec+phase*kin*weight
    obs(3)%Obs_vec=obs(3)%Obs_vec+phase*transverse*weight
    obs(4)%Obs_vec(1)=obs(4)%Obs_vec(1)+phase*density*weight
    obs(5)%Obs_vec=obs(5)%Obs_vec+phase*spin*weight
    obs(6)%Obs_vec=obs(6)%Obs_vec+phase*pair*weight
    obs(7)%Obs_vec=obs(7)%Obs_vec+phase*flux*weight
    obs(8)%Obs_vec(1)=obs(8)%Obs_vec(1)+phase*gauss*weight
    obs(9)%Obs_vec=obs(9)%Obs_vec+phase*nn*weight
    if (directed) then
      obs(10)%Obs_vec(1)=obs(10)%Obs_vec(1)+phase*relative*weight
      if (ndir==3) obs(11)%Obs_vec=obs(11)%Obs_vec+phase*ff*weight
    else
      obs(10)%Obs_vec=obs(10)%Obs_vec+phase*means*weight
      obs(11)%Obs_vec=obs(11)%Obs_vec+phase*bb*weight
      obs(12)%Obs_vec=obs(12)%Obs_vec+phase*ff*weight
    endif
    status=0
  end subroutine
end module
