! Deterministic periodic geometry checks; intended for remote CTest execution.
program test_geometry
  use Lattices_v3, only: Lattice,Unit_cell,Clear_Lattice
  use Predefined_Lattices, only: Predefined_Latt
  use Z2_NH_model_mod, only: line_qr_interval,make_bonds,assemble_kinetic,incident_fields,make_trial
  implicit none
  integer, parameter :: dp=kind(0.d0)
  integer, parameter :: lengths(2,4)=reshape([2,2,2,3,3,3,3,4],[2,4])
  integer, parameter :: dx(3)=[1,0,-1],dy(3)=[0,1,1]
  real(dp), parameter :: coupling=0.8_dp,tol=1.e-13_dp
  type(Lattice) :: latt
  type(Unit_cell) :: unit
  integer, allocatable :: list(:,:),invlist(:,:),bonds(:,:),stars(:,:),counts(:),z(:)
  real(dp), allocatable :: K(:,:),Kflip(:,:),expected(:,:),trial(:,:),overlap(:,:)
  character(64) :: lattice_type
  integer :: geometry,cluster,l1,l2,n,ndir,nb,nf,ndim,status,i,j,q,d,b,a,partner,r,c,p
  integer :: expected_j,matches,x,y,oldsign

  do geometry=1,2
    ndir=geometry+1
    lattice_type='Square'
    if (geometry==2) lattice_type='Triangular'
    do cluster=1,4
      l1=lengths(1,cluster); l2=lengths(2,cluster)
      n=l1*l2; nb=ndir*n; nf=2*nb
      call Predefined_Latt(lattice_type,l1,l2,ndim,list,invlist,latt,unit)
      call check(latt%N==n .and. ndim==n,'one-orbital dimension')
      call check(unit%Norb==1 .and. unit%N_coord==ndir,'unit cell')
      call make_bonds(latt,ndir,bonds,status,invlist(:,1))
      call check(status==0,'bond construction')
      call check(line_qr_interval(bonds,n,0.d0,.true.,64,7)==7,'short half')
      call check(line_qr_interval(bonds,n,-0.1d0,.true.,100,100)==merge(14,9,ndir==2),'degree bound')
      call check(line_qr_interval(bonds,n,0.1d0,.false.,4,17)==4,'safe ordered bonds')
      call check(line_qr_interval(bonds,n,-1.d0,.false.,64,100)==1,'ordered bond growth')
      call check(line_qr_interval(bonds,n,1.d0,.true.,64,100)==1,'directed growth')
      call check(size(bonds,1)==2 .and. size(bonds,2)==nb,'bond count')
      call check(all(bonds(1,:)/=bonds(2,:)),'no self links')
      do i=1,n
        call check(list(invlist(i,1),1)==i,'cell to matrix inverse map')
        do d=1,ndir
          ! Independent neighbor lookup from primitive integer coordinates.
          x=modulo(latt%list(i,1)+dx(d),l1)
          y=modulo(latt%list(i,2)+dy(d),l2)
          expected_j=0; matches=0
          do q=1,n
            if (modulo(latt%list(q,1),l1)==x .and. modulo(latt%list(q,2),l2)==y) then
              expected_j=q; matches=matches+1
            end if
          end do
          call check(matches==1,'unique modular-coordinate neighbor')
          b=(i-1)*ndir+d
          call check(bonds(1,b)==invlist(i,1),'ordered bond origin')
          call check(bonds(2,b)==invlist(expected_j,1),'displacement and wraparound')
        end do
      end do
      call incident_fields(bonds,n,stars,counts,status)
      call check(status==0,'incident field construction')
      call check(all(counts==4*ndir),'star size')
      call check(sum(counts)==2*nf,'two field endpoints in total')
      do a=1,nf
        b=(a+1)/2
        call check(count(stars==a)==2,'two endpoints for each field')
        do i=1,n
          matches=count(stars(:,i)==a)
          if (any(bonds(:,b)==i)) then
            call check(matches==1,'field belongs to each endpoint star')
          else
            call check(matches==0,'field excluded from other stars')
          end if
        end do
      end do
      allocate(z(nf),K(n,n),Kflip(n,n),expected(n,n))
      z=1
      call assemble_kinetic(bonds,z,coupling,K,status)
      call check(status==0,'all-positive kinetic assembly')
      call check(maxval(abs(sum(K,dim=2)-2._dp*real(ndir,dp)*coupling))<tol,'all-positive row sums')
      ! Every length-two periodic link remains present, even with repeated endpoints.
      do a=1,nf
        b=(a+1)/2
        i=bonds(1,b); j=bonds(2,b)
        r=i; c=j
        if (mod(a,2)==0) then
          r=j; c=i
        end if
        partner=a+1
        if (mod(a,2)==0) partner=a-1
        oldsign=z(a); z(a)=-oldsign
        call assemble_kinetic(bonds,z,coupling,Kflip,status)
        call check(status==0,'single-field assembly')
        expected=K; expected(r,c)=expected(r,c)-2._dp*coupling*real(oldsign,dp)
        call check(maxval(abs(Kflip-expected))<tol,'single directed entry changes')
        call check(abs(Kflip(c,r)-K(c,r))<tol,'reverse entry unchanged')
        call check(z(partner)==1,'partner field unchanged')
        z(a)=oldsign
      end do
      do a=1,nf
        z(a)=1
        if (mod(a*7+a/3,5)<2) z(a)=-1
      end do
      call assemble_kinetic(bonds,z,coupling,K,status)
      call check(status==0,'nonsymmetric assembly')
      do a=1,nf,2
        oldsign=z(a); z(a)=z(a+1); z(a+1)=oldsign
      end do
      call assemble_kinetic(bonds,z,coupling,Kflip,status)
      call check(status==0,'swapped assembly')
      call check(maxval(abs(Kflip-transpose(K)))<tol,'field swap transposes K')
      ! Gauge covariance on arbitrary signs, including all parallel links.
      do i=1,n
        call assemble_kinetic(bonds,z,coupling,K,status)
        call check(status==0,'pre-star assembly')
        do q=1,counts(i)
          a=stars(q,i); z(a)=-z(a)
        end do
        call assemble_kinetic(bonds,z,coupling,Kflip,status)
        call check(status==0,'star-flipped assembly')
        expected=K; expected(i,:)=-expected(i,:); expected(:,i)=-expected(:,i)
        call check(maxval(abs(Kflip-expected))<tol,'spatial-star gauge covariance')
        do q=1,counts(i)
          a=stars(q,i); z(a)=-z(a)
        end do
      end do
      p=n/2
      allocate(trial(n,p),overlap(p,p))
      call make_trial(trial)
      overlap=matmul(transpose(trial),trial)
      do i=1,p
        overlap(i,i)=overlap(i,i)-1._dp
      end do
      call check(maxval(abs(overlap))<tol,'trial orthonormality')
      do i=1,n
        call check(modulo(nint(2._dp*sum(trial(i,:)**2)),2)==0,'paired trial local fermion parity')
      end do
      deallocate(z,K,Kflip,expected,trial,overlap,bonds,stars,counts,list,invlist)
      deallocate(unit%Orb_pos_p)
      call Clear_Lattice(latt)
    end do
  end do
contains
  subroutine check(ok,message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (.not.ok) then
      write(*,*) 'FAIL: ',trim(lattice_type),l1,l2,': ',message
      error stop 1
    end if
  end subroutine check
end program test_geometry
