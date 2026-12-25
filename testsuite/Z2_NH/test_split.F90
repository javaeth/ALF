! Bond splittings: slice matrix, order in dt, and low-rank updates.
program test_split
  use Z2_NH_model_mod, only: assemble_kinetic
  use Z2_NH_split_mod
  use Dense_projector_mod, only: slice_exp,thin_qr,project
  implicit none
  integer, parameter :: dp=kind(0.d0),n=6,nb=9
  ! Six-site ring, two chords and one parallel link.
  integer, parameter :: bonds(2,nb)=reshape([1,2, 2,3, 3,4, 4,5, 5,6, 6,1, 1,3, 5,2, 2,1],[2,nb])
  real(dp), parameter :: coupling=-0.9_dp
  integer :: z(2*nb),swapped(2*nb),b,status,splitting
  real(dp) :: r(n,n),factor(3,nb),B1(n,n),B2(n,n),one(n,n),K(n,n),err(3),dt
  ! Each of the four sign pairs occurs at least twice.
  z=[1,1, 1,-1, -1,-1, -1,1, 1,1, -1,-1, 1,-1, -1,1, 1,1]
  call check(any(z(1::2)==z(2::2)).and.any(z(1::2)/=z(2::2)),'both bond types present')
  r=reshape([(modulo(b*b*0.569840290_dp,1._dp),b=1,n*n)],[n,n])
  do splitting=asymmetric_bonds,symmetric_bonds
    call slices
    do b=0,n,3
      call updates(b)
      call midpoint(b)
    enddo
  enddo
  print *,'bond splitting checks passed'
contains
  subroutine slices
    ! Product of independently exponentiated single-bond generators.
    dt=0.2_dp
    call split_factors(z,dt*coupling/splitting,factor)
    B1=dense_slice(factor,splitting)
    B2=0; do b=1,n; B2(b,b)=1; enddo
    do b=nb,1,-1
      call assemble_kinetic(bonds(:,b:b),z(2*b-1:2*b),coupling,K,status)
      call slice_exp(K,dt/splitting,one,status)
      call check(status==0,'single bond exponential')
      B2=matmul(one,B2)
      if (splitting==symmetric_bonds) B2=matmul(B2,one)
    enddo
    call check(maxval(abs(B1-B2))<1.e-14_dp,'ordered product of bond exponentials')
    ! Swapping the two fields of every bond transposes each factor. This maps
    ! the symmetric slice to its transpose. For the asymmetric slice it also
    ! reverses the order of the bonds.
    swapped(1::2)=z(2::2); swapped(2::2)=z(1::2)
    call split_factors(swapped,dt*coupling/splitting,factor)
    B2=dense_slice(factor,splitting)
    call check((maxval(abs(B2-transpose(B1)))<1.e-14_dp).eqv.(splitting==symmetric_bonds), &
               'only the symmetric slice is transposed by a field swap')
    ! Local error dt**3 (symmetric) or dt**2 (asymmetric) under halving of dt.
    call assemble_kinetic(bonds,z,coupling,K,status)
    do b=1,3
      dt=0.04_dp/2**b
      call split_factors(z,dt*coupling/splitting,factor)
      B1=dense_slice(factor,splitting)
      call slice_exp(K,dt,B2,status)
      err(b)=maxval(abs(B1-B2))
    enddo
    call check(all(abs(err(1:2)/err(2:3)-2._dp**(splitting+1))<0.3_dp),'order of the local error')
  end subroutine
  function dense_slice(f,scheme) result(B)
    real(dp), intent(in) :: f(:,:)
    integer, intent(in) :: scheme
    real(dp) :: B(n,n),Bt(n,n)
    integer :: k
    B=0
    do k=1,n
      B(k,k)=1
    enddo
    Bt=B
    call times_slice(B,bonds,f,scheme,'B')
    call times_slice(Bt,bonds,f,scheme,'T')
    call check(maxval(abs(Bt-transpose(B)))<1.e-15_dp,'transposed slice')
    Bt=B
    call times_slice(Bt,bonds,f,scheme,'I')
    do k=1,n
      Bt(k,k)=Bt(k,k)-1
    enddo
    call check(maxval(abs(Bt))<1.e-14_dp,'inverse slice')
  end function
  ! W and log|det(L^T B R)| from dense products and Gauss elimination.
  subroutine direct(left,B,right,W,logdet)
    real(dp), intent(in) :: left(:,:),B(:,:),right(:,:)
    real(dp), intent(out) :: W(:,:),logdet
    real(dp) :: c(size(left,2),size(left,2)),x(size(left,2),n)
    integer :: pivot(size(left,2)),k
    W=0; logdet=0
    if (size(left,2)==0) return
    c=matmul(transpose(left),matmul(B,right)); x=transpose(left)
    call dgesv(size(c,1),n,c,size(c,1),pivot,x,size(c,1),status)
    call check(status==0,'direct solution')
    do k=1,size(c,1)
      logdet=logdet+log(abs(c(k,k)))
    enddo
    W=matmul(right,x)
  end subroutine
  ! Projection of a four-slice history against the dense projector.
  subroutine midpoint(p)
    integer, intent(in) :: p
    integer :: history(2*nb,4),t,interval
    real(dp) :: trial(n,p),B(n,n,4),G(n,n),G2(n,n),value,value2
    trial=0
    do t=1,p
      trial(t,t)=1
    enddo
    do t=1,4
      history(:,t)=cshift(z,t)
      call split_factors(history(:,t),0.2_dp*coupling/splitting,factor)
      B(:,:,t)=dense_slice(factor,splitting)
    enddo
    call project(B,trial,2,value2,G2,status)
    call check(status==0,'dense midpoint')
    do interval=1,3
      call split_project(history,bonds,0.2_dp*coupling/splitting,splitting,interval,trial,value,G,status)
      call check(status==0,'bond-product midpoint')
      call check(abs(value-value2)<1.e-12_dp.and.maxval(abs(G-G2))<1.e-12_dp,'midpoint Green function')
    enddo
  end subroutine
  subroutine updates(p)
    integer, intent(in) :: p
    type(split_move) :: move
    real(dp) :: left(n,p),right(n,p),bra(p,n),ket(p,n),slice(n,n),W(n,n),W2(n,n),old,new,ratio,theta,scale
    integer :: a,edge,pair(2),trial(2*nb),pivot(n)
    theta=0.2_dp*coupling/splitting
    left=r(:,1:p); right=r(:,n-p+1:n)+0.3_dp*r(:,1:p); scale=0
    if (p>0) then
      call thin_qr(left,scale,status)
      call thin_qr(right,scale,status)
    endif
    allocate(move%factor(3,nb))
    trial=z
    call split_factors(trial,theta,move%factor)
    bra=transpose(left); ket=transpose(right)
    call split_environment(bra,bonds,move%factor,splitting,ket,W,old,status)
    call check(status==0,'environment')
    do a=1,2*nb
      edge=(a+1)/2
      trial(a)=-trial(a)
      pair=trial(2*edge-1:2*edge)
      call split_propose(move,bonds,edge,pair,theta,W,ratio,status,splitting)
      call check(status==0,'proposal')
      call split_factors(trial,theta,factor)
      slice=dense_slice(factor,splitting)
      call direct(left,slice,right,W2,new)
      call check(abs(ratio-(new-old))<1.e-11_dp,'low-rank ratio equals full determinants')
      if (mod(a,3)==0) then      ! rejected: nothing may change
        trial(a)=-trial(a)
        cycle
      endif
      call split_commit(move,W,status)
      call check(status==0,'commit')
      call check(all(move%factor==factor),'bond factors after acceptance')
      call check(maxval(abs(W-W2))<1.e-11_dp*max(1._dp,maxval(abs(W2))),'updated environment')
      old=new
    enddo
    ! Wrap to the next slice, with the last slice as B_t and z as B_(t+1).
    call split_factors(z,theta,factor)
    call split_wrap(W,bonds,move%factor,factor,splitting)
    slice=dense_slice(move%factor,splitting)
    right=matmul(slice,right)
    slice=dense_slice(factor,splitting)
    ! L_t^T = L_(t+1)^T B_(t+1), so solve for L_(t+1).
    slice=transpose(slice)
    call dgesv(n,p,slice,n,pivot,left,n,status)
    call check(status==0.or.p==0,'next bra')
    slice=dense_slice(factor,splitting)
    call direct(left,slice,right,W2,new)
    call check(maxval(abs(W-W2))<1.e-11_dp*max(1._dp,maxval(abs(W2))),'wrapped environment')
  end subroutine
  subroutine check(ok,message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (ok) return
    write(*,*) 'FAIL: ',message
    error stop 1
  end subroutine
end program
