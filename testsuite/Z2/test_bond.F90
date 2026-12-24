! Compare the Gauss denominator and insertion to direct ordered dense multiplication.
program test_bond
  use Dense_projector_mod, only: slice_exp
  use Z2_bond_mod, only: bond_logdet
  implicit none
  integer, parameter :: dp=kind(0.d0), nt=10
  real(dp), parameter :: step=-0.09375_dp
  integer :: bonds(2,12),z(12,nt),b,i,j,t,d,nb,site,status
  real(dp) :: P(4,2),columns(4,2),K(4,4),Bmat(4,4),ref,ld
  P=0._dp; P(1,1)=1._dp; P(2,2)=1._dp
  do d=2,3
    nb=4*d
    do b=1,nb
      i=(b-1)/d
      bonds(:,b)=[i+1,ieor(i,1+mod(b-1,d))+1]
      do t=1,nt
        z(b,t)=merge(1,-1,mod(t*t+3*t*b+b,17)<8)
      enddo
    enddo
    do site=0,4
      columns=P
      do t=1,nt
        do b=1,nb
          i=bonds(1,b); j=bonds(2,b)
          K=0._dp; K(i,j)=z(b,t)
          if (t<=nt/2.and.(site==i.or.site==j)) K(i,j)=-K(i,j)
          K(j,i)=K(i,j)
          call slice_exp(K,step,Bmat,status)
          if (status/=0) error stop 'dense bond exponential'
          columns=matmul(Bmat,columns)
        enddo
        if (t==nt/2.and.site>0) columns(site,:)=-columns(site,:)
      enddo
      ref=log(abs(columns(1,1)*columns(2,2)-columns(1,2)*columns(2,1)))
      if (site==0) then
        call bond_logdet(bonds(:,:nb),z(:nb,:),step,P,ld,status)
      else
        call bond_logdet(bonds(:,:nb),z(:nb,:),step,P,ld,status,gauss_site=site)
      endif
      if (status/=0.or.abs(ld-ref)>1.e-11_dp) error stop 'ordered bond determinant'
    enddo
  enddo
end program
