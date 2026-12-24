! Compare the whole-line evaluator to direct ordered dense multiplication.
program test_bond
  use Dense_projector_mod, only: slice_exp
  use Z2_bond_mod, only: bond_logdet,accept_line
  implicit none
  integer, parameter :: dp=kind(0.d0), nt=10
  real(dp), parameter :: step=-0.09375_dp
  integer :: bonds(2,12),z(12,nt),b,i,j,t,d,nb,flip,status,checked,interval
  real(dp) :: P(4,2),columns(4,2),K(4,4),Bmat(4,4),ref,ld,oldref,oldld,prob,lo,hi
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
    do interval=1,8
      checked=0
      do flip=0,nb
        if (flip>0) z(flip,:)=-z(flip,:)
        columns=P
        do t=1,nt
          do b=1,nb
            i=bonds(1,b); j=bonds(2,b)
            K=0._dp; K(i,j)=z(b,t); K(j,i)=z(b,t)
            call slice_exp(K,step,Bmat,status)
            if (status/=0) error stop 'dense bond exponential'
            columns=matmul(Bmat,columns)
          enddo
        enddo
        ref=log(abs(columns(1,1)*columns(2,2)-columns(1,2)*columns(2,1)))
        call bond_logdet(bonds(:,:nb),z(:nb,:),step,P,ld,status,interval)
        if (status/=0.or.abs(ld-ref)>1.e-11_dp) error stop 'ordered bond determinant'
        if (flip>0) then
          ! Compare to the direct many-body weight ratio. Orient each
          ! tested pair downhill, then check both sides of its threshold.
          prob=exp(-2*abs(ref-oldref))
          if (prob<1._dp-1.e-8_dp) then
            lo=min(oldld,ld); hi=max(oldld,ld)
            if (.not.accept_line(hi,lo,prob*(1._dp-1.e-9_dp))) error stop 'line should accept'
            if (accept_line(hi,lo,prob*(1._dp+1.e-9_dp))) error stop 'line should reject'
            if (.not.accept_line(lo,hi,1._dp-epsilon(1._dp))) error stop 'reverse should accept'
            checked=checked+1
          endif
        endif
        oldref=ref; oldld=ld
      enddo
      z(:nb,:)=-z(:nb,:)  ! Restore the same starting history for every interval.
      if (checked==0) error stop 'no line thresholds exercised'
    enddo
  enddo
end program
