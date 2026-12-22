  ! Shared by the square-lattice altermagnets.
  subroutine Ham_Set()
    integer :: i, n

    call read_parameters()
    if (str_to_upper(Lattice_type) /= 'SQUARE' .or. L1 /= L2 .or. L1 < 2 .or. mod(L1,2) /= 0) then
      write(error_unit,*) 'Altermagnets require an even L x L square lattice.'
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif
    if (N_Phi == -1) N_Phi = L1*L2/2
    if (N_Phi /= L1*L2/2 .or. Ham_U < 0.d0) then
      write(error_unit,*) 'Expected N_Phi = L1*L2/2 and Ham_U >= 0.'
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif

    mixed = str_to_upper(Spin_axis) == 'X'
    if (.not.mixed .and. str_to_upper(Spin_axis) /= 'Z' .or. .not.Mz .and. (mixed .or. Ham_h /= 0.d0)) then
      write(error_unit,*) 'Spin_axis must be z or x. Spin_axis = x and Ham_h /= 0 require Mz = .true.'
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif
    N_FL = merge(1,2,mixed)
    N_SUN = 1
    Thtrot = 0
    if (Projector) Thtrot = nint(Theta/Dtau)
    Ltrot = nint(Beta/Dtau) + 2*Thtrot
    call Predefined_Latt(Lattice_type, L1, L2, Ndim, List, Invlist, Latt, Latt_unit)
    Ns = Ndim
    if (mixed) Ndim = 2*Ns
    nt_defect = Thtrot + 1

    if (.not.Mz .and. allocated(Calc_Fl)) then
      write(error_unit,*) 'Spin reconstruction requires Mz = .true.'
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif
    call set_kinetic()

    if (allocated(Calc_Fl) .and. (mixed .or. Ham_h /= 0.d0)) then
      write(error_unit,*) 'Spin reconstruction is not available with Spin_axis = x or a point defect.'
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif

    n = merge(Ns,0,Ham_U > 0.d0)
    allocate(Op_V(n+merge(1,0,Ham_h /= 0.d0),N_FL))
    do i = 1,n
      if (mixed) then
        call set_spin_x(Op_V(i,1),i,sqrt(Dtau*Ham_U/2.d0))
      elseif (Mz) then
        call Predefined_Int_U_MZ(Op_V(i,1), Op_V(i,2), i, Dtau, Ham_U)
      else
        ! U/2 (n_up + n_down - 1)^2 with one common imaginary coupling.
        call Predefined_Int_U_SUN(Op_V(i,1), i, 2, Dtau, Ham_U)
        call Predefined_Int_U_SUN(Op_V(i,2), i, 2, Dtau, Ham_U)
      endif
    enddo
    if (Ham_h /= 0.d0) call set_defect(n+1)
    if (Projector .and. str_to_upper(Trial) == 'SQUARE') call Predefined_TrialWaveFunction(Lattice_type, Ndim, List, Invlist, Latt, Latt_unit, &
                                                     Ndim/2, N_FL, WF_L, WF_R)
  end subroutine

  ! g (c^dag_up c_down + h.c.) on site i of the mixed basis.
  subroutine set_spin_x(op,i,g)
    type(Operator), intent(out) :: op
    integer, intent(in) :: i
    real(kind(0.d0)), intent(in) :: g
    call Op_make(op,2)
    op%P = [i,i+Ns]
    op%O(1,2) = 1.d0
    op%O(2,1) = 1.d0
    op%g = g
    op%alpha = 0.d0
    op%type = 2
    call Op_set(op)
  end subroutine

  ! Space-time point defect: sum over an Ising field s = +-1 of exp(s h m_1) on slice nt_defect.
  ! Both signs have the same partition function, and s <m_i(tau)>_s is even in s, so sampling s
  ! leaves <m_i(tau)>_h unchanged while the order parameter can no longer get stuck in one direction.
  subroutine set_defect(n)
    integer, intent(in) :: n
    integer :: nf
    if (mixed) call set_spin_x(Op_V(n,1),1,Ham_h)
    do nf = 1,N_FL
      if (.not.mixed) then
        call Op_make(Op_V(n,nf),1)
        Op_V(n,nf)%P(1) = 1
        Op_V(n,nf)%O(1,1) = 1.d0
        Op_V(n,nf)%alpha = -0.5d0
      endif
      Op_V(n,nf)%g = merge(Ham_h,-Ham_h,nf == 1)
      Op_V(n,nf)%type = 1
      allocate(Op_V(n,nf)%g_t(Ltrot))
      Op_V(n,nf)%g_t = 0.d0
      Op_V(n,nf)%g_t(nt_defect) = Op_V(n,nf)%g
      call Op_set(Op_V(n,nf))
    enddo
  end subroutine

  ! The Ising field of the defect has no weight of its own.
  real(kind(0.d0)) function S0(n,nt,Hs_new)
    integer, intent(in) :: n, nt
    complex(kind(0.d0)), intent(in) :: Hs_new
    S0 = 1.d0
  end function

  subroutine set_kinetic()
    integer :: i
    allocate(kinetic(Ns,Ns,2))
    kinetic = 0.d0
    call set_bonds()
    ! The predefined square-lattice trial state carries a complex twist.
    if (Projector .and. str_to_upper(Trial) /= 'SQUARE') call set_real_trial()
    call real_configure(Real_Arithmetic .and. Mz .and. .not.(Projector .and. str_to_upper(Trial) == 'SQUARE'),kinetic,Ham_U, &
                        mixed,nt_defect,Ham_h)
    if (Checkerboard .and. L1 > 2) then
      call set_checkerboard()
      if (real_active .or. mixed) deallocate(kinetic)
    else
      ! On 2x2 the entire torus is already one plaquette.
      allocate(Op_T(merge(2,1,mixed),N_FL))
      call set_block(1,[(i,i=1,Ns)],1.d0)
      deallocate(kinetic)
    endif
  end subroutine

  ! Half-filled ground state of the pi-flux hopping itself. A weak x
  ! dimerization or staggered field lifts the Dirac-point degeneracy at L=4n.
  subroutine set_real_trial()
    real(kind(0.d0)) :: h(Ns,Ns), e(Ns), work(64*Ns), s
    integer :: nf, i, j, info, f, r, k
    allocate(WF_L(N_FL),WF_R(N_FL))
    do f = 1,N_FL
      call WF_alloc(WF_L(f),Ndim,Ndim/2)
      call WF_alloc(WF_R(f),Ndim,Ndim/2)
    enddo
    if (mixed .and. str_to_upper(Trial) /= 'DIMER') then
      write(error_unit,*) 'Spin_axis = x requires the dimer trial state.'
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif
    do nf = 1,2
      h = real(kinetic(:,:,nf),kind(0.d0))
      do i = 1,Ns
        select case (str_to_upper(Trial))
        case ('DIMER')
          j = Latt%nnlist(i,1,0)
          s = 1.d0 + merge(Trial_delta,-Trial_delta,modulo(Latt%list(i,1),2) == 0)
          h(i,j) = h(i,j)*s
          h(j,i) = h(j,i)*s
        case ('AFM')
          s = merge(Trial_delta,-Trial_delta,modulo(sum(Latt%list(i,1:2))+nf,2) == 0)
          h(i,i) = h(i,i) + s
        case default
          write(error_unit,*) 'Trial must be square, dimer or afm.'
          call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
        end select
      enddo
      call dsyev('V','U',Ns,h,Ns,e,work,size(work),info)
      if (info /= 0) call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      f = merge(1,nf,mixed)
      r = merge((nf-1)*Ns,0,mixed)
      k = r/2
      if (r == 0) WF_L(f)%P = 0.d0
      WF_L(f)%P(r+1:r+Ns,k+1:k+Ns/2) = h(:,:Ns/2)
      WF_R(f)%P = WF_L(f)%P
      WF_L(f)%Degen = e(Ns/2+1) - e(Ns/2)
      WF_R(f)%Degen = WF_L(f)%Degen
    enddo
  end subroutine

  subroutine set_checkerboard()
    integer :: i, j, color, axis, nlinks, k, n
    integer :: sites(4), step(2), links(2,2*Ns)
    logical :: used(Ns)
    logical, allocatable :: pending(:,:)

    ! Distance-two links live on cycles of length L/2, possibly odd.
    ! Peel off disjoint matchings until all links are covered. Use the
    ! assembled matrix so coincident paths at L=4 form a single bond.
    allocate(pending(Ns,Ns))
    pending = .false.
    do axis = 1,2
      step = 0
      step(axis) = 1
      do i = 1,Ns
        j = Latt%nnlist(i,step(1),step(2))
        j = Latt%nnlist(j,step(1),step(2))
        if (any(kinetic(i,j,:) /= 0.d0)) pending(min(i,j),max(i,j)) = .true.
      enddo
    enddo
    nlinks = 0
    do while (any(pending))
      used = .false.
      do j = 1,Ns
        if (used(j)) cycle
        do i = 1,j-1
          if (.not.pending(i,j) .or. used(i)) cycle
          nlinks = nlinks + 1
          links(:,nlinks) = [i,j]
          pending(i,j) = .false.
          used([i,j]) = .true.
          exit
        enddo
      enddo
    enddo

    ! Two disjoint plaquette coverings (even/even and odd/odd origins)
    ! partition all NN bonds. Use a palindromic Strang product with
    ! full steps on the central covering and half steps elsewhere.
    n = 2*nlinks + 3*(Ns/4)
    allocate(Op_T(merge(2*n,n,mixed),N_FL))
    k = 0
    do i = 1,nlinks
      k = k + 1
      call set_block(k,links(:,i),0.5d0)
      call set_block(n+1-k,links(:,i),0.5d0)
    enddo
    do color = 0,1
      do i = 1,Ns
        if (any(modulo(Latt%list(i,1:2),2) /= color)) cycle
        sites = [i,Latt%nnlist(i,1,0),Latt%nnlist(i,1,1),Latt%nnlist(i,0,1)]
        k = k + 1
        if (color == 0) then
          call set_block(k,sites,0.5d0)
          call set_block(n+1-k,sites,0.5d0)
        else
          call set_block(k,sites,1.d0)
        endif
      enddo
    enddo
  end subroutine

  ! One hopping factor for both spins. In the mixed basis they act on
  ! disjoint sites of one flavor, so they commute.
  subroutine set_block(k,sites,fraction)
    integer, intent(in) :: k, sites(:)
    real(kind(0.d0)), intent(in) :: fraction
    integer :: spin, n, nf
    do spin = 1,2
      n = merge(2*k-2+spin,k,mixed)
      nf = merge(1,spin,mixed)
      call Op_make(Op_T(n,nf),size(sites))
      Op_T(n,nf)%P = sites + merge((spin-1)*Ns,0,mixed)
      Op_T(n,nf)%O = kinetic(sites,sites,spin)
      Op_T(n,nf)%g = -Dtau*fraction
      if (.not.real_active) call Op_set(Op_T(n,nf))
    enddo
  end subroutine

  subroutine log_parameters(coupling)
#ifdef MPI
    use mpi
#endif
    real(kind(0.d0)), intent(in) :: coupling
    integer :: unit_info
    character(len=64) :: filename
#ifdef MPI
    integer :: rank, ierr, world_rank, group_size
    call MPI_Comm_rank(Group_Comm,rank,ierr)
    if (rank /= 0) return
#endif
    filename = 'info'
#ifdef TEMPERING
    call MPI_Comm_rank(MPI_COMM_WORLD,world_rank,ierr)
    call MPI_Comm_size(Group_Comm,group_size,ierr)
    write(filename,'(A,I0,A)') 'Temp_',world_rank/group_size,'/info'
#endif
    open(newunit=unit_info,file=filename,status='unknown',position='append')
    write(unit_info,*) 'Model ', trim(Model)
    write(unit_info,*) 'Spin reconstruction ', allocated(Calc_Fl)
    write(unit_info,*) 'Checkerboard ', Checkerboard
    write(unit_info,*) 'Mz decoupling ', Mz
    write(unit_info,*) 'Spin axis, defect h, slice ', trim(Spin_axis), Ham_h, nt_defect
    write(unit_info,*) 'Square L, N_Phi ', L1, N_Phi
    write(unit_info,*) 'Ham_T, Ham_U, ', coupling_name, Ham_T, Ham_U, coupling
    write(unit_info,*) 'Beta, Dtau, Ltrot ', Beta, Dtau, Ltrot
    close(unit_info)
  end subroutine

  subroutine add_bond(dx, dy, hopping)
    integer, intent(in) :: dx, dy
    real(kind(0.d0)), intent(in) :: hopping(2)
    integer :: i, j, step, nf
    complex(kind(0.d0)) :: phase, z

    do i = 1,Latt%N
      ! nnlist covers one step. Use the full straight displacement for the phase.
      j = i
      do step = 1,max(dx,dy)
        j = Latt%nnlist(j,min(dx,1),min(dy,1))
      enddo
      phase = Generic_hopping(i,1,dx,dy,1,N_Phi,0.d0,0.d0,.true.,Latt,Latt_unit)
      do nf = 1,2
        z = hopping(nf)*phase
        ! Periodic paths can share endpoints on small tori. Retain both.
        kinetic(i,j,nf) = kinetic(i,j,nf) + z
        kinetic(j,i,nf) = kinetic(j,i,nf) + conjg(z)
      enddo
    enddo
  end subroutine

  subroutine Alloc_obs(Ltau)
    integer, intent(in) :: Ltau
    character(len=64), parameter :: scal(*) = [character(len=64) :: 'Kin','Pot','Part','Ener']
    character(len=64), parameter :: corr(*) = [character(len=64) :: 'Green','SpinZ','SpinXY','SpinT','Den']
    character(len=2) :: channel
    character(len=64) :: name
    integer :: i

    allocate(Obs_scal(size(scal)))
    ! The defect distorts equal-time correlations, so those runs skip them.
    if (Ham_h == 0.d0) allocate(Obs_eq(size(corr)))
    if (Ltau == 1) allocate(Obs_tau(size(corr)))
    if (Ham_h /= 0.d0) then
      allocate(Obs_local(1))
      name = 'Spin'//merge('X','Z',mixed)
      call Obser_Latt_Local_make(Obs_local(1),Ltrot-2*Thtrot,name,Latt,Latt_unit,'--',Dtau)
    endif
    do i = 1,size(scal)
      call Obser_Vec_make(Obs_scal(i),1,scal(i))
    enddo
    do i = 1,size(corr)
      if (allocated(Obs_eq)) call Obser_Latt_make(Obs_eq(i),1,corr(i),Latt,Latt_unit,'--',Dtau)
      if (Ltau == 1) then
        channel = merge('P ','PH',i == 1)
        if (Projector) channel = 'T0'
        call Obser_Latt_make(Obs_tau(i),Ltrot+1-2*Thtrot,corr(i),Latt,Latt_unit,channel,Dtau)
      endif
    enddo
  end subroutine

  subroutine Obser(GR,Phase,Ntau,Mc_step_weight)
    complex(kind(0.d0)), intent(in) :: GR(Ndim,Ndim,N_FL), Phase
    integer, intent(in) :: Ntau
    real(kind(0.d0)), intent(in) :: Mc_step_weight
    complex(kind(0.d0)), allocatable :: GRC(:,:,:)
    complex(kind(0.d0)) :: kin, pot, part, values(4), ZS, ZP
    integer :: i, nf

    if (mixed) then
      call measure_slice(real(GR,kind(0.d0)),nint(real(Phase,kind(0.d0))),Ntau)
      return
    endif
    ZP = Phase/real(Phase,kind(0.d0))
    ZS = sign(Mc_step_weight,real(Phase,kind(0.d0)))
    if (allocated(Obs_local)) call measure_defect([(real(GR(i,i,2)-GR(i,i,1),kind(0.d0)),i=1,Ns)], &
                                                  nint(real(Phase,kind(0.d0))),Ntau)
    allocate(GRC(Ndim,Ndim,N_FL))
    kin = 0.d0
    do nf = 1,N_FL
      GRC(:,:,nf) = -transpose(GR(:,:,nf))
      do i = 1,Ndim
        GRC(i,i,nf) = 1.d0 + GRC(i,i,nf)
      enddo
      ! Measure the original hopping, never a single checkerboard factor.
      if (allocated(kinetic)) then
        kin = kin + sum(kinetic(:,:,nf) * GRC(:,:,nf))
      else
        kin = kin + sum(Op_T(1,nf)%O * GRC(:,:,nf))
      endif
    enddo
    pot = 0.d0
    part = 0.d0
    do i = 1,Ndim
      pot = pot + Ham_U*(GRC(i,i,1)-0.5d0)*(GRC(i,i,2)-0.5d0)
      part = part + sum(GRC(i,i,:))
    enddo
    values = [kin, pot, part, kin+pot]
    do i = 1,size(values)
      Obs_scal(i)%N = Obs_scal(i)%N + 1
      Obs_scal(i)%Ave_sign = Obs_scal(i)%Ave_sign + real(ZS,kind(0.d0))
      Obs_scal(i)%Obs_vec(1) = Obs_scal(i)%Obs_vec(1) + values(i)*ZP*ZS
    enddo
    if (.not. allocated(Obs_eq)) return
    call Predefined_Obs_eq_Green_measure(Latt,Latt_unit,List,GR,GRC,N_SUN,ZS,ZP,Obs_eq(1))
    call Predefined_Obs_eq_SpinMz_measure(Latt,Latt_unit,List,GR,GRC,N_SUN,ZS,ZP,Obs_eq(2),Obs_eq(3),Obs_eq(4))
    call Predefined_Obs_eq_Den_measure(Latt,Latt_unit,List,GR,GRC,N_SUN,ZS,ZP,Obs_eq(5))
  end subroutine

  subroutine ObserT(NT,GT0,G0T,G00,GTT,Phase,Mc_step_weight)
    integer, intent(in) :: NT
    complex(kind(0.d0)), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), &
                                       G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), Phase
    real(kind(0.d0)), intent(in) :: Mc_step_weight
    complex(kind(0.d0)) :: ZS, ZP

    if (mixed) then
      call correlations_mixed(Obs_tau,NT,nint(real(Phase,kind(0.d0))),real(GT0(:,:,1),kind(0.d0)),real(G0T(:,:,1),kind(0.d0)), &
                              real(G00(:,:,1),kind(0.d0)),real(GTT(:,:,1),kind(0.d0)),.false.)
      return
    endif
    ZP = Phase/real(Phase,kind(0.d0))
    ZS = sign(Mc_step_weight,real(Phase,kind(0.d0)))
    call Predefined_Obs_tau_Green_measure(Latt,Latt_unit,List,NT,GT0,G0T,G00,GTT,N_SUN,ZS,ZP,Obs_tau(1))
    call Predefined_Obs_tau_SpinMz_measure(Latt,Latt_unit,List,NT,GT0,G0T,G00,GTT,N_SUN,ZS,ZP, &
                                         Obs_tau(2),Obs_tau(3),Obs_tau(4))
    call Predefined_Obs_tau_Den_measure(Latt,Latt_unit,List,NT,GT0,G0T,G00,GTT,N_SUN,ZS,ZP,Obs_tau(5))
    call chi_sweep(NT,GT0,G0T,G00,GTT,real(ZS,kind(0.d0)))
  end subroutine

  ! One line per sweep in Chi_sweep: sign, then for Z and XY spin the susceptibility
  ! int dtau <S(tau)S(0)> (trapezoid) at Q=(pi,pi) and at the mean of Q+-dk, and the tau=0 value at Q.
  subroutine chi_sweep(NT,GT0,G0T,G00,GTT,sgn)
    integer, intent(in) :: NT
    complex(kind(0.d0)), intent(in), dimension(:,:,:) :: GT0,G0T,G00,GTT
    real(kind(0.d0)), intent(in) :: sgn
    real(kind(0.d0)), allocatable, save :: w(:,:,:)
    real(kind(0.d0)), save :: chi(2,2), eq(2)
    real(kind(0.d0)) :: zz, xy, c(2,2), d(2), dk
    integer :: i, j, u

    if (.not.allocated(w)) then
      allocate(w(Ndim,Ndim,2))
      dk = 2.d0*acos(-1.d0)/L1
      do j = 1,Ndim
        do i = 1,Ndim
          d = matmul(real(Latt%list(i,:)-Latt%list(j,:),kind(0.d0)),reshape([1.d0,0.d0,0.d0,1.d0],[2,2]))
          w(i,j,1) = merge(1.d0,-1.d0,modulo(nint(d(1)+d(2)),2)==0)/Ndim
          w(i,j,2) = w(i,j,1)*0.5d0*(cos(dk*d(1))+cos(dk*d(2)))
        enddo
      enddo
    endif
    c = 0.d0
    do j = 1,Ndim
      do i = 1,Ndim
        zz = real((GTT(i,i,1)-GTT(i,i,2))*(G00(j,j,1)-G00(j,j,2)) - G0T(j,i,1)*GT0(i,j,1) - G0T(j,i,2)*GT0(i,j,2),kind(0.d0))
        xy = real(-G0T(j,i,1)*GT0(i,j,2) - G0T(j,i,2)*GT0(i,j,1),kind(0.d0))
        c(1,:) = c(1,:) + zz*w(i,j,:)
        c(2,:) = c(2,:) + xy*w(i,j,:)
      enddo
    enddo
    if (NT == 0) then
      chi = 0.d0
      eq = c(:,1)
    endif
    chi = chi + c*Dtau*merge(0.5d0,1.d0,NT==0 .or. NT==Ltrot-2*Thtrot)
    if (NT == Ltrot-2*Thtrot) then
      open(newunit=u,file='Chi_sweep',position='append')
      write(u,'(F5.1,6ES16.7)') sgn, chi(1,1), chi(2,1), chi(1,2), chi(2,2), eq
      close(u)
    endif
  end subroutine
