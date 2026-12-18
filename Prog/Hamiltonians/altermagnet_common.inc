  ! Shared by the square-lattice altermagnets.
  subroutine Ham_Set()
    integer :: i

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

    N_FL = 2
    N_SUN = 1
    Thtrot = 0
    if (Projector) Thtrot = nint(Theta/Dtau)
    Ltrot = nint(Beta/Dtau) + 2*Thtrot
    call Predefined_Latt(Lattice_type, L1, L2, Ndim, List, Invlist, Latt, Latt_unit)

    call set_kinetic()

    allocate(Op_V(merge(Ndim,0,Ham_U > 0.d0),N_FL))
    do i = 1,size(Op_V,1)
      call Predefined_Int_U_MZ(Op_V(i,1), Op_V(i,2), i, Dtau, Ham_U)
    enddo
    if (Projector) call Predefined_TrialWaveFunction(Lattice_type, Ndim, List, Invlist, Latt, Latt_unit, &
                                                     Ndim/2, N_FL, WF_L, WF_R)
  end subroutine

  subroutine set_kinetic()
    integer :: nf, i
    allocate(kinetic(Ndim,Ndim,N_FL))
    kinetic = 0.d0
    call set_bonds()
    call real_configure(Real_Arithmetic,kinetic,Ham_U)
    if (Checkerboard .and. L1 > 2) then
      call set_checkerboard()
      if (real_active) deallocate(kinetic)
    else
      ! On 2x2 the entire torus is already one plaquette.
      allocate(Op_T(1,N_FL))
      do nf = 1,N_FL
        call Op_make(Op_T(1,nf),Ndim)
        Op_T(1,nf)%P = [(i,i=1,Ndim)]
        Op_T(1,nf)%O = kinetic(:,:,nf)
        Op_T(1,nf)%g = -Dtau
        if (.not.real_active) call Op_set(Op_T(1,nf))
      enddo
      deallocate(kinetic)
    endif
  end subroutine

  subroutine set_checkerboard()
    integer :: i, j, color, axis, nlinks, k, n
    integer :: sites(4), step(2), links(2,2*Ndim)
    logical :: used(Ndim)
    logical, allocatable :: pending(:,:)

    ! Distance-two links live on cycles of length L/2, possibly odd.
    ! Peel off disjoint matchings until all links are covered. Use the
    ! assembled matrix so coincident paths at L=4 form a single bond.
    allocate(pending(Ndim,Ndim))
    pending = .false.
    do axis = 1,2
      step = 0
      step(axis) = 1
      do i = 1,Ndim
        j = Latt%nnlist(i,step(1),step(2))
        j = Latt%nnlist(j,step(1),step(2))
        if (any(kinetic(i,j,:) /= 0.d0)) pending(min(i,j),max(i,j)) = .true.
      enddo
    enddo
    nlinks = 0
    do while (any(pending))
      used = .false.
      do j = 1,Ndim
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
    n = 2*nlinks + 3*(Ndim/4)
    allocate(Op_T(n,N_FL))
    k = 0
    do i = 1,nlinks
      k = k + 1
      call set_block(k,links(:,i),0.5d0)
      call set_block(n+1-k,links(:,i),0.5d0)
    enddo
    do color = 0,1
      do i = 1,Ndim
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

  subroutine set_block(k,sites,fraction)
    integer, intent(in) :: k, sites(:)
    real(kind(0.d0)), intent(in) :: fraction
    integer :: nf
    do nf = 1,N_FL
      call Op_make(Op_T(k,nf),size(sites))
      Op_T(k,nf)%P = sites
      Op_T(k,nf)%O = kinetic(sites,sites,nf)
      Op_T(k,nf)%g = -Dtau*fraction
      if (.not.real_active) call Op_set(Op_T(k,nf))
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
      do nf = 1,N_FL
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
    integer :: i

    allocate(Obs_scal(size(scal)), Obs_eq(size(corr)))
    if (Ltau == 1) allocate(Obs_tau(size(corr)))
    do i = 1,size(scal)
      call Obser_Vec_make(Obs_scal(i),1,scal(i))
    enddo
    do i = 1,size(corr)
      call Obser_Latt_make(Obs_eq(i),1,corr(i),Latt,Latt_unit,'--',Dtau)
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

    ZP = Phase/real(Phase,kind(0.d0))
    ZS = sign(Mc_step_weight,real(Phase,kind(0.d0)))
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

    ZP = Phase/real(Phase,kind(0.d0))
    ZS = sign(Mc_step_weight,real(Phase,kind(0.d0)))
    call Predefined_Obs_tau_Green_measure(Latt,Latt_unit,List,NT,GT0,G0T,G00,GTT,N_SUN,ZS,ZP,Obs_tau(1))
    call Predefined_Obs_tau_SpinMz_measure(Latt,Latt_unit,List,NT,GT0,G0T,G00,GTT,N_SUN,ZS,ZP, &
                                         Obs_tau(2),Obs_tau(3),Obs_tau(4))
    call Predefined_Obs_tau_Den_measure(Latt,Latt_unit,List,NT,GT0,G0T,G00,GTT,N_SUN,ZS,ZP,Obs_tau(5))
  end subroutine
