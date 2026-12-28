! SPDX-License-Identifier: GPL-3.0-or-later
! Two independent Z fields on each bond. See Z2_non_hermitian_PLAN.md for
! ordering, boundary state, transfer weights and midpoint insertions.
submodule (Hamiltonian_main) ham_Z2_NH_smod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Lattices_v3, only: Lattice, Unit_cell
  use Predefined_Lattices, only: Predefined_Latt
  use WaveFunction_mod, only: WF_alloc
  use Z2_observables_mod, only: setup_z2_obs,record_z2_obs,record_displaced_obs,nh_equal,nh_tau
  use QMC_runtime_var
  use Z2_NH_model_mod, only: make_bonds, make_trial, measure_midpoint, checkpoint_metadata
  use Z2_NH_sampling_mod, only: evaluate_history, sweep, displaced_hops
  use Z2_NH_split_mod, only: full_exponential, asymmetric_bonds, symmetric_bonds
  implicit none
  integer, parameter :: rk = kind(0.d0)
  type, extends(ham_base) :: ham_Z2_NH
  contains
    procedure, nopass :: Ham_Set
    procedure, nopass :: Alloc_obs
    procedure, nopass :: Obser
    procedure, nopass :: Hamiltonian_set_nsigma
    procedure, nopass :: dense_field_count
    procedure, nopass :: dense_start
    procedure, nopass :: dense_sweep
#ifdef HDF5
    procedure, nopass :: write_parameters_hdf5
#endif
  end type

  !#PARAMETERS START# VAR_lattice
  character(len=64) :: Model = 'Z2_NH'
  character(len=64) :: Lattice_type = 'Triangular'
  integer :: L1 = 3
  integer :: L2 = 3
  !#PARAMETERS END#

  !#PARAMETERS START# VAR_Z2_NH
  !integer :: N_SUN = 2
  !logical :: Projector = .true.
  !logical :: Symm = .true.   ! Symmetric (T) or asymmetric (F) product of bond exponentials
  logical :: GaugeScreen = .true.
  logical :: FullExponential = .false.   ! Full hopping exponential, O(N^3) per proposal, ignores Symm
  integer :: N_part = -1   ! Explicit particles per spin
  real(kind=kind(0.d0)) :: Ham_g = 1.d0
  real(kind=kind(0.d0)) :: Ham_h_gt = 1.d0   ! h^>, transverse field of Z^> in Z^> c_i^dagger c_j, j = i + direction
  real(kind=kind(0.d0)) :: Ham_h_lt = 1.d0   ! h^<, transverse field of Z^< in Z^< c_j^dagger c_i
  real(kind=kind(0.d0)) :: Dtau = 0.1d0
  real(kind=kind(0.d0)) :: Theta = 1.d0   ! Projection on each side of the measurement window
  real(kind=kind(0.d0)) :: Beta = 0.d0    ! Measurement window, longest imaginary time for Ltau=1
  !#PARAMETERS END#

  integer :: probe_site
  integer :: equal_time   ! number of observables before the time-displaced ones
  integer, allocatable :: displacement(:,:)
  type(Lattice) :: latt
  type(Unit_cell) :: cell
  integer, allocatable :: bonds(:,:), z(:,:)
  real(rk), allocatable :: trial(:,:), green(:,:)
  real(rk) :: log_weight
  integer :: splitting

contains
  module subroutine Ham_Alloc_Z2_NH
    allocate(ham_Z2_NH::ham)
  end subroutine
#include "Hamiltonian_Z2_NH_read_write_parameters.F90"

  subroutine require(ok, message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (.not.ok) then
      write(error_unit,'(A)') 'Z2_NH: '//message
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif
  end subroutine

  ! Directory of this simulation: Temp_<n>/ with parallel parameters, else empty.
  function run_directory() result(dir)
#ifdef PARALLEL_PARAMS
    use mpi
    integer :: rank_all,size_group,ierr
#endif
    character(32) :: dir
    dir=''
#ifdef PARALLEL_PARAMS
    call MPI_Comm_rank(MPI_COMM_WORLD,rank_all,ierr)
    call MPI_Comm_size(Group_Comm,size_group,ierr)
    write(dir,'(A,I0,A)') 'Temp_',rank_all/size_group,'/'
#endif
  end function

  subroutine Ham_Set()
#ifdef MPI
    use mpi
    integer :: ierr
#endif
    integer, allocatable :: list(:,:), invlist(:,:)
    integer :: rank_id, status, unit_info
    real(rk) :: steps,window
    call read_parameters()
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    call require(.false.,'Parallel tempering is unsupported')
#endif
    call require(str_to_upper(Model)=='Z2_NH','Model must be Z2_NH')
    call require(str_to_upper(Lattice_type)=='SQUARE' .or. str_to_upper(Lattice_type)=='TRIANGULAR', &
                 'Lattice_type must be Square or Triangular')
    call require(L1>=2 .and. L2>=2,'Require L1 and L2 >= 2')
    call require(real(L1,rk)*real(L2,rk)*6 <= real(huge(Ndim),rk),'Lattice exceeds index range')
    call require(N_part>=0 .and. N_part<=L1*L2,'Specify N_part between 0 and L1*L2 per spin')
    call require(N_SUN==2 .and. Projector,'Require N_SUN=2, Projector=T')
    call require(all(ieee_is_finite([Ham_g,Ham_h_gt,Ham_h_lt,Dtau,Theta,Beta])),'Nonfinite g, h, Dtau, Theta or Beta')
    call require(min(Ham_h_gt,Ham_h_lt)>0 .and. Dtau>0 .and. Theta>0, &
                 'Require Ham_h_gt, Ham_h_lt > 0 for sequential updates and positive Dtau, Theta')
    steps=Theta/Dtau
    window=Beta/(2*Dtau)
    call require(steps>=0.5_rk .and. window>=0 .and. 2*(steps+window)<real(huge(Ltrot),rk), &
                 'Theta/Dtau or Beta/Dtau out of range')
    Thtrot=nint(steps)
    call require(abs(real(Thtrot,rk)-steps)<=64*epsilon(steps)*max(1._rk,steps),'Theta/Dtau must be integral')
    ! The equal-time cut lies in the middle of the window, on a slice boundary.
    call require(abs(anint(window)-window)<=64*epsilon(window)*max(1._rk,window),'Beta/Dtau must be an even integer')
    Ltrot=2*(Thtrot+nint(window))
    ! Slices between rebuilds of the wrapped W, as in ALF. The value 0 means
    ! that Nwrap is not set.
    if (get_Nwrap()==0) call set_Nwrap(10)
    call require(get_Nwrap()>0,'Require positive Nwrap')
    call require(get_Ltau()==0 .or. get_Ltau()==1,'Require Ltau=0 or 1')
    if (get_Ltau()==1) then
      call require(Ltrot>2*Thtrot,'Time-displaced measurements (Ltau=1) require Beta > 0')
      call require(.not.FullExponential,'Time-displaced measurements (Ltau=1) require FullExponential=F')
    endif
    call require(get_NSweep()>0 .and. get_NBin()>0,'Require positive NSweep and NBin')
    call require(get_LOBS_ST()==0 .and. get_LOBS_EN()==0,'Use default LOBS_ST=LOBS_EN=0 for midpoint')
    call require(get_sequential() .and. .not.get_Propose_S0(),'Require Sequential=T and Propose_S0=F')
    call require(.not.(get_Global_moves().or.get_Global_tau_moves()),'Disable Global_moves and Global_tau_moves')
    call require(.not.(get_Langevin().or.get_HMC()),'Disable Langevin and HMC')
    call require(.not.(get_Global_MALA_moves().or.get_Global_tau_MALA_moves().or.get_Sequential_MALA()), &
                 'Disable all MALA updates')

    splitting=merge(symmetric_bonds,asymmetric_bonds,Symm)
    if (FullExponential) splitting=full_exponential

    call Predefined_Latt(Lattice_type,L1,L2,Ndim,list,invlist,latt,cell)
    call require(cell%Norb==1 .and. Ndim==L1*L2,'Invalid orbital mapping')
    call make_bonds(latt,cell%N_coord,bonds,status,invlist(:,1))
    call require(status==0,'Invalid bond geometry')
    N_FL=1
    allocate(Op_T(0,1),Op_V(0,1),WF_L(1),WF_R(1))
    call WF_alloc(WF_L(1),Ndim,N_part)
    call WF_alloc(WF_R(1),Ndim,N_part)
    allocate(trial(Ndim,N_part))
    ! Paired occupations have even parity at each site. Together with |+x>
    ! on every link this puts both boundaries in the physical Gauss sector.
    call make_trial(trial)
    WF_L(1)%P=cmplx(trial,0._rk,kind=rk)
    WF_R(1)%P=WF_L(1)%P
    WF_L(1)%Degen=0._rk
    WF_R(1)%Degen=0._rk
    rank_id=0
#ifdef MPI
    call MPI_Comm_rank(Group_Comm,rank_id,ierr)
#endif
    if (rank_id==0) then
      open(newunit=unit_info,file=trim(run_directory())//'info',position='append',status='unknown')
      write(unit_info,*) 'Z2_NH dense projector ',trim(Lattice_type),L1,L2
      write(unit_info,*) 'Sites, bonds, fields (>,< per bond)',Ndim,size(bonds,2),dense_field_count()
      write(unit_info,*) 'Local gauge screening enabled',GaugeScreen
      if (FullExponential) then
        write(unit_info,*) 'Hopping slice: full exponential, no bond splitting, Symm ignored'
      else
        write(unit_info,*) 'Symm. decomp of the hopping bonds',Symm
        write(unit_info,*) 'Nwrap, slices between rebuilds',get_Nwrap()
      endif
      write(unit_info,*) 'g, h>, h<, Dtau, Theta, Beta',Ham_g,Ham_h_gt,Ham_h_lt,Dtau,Theta,Beta
      write(unit_info,*) 'Slices, midpoint, sweeps/bin, bins',Ltrot,Ltrot/2,get_NSweep(),get_NBin()
      if (get_Ltau()==1) write(unit_info,*) 'Time-displaced window, slices',Thtrot,Ltrot-Thtrot
      write(unit_info,*) 'Gauss +1, gauge |+x>, paired first N_part sites',N_part
      close(unit_info)
    endif
  end subroutine

  integer function dense_field_count()
    dense_field_count=2*size(bonds,2)
  end function

  subroutine Hamiltonian_set_nsigma(Initial_field)
#ifdef MPI
    use mpi
    integer :: ierr
#endif
    complex(rk), allocatable, intent(inout) :: Initial_field(:,:)
    integer :: unit, rank_id
    logical :: restart, found, matches
    character(160) :: record
    character(384) :: signature, stored
    character(64) :: path
    logical :: has_bins, has_input, has_h5, has_output
    integer :: ios, i
    logical :: present_text(size(nh_equal)+size(nh_tau)), expected(size(nh_equal)+size(nh_tau))
    character(64), parameter :: names(*)=[nh_equal,nh_tau]
    ! Leave Initial_field unallocated. Fields_in draws independent fair
    ! Ising signs at every bond and slice after seeding, or restores a checkpoint.
    rank_id=0
#ifdef MPI
    call MPI_Comm_rank(Group_Comm,rank_id,ierr)
#endif
    if (rank_id/=0) return
    write(record,'(A,1X,A,5(1X,I0))') 'Z2_NH_v1',trim(str_to_upper(Lattice_type)),L1,L2,N_part,dense_field_count(),Ltrot
    ! Configuration dimensions alone do not identify an ensemble. Protect
    ! existing bins independently, while still allowing a configuration as
    ! a warm start in an empty directory. Include the displaced time grid and
    ! the number of time-displaced observables, 0 for Ltau=0.
    path=trim(run_directory())//'Z2_NH_run.meta'
    write(signature,'(A,4(1X,ES26.17E3),3(1X,I0))') trim(record),Ham_g,Ham_h_gt,Ham_h_lt,Dtau,Thtrot,splitting, &
         get_Ltau()*size(nh_tau)
    ! A missing energy file must not turn a partial run into a fresh start.
    do i=1,size(names)
      inquire(file=trim(run_directory())//trim(names(i))//'_scal',exist=present_text(i))
    enddo
    has_bins=any(present_text)
    if (has_bins) then
      ! WW is the last equal-time observable and exists only on triangular lattices.
      expected(:size(nh_equal)-1)=.true.
      expected(size(nh_equal))=cell%N_coord==3
      expected(size(nh_equal)+1:)=get_Ltau()==1
      call require(all(present_text.eqv.expected),'Incomplete or incompatible Z2_NH observable files. Check the run directory.')
    endif
    inquire(file=trim(run_directory())//'data.h5',exist=has_h5)
    has_bins=has_bins.or.has_h5
    if (has_bins) then
      open(newunit=unit,file=path,status='old',action='read',iostat=ios)
      call require(ios==0,'Existing output has no Z2_NH_run.meta. Use a fresh output directory.')
      stored=''
      read(unit,'(A)',iostat=ios) stored
      close(unit)
      call require(ios==0.and.stored==signature,'Incompatible checkpoint or output parameters. Use a fresh directory.')
      inquire(file=trim(run_directory())//'confin_0',exist=has_input)
      inquire(file=trim(run_directory())//'confin_0.h5',exist=has_h5)
      call require(has_input.or.has_h5,'Existing bins without restart input. Run out_to_in or use a fresh directory.')
      inquire(file=trim(run_directory())//'confout_0',exist=has_output)
      inquire(file=trim(run_directory())//'confout_0.h5',exist=has_h5)
      call require(.not.(has_output.or.has_h5),'Unrotated checkpoint. Run out_to_in before continuing.')
    endif
    call checkpoint_metadata(trim(run_directory()),record,restart,found,matches)
    call require(matches,'Incompatible checkpoint metadata in confout_z2.meta or confin_z2.meta')
    if (.not.has_bins) then
      open(newunit=unit,file=path,status='replace',action='write')
      write(unit,'(A)') trim(signature)
      close(unit)
    endif
    if (restart.and..not.found) then
      open(newunit=unit,file=trim(run_directory())//'info',position='append',status='unknown')
      write(unit,*) 'Restart without confout_z2.meta, dimensions of confin not checked'
      close(unit)
    endif
  end subroutine

  subroutine dense_start()
    integer :: status
    allocate(z(dense_field_count(),Ltrot),green(Ndim,Ndim))
    call require(all(abs(real(nsigma%f,rk))==1._rk .and. aimag(nsigma%f)==0._rk),'Expected real Ising signs')
    z=nint(real(nsigma%f,rk))
    call evaluate_history(z,bonds,Ham_g,[Ham_h_gt,Ham_h_lt],Dtau,trial,log_weight,green,status, &
                          splitting=splitting,interval=get_Nwrap())
    call require(status==0,'Initial or restarted history has zero weight or failed factorization')
  end subroutine

  subroutine dense_sweep(GR)
    complex(rk), intent(out) :: GR(:,:,:)
    integer :: status
    call sweep(z,bonds,Ham_g,[Ham_h_gt,Ham_h_lt],Dtau,trial,log_weight,green,status,gauge_screen=GaugeScreen, &
               splitting=splitting,interval=get_Nwrap())
    call require(status==0,'Numerical failure in projector sweep')
    nsigma%f=cmplx(z,0,kind=rk)
    GR(:,:,1)=cmplx(green,0._rk,kind=rk)
  end subroutine

  subroutine Alloc_obs(Ltau)
    integer, intent(in) :: Ltau
    if (Ltau==1) then
      call setup_z2_obs(Obs_scal,latt,L1,L2,cell%N_coord,bonds,.true.,displacement,Ltrot-2*Thtrot)
    else
      call setup_z2_obs(Obs_scal,latt,L1,L2,cell%N_coord,bonds,.true.,displacement)
    endif
    equal_time=size(Obs_scal)-merge(size(nh_tau),0,Ltau==1)
    probe_site=0
  end subroutine

  subroutine Obser(GR,Phase,Ntau,Mc_step_weight)
    complex(rk), intent(in) :: GR(Ndim,Ndim,N_FL),Phase
    integer, intent(in) :: Ntau
    real(rk), intent(in) :: Mc_step_weight
    integer :: status
    real(rk) :: gauss,inserted
    real(rk), allocatable :: work(:,:),hops(:,:,:),spin(:)
    real(rk) :: energies(3),density,x_mean(2),kinetic(2)
    call require(Ntau==Ltrot/2,'Expected a midpoint measurement')
    call measure_midpoint(z,bonds,Ham_g,[Ham_h_gt,Ham_h_lt],Dtau,real(GR(:,:,1),rk),energies,density, &
                          x_mean,kinetic)
    ! Cycle through sites without drawing any Monte Carlo random numbers.
    probe_site=mod(probe_site,Ndim)+1
    allocate(work(Ndim,Ndim))
    call evaluate_history(z,bonds,Ham_g,[Ham_h_gt,Ham_h_lt],Dtau,trial,inserted,work,status,gauss_site=probe_site, &
                          splitting=splitting,interval=get_Nwrap())
    call require(status==0,'Gauss insertion failed')
    gauss=exp(inserted-log_weight)
    call record_z2_obs(Obs_scal(:equal_time),latt,cell%N_coord,bonds,displacement,z(:,Ntau:Ntau+1),[Ham_h_gt,Ham_h_lt]*Dtau, &
                       real(GR(:,:,1),rk),energies(1),kinetic,x_mean,density,gauss,Phase,Mc_step_weight,status)
    call require(status==0,'Nonfinite midpoint measurement')
    if (size(Obs_scal)==equal_time) return
    allocate(hops(2,size(bonds,2),0:Ltrot-2*Thtrot),spin(0:Ltrot-2*Thtrot))
    call displaced_hops(z,bonds,Ham_g,Dtau,trial,Thtrot,Ltrot-2*Thtrot,splitting,get_Nwrap(),hops,spin,status)
    call require(status==0,'Time-displaced Green function failed')
    call record_displaced_obs(Obs_scal(equal_time+1:),cell%N_coord,z(:,Thtrot:Thtrot+1),[Ham_h_gt,Ham_h_lt]*Dtau, &
                              hops,spin,Phase,Mc_step_weight,status)
    call require(status==0,'Nonfinite time-displaced measurement')
  end subroutine
end submodule ham_Z2_NH_smod
