! SPDX-License-Identifier: GPL-3.0-or-later
! One physical Ising field per undirected bond, shared by both hoppings.
submodule (Hamiltonian_main) ham_Z2_smod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use Lattices_v3, only: Lattice, Unit_cell
  use Predefined_Lattices, only: Predefined_Latt
  use WaveFunction_mod, only: WF_alloc
  use Z2_observables_mod, only: setup_z2_obs,record_z2_obs
  use QMC_runtime_var
  use Z2_NH_model_mod, only: line_qr_interval, make_bonds, make_trial
  use Predefined_Int, only: Predefined_Int_Ising_SUN
  use Z2_bond_mod, only: bond_logdet, accept_line
  use Dense_projector_mod, only: dense_zero_weight
  use Random_Wrap, only: ranf_wrap
  use Control, only: Control_upgrade_Glob
  implicit none
  integer, parameter :: rk = kind(0.d0)
  type, extends(ham_base) :: ham_Z2
  contains
    procedure, nopass :: Ham_Set
    procedure, nopass :: Alloc_obs
    procedure, nopass :: Obser
    procedure, nopass :: Hamiltonian_set_nsigma
    procedure, nopass :: S0
    procedure, nopass :: projector_lines
#ifdef HDF5
    procedure, nopass :: write_parameters_hdf5
#endif
  end type

  !#PARAMETERS START# VAR_lattice
  character(len=64) :: Model = 'Z2'
  character(len=64) :: Lattice_type = 'Triangular'
  integer :: L1 = 3
  integer :: L2 = 3
  !#PARAMETERS END#

  !#PARAMETERS START# VAR_Z2
  !integer :: N_SUN = 2
  !logical :: Projector = .true.
  !logical :: Symm = .false.
  logical :: Worldline = .true.
  integer :: LineQR = 1
  integer :: N_part = -1   ! Explicit particles per spin
  real(kind=kind(0.d0)) :: Ham_g = 1.d0
  real(kind=kind(0.d0)) :: Ham_h = 1.d0
  real(kind=kind(0.d0)) :: Dtau = 0.1d0
  real(kind=kind(0.d0)) :: Theta = 1.d0
  !#PARAMETERS END#

  integer :: line_interval,probe_site
  integer, allocatable :: displacement(:,:)
  type(Lattice) :: latt
  type(Unit_cell) :: cell
  integer, allocatable :: bonds(:,:), z(:,:)
  real(rk), allocatable :: trial(:,:)
  real(rk) :: kink

contains
  module subroutine Ham_Alloc_Z2
    allocate(ham_Z2::ham)
  end subroutine
#include "Hamiltonian_Z2_read_write_parameters.F90"

  subroutine require(ok, message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message
    if (.not.ok) then
      write(error_unit,'(A)') 'Z2: '//message
      call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    endif
  end subroutine

  subroutine Ham_Set()
#ifdef MPI
    use mpi
    integer :: ierr
#endif
    integer, allocatable :: list(:,:), invlist(:,:)
    integer :: rank_id, status, unit_info, b
    real(rk) :: steps
    call read_parameters()
#ifdef TEMPERING
    call require(.false.,'Tempering and parallel parameter mode are unsupported')
#endif
    call require(str_to_upper(Model)=='Z2','Model must be Z2')
    call require(str_to_upper(Lattice_type)=='SQUARE' .or. str_to_upper(Lattice_type)=='TRIANGULAR', &
                 'Lattice_type must be Square or Triangular')
    call require(L1>=2 .and. L2>=2,'Require L1 and L2 >= 2')
    call require(real(L1,rk)*real(L2,rk)*6 <= real(huge(Ndim),rk),'Lattice exceeds index range')
    call require(N_part>=1 .and. N_part<=L1*L2,'Specify N_part between 1 and L1*L2 per spin')
    call require(N_SUN==2 .and. Projector .and. .not.Symm,'Require N_SUN=2, Projector=T, Symm=F')
    call require(all(ieee_is_finite([Ham_g,Ham_h,Dtau,Theta])),'Nonfinite g, h, Dtau or Theta')
    call require(Ham_h>=0 .and. Dtau>0 .and. Theta>0,'Require Ham_h >= 0 and Dtau, Theta > 0')
    steps=Theta/Dtau
    call require(steps>=0.5_rk .and. 2*steps<real(huge(Ltrot),rk),'Theta/Dtau out of range')
    Thtrot=nint(steps)
    call require(abs(real(Thtrot,rk)-steps)<=64*epsilon(steps)*max(1._rk,steps),'Theta/Dtau must be integral')
    Ltrot=2*Thtrot
    call require(get_Nwrap()>0 .and. get_Ltau()==0,'Require positive Nwrap and Ltau=0')
    call require(LineQR>=1,'LineQR must be positive')
    call require(Worldline .or. Ham_h>0,'Ham_h=0 requires Worldline=.true. for static gauge histories')
    call require(get_NSweep()>0 .and. get_NBin()>0,'Require positive NSweep and NBin')
    call require(get_LOBS_ST()==0 .and. get_LOBS_EN()==0,'Use default LOBS_ST=LOBS_EN=0 for midpoint')
    call require(get_sequential(),'Require Sequential=T')
    call require(.not.(get_Global_moves().or.get_Global_tau_moves()),'Disable Global_moves and Global_tau_moves')
    call require(.not.(get_Langevin().or.get_HMC()),'Disable Langevin and HMC')
    call require(.not.(get_Global_MALA_moves().or.get_Global_tau_MALA_moves().or.get_Sequential_MALA()), &
                 'Disable all MALA updates')

    call Predefined_Latt(Lattice_type,L1,L2,Ndim,list,invlist,latt,cell)
    call require(cell%Norb==1 .and. Ndim==L1*L2,'Invalid orbital mapping')
    call make_bonds(latt,cell%N_coord,bonds,status,invlist(:,1))
    call require(status==0,'Invalid bond geometry')
    line_interval=line_qr_interval(bonds,Ndim,Ham_g*Dtau,.false.,LineQR,Thtrot)
    N_FL=1
    kink=tanh(Dtau*Ham_h)
    call require(Ham_h==0._rk.or.kink>sqrt(tiny(1._rk)),'Positive h*Dtau too small for local S0 ratios')
    allocate(Op_T(0,1),Op_V(size(bonds,2),1),WF_L(1),WF_R(1))
    do b=1,size(bonds,2)
      call Predefined_Int_Ising_SUN(Op_V(b,1),bonds(1,b),bonds(2,b),Dtau,Ham_g)
    enddo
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
      open(newunit=unit_info,file='info',position='append',status='unknown')
      write(unit_info,*) 'Z2 Hermitian projector ',trim(Lattice_type),L1,L2
      write(unit_info,*) 'Sites, bonds, fields',Ndim,size(bonds,2),size(Op_V,1)
      write(unit_info,*) 'LineQR requested and effective',LineQR,line_interval
      write(unit_info,*) 'Worldline enabled',Worldline
      write(unit_info,*) 'Local Propose_S0',get_Propose_S0()
      write(unit_info,*) 'g, h, Dtau, Theta',Ham_g,Ham_h,Dtau,Theta
      write(unit_info,*) 'Slices, midpoint, sweeps/bin, bins',Ltrot,Thtrot,get_NSweep(),get_NBin()
      write(unit_info,*) 'Gauss +1, gauge |+x>, paired first N_part sites',N_part
      close(unit_info)
    endif
  end subroutine

  subroutine Hamiltonian_set_nsigma(Initial_field)
    complex(rk), allocatable, intent(inout) :: Initial_field(:,:)
    integer :: unit, ios
    logical :: exists_txt, exists_h5
    character(160) :: expected, actual
    ! ALF's text configuration lacks dimensions. Validate before reading it.
    write(expected,'(A,1X,A,5(1X,I0))') 'Z2_H_v1',trim(str_to_upper(Lattice_type)),L1,L2,N_part,size(bonds,2),Ltrot
    inquire(file='confin_0',exist=exists_txt)
    inquire(file='confin_0.h5',exist=exists_h5)
    if (exists_txt.or.exists_h5) then
      open(newunit=unit,file='confin_z2.meta',status='old',action='read',iostat=ios)
      call require(ios==0,'Missing confin_z2.meta for restart')
      read(unit,'(A)',iostat=ios) actual
      close(unit)
      call require(ios==0,'Unreadable confin_z2.meta')
      call require(expected==actual,'Incompatible checkpoint metadata')
    endif
    call write_metadata(expected)
    allocate(Initial_field(size(bonds,2),Ltrot))
    Initial_field=cmplx(1._rk,0._rk,kind=rk)
  end subroutine

  subroutine write_metadata(record)
#ifdef MPI
    use mpi
    integer :: rank_id, ierr
#endif
    character(*), intent(in) :: record
    integer :: unit
#ifdef MPI
    call MPI_Comm_rank(Group_Comm,rank_id,ierr)
    if (rank_id/=0) return
#endif
    open(newunit=unit,file='confout_z2.meta',status='replace',action='write')
    write(unit,'(A)') trim(record)
    close(unit)
  end subroutine

  ! Ratio of open-time transfer weights. The +X boundaries are constant.
  real(rk) function S0(n,nt,Hs_new)
    integer, intent(in) :: n,nt
    complex(rk), intent(in) :: Hs_new
    integer :: delta
    S0=1._rk
    if (Hs_new==nsigma%f(n,nt)) return
    if (Ham_h==0._rk) then
      S0=0._rk
      return
    endif
    delta=0
    if (nt>1) delta=delta+nsigma%i(n,nt)*nsigma%i(n,nt-1)
    if (nt<Ltrot) delta=delta+nsigma%i(n,nt)*nsigma%i(n,nt+1)
    S0=kink**delta
  end function

  subroutine projector_lines(changed)
    logical, intent(out) :: changed
    integer :: b,status
    real(rk) :: current,proposed,u
    logical :: accepted
    changed=.false.
    if (.not.allocated(z)) then
      call require(all(abs(real(nsigma%f,rk))==1._rk.and.aimag(nsigma%f)==0._rk),'Expected real Ising signs')
      allocate(z(size(bonds,2),Ltrot))
      if (Ham_h==0._rk) call require(all(nsigma%f(:,2:)==nsigma%f(:,:Ltrot-1)),'Kinks forbidden at h=0')
    endif
    if (.not.Worldline) return
    z=nint(real(nsigma%f,rk))
    call bond_logdet(bonds,z,Dtau*Ham_g,trial,current,status,line_interval)
    call require(status==0,'Invalid starting overlap')
    do b=1,size(bonds,2)
      if (ranf_wrap(0)>=0.5_rk) cycle
      z(b,:)=-z(b,:)
      call bond_logdet(bonds,z,Dtau*Ham_g,trial,proposed,status,line_interval)
      call require(status==0.or.status==dense_zero_weight,'Worldline factorization failed')
      accepted=.false.
      if (status==0) then
        do
          u=ranf_wrap(0)
          if (u>0._rk.and.u<1._rk) exit
        enddo
        ! One bond sign multiplies BOTH hopping directions. The whole
        ! line leaves every kink invariant and both colors are identical.
        accepted=accept_line(current,proposed,u)
      endif
      call Control_upgrade_Glob(accepted,real(Ltrot,rk))
      if (accepted) then
        current=proposed
        changed=.true.
      else
        z(b,:)=-z(b,:)
      endif
    enddo
    if (changed) nsigma%f=cmplx(z,0,kind=rk)
  end subroutine

  subroutine Alloc_obs(Ltau)
    integer, intent(in) :: Ltau
    call require(Ltau==0,'No time-displaced measurements')
    call setup_z2_obs(Obs_scal,latt,L1,L2,cell%N_coord,bonds,.false.,displacement)
    probe_site=0
  end subroutine

  subroutine Obser(GR,Phase,Ntau,Mc_step_weight)
    complex(rk), intent(in) :: GR(Ndim,Ndim,N_FL),Phase
    integer, intent(in) :: Ntau
    real(rk), intent(in) :: Mc_step_weight
    integer :: status
    real(rk) :: gauss,inserted
    real(rk) :: reference
    real(rk) :: values(4),field,sechx
    integer :: i,j,b,z1,z2
    call require(Ntau==Thtrot,'Expected a midpoint measurement')
    ! Insert H between the two half transverse-field transfers at the cut.
    values=0._rk
    sechx=2._rk*exp(-Dtau*Ham_h)/(1._rk+exp(-2._rk*Dtau*Ham_h))
    do b=1,size(bonds,2)
      i=bonds(1,b); j=bonds(2,b)
      z1=nsigma%i(b,Ntau); z2=nsigma%i(b,Ntau+1)
      field=0.5_rk*(z1+z2)*sechx
      values(2)=values(2)-2._rk*Ham_g*field*real(GR(j,i,1)+GR(i,j,1),rk)
      if (z1==z2) then
        values(3)=values(3)-Ham_h*kink
      else
        values(3)=values(3)-Ham_h/kink
      endif
    enddo
    values(1)=values(2)+values(3)
    do i=1,Ndim
      values(4)=values(4)+2._rk*(1._rk-real(GR(i,i,1),rk))/Ndim
    enddo
    ! Cycle through sites without drawing any Monte Carlo random numbers.
    probe_site=mod(probe_site,Ndim)+1
    ! Use the instantaneous fields on each ALF pass, including local-only runs.
    z=nint(real(nsigma%f,rk))
    call bond_logdet(bonds,z,Dtau*Ham_g,trial,reference,status)
    call require(status==0,'Gauss denominator failed')
    call bond_logdet(bonds,z,Dtau*Ham_g,trial,inserted,status,gauss_site=probe_site)
    call require(status==0,'Gauss insertion failed')
    gauss=exp(2._rk*(inserted-reference))
    call record_z2_obs(Obs_scal,latt,cell%N_coord,bonds,displacement,z(:,Ntau:Ntau+1),Ham_h*Dtau, &
                       real(GR(:,:,1),rk),values,gauss,Phase,Mc_step_weight,status)
    call require(status==0,'Nonfinite midpoint measurement')
  end subroutine
end submodule ham_Z2_smod
