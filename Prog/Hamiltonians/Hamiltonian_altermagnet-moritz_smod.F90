!  Copyright (C) 2016 - 2023 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
submodule (Hamiltonian_main) ham_altermagnet_moritz_smod
  use real_altermagnet_mod, only: real_configure,real_active
  use real_measure_mod, only: measure_slice,measure_defect,correlations_mixed
  use Operator_mod
  use Lattices_v3
  use Predefined_Lattices
  use Predefined_Hoppings, only: Generic_hopping
  use Predefined_Int, only: Predefined_Int_U_MZ, Predefined_Int_U_SUN
  use Predefined_Trial, only: Predefined_TrialWaveFunction
  use WaveFunction_mod, only: WF_alloc
  use Predefined_Obs
  implicit none

  type, extends(ham_base) :: altermagnet
  contains
    procedure, nopass :: Ham_Set
    procedure, nopass :: Alloc_obs
    procedure, nopass :: Obser
    procedure, nopass :: ObserT
    procedure, nopass :: S0
#ifdef HDF5
    procedure, nopass :: write_parameters_hdf5
#endif
  end type

  !#PARAMETERS START# VAR_lattice
  character(len=64) :: Model = 'altermagnet-moritz'
  character(len=64) :: Lattice_type = 'Square'
  integer :: L1 = 6
  integer :: L2 = 6
  !#PARAMETERS END#

  !#PARAMETERS START# VAR_Model_Generic
  integer :: N_Phi = -1  ! -1 selects pi flux for the given size
  real(kind(0.d0)) :: Dtau = 0.1d0
  real(kind(0.d0)) :: Beta = 5.d0
  logical :: Real_Arithmetic = .true.  ! Real finite-temperature sequential sweeps
  logical :: Checkerboard = .false.  ! Symmetric plaquette splitting
  !logical :: Symm = .true.
  !logical :: Projector = .false.
  real(kind(0.d0)) :: Theta = 10.d0
  !#PARAMETERS END#

  !#PARAMETERS START# VAR_Altermagnet
  logical :: Mz = .true.  ! .true.: couple fields to the spin along Spin_axis, .false.: to the density
  character(len=64) :: Spin_axis = 'z'  ! Axis of the auxiliary field and of the point defect: z or x
  real(kind(0.d0)) :: Ham_h = 0.d0  ! Point defect exp(+-h m_1) on one time slice, m = 2 S along Spin_axis
  character(len=64) :: Trial = 'square'  ! Projector trial state: square, dimer or afm
  real(kind(0.d0)) :: Trial_delta = 0.01d0  ! Dimerization or staggered field of the trial state
  real(kind(0.d0)) :: Ham_T = 1.d0
  real(kind(0.d0)) :: Ham_U = 4.d0
  real(kind(0.d0)) :: Ham_T_AM = 0.d0
  !#PARAMETERS END#

  character(len=*), parameter :: coupling_name = "Ham_T_AM"
  complex(kind(0.d0)), allocatable :: kinetic(:,:,:)
  type(Lattice), target :: Latt
  type(Unit_cell), target :: Latt_unit
  integer, allocatable :: List(:,:), Invlist(:,:)
  integer :: Ns           ! Lattice sites. Ndim = 2 Ns when the x axis mixes both spins
  integer :: nt_defect    ! Time slice of the point defect
  logical :: mixed        ! Fields along x: one flavor (up sites, down sites)

contains
  module subroutine Ham_Alloc_altermagnet_moritz()
    allocate(altermagnet::ham)
  end subroutine

  subroutine set_bonds()
    call log_parameters(Ham_T_AM)
    ! Entries are ordered (up, down). The d-wave term reverses sign on y.
    call add_bond(1, 0, -Ham_T - [Ham_T_AM, -Ham_T_AM])
    call add_bond(0, 1, -Ham_T + [Ham_T_AM, -Ham_T_AM])
  end subroutine

#include "Hamiltonian_altermagnet-moritz_read_write_parameters.F90"
#include "altermagnet_common.inc"
end submodule
