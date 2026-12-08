!  Copyright (C) 2022 The ALF project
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
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Unconstrained Z2 gauge theory coupled to spin-1/2 fermions on the triangular lattice,
!>
!>   H = t sum_b Z_b K_b - h sum_b X_b ,   K_b = sum_sigma ( c^dag_{i,sigma} c_{j,sigma} + h.c. ),
!>
!> following W. Kennedy, J. C. Inacio, F. F. Assaad, arXiv:2611.16988, Appendix B.
!> Each bond b carries an Ising field s_b(tau) (Z eigenvalue); the transverse field h generates the
!> Ising coupling in imaginary time, J = -1/2 ln tanh(Dtau h).
!>
!> Operator layout in Op_V(:,1):
!>   1 .. N_bonds                : bond operators exp(-Dtau t s_b K_b)        (type 1)
!>   N_bonds+1 .. N_bonds+Latt%N : theta_i fields of the Gauss-law projector  (type 3, only if Constraint)
!--------------------------------------------------------------------

    submodule (Hamiltonian_main) ham_Z2_Gauge_Tri_smod

      Use Operator_mod
      Use WaveFunction_mod
      Use Lattices_v3
      Use MyMats
      Use Random_Wrap
      Use Files_mod
      Use Matrix
      Use Observables
      Use Fields_mod
      Use Predefined_Hoppings
      Use LRC_Mod

      Implicit none

      type, extends(ham_base) :: ham_Z2_Gauge_Tri
      contains
        ! Set Hamiltonian-specific procedures
        procedure, nopass :: Ham_Set
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
        procedure, nopass :: S0
        procedure, nopass :: Hamiltonian_set_nsigma
        procedure, nopass :: Global_move_tau
        procedure, nopass :: Overide_global_tau_sampling_parameters
#ifdef HDF5
        procedure, nopass :: write_parameters_hdf5
#endif
      end type ham_Z2_Gauge_Tri

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = 'Z2_Gauge_Tri'   ! Value not relevant
      Character (len=64) :: Lattice_type = 'Triangular'
      Integer            :: L1 = 4   ! Length in direction a_1 (must be even for the pi-flux trial state)
      Integer            :: L2 = 4   ! Length in direction a_2
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_Model_Generic
      !Integer              :: N_SUN        = 2        ! Number of colors
      !Integer              :: N_FL         = 1        ! Number of flavors
      real(Kind=Kind(0.d0)) :: Dtau         = 0.1d0    ! Thereby Ltrot=Beta/dtau
      real(Kind=Kind(0.d0)) :: Beta         = 5.d0     ! Inverse temperature
      !logical              :: Symm         = .false.  ! Whether symmetrization takes place
      !logical              :: Projector    = .false.  ! Whether the projective algorithm is used
      real(Kind=Kind(0.d0)) :: Theta        = 10.d0    ! Projection parameter
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_Z2_Gauge_Tri
      real(Kind=Kind(0.d0)) :: Ham_t         = 1.d0    ! Fermion hopping amplitude t in t*Z_b*K_b
      real(Kind=Kind(0.d0)) :: Ham_h         = 0.5d0   ! Transverse field h (must be > 0)
      real(Kind=Kind(0.d0)) :: Ham_chem      = 0.d0    ! Chemical potential (0 = half filling by symmetry)
      Integer               :: N_part        = -1      ! Particles per flavor in trial state; <0 -> Ndim/2
      real(Kind=Kind(0.d0)) :: Trial_eps     = 1.d-4   ! Weak perturbation if the pi-flux trial state is degenerate
      logical               :: Constraint    = .false. ! Impose Gauss law Q_i = +1 via projector
      Integer               :: N_theta_moves = -1      ! theta-flip attempts per visit of slice Ltrot; <0 -> 10*N_sites
      !#PARAMETERS END#

      Type (Lattice),       target :: Latt
      Type (Unit_cell),     target :: Latt_unit
      Type (Unit_cell),     target :: Latt_unit_flux   ! Norb=2: up / down triangle attached to each site
      Type (Hopping_Matrix_type), Allocatable :: Hopping_Matrix(:)
      Integer, allocatable :: List(:,:), Invlist(:,:)  ! For orbital structure of Unit cell

      !> Bond and plaquette bookkeeping
      Integer              :: N_bonds, N_ops
      Integer, allocatable :: Bond_list(:,:)   ! Bond_list(nb,1:3) = (I, J, orientation)
      Integer, allocatable :: Bond_of(:,:)     ! Bond_of(I,o) = nb
      Integer, allocatable :: Star(:,:)        ! Star(I,1:6) = bonds touching site I
      Integer, allocatable :: Tri_up(:,:), Tri_dn(:,:)  ! Bonds of up/down triangles attached to site I

      !> Ising action in imaginary time: DW_Ising_tau(x) = exp(-2 J x), x = product of the two spins on a link
      Real (Kind=Kind(0.d0)) :: DW_Ising_tau(-1:1)

      !> Copy of the theta fields at the previous call of Obser (Theta_flips observable)
      Real (Kind=Kind(0.d0)), allocatable :: Theta_saved(:)

    contains

      module Subroutine Ham_Alloc_Z2_Gauge_Tri
        allocate(ham_Z2_Gauge_Tri::ham)
      end Subroutine Ham_Alloc_Z2_Gauge_Tri

! Dynamically generated on compile time from parameters list.
! Supplies the subroutines read_parameters and write_parameters_hdf5.
#include "Hamiltonian_Z2_Gauge_Tri_read_write_parameters.F90"

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets the Hamiltonian
!--------------------------------------------------------------------
      Subroutine Ham_Set

#if defined (MPI) || defined(TEMPERING)
          Use mpi
#endif
          Use QMC_runtime_var, only: get_Global_tau_moves, get_Global_moves, get_Langevin, get_HMC, &
               &                     get_Sequential_MALA, get_Global_tau_MALA_moves, get_Global_MALA_moves
          Implicit none

          integer                :: ierr, nf, unit_info, I
          Character (len=64)     :: file_info


#ifdef MPI
          Integer        :: Isize, Irank, irank_g, isize_g, igroup
          Integer        :: STATUS(MPI_STATUS_SIZE)
          CALL MPI_COMM_SIZE(MPI_COMM_WORLD,ISIZE,IERR)
          CALL MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,IERR)
          call MPI_Comm_rank(Group_Comm, irank_g, ierr)
          call MPI_Comm_size(Group_Comm, isize_g, ierr)
          igroup           = irank/isize_g
#endif

          ! From dynamically generated file "Hamiltonian_Z2_Gauge_Tri_read_write_parameters.F90"
          call read_parameters()

          ! Setup the Bravais lattice
          call Ham_Latt

          ! Checks
          If ( str_to_upper(Lattice_type) /= "TRIANGULAR" ) then
             Write(error_unit,*) 'Ham_Set: Z2_Gauge_Tri is only implemented for Lattice_type = Triangular'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If ( N_FL /= 1 ) then
             Write(error_unit,*) 'Ham_Set: Z2_Gauge_Tri requires N_FL = 1 (spin is the color index N_SUN)'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If ( .not. ( Ham_h > 0.d0 ) ) then
             Write(error_unit,*) 'Ham_Set: Z2_Gauge_Tri requires Ham_h > 0'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If ( Projector .and. mod(L1,2) /= 0 ) then
             Write(error_unit,*) 'Ham_Set: the pi-flux trial state of Z2_Gauge_Tri requires even L1'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If (Constraint) then
             If ( .not. get_Global_tau_moves() ) then
                Write(error_unit,*) 'Ham_Set: Constraint = .true. requires Global_tau_moves = .true. (theta moves)'
                CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
             endif
             If ( get_Global_moves() .or. get_Langevin() .or. get_HMC() .or. get_Sequential_MALA() .or. &
                  & get_Global_tau_MALA_moves() .or. get_Global_MALA_moves() ) then
                Write(error_unit,*) 'Ham_Set: Constraint = .true. is incompatible with Global_moves, Langevin, HMC'
                Write(error_unit,*) '         and the MALA updates (the theta fields are discrete type-3 fields).'
                CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
             endif
             If ( N_theta_moves < 0 ) N_theta_moves = 10*Latt%N
          endif
          Do I = 1,Latt%N
             If ( Invlist(I,1) /= I ) then
                Write(error_unit,*) 'Ham_Set: unexpected orbital ordering (Invlist(I,1) /= I)'
                CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
             endif
          Enddo

          Ltrot  = nint(beta/dtau)
          Thtrot = 0
          if (Projector) Thtrot = nint(theta/dtau)
          Ltrot = Ltrot+2*Thtrot

          ! Bonds, stars and triangles
          call Setup_bonds

          ! Setup the hopping / single-particle part (chemical potential only)
          call Ham_Hop

          ! Setup the interaction.
          call Ham_V

          ! Setup the trial wave function, in case of a projector approach
          if (Projector) Call Ham_Trial()

          ! Ising action in imaginary time
          DW_Ising_tau( 1) = tanh(Dtau*Ham_h)
          DW_Ising_tau(-1) = 1.d0/DW_Ising_tau(1)
          DW_Ising_tau( 0) = 1.d0

#ifdef MPI
          If (Irank_g == 0) then
#endif
             File_info = "info"
#if defined(TEMPERING)
             write(File_info,'(A,I0,A)') "Temp_",igroup,"/info"
#endif
             Open(newunit=unit_info, file=file_info, status="unknown", position="append")
             Write(unit_info,*) '====================================='
             Write(unit_info,*) 'Model is      :  Z2_Gauge_Tri'
             Write(unit_info,*) 'Lattice is    : ', Lattice_type
             Write(unit_info,*) 'L1, L2        : ', L1, L2
             Write(unit_info,*) '# unit cells  : ', Latt%N
             Write(unit_info,*) '# of orbitals : ', Latt_unit%Norb
             Write(unit_info,*) '# of bonds    : ', N_bonds
             Write(unit_info,*) 'Symm. decomp  : ', Symm
             if (Projector) then
                Write(unit_info,*) 'Projective version'
                Write(unit_info,*) 'Theta         : ', Theta
                Write(unit_info,*) 'Tau_max       : ', beta
                Write(unit_info,*) '# of particles: ', N_part
             else
                Write(unit_info,*) 'Finite temperture version'
                Write(unit_info,*) 'Beta          : ', Beta
             endif
             Write(unit_info,*) 'dtau,Ltrot_eff: ', dtau,Ltrot
             Write(unit_info,*) 'N_SUN         : ', N_SUN
             Write(unit_info,*) 'N_FL          : ', N_FL
             Write(unit_info,*) 'Ham_t         : ', Ham_t
             Write(unit_info,*) 'Ham_h         : ', Ham_h
             Write(unit_info,*) 'Ham_chem      : ', Ham_chem
             Write(unit_info,*) 'J (tau)       : ', -0.5d0*log(tanh(Dtau*Ham_h))
             Write(unit_info,*) 'Constraint    : ', Constraint
             If (Constraint) then
                Write(unit_info,*) 'Gauss-law projector Q_i=+1 inserted after time slice Ltrot = ', Ltrot
                Write(unit_info,*) 'N_theta_moves : ', N_theta_moves
                If ( .not. Projector ) then
                   Write(unit_info,*) 'Dtau*Ham_h    : ', Dtau*Ham_h
                   Write(unit_info,*) 'WARNING: theta moves mix slowly when Dtau*Ham_h < 0.05'
                endif
             endif
             if (Projector) then
                Do nf = 1,N_FL
                   Write(unit_info,*) 'Degen of right trial wave function: ', WF_R(nf)%Degen
                   Write(unit_info,*) 'Degen of left  trial wave function: ', WF_L(nf)%Degen
                enddo
             endif
             Close(unit_info)
#ifdef MPI
          Endif
#endif
        end Subroutine Ham_Set

!--------------------------------------------------------------------
!> @brief
!> Sets the lattice
!--------------------------------------------------------------------
        Subroutine Ham_Latt

          Use Predefined_Lattices

          Implicit none

          Call Predefined_Latt(Lattice_type, L1, L2, Ndim, List, Invlist, Latt, Latt_Unit)

        end Subroutine Ham_Latt

!--------------------------------------------------------------------
!> @brief
!> Bond list, stars of the Gauss operators and elementary triangles.
!> Bond nb = 3*(I-1)+o connects I with I+a1 (o=1), I+a2 (o=2), I+a2-a1 (o=3).
!--------------------------------------------------------------------
        Subroutine Setup_bonds

          Implicit none

          Integer :: I, J, o, nb, n, Ia1
          Integer, allocatable :: N_star(:)

          N_bonds = 3*Latt%N
          N_ops   = N_bonds
          If (Constraint) N_ops = N_bonds + Latt%N

          Allocate ( Bond_list(N_bonds,3), Bond_of(Latt%N,3), Star(Latt%N,6), N_star(Latt%N) )
          Allocate ( Tri_up(Latt%N,3), Tri_dn(Latt%N,3) )

          Do I = 1,Latt%N
             Do o = 1,3
                select case (o)
                case (1)
                   J = Latt%nnlist(I, 1,0)
                case (2)
                   J = Latt%nnlist(I, 0,1)
                case (3)
                   J = Latt%nnlist(I,-1,1)
                end select
                nb = 3*(I-1) + o
                Bond_list(nb,1) = I
                Bond_list(nb,2) = J
                Bond_list(nb,3) = o
                Bond_of(I,o)    = nb
             Enddo
          Enddo

          N_star = 0
          Star   = 0
          Do nb = 1,N_bonds
             Do n = 1,2
                I = Bond_list(nb,n)
                N_star(I) = N_star(I) + 1
                If (N_star(I) > 6) then
                   Write(error_unit,*) 'Setup_bonds: more than 6 bonds touch site ', I
                   CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
                endif
                Star(I,N_star(I)) = nb
             Enddo
          Enddo
          Do I = 1,Latt%N
             If (N_star(I) /= 6) then
                Write(error_unit,*) 'Setup_bonds: site ', I, ' has ', N_star(I), ' bonds instead of 6'
                CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
             endif
          Enddo

          Do I = 1,Latt%N
             Ia1 = Latt%nnlist(I,1,0)
             Tri_up(I,1) = Bond_of(I,1)
             Tri_up(I,2) = Bond_of(I,2)
             Tri_up(I,3) = Bond_of(Ia1,3)
             Tri_dn(I,1) = Bond_of(Ia1,3)
             Tri_dn(I,2) = Bond_of(Latt%nnlist(I,0,1),1)
             Tri_dn(I,3) = Bond_of(Ia1,2)
          Enddo

          Deallocate (N_star)

        end Subroutine Setup_bonds

!--------------------------------------------------------------------
!> @brief
!> Sets the hopping: no hopping in Op_T (all hopping sits in the bond operators),
!> only the chemical potential.
!--------------------------------------------------------------------
        Subroutine Ham_Hop

          Implicit none

          Real (Kind=Kind(0.d0) ), allocatable :: Ham_T_vec(:), Ham_Chem_vec(:), Phi_X_vec(:), Phi_Y_vec(:)
          Integer, allocatable ::   N_Phi_vec(:)
          Logical ::  Bulk = .False.,  Checkerboard = .False.

          Allocate (Ham_T_vec(N_FL), Ham_Chem_vec(N_FL), Phi_X_vec(N_FL), Phi_Y_vec(N_FL), N_Phi_vec(N_FL) )

          Ham_T_vec      = 0.d0
          Ham_Chem_vec   = Ham_chem
          Phi_X_vec      = 0.d0
          Phi_Y_vec      = 0.d0
          N_Phi_vec      = 0

          Call  Set_Default_hopping_parameters_triangular(Hopping_Matrix, Ham_T_vec, Ham_Chem_vec, Phi_X_vec, Phi_Y_vec, &
               &                                          Bulk, N_Phi_vec, N_FL, List, Invlist, Latt, Latt_unit )
          Call  Predefined_Hoppings_set_OPT(Hopping_Matrix, List, Invlist, Latt, Latt_unit, Dtau, Checkerboard, Symm, OP_T )

          Deallocate (Ham_T_vec, Ham_Chem_vec, Phi_X_vec, Phi_Y_vec, N_Phi_vec )

        end Subroutine Ham_Hop

!--------------------------------------------------------------------
!> @brief
!> Sets the interaction: one Ising operator exp(-Dtau t s_b K_b) per bond.
!--------------------------------------------------------------------
        Subroutine Ham_V

          Use Predefined_Int
          Use Natural_Constants, only: pi
          Implicit none

          Integer :: nb, I, nc, nf

          Allocate(Op_V(N_ops, N_FL))
          Do nb = 1,N_bonds
             Call Predefined_Int_Ising_SUN( Op_V(nb,1), Bond_list(nb,1), Bond_list(nb,2), Dtau, Ham_t )
          Enddo

          ! Gauss-law projector: exp( i pi theta_I n_I ) on time slice Ltrot only. These operators must be
          ! the last entries of Op_V: they act last on slice Ltrot, i.e. at the boundary Ltrot -> 1.
          If (Constraint) then
             nf = 1
             Do I = 1,Latt%N
                nc = N_bonds + I
                Call Op_make(Op_V(nc,nf), 1)
                Op_V(nc,nf)%P(1)   = I
                Op_V(nc,nf)%O(1,1) = cmplx(1.d0, 0.d0, kind(0.d0))
                Op_V(nc,nf)%alpha  = cmplx(0.d0, 0.d0, kind(0.d0))
                Op_V(nc,nf)%g      = cmplx(0.d0, 0.d0, kind(0.d0))
                Op_V(nc,nf)%type   = 3
                Allocate(Op_V(nc,nf)%g_t(Ltrot))
                Op_V(nc,nf)%g_t        = cmplx(0.d0, 0.d0, kind(0.d0))
                Op_V(nc,nf)%g_t(Ltrot) = cmplx(0.d0, pi,   kind(0.d0))
                Call Op_set(Op_V(nc,nf))
             Enddo
          endif

        end Subroutine Ham_V

!--------------------------------------------------------------------
!> @brief
!> Trial wave function: ground state of a staggered pi-flux hopping on the triangular lattice
!> (product of eta around every up triangle = -1, around every down triangle = +1).
!--------------------------------------------------------------------
        Subroutine Ham_Trial()

          Use Natural_Constants, only: pi
          Implicit none

          Integer                              :: nf, I, J, n, nb, o, x, k
          Real (Kind=Kind(0.d0)), allocatable  :: H0(:,:), U0(:,:), E0(:), eta(:)
          Real (Kind=Kind(0.d0))               :: Degen, P_up, P_dn
          Integer                              :: unit_info

          If (N_part < 0) N_part = Ndim/2

          Allocate(WF_L(N_FL),WF_R(N_FL))
          do nf=1,N_FL
             Call WF_alloc(WF_L(nf),Ndim,N_part)
             Call WF_alloc(WF_R(nf),Ndim,N_part)
          enddo

          Allocate( eta(N_bonds) )
          Do nb = 1,N_bonds
             I = Bond_list(nb,1)
             o = Bond_list(nb,3)
             x = modulo(Latt%list(I,1),2)
             eta(nb) = 1.d0
             If ( o /= 1 .and. x == 1 ) eta(nb) = -1.d0
          Enddo

          ! Check the flux pattern
          Do I = 1,Latt%N
             P_up = 1.d0; P_dn = 1.d0
             Do k = 1,3
                P_up = P_up*eta(Tri_up(I,k))
                P_dn = P_dn*eta(Tri_dn(I,k))
             Enddo
             If ( nint(P_up) /= -1 .or. nint(P_dn) /= 1 ) then
                Write(error_unit,*) 'Ham_Trial: wrong flux pattern at site ', I, P_up, P_dn
                CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
             endif
          Enddo

          Allocate(H0(Ndim,Ndim), U0(Ndim,Ndim), E0(Ndim))
          Call Build_trial_H0(0.d0)
          Call Diag(H0,U0,E0)
          Degen = E0(N_part+1) - E0(N_part)
          If ( Degen < 1.d-6 ) then
             Call Build_trial_H0(Trial_eps)
             Call Diag(H0,U0,E0)
             Open(newunit=unit_info, file="info", status="unknown", position="append")
             Write(unit_info,*) 'Trial state degenerate (', Degen, '); perturbed with Trial_eps = ', Trial_eps
             Degen = E0(N_part+1) - E0(N_part)
             Write(unit_info,*) 'New trial-state gap: ', Degen
             Close(unit_info)
          endif

          Do nf = 1,N_FL
             do n = 1,N_part
                do I = 1,Ndim
                   WF_L(nf)%P(I,n) = U0(I,n)
                   WF_R(nf)%P(I,n) = U0(I,n)
                enddo
             enddo
             WF_L(nf)%Degen = Degen
             WF_R(nf)%Degen = Degen
          enddo

          Deallocate(H0, U0, E0, eta)

        contains

          Subroutine Build_trial_H0(eps)
            Real (Kind=Kind(0.d0)), intent(in) :: eps
            Real (Kind=Kind(0.d0)) :: X1
            Integer :: nb1, I1, J1
            H0 = 0.d0
            Do nb1 = 1,N_bonds
               I1 = Bond_list(nb1,1)
               J1 = Bond_list(nb1,2)
               X1 = eta(nb1)
               If ( Bond_list(nb1,3) == 1 ) X1 = X1*(1.d0 + eps*cos(pi*real(Latt%list(I1,1),kind(0.d0))))
               H0(I1,J1) = H0(I1,J1) + X1
               H0(J1,I1) = H0(J1,I1) + X1
            Enddo
          end Subroutine Build_trial_H0

        end Subroutine Ham_Trial

!--------------------------------------------------------------------
!> @brief
!> theta_I in {0,1} of the Gauss-law projector (lives on time slice Ltrot).
!--------------------------------------------------------------------
        Integer function theta_of(I)
          Implicit none
          Integer, Intent(IN) :: I
          theta_of = nint(real(nsigma%f(N_bonds+I,Ltrot),kind(0.d0)))
        end function theta_of

!--------------------------------------------------------------------
!> @brief
!> Effective bond spin on time slice nt. At finite temperature with the constraint, the bond state on
!> slice Ltrot is twisted by prod_b X_b^{m_b}, m_b = theta_i + theta_j, so that
!> s_eff_b(Ltrot) = (-1)^{theta_i+theta_j} s_b(Ltrot). No twist in projective runs.
!--------------------------------------------------------------------
        Integer function s_eff(nb, nt)
          Implicit none
          Integer, Intent(IN) :: nb, nt
          s_eff = nsigma%i(nb,nt)
          If ( Constraint .and. .not. Projector .and. nt == Ltrot ) then
             If ( mod(theta_of(Bond_list(nb,1)) + theta_of(Bond_list(nb,2)), 2) == 1 ) s_eff = -s_eff
          endif
        end function s_eff

!--------------------------------------------------------------------
!> @brief
!> Product of the two bond spins on the imaginary-time link (nt, nt+1) (nt+1 -> 1 for nt = Ltrot).
!> The slice nt side enters through s_eff.
!--------------------------------------------------------------------
        Integer function link_prod(nb, nt)
          Implicit none
          Integer, Intent(IN) :: nb, nt
          Integer :: nt1
          nt1 = nt + 1
          If (nt1 > Ltrot) nt1 = 1
          link_prod = s_eff(nb,nt) * nsigma%i(nb,nt1)
        end function link_prod

!--------------------------------------------------------------------
!> @brief
!> Estimator of X_b on time slice nt: DW( s_eff_b(nt) * s_b(nt+1) ).
!> In projective runs the link above the last slice does not exist; the link below is used instead
!> (never needed inside the measurement window).
!--------------------------------------------------------------------
        Real (Kind=Kind(0.d0)) function x_est(nb, nt)
          Implicit none
          Integer, Intent(IN) :: nb, nt
          If ( Projector .and. nt >= Ltrot ) then
             x_est = DW_Ising_tau( link_prod(nb, Ltrot-1) )
          else
             x_est = DW_Ising_tau( link_prod(nb, nt) )
          endif
        end function x_est

!--------------------------------------------------------------------
!> @brief
!> Single spin flip S0 ratio: exp(-S0(new))/exp(-S0(old)) for flipping field n on slice nt.
!--------------------------------------------------------------------
        Real (Kind=Kind(0.d0)) function S0(n,nt,Hs_new)
          Implicit none
          Integer, Intent(IN) :: n,nt
          complex (Kind=Kind(0.d0)), Intent(In) :: Hs_new

          Integer :: nt_m

          S0 = 1.d0
          If ( n > N_bonds ) return

          nt_m = nt - 1
          If (nt_m < 1) nt_m = Ltrot
          If (Projector) then
             If ( nt < Ltrot ) S0 = S0*DW_Ising_tau( link_prod(n,nt) )
             If ( nt > 1     ) S0 = S0*DW_Ising_tau( link_prod(n,nt_m) )
          else
             S0 = DW_Ising_tau( link_prod(n,nt) ) * DW_Ising_tau( link_prod(n,nt_m) )
          endif

        end function S0

!--------------------------------------------------------------------
!> @brief
!> Initial field: one random +-1 per bond, constant in imaginary time.
!> With Constraint, every theta_I starts at a random 0 or 1. Starting from theta = 0 everywhere is
!> the unconstrained weight, and at finite T single theta flips (which twist the tau boundary of
!> 6 bonds at once) are accepted so rarely that theta would not relax. When Q_i = +1 dominates,
!> the theta distribution of the constrained ensemble is nearly uniform, so this starts close to
!> equilibrium; the bond spins then adapt to the twisted boundaries through sequential updates.
!--------------------------------------------------------------------
        Subroutine  Hamiltonian_set_nsigma(Initial_field)

          Implicit none
          Complex (Kind=Kind(0.d0)), allocatable, dimension(:,:), Intent(INOUT) :: Initial_field

          Integer :: nb, nt, I
          Real (Kind=Kind(0.d0)) :: X

          Allocate( Initial_field(N_ops, Ltrot) )
          Initial_field = cmplx(0.d0, 0.d0, kind(0.d0))
          Do nb = 1,N_bonds
             X = 1.d0
             If ( ranf_wrap() > 0.5d0 ) X = -1.d0
             Do nt = 1,Ltrot
                Initial_field(nb,nt) = cmplx(X, 0.d0, kind(0.d0))
             Enddo
          Enddo
          If (Constraint) then
             Do I = 1,Latt%N
                X = 0.d0
                If ( ranf_wrap() > 0.5d0 ) X = 1.d0
                Do nt = 1,Ltrot
                   Initial_field(N_bonds+I,nt) = cmplx(X, 0.d0, kind(0.d0))
                Enddo
             Enddo
          endif

        end Subroutine Hamiltonian_set_nsigma

!--------------------------------------------------------------------
!> @brief
!> Single theta flip on time slice Ltrot (Gauss-law projector). On all other slices no move is proposed.
!> S0_ratio: projective -> 1 (left bosonic trial state <+| is invariant under X);
!> finite T -> flipping theta_I negates the twisted link product of the 6 bonds of site I.
!--------------------------------------------------------------------
        Subroutine Global_move_tau(T0_Proposal_ratio, S0_ratio, &
             &                     Flip_list, Flip_length,Flip_value,ntau)

          Implicit none
          Real (Kind= kind(0.d0)),INTENT(OUT) :: T0_Proposal_ratio, S0_ratio
          Integer                ,INTENT(OUT) :: Flip_list(:)
          Complex (Kind= Kind(0.d0)),INTENT(out) :: Flip_value(:)
          Integer, INTENT(OUT) :: Flip_length
          Integer, INTENT(IN)    :: ntau

          Integer :: I, n, k

          If ( .not. Constraint .or. ntau /= Ltrot ) then
             Flip_length       = 0
             T0_Proposal_ratio = 0.d0
             S0_ratio          = 1.d0
             return
          endif

          I = nranf(Latt%N)
          n = N_bonds + I
          Flip_length   = 1
          Flip_list(1)  = n
          Flip_value(1) = cmplx(1.d0 - real(nsigma%f(n,ntau),kind(0.d0)), 0.d0, kind(0.d0))
          T0_Proposal_ratio = 1.d0

          S0_ratio = 1.d0
          If ( .not. Projector ) then
             Do k = 1,6
                S0_ratio = S0_ratio * DW_Ising_tau( link_prod(Star(I,k), Ltrot) )
             Enddo
          endif

        end Subroutine Global_move_tau

!--------------------------------------------------------------------
!> @brief
!> Sequential updates for the bond fields, global-tau moves only for the theta fields.
!--------------------------------------------------------------------
        Subroutine Overide_global_tau_sampling_parameters(Nt_sequential_start,Nt_sequential_end,N_Global_tau, N_Global_tau_MALA)

          Implicit none
          Integer, Intent(INOUT) :: Nt_sequential_start,Nt_sequential_end, N_Global_tau, N_Global_tau_MALA

          Nt_sequential_start = 1
          Nt_sequential_end   = N_bonds
          N_Global_tau        = 0
          If (Constraint) N_Global_tau = N_theta_moves
          N_Global_tau_MALA   = 0

        end Subroutine Overide_global_tau_sampling_parameters

!--------------------------------------------------------------------
!> @brief
!> Specifiy the equal time and time displaced observables
!--------------------------------------------------------------------
        Subroutine  Alloc_obs(Ltau)

          Implicit none
          !>  Ltau=1 if time displaced correlations are considered.
          Integer, Intent(In) :: Ltau
          Integer    ::  i, N, Nt, N_eq
          Character (len=64) ::  Filename
          Character (len=:), allocatable ::  Channel

          ! Scalar observables
          Allocate ( Obs_scal(10) )
          Do I = 1,Size(Obs_scal,1)
             select case (I)
             case (1)
                N = 1;   Filename = "Kin"
             case (2)
                N = 1;   Filename = "X"
             case (3)
                N = 1;   Filename = "Energy"
             case (4)
                N = 1;   Filename = "Part"
             case (5)
                N = 1;   Filename = "Parity"
             case (6)
                N = 1;   Filename = "Gauss"
             case (7)
                N = 1;   Filename = "Flux"
             case (8)
                N = 1;   Filename = "Double"
             case (9)
                N = 1;   Filename = "Theta"
             case (10)
                N = 1;   Filename = "Theta_flips"
             case default
                Write(6,*) ' Error in Alloc_obs '
             end select
             Call Obser_Vec_make(Obs_scal(I),N,Filename)
          enddo

          ! Unit cell for the flux correlations: orbital 1 = up triangle, 2 = down triangle
          Latt_unit_flux%Norb    = 2
          Latt_unit_flux%N_coord = 0
          Allocate( Latt_unit_flux%Orb_pos_p(2,2) )
          Latt_unit_flux%Orb_pos_p(1,:) =       (Latt%a1_p(:) + Latt%a2_p(:))/3.d0
          Latt_unit_flux%Orb_pos_p(2,:) = 2.d0*(Latt%a1_p(:) + Latt%a2_p(:))/3.d0

          ! Equal time correlators
          N_eq = 4
          If (N_SUN == 2) N_eq = 5
          Allocate ( Obs_eq(N_eq) )
          Do I = 1,Size(Obs_eq,1)
             Nt = 1
             Channel = '--'
             select case (I)
             case (1)
                Filename = "Green"
                Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             case (2)
                Filename = "SpinZ"
                Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             case (3)
                Filename = "Den"
                Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             case (4)
                Filename = "Flux"
                Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit_flux, Channel, dtau)
             case (5)
                Filename = "Pair"
                Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             case default
                Write(6,*) ' Error in Alloc_obs '
             end select
          enddo

          If (Ltau == 1) then
             ! Time-displaced correlators
             Allocate ( Obs_tau(3) )
             Do I = 1,Size(Obs_tau,1)
                select case (I)
                case (1)
                   Channel = 'P' ; Filename = "Green"
                case (2)
                   Channel = 'PH'; Filename = "SpinZ"
                case (3)
                   Channel = 'PH'; Filename = "Den"
                case default
                   Write(6,*) ' Error in Alloc_obs '
                end select
                Nt = Ltrot+1-2*Thtrot
                If(Projector) Channel = 'T0'
                Call Obser_Latt_make(Obs_tau(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             enddo
          endif

        End Subroutine Alloc_obs

!--------------------------------------------------------------------
!> @brief
!> Computes equal time observables
!-------------------------------------------------------------------
        subroutine Obser(GR,Phase,Ntau, Mc_step_weight)

          Use Predefined_Obs

          Implicit none

          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GR(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), Intent(IN) :: PHASE
          Integer,                   INTENT(IN) :: Ntau
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          !Local
          Complex (Kind=Kind(0.d0)), allocatable :: GRC(:,:,:)
          Complex (Kind=Kind(0.d0)) :: ZP, ZS, Zkin, Zpar, Zgauss, Zpart, Zdouble
          Real    (Kind=Kind(0.d0)) :: X_sum, X, F_sum, P_up, P_dn, Theta_sum, Flips
          Integer :: I, J, nf, nb, k, imj, no_I, no_J
          Real    (Kind=Kind(0.d0)), allocatable :: F_tri(:,:)

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))

          ZS = ZS*Mc_step_weight

          allocate(GRC(Ndim,Ndim,N_FL))

          Do nf = 1,N_FL
             Do I = 1,Ndim
                Do J = 1,Ndim
                   GRC(I, J, nf) = -GR(J, I, nf)
                Enddo
                GRC(I, I, nf) = 1.D0 + GRC(I, I, nf)
             Enddo
          Enddo
          ! GRC(i,j,nf) = < c^{dagger}_{i,nf } c_{j,nf } >

          ! Compute scalar observables.
          Do I = 1,Size(Obs_scal,1)
             Obs_scal(I)%N         =  Obs_scal(I)%N + 1
             Obs_scal(I)%Ave_sign  =  Obs_scal(I)%Ave_sign + Real(ZS,kind(0.d0))
          Enddo

          ! Kinetic energy and X
          Zkin  = cmplx(0.d0, 0.d0, kind(0.D0))
          X_sum = 0.d0
          Do nb = 1,N_bonds
             I = Bond_list(nb,1)
             J = Bond_list(nb,2)
             Zkin  = Zkin + real(s_eff(nb,Ntau),kind(0.d0)) * ( GRC(I,J,1) + GRC(J,I,1) )
             X_sum = X_sum + x_est(nb,Ntau)
          Enddo
          Zkin = Zkin * Ham_t * dble(N_SUN)
          Obs_scal(1)%Obs_vec(1) = Obs_scal(1)%Obs_vec(1) + Zkin * ZP*ZS
          Obs_scal(2)%Obs_vec(1) = Obs_scal(2)%Obs_vec(1) + X_sum/dble(N_bonds) * ZP*ZS
          Obs_scal(3)%Obs_vec(1) = Obs_scal(3)%Obs_vec(1) + (Zkin - Ham_h*X_sum) * ZP*ZS

          ! Site observables
          Zpart   = cmplx(0.d0, 0.d0, kind(0.D0))
          Zpar    = cmplx(0.d0, 0.d0, kind(0.D0))
          Zgauss  = cmplx(0.d0, 0.d0, kind(0.D0))
          Zdouble = cmplx(0.d0, 0.d0, kind(0.D0))
          Do I = 1,Latt%N
             Zpart = Zpart + GRC(I,I,1)
             Zpar  = Zpar  + (1.d0 - 2.d0*GRC(I,I,1))**N_SUN
             X = 1.d0
             Do k = 1,6
                X = X * x_est(Star(I,k),Ntau)
             Enddo
             Zgauss = Zgauss + (1.d0 - 2.d0*GRC(I,I,1))**N_SUN * X
             If (N_SUN == 2) Zdouble = Zdouble + GRC(I,I,1)**2
          Enddo
          Obs_scal(4)%Obs_vec(1) = Obs_scal(4)%Obs_vec(1) + Zpart  *dble(N_SUN)/dble(Latt%N) * ZP*ZS
          Obs_scal(5)%Obs_vec(1) = Obs_scal(5)%Obs_vec(1) + Zpar   /dble(Latt%N) * ZP*ZS
          Obs_scal(6)%Obs_vec(1) = Obs_scal(6)%Obs_vec(1) + Zgauss /dble(Latt%N) * ZP*ZS
          Obs_scal(8)%Obs_vec(1) = Obs_scal(8)%Obs_vec(1) + Zdouble/dble(Latt%N) * ZP*ZS

          ! Flux through up and down triangles
          F_sum = 0.d0
          Do I = 1,Latt%N
             P_up = 1.d0; P_dn = 1.d0
             Do k = 1,3
                P_up = P_up * real(s_eff(Tri_up(I,k),Ntau),kind(0.d0))
                P_dn = P_dn * real(s_eff(Tri_dn(I,k),Ntau),kind(0.d0))
             Enddo
             F_sum = F_sum + P_up + P_dn
          Enddo
          Obs_scal(7)%Obs_vec(1) = Obs_scal(7)%Obs_vec(1) + F_sum/dble(2*Latt%N) * ZP*ZS

          ! Theta fields of the Gauss-law projector
          Theta_sum = 0.d0
          Flips     = 0.d0
          If (Constraint) then
             If (.not. allocated(Theta_saved)) then
                Allocate(Theta_saved(Latt%N))
                Do I = 1,Latt%N
                   Theta_saved(I) = real(nsigma%f(N_bonds+I,Ltrot),kind(0.d0))
                Enddo
             endif
             Do I = 1,Latt%N
                X = real(nsigma%f(N_bonds+I,Ltrot),kind(0.d0))
                Theta_sum = Theta_sum + X
                If ( abs(X - Theta_saved(I)) > 0.5d0 ) Flips = Flips + 1.d0
                Theta_saved(I) = X
             Enddo
          endif
          Obs_scal(9 )%Obs_vec(1) = Obs_scal(9 )%Obs_vec(1) + Theta_sum/dble(Latt%N) * ZP*ZS
          Obs_scal(10)%Obs_vec(1) = Obs_scal(10)%Obs_vec(1) + Flips    /dble(Latt%N) * ZP*ZS

          ! Equal-time correlations
          Call Predefined_Obs_eq_Green_measure  ( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(1) )
          Call Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(2) )
          Call Predefined_Obs_eq_Den_measure    ( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(3) )

          ! Flux-flux correlations, F_1(I) = up triangle, F_2(I) = down triangle
          Allocate( F_tri(Latt%N,2) )
          Do I = 1,Latt%N
             P_up = 1.d0; P_dn = 1.d0
             Do k = 1,3
                P_up = P_up * real(s_eff(Tri_up(I,k),Ntau),kind(0.d0))
                P_dn = P_dn * real(s_eff(Tri_dn(I,k),Ntau),kind(0.d0))
             Enddo
             F_tri(I,1) = P_up
             F_tri(I,2) = P_dn
          Enddo
          Obs_eq(4)%N        = Obs_eq(4)%N + 1
          Obs_eq(4)%Ave_sign = Obs_eq(4)%Ave_sign + Real(ZS,kind(0.d0))
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj = Latt%imj(I,J)
                Do no_I = 1,2
                   Do no_J = 1,2
                      Obs_eq(4)%Obs_Latt(imj,1,no_I,no_J) = Obs_eq(4)%Obs_Latt(imj,1,no_I,no_J) + &
                           &                                F_tri(I,no_I)*F_tri(J,no_J) * ZP*ZS
                   Enddo
                Enddo
             Enddo
             Do no_I = 1,2
                Obs_eq(4)%Obs_Latt0(no_I) = Obs_eq(4)%Obs_Latt0(no_I) + F_tri(I,no_I) * ZP*ZS
             Enddo
          Enddo
          Deallocate( F_tri )

          ! s-wave pairing correlations <Delta^dag_I Delta_J> + <Delta_J Delta^dag_I>
          If (N_SUN == 2) then
             Obs_eq(5)%N        = Obs_eq(5)%N + 1
             Obs_eq(5)%Ave_sign = Obs_eq(5)%Ave_sign + Real(ZS,kind(0.d0))
             Do I = 1,Latt%N
                Do J = 1,Latt%N
                   imj = Latt%imj(I,J)
                   Obs_eq(5)%Obs_Latt(imj,1,1,1) = Obs_eq(5)%Obs_Latt(imj,1,1,1) + &
                        &                          ( GRC(I,J,1)**2 + GR(J,I,1)**2 ) * ZP*ZS
                Enddo
             Enddo
          endif

          deallocate(GRC)
        end Subroutine Obser

!--------------------------------------------------------------------
!> @brief
!> Computes time displaced  observables
!-------------------------------------------------------------------
        Subroutine ObserT(NT,  GT0,G0T,G00,GTT, PHASE,  Mc_step_weight)

          Use Predefined_Obs

          Implicit none

          Integer         , INTENT(IN) :: NT
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GT0(Ndim,Ndim,N_FL),G0T(Ndim,Ndim,N_FL),G00(Ndim,Ndim,N_FL),GTT(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          !Locals
          Complex (Kind=Kind(0.d0)) :: ZP, ZS

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
          ZS = ZS * Mc_step_weight

          Call Predefined_Obs_tau_Green_measure  ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(1) )
          Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(2) )
          Call Predefined_Obs_tau_Den_measure    ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(3) )

        end Subroutine OBSERT

    end submodule ham_Z2_Gauge_Tri_smod
