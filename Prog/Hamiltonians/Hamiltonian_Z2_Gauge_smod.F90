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
!> This module defines the Hamiltonian and observables for the unconstrained Z2 lattice gauge
!> theory coupled to fermions (no Z2 matter field).
!--------------------------------------------------------------------



    submodule (Hamiltonian_main) ham_Z2_Gauge_smod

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
      Use Predefined_Obs
      Use Natural_Constants, only: Eps_small

      Implicit none
      
      type, extends(ham_base) :: ham_Z2_Gauge
      contains
        ! Set Hamiltonian-specific procedures
        procedure, nopass :: Ham_Set
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
        procedure, nopass :: Hamiltonian_set_nsigma
        procedure, nopass :: Overide_global_tau_sampling_parameters
        procedure, nopass :: S0
#ifdef HDF5
        procedure, nopass :: write_parameters_hdf5
#endif
      end type ham_Z2_Gauge

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = 'Z2_Gauge'  ! Possible Values: 'Z2_Gauge'
      Character (len=64) :: Lattice_type = 'Triangular'  ! Possible Values: 'Square', 'Triangular'
      Integer            :: L1 = 6   ! Length in direction a_1
      Integer            :: L2 = 6   ! Length in direction a_2
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_Z2_Gauge
      !Integer              :: N_SUN = 2
      real(Kind=Kind(0.d0)) :: ham_TZ2  = 1.d0   ! Hopping for orthogonal fermions (Z2 gauge hopping)
      real(Kind=Kind(0.d0)) :: Ham_chem = 0.d0   ! Chemical potential for fermions
      real(Kind=Kind(0.d0)) :: Ham_U    = 0.d0   ! Hubbard for fermions
      real(Kind=Kind(0.d0)) :: Ham_K    = 0.d0   ! Plaquette term for gauge fields
      real(Kind=Kind(0.d0)) :: Ham_g    = 1.d0   ! sigma^x-term for gauge fields (must be > 0)
      real(Kind=Kind(0.d0)) :: Dtau     = 0.1d0  ! Thereby Ltrot=Beta/dtau
      real(Kind=Kind(0.d0)) :: Beta     = 10.d0  ! Inverse temperature
      !logical              :: Projector = .false.  ! Whether the projective algorithm is used
      real(Kind=Kind(0.d0)) :: Theta    = 10.d0  ! Projection parameter
      Integer               :: N_part   = -1        ! Number of particles in trial wave function. If N_part < 0 -> N_part = L1*L2/2
      !#PARAMETERS END#
      
      Type (Lattice),        target :: Latt
      Type (Unit_cell),      target :: Latt_unit
      Type (Unit_cell),      target :: Latt_unit_flux   ! one orbital per plaquette type (flux correlator)
      Logical                :: One_dimensional
      Integer, allocatable   :: List(:,:), Invlist(:,:)  ! For orbital structure of Unit cell
      real (Kind=Kind(0.d0)) :: Zero = Eps_small

      !>    Storage for the Ising action
      Real (Kind=Kind(0.d0)) :: DW_Ising_tau(-1:1), DW_Ising_Space(-1:1), DW_Ising_Flux(-1:1,-1:1)

      !>    Geometry tables, filled by Setup_geometry (meaning of the indices is given there)
      Integer :: N_orient, N_ptype, N_edge, N_star
      Integer :: Pi_coef(3,3)     ! Sign rule of the starting pi-flux, used by s_pi
      Integer, allocatable :: Bond_op(:,:), Op_bond(:,:), Op_sites(:,:), Plaq_op(:,:,:)
      Integer, allocatable :: Bond_plaq(:,:,:), Star_op(:,:), Hub_op(:)
      Logical, parameter   :: Debug_geometry = .true.
      !>    Set by Ham_Trial if the pi-flux trial state is degenerate (bond modulation Trial_Delta applied)
      Logical              :: Trial_open_shell = .false.
      Real (Kind=Kind(0.d0)), parameter :: Trial_Delta = 0.01d0

    contains
      
      module Subroutine Ham_Alloc_Z2_Gauge
        allocate(ham_Z2_Gauge::ham)
      end Subroutine Ham_Alloc_Z2_Gauge

! Dynamically generated on compile time from parameters list.
! Supplies the subroutines read_parameters and write_parameters_hdf5.
#include "Hamiltonian_Z2_Gauge_read_write_parameters.F90"

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets the Hamiltonian.  Called by main.
!--------------------------------------------------------------------
      Subroutine Ham_Set

#if defined (MPI) || defined(TEMPERING)
          use mpi
#endif
          Implicit none

          integer :: nf, unit_info
          Character (len=64) :: file_info
          
#ifdef MPI
          Integer        :: ierr
          Integer        :: Isize, Irank, igroup, irank_g, isize_g
          CALL MPI_COMM_SIZE(MPI_COMM_WORLD,ISIZE,IERR)
          CALL MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,IERR)
          call MPI_Comm_rank(Group_Comm, irank_g, ierr)
          call MPI_Comm_size(Group_Comm, isize_g, ierr)
          igroup           = irank/isize_g
          !if ( irank_g == 0 )   write(6,*) "Mpi Test", igroup, isize_g
#endif

          ! From dynamically generated file "Hamiltonian_Z2_Gauge_read_write_parameters.F90"
          call read_parameters()

          if ( str_to_upper(Model) /= "Z2_GAUGE" ) then
             Write(error_unit,*) "Ham_set: Model not yet implemented!"
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If ( str_to_upper(Lattice_type) /= "SQUARE" .and. str_to_upper(Lattice_type) /= "TRIANGULAR" ) then
             Write(error_unit,*) "Ham_set: Z2_Gauge is only implemented for Square and Triangular lattices"
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If ( mod(L1,2) /= 0 .or. mod(L2,2) /= 0 ) then
             Write(error_unit,*) "Ham_set: L1 and L2 must be even"
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If ( Ham_g <= 0.d0 ) then
             Write(error_unit,*) "Ham_set: Ham_g must be > 0"
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          N_FL = 1

          Call Ham_latt
          if (N_part < 0) N_part = L1*L2/2

          Call Ham_hop
          Ltrot = nint(beta/dtau)
          Thtrot = 0
          if (Projector) Thtrot = nint(theta/dtau)
          Ltrot = Ltrot+2*Thtrot

          Call Setup_geometry

          call Ham_V

          if (Projector) Call Ham_Trial()

#if defined(MPI)
           If (irank_g == 0 ) then
#endif
              File_info = "info"
#if defined(TEMPERING)
              write(File_info,'(A,I0,A)') "Temp_",igroup,"/info"
#endif
              Open(newunit=unit_info, file=file_info, status="unknown", position="append")
              Write(unit_info,*) '====================================='
              Write(unit_info,*) 'Model is      : Z2_Gauge'
              Write(unit_info,*) 'Lattice is    : ', Lattice_type
              Write(unit_info,*) 'L1, L2        : ', L1, L2
              Write(unit_info,*) '# of orbitals : ', Ndim
              if (Projector) then
                 Write(unit_info,*) 'Projective version'
                 Write(unit_info,*) 'Theta         : ', Theta
                 Write(unit_info,*) 'Tau_max       : ', beta
                 Write(unit_info,*) '# of particles: ', N_part
              else
                 Write(unit_info,*) 'Finite temperture version'
                 Write(unit_info,*) 'Beta          : ', Beta
              endif
              Write(unit_info,*) 'dtau,Ltrot    : ', dtau,Ltrot
              Write(unit_info,*) 'N_SUN         : ', N_SUN
              Write(unit_info,*) 'N_FL          : ', N_FL
              Write(unit_info,*) 't_Z2          : ', Ham_TZ2
              Write(unit_info,*) 'g_Z2          : ', Ham_g
              Write(unit_info,*) 'K_Gauge       : ', Ham_K
              Write(unit_info,*) 'Ham_chem      : ', Ham_chem
              Write(unit_info,*) 'Ham_U         : ', Ham_U
              if (Projector) then
                 Do nf = 1,N_FL
                    Write(unit_info,*) 'Degen of right trial wave function: ', WF_R(nf)%Degen
                    Write(unit_info,*) 'Degen of left  trial wave function: ', WF_L(nf)%Degen
                 enddo
                 if (Trial_open_shell) Write(unit_info,*) 'Warning: open-shell trial state, bond modulation Delta = ', Trial_Delta
              endif
              close(unit_info)
#if defined(MPI)
           endif
#endif
         end Subroutine Ham_Set

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets  the  Lattice
!--------------------------------------------------------------------
        Subroutine Ham_Latt

          Use Predefined_Lattices

          Implicit none
          ! Use predefined stuctures or set your own lattice.
          If ( L1 == 1 .or. L2 == 1 ) then
             Write(error_unit,*) 'Ham_Latt: One dimensional systems are not included '
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          Call Predefined_Latt(Lattice_type, L1,L2,Ndim, List,Invlist,Latt,Latt_Unit)


        end Subroutine Ham_Latt

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets  the Hopping
!--------------------------------------------------------------------
        Subroutine Ham_Hop

          Implicit none


          Type (Hopping_Matrix_type), Allocatable :: Hopping_Matrix(:)

          Real (Kind=Kind(0.d0) ), allocatable :: Ham_T_vec(:), Ham_Tperp_vec(:), Ham_Chem_vec(:), Phi_X_vec(:),&
               &                                  Phi_Y_vec(:),  Ham_T2_vec(:),  Ham_Lambda_vec(:)
          Integer, allocatable ::   N_Phi_vec(:)

          Logical ::  Bulk = .False.,  Checkerboard = .False.

          Allocate (Ham_T_vec(N_FL), Ham_T2_vec(N_FL), Ham_Tperp_vec(N_FL), Ham_Chem_vec(N_FL), &
               &    Phi_X_vec(N_FL), Phi_Y_vec(N_FL), N_Phi_vec(N_FL), Ham_Lambda_vec(N_FL) )

          ! Here we consider no N_FL  dependence of the hopping parameters.
          Ham_T_vec      = 0.d0
          Ham_Tperp_vec  = 0.d0
          Ham_Chem_vec   = Ham_Chem
          Phi_X_vec      = 0.d0
          Phi_Y_vec      = 0.d0
          Ham_T2_vec     = 0.d0
          Ham_Lambda_vec = 0.d0
          N_Phi_vec      = 0

          select case (str_to_upper(Lattice_type))
          case ("SQUARE")
             Call  Set_Default_hopping_parameters_square(Hopping_Matrix,Ham_T_vec, Ham_Chem_vec, Phi_X_vec, Phi_Y_vec, &
                  &                                      Bulk, N_Phi_vec, N_FL, List, Invlist, Latt, Latt_unit )
          case ("TRIANGULAR")
             Call  Set_Default_hopping_parameters_triangular(Hopping_Matrix,Ham_T_vec, Ham_Chem_vec, Phi_X_vec, Phi_Y_vec, &
                  &                                      Bulk, N_Phi_vec, N_FL, List, Invlist, Latt, Latt_unit )
          end select
          Call  Predefined_Hoppings_set_OPT(Hopping_Matrix,List,Invlist,Latt,  Latt_unit,  Dtau, Checkerboard, Symm, OP_T )

          Deallocate (Ham_T_vec, Ham_T2_vec, Ham_Tperp_vec, Ham_Chem_vec, Phi_X_vec, Phi_Y_vec, &
               &                                   N_Phi_vec,  Ham_Lambda_vec )


        end Subroutine Ham_Hop
!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets the interaction
!--------------------------------------------------------------------
        Subroutine Ham_V

          Use Predefined_Int
          Implicit none

          Integer :: nf, I, nc, N_Field_type, N_ops

          N_ops = size(Op_bond,1)
          Allocate(Op_V(N_ops, N_FL))

          Do nc = 1, N_ops
             N_Field_type = Op_bond(nc,3)
             select case (N_Field_type)
             case (3 ) ! Hubbard
                I = Op_bond(nc,1)
                do nf = 1,N_FL
                   Call Predefined_Int_U_SUN( OP_V(nc,nf), I, N_SUN, DTAU, Ham_U  )
                enddo
             case (1 ) ! Z2_Gauge
                do nf = 1,N_FL
                   Call Predefined_Int_Ising_SUN( OP_V(nc,nf), Op_sites(nc,1), Op_sites(nc,2), DTAU, -Ham_TZ2  )
                enddo
             end select
          end Do

        end Subroutine Ham_V

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets the trial wave function
!--------------------------------------------------------------------
        Subroutine Ham_Trial()

          Use Predefined_Trial
          Use Natural_Constants, only: pi

          Implicit none
          
          Integer                              :: nf, I, J, nc, n, pass
          Real (Kind=Kind(0.d0)), allocatable  :: H0(:,:),  U0(:,:), E0(:)
          Real (Kind=Kind(0.d0))               :: amp, Degen

          Allocate(WF_L(N_FL),WF_R(N_FL))
          do nf=1,N_FL
             Call WF_alloc(WF_L(nf),Ndim,N_part)
             Call WF_alloc(WF_R(nf),Ndim,N_part)
          enddo

          Allocate(H0(Ndim,Ndim),  U0(Ndim, Ndim),  E0(Ndim) )
          ! Pass 1: pure pi-flux H_T; pass 2 (only if open shell): bond modulation Delta
          Trial_open_shell = .false.
          Do pass = 1,2
             amp = 0.d0
             if (pass == 2) amp = Trial_Delta
             H0 = 0.d0; U0 = 0.d0;  E0=0.d0
             Do nc = 1,size(Op_bond,1)
                If (Op_bond(nc,3) /= 1) cycle     ! gauge bonds only
                I = Op_sites(nc,1);  J = Op_sites(nc,2)
                H0(I,J) = -Ham_TZ2*s_pi(nc)*(1.d0 + amp*cos(Pi*real(Latt%list(I,1) + Latt%list(I,2),Kind(0.d0))))
                H0(J,I) = H0(I,J)
             Enddo
             Call  Diag(H0,U0,E0)
             Degen = E0(N_part+1) - E0(N_part)
             If (pass == 1 .and. Degen >= 1.d-6) exit
             If (pass == 1) Trial_open_shell = .true.
          Enddo

          Do nf = 1,N_FL
             do n=1,N_part
                do I=1,Ndim
                   WF_L(nf)%P(I,n)=U0(I,n)
                   WF_R(nf)%P(I,n)=U0(I,n)
                enddo
             enddo
             WF_L(nf)%Degen = Degen
             WF_R(nf)%Degen = Degen
          enddo

          Deallocate(H0,  U0,  E0 )

        end Subroutine Ham_Trial
!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Single spin flip S0 ratio
!> @details
!> S0=exp(-S0(new))/exp(-S0(old)) where the new configuration correpsonds to the old one up to
!> a spin flip of Operator n on time slice nt
!> @details
!--------------------------------------------------------------------
        Real (Kind=Kind(0.d0)) function S0(n,nt,Hs_new)
          Implicit none
          Integer, Intent(IN) :: n,nt
          complex (Kind=Kind(0.d0)), Intent(In) :: Hs_new

          !Local
          Integer :: nt1, F1, F2

          !> Ratio for local spin-flip  of gauge field only.

          S0 = 1.d0
          If ( Abs(Ham_TZ2) > Zero ) then
             If (Op_bond(n,3) == 1 ) then
                If (Projector) then
                   if   (nt == Ltrot)  then
                      S0 = S0*DW_Ising_tau(nsigma%i(n,nt)*nsigma%i(n,nt-1))
                   elseif ( nt == 1 ) then
                      S0 = S0*DW_Ising_tau(nsigma%i(n,nt)*nsigma%i(n,nt+1))
                   else
                      S0 = S0*DW_Ising_tau(nsigma%i(n,nt)*nsigma%i(n,nt+1))*DW_Ising_tau(nsigma%i(n,nt)*nsigma%i(n,nt-1))
                   endif
                else
                   nt1 = nt +1
                   if (nt1 > Ltrot) nt1 = 1
                   S0 = S0*DW_Ising_tau(nsigma%i(n,nt)*nsigma%i(n,nt1))
                   nt1 = nt - 1
                   if (nt1 < 1  ) nt1 = Ltrot
                   S0 = S0*DW_Ising_tau(nsigma%i(n,nt)*nsigma%i(n,nt1))
                endif
                ! Magnetic flux terms of the two plaquettes containing bond n
                F1 = iFlux(Bond_plaq(n,1,1), nt, Bond_plaq(n,1,2))
                F2 = iFlux(Bond_plaq(n,2,1), nt, Bond_plaq(n,2,2))
                S0 = S0*DW_Ising_Flux(F1,F2)
             endif
          endif

        end function S0

!--------------------------------------------------------------------
!> @brief
!> Sets up the geometry tables and the Ising action. This is the only routine
!> that branches on Lattice_type.
!> @details
!>  Gauge bonds (I,o), o = 1..N_orient, go from I to J = I + a_o.
!>  Op_bond(nc,:)  = (I, o, field_type)   field_type 1 = gauge bond, 3 = Hubbard (o = 0)
!>  Op_sites(nc,:) = (I, J) end points of gauge bond nc (0 for Hubbard)
!>  Bond_op(I,o)   = nc of gauge bond (I,o)
!>  Plaq_op(I,p,e) = nc of edge e of plaquette (I,p), p = 1..N_ptype
!>  Bond_plaq(nc,k,:) = (I,p) of the k-th plaquette containing bond nc
!>  Star_op(I,k)   = nc of the k-th bond of the star of site I
!>  Hub_op(I)      = nc of the Hubbard field on site I
!>  Op_V order: all gauge bonds first, then Hubbard fields (if Ham_U /= 0).
!--------------------------------------------------------------------
        Subroutine Setup_geometry

          Integer :: Plaq_off(3,4,2), Star_off(3,6), BP_off(3,2,3), Bond_off(2,3)
          Integer :: nc, I, J, o, p, e, k, N_ops, n, n1, ofs(3)

          select case (str_to_upper(Lattice_type))
          case ("SQUARE")
             N_orient = 2;  N_ptype = 1;  N_edge = 4;  N_star = 4
             Bond_off(:,1) = [1,0];  Bond_off(:,2) = [0,1]
             ! Plaquette (I,1): (I,1), (I+a1,2), (I+a2,1), (I,2)
             Plaq_off(:,1,1) = [0,0,1];  Plaq_off(:,2,1) = [1,0,2]
             Plaq_off(:,3,1) = [0,1,1];  Plaq_off(:,4,1) = [0,0,2]
             ! Star of I: (I,1), (I,2), (I-a1,1), (I-a2,2)
             Star_off(:,1) = [0,0,1];  Star_off(:,2) = [0,0,2]
             Star_off(:,3) = [-1,0,1]; Star_off(:,4) = [0,-1,2]
             ! Bond (I,1) lies in plaquettes (I,1) and (I-a2,1); bond (I,2) in (I,1) and (I-a1,1)
             BP_off(:,1,1) = [0,0,1];  BP_off(:,2,1) = [0,-1,1]
             BP_off(:,1,2) = [0,0,1];  BP_off(:,2,2) = [-1,0,1]
             ! s_pi(I,o) = Pi_coef(o,1) * (-1)**(Pi_coef(o,2)*y + Pi_coef(o,3)*x)
             Pi_coef(1,:) = [ 1, 0, 0]
             Pi_coef(2,:) = [-1, 1, 1]
          case ("TRIANGULAR")
             N_orient = 3;  N_ptype = 2;  N_edge = 3;  N_star = 6
             Bond_off(:,1) = [1,0];  Bond_off(:,2) = [0,1];  Bond_off(:,3) = [-1,1]
             ! Up triangle (I,1): (I,1), (I,2), (I+a1,3)
             Plaq_off(:,1,1) = [0,0,1];  Plaq_off(:,2,1) = [0,0,2];  Plaq_off(:,3,1) = [1,0,3]
             ! Down triangle (I,2): (I+a1,2), (I+a2,1), (I+a1,3)
             Plaq_off(:,1,2) = [1,0,2];  Plaq_off(:,2,2) = [0,1,1];  Plaq_off(:,3,2) = [1,0,3]
             ! Star of I: (I,1), (I,2), (I,3), (I-a1,1), (I-a2,2), (I+a1-a2,3)
             Star_off(:,1) = [0,0,1];  Star_off(:,2) = [0,0,2];  Star_off(:,3) = [0,0,3]
             Star_off(:,4) = [-1,0,1]; Star_off(:,5) = [0,-1,2]; Star_off(:,6) = [1,-1,3]
             ! Bond (I,1): up(I), down(I-a2); (I,2): up(I), down(I-a1); (I,3): up(I-a1), down(I-a1)
             BP_off(:,1,1) = [0,0,1];  BP_off(:,2,1) = [0,-1,2]
             BP_off(:,1,2) = [0,0,1];  BP_off(:,2,2) = [-1,0,2]
             BP_off(:,1,3) = [-1,0,1]; BP_off(:,2,3) = [-1,0,2]
             ! s_pi(I,1) = (-1)^y, s_pi(I,2) = +1, s_pi(I,3) = -(-1)^y
             Pi_coef(1,:) = [ 1, 1, 0]
             Pi_coef(2,:) = [ 1, 0, 0]
             Pi_coef(3,:) = [-1, 1, 0]
          case default
             Write(error_unit,*) 'Setup_geometry: Lattice_type must be Square or Triangular'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          end select

          N_ops = 0
          If (Abs(Ham_TZ2) > Zero) N_ops = N_ops + Latt%N*N_orient   ! Z2 gauge fields
          If (Abs(Ham_U)   > Zero) N_ops = N_ops + Latt%N            ! Hubbard
          Allocate ( Op_bond(N_ops,3), Op_sites(N_ops,2), Bond_op(Latt%N,N_orient), &
               &     Plaq_op(Latt%N,N_ptype,N_edge), Bond_plaq(N_ops,2,2), Star_op(Latt%N,N_star), Hub_op(Latt%N) )
          Op_bond = 0;  Op_sites = 0;  Bond_op = 0;  Plaq_op = 0;  Bond_plaq = 0;  Star_op = 0;  Hub_op = 0

          nc = 0
          If (Abs(Ham_TZ2) > Zero) then
             Do I = 1,Latt%N
                Do o = 1,N_orient
                   nc = nc + 1
                   Bond_op(I,o)   = nc
                   Op_bond(nc,:)  = [I, o, 1]
                   Op_sites(nc,:) = [I, Latt%nnlist(I, Bond_off(1,o), Bond_off(2,o))]
                Enddo
             Enddo
             Do I = 1,Latt%N
                Do p = 1,N_ptype
                   Do e = 1,N_edge
                      ofs = Plaq_off(:,e,p)
                      Plaq_op(I,p,e) = Bond_op(Latt%nnlist(I,ofs(1),ofs(2)), ofs(3))
                   Enddo
                Enddo
                Do k = 1,N_star
                   ofs = Star_off(:,k)
                   Star_op(I,k) = Bond_op(Latt%nnlist(I,ofs(1),ofs(2)), ofs(3))
                Enddo
                Do o = 1,N_orient
                   Do k = 1,2
                      ofs = BP_off(:,k,o)
                      Bond_plaq(Bond_op(I,o),k,:) = [Latt%nnlist(I,ofs(1),ofs(2)), ofs(3)]
                   Enddo
                Enddo
             Enddo
          Endif

          If (Abs(Ham_U) > Zero) then
             Do I = 1,Latt%N
                nc = nc + 1
                Op_bond(nc,:) = [I, 0, 3]
                Hub_op(I)     = nc
             Enddo
          Endif

          DW_Ising_tau = 1.d0
          If (Ham_g > Zero ) then
             DW_Ising_tau  ( 1) = tanh(Dtau*Ham_g)
             DW_Ising_tau  (-1) = 1.D0/DW_Ising_tau(1)
          endif
          DO n = -1,1,2
             do n1 = -1,1,2
                DW_Ising_Flux(n,n1) = exp( Dtau*Ham_K*(dble(n) +  dble(n1) ))/ exp(  -Dtau*Ham_K*(dble(n) +  dble(n1) ))
             enddo
          enddo

          If (Debug_geometry .and. Abs(Ham_TZ2) > Zero) Call Test_geometry

        End Subroutine Setup_geometry

!--------------------------------------------------------------------
!> @brief
!> Starting pi-flux value (+1 or -1) of gauge bond nc, see Setup_geometry for Pi_coef.
!--------------------------------------------------------------------
        Pure Real (Kind=Kind(0.d0)) Function s_pi(nc)

          Integer, Intent(In) :: nc
          Integer :: I, o, par

          I   = Op_bond(nc,1)
          o   = Op_bond(nc,2)
          par = modulo( Pi_coef(o,2)*Latt%list(I,2) + Pi_coef(o,3)*Latt%list(I,1), 2 )
          s_pi = Real( Pi_coef(o,1)*(1-2*par), Kind(0.d0) )

        End Function s_pi

!--------------------------------------------------------------------
!> @brief
!> Self-test of the geometry tables (switched by Debug_geometry). Terminates on failure.
!--------------------------------------------------------------------
        Subroutine Test_geometry

          Integer :: nc, I, p, e, k, N_gauge, nerr, cnt_p, cnt_s, Fl, Ftot, ex
          Integer, allocatable :: sc(:)

          N_gauge = Latt%N*N_orient
          nerr = 0
          allocate(sc(N_gauge))

          ! (1) every gauge op lies in exactly 2 plaquettes and 2 stars; Bond_plaq agrees with Plaq_op
          Do nc = 1,N_gauge
             cnt_p = count(Plaq_op == nc)
             cnt_s = count(Star_op == nc)
             if (cnt_p /= 2 .or. cnt_s /= 2) then
                nerr = nerr + 1
                Write(error_unit,*) 'gauge op ', nc, ' in plaquettes/stars: ', cnt_p, cnt_s
             endif
             Do k = 1,2
                I = Bond_plaq(nc,k,1)
                p = Bond_plaq(nc,k,2)
                if (.not. any(Plaq_op(I,p,:) == nc)) then
                   nerr = nerr + 1
                   Write(error_unit,*) 'Bond_plaq inconsistent for op ', nc, ' plaquette ', I, p
                endif
             Enddo
             if (Bond_plaq(nc,1,1) == Bond_plaq(nc,2,1) .and. Bond_plaq(nc,1,2) == Bond_plaq(nc,2,2)) nerr = nerr + 1
          Enddo

          ! (2) pi-flux: F = -1 on type-1 plaquettes, +1 on type-2 (triangular down) plaquettes.
          ! (3) product of all plaquette fluxes is +1, for the pi-flux and for a deterministic pseudo-random configuration.
          Do k = 1,2
             Do nc = 1,N_gauge
                if (k == 1) then
                   sc(nc) = nint(s_pi(nc))
                else
                   sc(nc) = 1 - 2*mod(nc*(nc+3)/2, 2)
                endif
             Enddo
             Ftot = 1
             Do I = 1,Latt%N
                Do p = 1,N_ptype
                   Fl = 1
                   Do e = 1,N_edge
                      Fl = Fl*sc(Plaq_op(I,p,e))
                   Enddo
                   Ftot = Ftot*Fl
                   if (k == 1) then
                      ex = 1
                      if (p == 1) ex = -1
                      if (Fl /= ex) then
                         nerr = nerr + 1
                         Write(error_unit,*) 'pi-flux wrong on plaquette ', I, p, Fl
                      endif
                   endif
                Enddo
             Enddo
             if (Ftot /= 1) then
                nerr = nerr + 1
                Write(error_unit,*) 'product of plaquette fluxes is not +1, configuration ', k
             endif
          Enddo

          if (nerr > 0) then
             Write(error_unit,*) 'Geometry self-test FAILED, number of errors: ', nerr
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          deallocate(sc)
          Write(6,*) 'Geometry self-test passed'

        End Subroutine Test_geometry

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Specifiy the equal time and time displaced observables
!> @details
!--------------------------------------------------------------------

        Subroutine  Alloc_obs(Ltau)

          Implicit none
          Integer, Intent(In) :: Ltau
          Integer    ::  i, N, Nt, p, e, k, nc, J, dx, dy, nscal
          Integer    ::  dd(2)
          Real (Kind=Kind(0.d0)) :: c(2)
          Logical    :: found
          Character (len=64) ::  Filename
          Character (len=:), allocatable ::  Channel

          ! Scalar observables: Part, Kin, X, Flux (N_ptype), Flux_abs (N_ptype), Q, [Pot if Ham_U/=0]
          nscal = 6
          If ( Abs(Ham_U) > Zero ) nscal = 7
          Allocate ( Obs_scal(nscal) )
          Do I = 1,Size(Obs_scal,1)
             select case (I)
             case (1)
                N = 1;       Filename ="Part"
             case (2)
                N = 1;       Filename ="Kin"
             case (3)
                N = 1;       Filename ="X"
             case (4)
                N = N_ptype; Filename ="Flux"
             case (5)
                N = N_ptype; Filename ="Flux_abs"
             case (6)
                N = 1;       Filename ="Q"
             case (7)
                N = 1;       Filename ="Pot"
             case default
                Write(6,*) ' Error in Alloc_obs '
             end select
             Call Obser_Vec_make(Obs_scal(I),N,Filename)
          enddo

          ! Flux unit cell: one orbital per plaquette type, at the centroid of its corners.
          ! Every corner is the start or end point of two edges of the plaquette, so the mean of
          ! all edge end points is the centroid. Corner offsets come from the neighbour table of cell 1.
          Latt_unit_flux%Norb    = N_ptype
          Latt_unit_flux%N_coord = Latt_unit%N_coord
          Allocate ( Latt_unit_flux%Orb_pos_p(N_ptype,2) )
          Latt_unit_flux%Orb_pos_p = 0.d0
          If ( Abs(Ham_TZ2) > Zero ) then
             Do p = 1,N_ptype
                c = 0.d0
                Do e = 1,N_edge
                   nc = Plaq_op(1,p,e)
                   Do k = 1,2
                      J = Op_sites(nc,k)
                      found = .false.
                      Do dx = -1,1
                         Do dy = -1,1
                            If ( .not. found .and. Latt%nnlist(1,dx,dy) == J ) then
                               dd = [dx,dy]
                               found = .true.
                            endif
                         Enddo
                      Enddo
                      c = c + dd
                   Enddo
                Enddo
                c = c/(2.d0*N_edge)
                Latt_unit_flux%Orb_pos_p(p,:) = c(1)*Latt%a1_p + c(2)*Latt%a2_p
             Enddo
          Endif

          ! Equal time correlators: Green, SpinZ, Den (predefined), Pair, Flux, Q
          Allocate ( Obs_eq(6) )
          Nt = 1
          Channel = '--'
          Filename = "Green"; Call Obser_Latt_make(Obs_eq(1), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          Filename = "SpinZ"; Call Obser_Latt_make(Obs_eq(2), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          Filename = "Den";   Call Obser_Latt_make(Obs_eq(3), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          Filename = "Pair";  Call Obser_Latt_make(Obs_eq(4), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          Filename = "Flux";  Call Obser_Latt_make(Obs_eq(5), Nt, Filename, Latt, Latt_unit_flux, Channel, dtau)
          Filename = "Q";     Call Obser_Latt_make(Obs_eq(6), Nt, Filename, Latt, Latt_unit, Channel, dtau)

          If (Ltau == 1) then
             ! Time-displaced correlators: Green, SpinZ, Den (predefined), Pair
             Allocate ( Obs_tau(4) )
             Do I = 1,Size(Obs_tau,1)
                select case (I)
                case (1)
                   Channel = 'P' ; Filename ="Green"
                case (2)
                   Channel = 'PH'; Filename ="SpinZ"
                case (3)
                   Channel = 'PH'; Filename ="Den"
                case (4)
                   Channel = 'PH'; Filename ="Pair"
                case default
                   Write(6,*) ' Error in Alloc_obs '
                end select
                Nt = Ltrot+1-2*Thtrot
                If(Projector) Channel = 'T0'
                Call Obser_Latt_make(Obs_tau(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             enddo
          endif

        end Subroutine Alloc_obs

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Computes equal time observables
!> @details
!> @param [IN] Gr   Complex(:,:,:)
!> \verbatim
!>  Green function: Gr(I,J,nf) = <c_{I,nf } c^{dagger}_{J,nf } > on time slice ntau
!> \endverbatim
!> @param [IN] Phase   Complex
!> \verbatim
!>  Phase
!> \endverbatim
!> @param [IN] Ntau Integer
!> \verbatim
!>  Time slice
!> \endverbatim
!--------------------------------------------------------------------
        Subroutine Obser(GR,Phase,Ntau, Mc_step_weight)

          Implicit none

          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GR(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), Intent(IN) :: PHASE
          Integer, INTENT(IN)          :: Ntau
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight


          !Local
          Complex (Kind=Kind(0.d0)) :: GRC(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)) :: Zrho, Zkin, Zpot, Zq, ZP,ZS, Z1
          Real    (Kind=Kind(0.d0)) :: Fsum, Xsum
          Integer :: I,J, imj, nf, no, p, q, nc

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
          ZS = ZS*Mc_step_weight

          Do nf = 1,N_FL
             Do I = 1,Ndim
                Do J = 1,Ndim
                   GRC(I, J, nf) = -GR(J, I, nf)
                Enddo
                GRC(I, I, nf) = 1.D0 + GRC(I, I, nf)
             Enddo
          Enddo
          ! GRC(i,j,nf) = < c^{dagger}_{i,nf } c_{j,nf } >

          ! Count and average sign for every scalar observable
          Do I = 1,Size(Obs_scal,1)
             Obs_scal(I)%N         =  Obs_scal(I)%N + 1
             Obs_scal(I)%Ave_sign  =  Obs_scal(I)%Ave_sign + Real(ZS,kind(0.d0))
          Enddo

          ! Part = N_SUN sum_i <n_i>
          Zrho = cmplx(0.d0,0.d0, kind(0.D0))
          Do I = 1,Latt%N
             Zrho = Zrho + GRC(I,I,1)
          Enddo
          Obs_scal(1)%Obs_vec(1) = Obs_scal(1)%Obs_vec(1) + Zrho*dble(N_SUN)*ZP*ZS

          If ( Abs(Ham_TZ2) > Zero ) then
             ! Kin = -t N_SUN sum_b s_b <c^dag_i c_j + h.c.>; gauge bonds are the first N_bonds operators
             Zkin = cmplx(0.d0,0.d0, kind(0.D0))
             Do nc = 1,Latt%N*N_orient
                I = Op_sites(nc,1)
                J = Op_sites(nc,2)
                Zkin = Zkin + dble(nsigma%i(nc,Ntau)) * ( GRC(I,J,1) + GRC(J,I,1) )
             Enddo
             Zkin = -Ham_TZ2*dble(N_SUN)*Zkin
             Obs_scal(2)%Obs_vec(1) = Obs_scal(2)%Obs_vec(1) + Zkin*ZP*ZS

             ! X = average of sigma^x over all bonds
             Xsum = 0.d0
             Do I = 1,Latt%N
                Do no = 1,N_orient
                   Xsum = Xsum + sigma_x(I,no,Ntau)
                Enddo
             Enddo
             Obs_scal(3)%Obs_vec(1) = Obs_scal(3)%Obs_vec(1) + cmplx(Xsum/dble(Latt%N*N_orient),0.d0,kind(0.d0))*ZP*ZS

             ! Flux per plaquette type: signed average, and modulus of the signed average
             Do p = 1,N_ptype
                Fsum = 0.d0
                Do I = 1,Latt%N
                   Fsum = Fsum + dble(iFlux(I,Ntau,p))
                Enddo
                Obs_scal(4)%Obs_vec(p) = Obs_scal(4)%Obs_vec(p) + cmplx(Fsum/dble(Latt%N),0.d0,kind(0.d0))*ZP*ZS
                Obs_scal(5)%Obs_vec(p) = Obs_scal(5)%Obs_vec(p) + cmplx(abs(Fsum)/dble(Latt%N),0.d0,kind(0.d0))*ZP*ZS
             Enddo
          Endif

          ! Q = (1/N) sum_i (1 - 2 <n_i>)^N_SUN star_x(i)
          Zq = cmplx(0.d0,0.d0, kind(0.D0))
          Do I = 1,Latt%N
             Z1 = (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1))**N_SUN
             Zq = Zq + Z1*cmplx(star_sigma_x(I,Ntau),0.d0,kind(0.d0))
          Enddo
          Obs_scal(6)%Obs_vec(1) = Obs_scal(6)%Obs_vec(1) + Zq/dble(Latt%N)*ZP*ZS

          ! Pot = <U/N_SUN (sum_sigma (n_sigma - 1/2))^2>.
          ! Wick: <S^2> = N/4 + N(N-1) (g^2 - g + 1/4) with g = <n_sigma> = GRC(i,i)
          If ( Abs(Ham_U) > Zero ) then
             Zpot = cmplx(0.d0,0.d0, kind(0.D0))
             Do I = 1,Latt%N
                Z1   = GRC(I,I,1)
                Zpot = Zpot + Ham_U/dble(N_SUN) * ( dble(N_SUN)/4.d0 + dble(N_SUN*(N_SUN-1))*(Z1*Z1 - Z1 + 0.25d0) )
             Enddo
             Obs_scal(7)%Obs_vec(1) = Obs_scal(7)%Obs_vec(1) + Zpot*ZP*ZS
          Endif

          ! Equal time correlators: Green, SpinZ, Den (predefined)
          Call Predefined_Obs_eq_Green_measure  ( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(1) )
          Call Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(2) )
          Call Predefined_Obs_eq_Den_measure    ( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(3) )

          ! Pair: <Delta^dag_i Delta_j> = <c^dag_i c_j>^2 + <c^dag_j c_i>^2 (colour pair), no background
          Obs_eq(4)%N        = Obs_eq(4)%N + 1
          Obs_eq(4)%Ave_sign = Obs_eq(4)%Ave_sign + Real(ZS,kind(0.d0))
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj = Latt%imj(I,J)
                Z1  = GRC(I,J,1)**2 + GRC(J,I,1)**2
                Obs_eq(4)%Obs_Latt(imj,1,1,1) = Obs_eq(4)%Obs_Latt(imj,1,1,1) + Z1*ZP*ZS
             Enddo
          Enddo

          ! Flux correlator on the plaquette unit cell Latt_unit_flux
          Obs_eq(5)%N        = Obs_eq(5)%N + 1
          Obs_eq(5)%Ave_sign = Obs_eq(5)%Ave_sign + Real(ZS,kind(0.d0))
          If ( Abs(Ham_TZ2) > Zero ) then
             Do I = 1,Latt%N
                Do p = 1,N_ptype
                   Obs_eq(5)%Obs_Latt0(p) = Obs_eq(5)%Obs_Latt0(p) + cmplx(dble(iFlux(I,Ntau,p)),0.d0,kind(0.d0))*ZP*ZS
                   Do J = 1,Latt%N
                      imj = Latt%imj(I,J)
                      Do q = 1,N_ptype
                         Z1 = cmplx(dble(iFlux(I,Ntau,p)*iFlux(J,Ntau,q)),0.d0,kind(0.d0))
                         Obs_eq(5)%Obs_Latt(imj,1,p,q) = Obs_eq(5)%Obs_Latt(imj,1,p,q) + Z1*ZP*ZS
                      Enddo
                   Enddo
                Enddo
             Enddo
          Endif

          ! Q correlator (no matter factor); star_sigma_x_c is 1 for i==j
          Obs_eq(6)%N        = Obs_eq(6)%N + 1
          Obs_eq(6)%Ave_sign = Obs_eq(6)%Ave_sign + Real(ZS,kind(0.d0))
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj = Latt%imj(I,J)
                If ( I == J ) then
                   Z1 = cmplx(1.d0,0.d0,kind(0.d0))
                else
                   Z1 =   (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)) *  &
                        & (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(J,J,1)) +  &
                        &  cmplx(4.d0,0.d0,kind(0.d0)) * GRC(I,J,1)*GR(I,J,1)
                   Z1 = Z1**(N_SUN) * cmplx(star_sigma_x_c(I,J,Ntau),0.d0,kind(0.d0))
                endif
                Obs_eq(6)%Obs_Latt(imj,1,1,1) = Obs_eq(6)%Obs_Latt(imj,1,1,1) + Z1*ZP*ZS
             Enddo
             Z1 = (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1))**N_SUN
             Z1 = Z1 * cmplx(star_sigma_x(I,Ntau),0.d0,kind(0.d0))
             Obs_eq(6)%Obs_Latt0(1) = Obs_eq(6)%Obs_Latt0(1) + Z1*ZP*ZS
          Enddo

        end Subroutine Obser

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Computes time displaced  observables
!> @details
!> @param [IN] NT, Integer
!> \verbatim
!>  Imaginary time
!> \endverbatim
!> @param [IN] GT0, GTT, G00, GTT,  Complex(:,:,:)
!> \verbatim
!>  Green functions:
!>  GT0(I,J,nf) = <T c_{I,nf }(tau) c^{dagger}_{J,nf }(0  )>
!>  G0T(I,J,nf) = <T c_{I,nf }(0  ) c^{dagger}_{J,nf }(tau)>
!>  G00(I,J,nf) = <T c_{I,nf }(0  ) c^{dagger}_{J,nf }(0  )>
!>  GTT(I,J,nf) = <T c_{I,nf }(tau) c^{dagger}_{J,nf }(tau)>
!> \endverbatim
!> @param [IN] Phase   Complex
!> \verbatim
!>  Phase
!> \endverbatim
!-------------------------------------------------------------------
        Subroutine ObserT(NT,  GT0,G0T,G00,GTT, PHASE,Mc_step_weight)
          Implicit none

          Integer         , INTENT(IN) :: NT
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GT0(Ndim,Ndim,N_FL),G0T(Ndim,Ndim,N_FL),G00(Ndim,Ndim,N_FL),GTT(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          !Locals
          Complex (Kind=Kind(0.d0)) :: ZP, ZS, Z1
          Integer :: I, J, imj

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
          ZS = ZS*Mc_step_weight

          Call Predefined_Obs_tau_Green_measure  ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(1) )
          Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(2) )
          Call Predefined_Obs_tau_Den_measure    ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(3) )

          ! Pair: <Delta^dag_I(tau) Delta_J(0)> = <c^dag_I(tau) c_J(0)>^2 = G0T(J,I)^2, since <c^dag_x(tau) c_y(0)> = -G0T(y,x)
          If (NT == 0) then
             Obs_tau(4)%N        = Obs_tau(4)%N + 1
             Obs_tau(4)%Ave_sign = Obs_tau(4)%Ave_sign + Real(ZS,kind(0.d0))
          Endif
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj = Latt%imj(I,J)
                Z1  = G0T(J,I,1)**2
                Obs_tau(4)%Obs_Latt(imj,NT+1,1,1) = Obs_tau(4)%Obs_Latt(imj,NT+1,1,1) + Z1*ZP*ZS
             Enddo
          Enddo

        end Subroutine ObserT

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Returns the flux on a plaquette. I is the left-bottom corner.
!>
!--------------------------------------------------------------------
      Integer Function  iFlux(I,nt,ptype)

        Implicit none

        Integer, INTENT(IN) :: I,nt, ptype

        ! Local
        Integer :: e

        ! Product of the gauge fields around plaquette (I,ptype); see Setup_geometry
        iFlux = 1
        Do e = 1,N_edge
           iFlux = iFlux * nsigma%i(Plaq_op(I,ptype,e),nt)
        Enddo

      end Function iFlux

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> The user can set the initial field.
!>
!> @details
!> @param[OUT] Initial_field Real(:,:)
!> \verbatim
!>  Upon entry Initial_field is not allocated. If alloacted then it will contain the
!>  the initial field
!> \endverbatim
!--------------------------------------------------------------------
      Subroutine  Hamiltonian_set_nsigma(Initial_field)

        ! The user can set the initial configuration

        Implicit none

        Complex (Kind=Kind(0.d0)), allocatable, dimension(:,:), Intent(INOUT) :: Initial_field

        ! Local
        Integer :: I,nc, nt, N_ops

        N_ops = size(Op_bond,1)

        Allocate  (Initial_field(N_ops, Ltrot) )

        Initial_field = 0.d0
        If ( Abs(Ham_U) > Zero ) then
           do nt = 1,Ltrot
              do I = 1,Latt%N
                 nc = Hub_op(I)
                 Initial_field(nc,nt) = cmplx(1.D0, 0.d0,Kind(0.d0))
                 if ( ranf_wrap()  > 0.5D0 ) Initial_field(nc,nt)  = cmplx(-1.D0,0.d0,Kind(0.d0))
              enddo
           enddo
        endif
        If ( Abs(Ham_TZ2) > Zero ) then
           !  Start with a pi-flux state (gauge bonds are the first Latt%N*N_orient ops).
           Do nt = 1,Ltrot
              Do nc = 1, Latt%N*N_orient
                 Initial_field(nc,nt) = cmplx( s_pi(nc), 0.d0, Kind(0.d0) )
              Enddo
           Enddo
        endif

      end Subroutine Hamiltonian_set_nsigma

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> This routine allows to user to  determine the global_tau sampling parameters at run time
!> It is especially usefull if these parameters are dependent on other parameters.
!>
!> @details
!> \endverbatim
!--------------------------------------------------------------------
      Subroutine Overide_global_tau_sampling_parameters(Nt_sequential_start,Nt_sequential_end,N_Global_tau, N_Global_tau_MALA)

        Implicit none
        Integer, Intent(INOUT) :: Nt_sequential_start,Nt_sequential_end, N_Global_tau, N_Global_tau_MALA


        Nt_sequential_start = 1
        Nt_sequential_end   = size(Op_bond,1)
        N_Global_tau = 0

      end Subroutine Overide_global_tau_sampling_parameters



!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> This function returns the expectation value of the operator sigma_x_(i,i + a_n_orientation)  on time slice nt
!>
!>
!> @details
!> \endverbatim
!--------------------------------------------------------------------
      Real (Kind=Kind(0.d0)) function sigma_x(i,n_orientation,nt)

        Implicit none

        Integer, Intent(IN) ::  i, nt, n_orientation

        Real ( Kind =Kind(0.d0) ) :: X
        Integer :: F1, F2, nt1, nc

        sigma_x = 1.d0
        X     = 1.d0
        nt1   = nt + 1
        If (nt == Ltrot )  nt1 = 1
        If  (Abs(Ham_TZ2) > Zero ) then
           nc = Bond_op(i,n_orientation)
           X = X *  DW_Ising_tau( nsigma%i(nc,nt)*nsigma%i(nc,nt1) )
           F1 = iFlux(Bond_plaq(nc,1,1), nt, Bond_plaq(nc,1,2))
           F2 = iFlux(Bond_plaq(nc,2,1), nt, Bond_plaq(nc,2,2))
           X  = X * DW_Ising_Flux(F1,F2)
           sigma_x  = X
        endif

      end function sigma_x

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> This function returns the expectation value of the operator <star_sigma_x(i) >
!> where star_sigma_x(j) = sigma^x(i,i+a_x) sigma^x(i,i-a_x) sigma^x(i,i+a_y) sigma^x(i,i-a_y)
!>
!> @details
!> \endverbatim
!--------------------------------------------------------------------
      Real (Kind=Kind(0.d0)) function star_sigma_x(i,nt)

        Implicit none

        Integer, Intent(IN) ::  i, nt

        Real ( Kind =Kind(0.d0) ) :: X
        Integer :: k, nc, ntp1

        star_sigma_x = 1.d0
        If  (Abs(Ham_TZ2) > Zero ) then
           X     = 1.d0
           ntp1   = nt + 1
           If ( nt == Ltrot )  ntp1 = 1
           Do k = 1,N_star
              nc = Star_op(I,k)
              X = X * DW_Ising_tau( nsigma%i(nc,nt)*nsigma%i(nc,ntp1) )
           Enddo
           ! Flux remains invariant.
           star_sigma_x  = X
        endif

      end function star_sigma_x

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> This function returns the expectation value of the operator <star_sigma_x(i) * star_sigma_x(j) >
!> where star_sigma_x(j) = sigma^x(i,i+a_x) sigma^x(i,i-a_x) sigma^x(i,i+a_y) sigma^x(i,i-a_y)
!>
!> @details
!> \endverbatim
!--------------------------------------------------------------------
      Real (Kind=Kind(0.d0)) function star_sigma_x_c(i,j,nt)

        Implicit none

        Integer, Intent(IN) ::  i, j, nt

        Integer :: k, nc, nt1
        Real (Kind=Kind(0.d0)) :: X

        nt1 = nt + 1
        if ( nt == Ltrot ) nt1 = 1

        if ( I == J ) then
           star_sigma_x_c = 1.d0
        elseif ( Abs(Ham_TZ2) < Zero ) then
           star_sigma_x_c = 1.d0
        else
           ! Bonds in both stars are flipped twice and drop out.
           X = 1.d0
           Do k = 1,N_star
              nc = Star_op(I,k)
              X = X * DW_Ising_tau( nsigma%i(nc,nt)*nsigma%i(nc,nt1) )
           Enddo
           Do k = 1,N_star
              nc = Star_op(J,k)
              If ( .not. any(Star_op(I,:) == nc) ) X = X * DW_Ising_tau( nsigma%i(nc,nt)*nsigma%i(nc,nt1) )
           Enddo
           star_sigma_x_c = X
        endif

      end function star_sigma_x_c


      end submodule ham_Z2_Gauge_smod
