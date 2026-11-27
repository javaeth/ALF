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
      Logical                :: One_dimensional
      Integer, allocatable   :: List(:,:), Invlist(:,:)  ! For orbital structure of Unit cell
      real (Kind=Kind(0.d0)) :: Zero = Eps_small

      !>    Storage for the Ising action
      Real (Kind=Kind(0.d0)) :: DW_Ising_tau(-1:1), DW_Ising_Space(-1:1), DW_Ising_Flux(-1:1,-1:1)
      Integer, allocatable   :: Field_list(:,:,:), Field_list_inv(:,:)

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

          Call Setup_Ising_action_and_field_list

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

          Call  Set_Default_hopping_parameters_square(Hopping_Matrix,Ham_T_vec, Ham_Chem_vec, Phi_X_vec, Phi_Y_vec, &
               &                                      Bulk, N_Phi_vec, N_FL, List, Invlist, Latt, Latt_unit )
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

          Integer :: nf, I, I1, nc, N_Field_type, N_ops

          N_ops = size(Field_list_inv,1)
          Allocate(Op_V(N_ops, N_FL))


          !Field_list_inv(nc,1) = I
          !Field_list_inv(nc,2) = n_orientation
          !Field_list_inv(nc,3) = N_Field_type
          Do nc = 1, N_ops
             N_Field_type = Field_list_inv(nc,3)
             select case (N_Field_type)
             case (3 ) ! Hubbard
                I = Field_list_inv(nc,1)
                do nf = 1,N_FL
                   Call Predefined_Int_U_SUN( OP_V(nc,nf), I, N_SUN, DTAU, Ham_U  )
                enddo
             case (1 ) ! Z2_Gauge
                I = Field_list_inv(nc,1)
                select case ( Field_list_inv(nc,2) )
                case (1)
                   I1 = Latt%nnlist(I,1,0)
                case (2)
                   I1 = Latt%nnlist(I,0,1)
                end select
                do nf = 1,N_FL
                   Call Predefined_Int_Ising_SUN( OP_V(nc,nf), I, I1, DTAU, -Ham_TZ2  )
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
          
          Integer                              :: nf, Ix, Iy, I, n
          Real (Kind=Kind(0.d0)), allocatable  :: H0(:,:),  U0(:,:), E0(:)
          Real (Kind=Kind(0.d0)), parameter    :: Delta = 0.01d0
          
          Allocate(WF_L(N_FL),WF_R(N_FL))
          do nf=1,N_FL
             Call WF_alloc(WF_L(nf),Ndim,N_part)
             Call WF_alloc(WF_R(nf),Ndim,N_part)
          enddo

          
          Allocate(H0(Ndim,Ndim),  U0(Ndim, Ndim),  E0(Ndim) )
          H0 = 0.d0; U0 = 0.d0;  E0=0.d0
          Do I = 1,Latt%N
             Ix = Latt%nnlist(I,1,0)
             H0(I,  Ix) = -(1.d0   +   Delta*cos(Pi*real(Latt%list(I,1) + Latt%list(I,2),Kind(0.d0))))
             H0(Ix, I ) = -(1.d0   +   Delta*cos(Pi*real(Latt%list(I,1) + Latt%list(I,2),Kind(0.d0))))
             If (L2  > 1 ) Then
                Iy = Latt%nnlist(I,0,1)
                H0(I,  Iy) = -(1.d0  -   Delta)
                H0(Iy, I ) = -(1.d0  -   Delta)
             Endif
          Enddo
          Call  Diag(H0,U0,E0)
!!$          Do I = 1,Ndim
!!$             Write(6,*) I,E0(I)
!!$          Enddo
          Do nf = 1,N_FL
             do n=1,N_part
                do I=1,Ndim
                   WF_L(nf)%P(I,n)=U0(I,n)
                   WF_R(nf)%P(I,n)=U0(I,n)
                enddo
             enddo
             WF_L(nf)%Degen = E0(N_part+1) - E0(N_part)
             WF_R(nf)%Degen = E0(N_part+1) - E0(N_part)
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
          Integer :: nt1, F1,F2,I1,I2,I3,  n_orientation

          !> Ratio for local spin-flip  of gauge field only.

          S0 = 1.d0
          If ( Abs(Ham_TZ2) > Zero ) then

             !Field_list_inv(nc,1) = I1
             !Field_list_inv(nc,2) = n_orientation
             !Field_list_inv(nc,3) = N_Field_type

             If (Field_list_inv(n,3) == 1 ) then
                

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
                ! Magnetic flux term
                I1 = Field_list_inv(n,1)
                if ( Field_list_inv(n,2) == 1 ) then
                   !     I2
                   !     I1 I3
                   I2 = Latt%nnlist(I1,0,1 )
                   I3 = Latt%nnlist(I1,1,0 )
                   F1 = nsigma%i(n,nt)*nsigma%i(Field_list(I1,2,1),nt)* nsigma%i(Field_list(I2,1,1),nt)*nsigma%i(Field_list(I3,2,1),nt)
                   !     I1
                   !     I2 I3
                   I2 = Latt%nnlist(I1,0,-1)
                   I3 = Latt%nnlist(I1,1,-1)
                   F2 = nsigma%i(n,nt)*nsigma%i(Field_list(I2,1,1),nt)* nsigma%i(Field_list(I2,2,1),nt)*nsigma%i(Field_list(I3,2,1),nt)
                else
                   !    I3
                   !    I2  I1
                   I2 = Latt%nnlist(I1,-1,0 )
                   I3 = Latt%nnlist(I1,-1,1 )
                   F1 = nsigma%i(n,nt)*nsigma%i(Field_list(I2,1,1),nt)* nsigma%i(Field_list(I2,2,1),nt)*nsigma%i(Field_list(I3,1,1),nt)
                   !    I2
                   !    I1  I3
                   I2 = Latt%nnlist(I1,0,1)
                   I3 = Latt%nnlist(I1,1,0)
                   F2 = nsigma%i(n,nt)*nsigma%i(Field_list(I1,1,1),nt)* nsigma%i(Field_list(I2,1,1),nt)*nsigma%i(Field_list(I3,2,1),nt)
                endif
                S0 = S0*DW_Ising_Flux(F1,F2)
             else
                S0 = 1.d0
             endif

          endif

        end function S0

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> This routine sets storage to estimate Ising action as well as the list and types of fields (HS or Ising)
!> so as to know if the field nsimg%i(nc,nt) corresponds to a HS field for the U term, an Ising gauge field,
!> (no matter field in this model).
!>  Field_list_inv(nc,1) = I              ! Postion on lattice
!>  Field_list_inv(nc,2) = n_orientation  ! Orientation 1=a_x, 2 = a_y , 3 = no-orientation for on-site interaction.
!>  Field_list_inv(nc,3) = Field_type     ! 1 = gauge Field, 3 =  HS for Hubbard.

!--------------------------------------------------------------------
        Subroutine Setup_Ising_action_and_field_list

          ! This subroutine sets up lists and arrays so as to enable an
          ! an efficient calculation of  S0(n,nt)

          Integer :: nc, n, n1, I, I1, n_orientation, Ix, Iy, N_Field_type,  N_Pos
          Integer :: N_ops


          N_ops = 0
          If (Abs(Ham_U)   > Zero )   N_ops = N_ops + Latt%N                          !  Hubbard
          If (Abs(Ham_TZ2) > Zero )   N_ops = N_ops + Latt%N*Latt_unit%N_coord        !  Z2 gauge fields

          ! Setup list of bonds for the square lattice.
          Allocate ( Field_list(Latt%N,3,4),  Field_list_inv(N_ops,3) )
          nc = 0
          If (Abs(Ham_U)   > Zero )  then
             DO I = 1,Latt%N
                nc = nc + 1
                N_Pos         = I
                N_orientation = 3
                N_Field_type  = 3
                Field_list_inv(nc,1) = N_Pos
                Field_list_inv(nc,2) = N_Orientation
                Field_list_inv(nc,3) = N_Field_type
                Field_list(N_pos,n_orientation,N_field_type) = nc
             Enddo
          Endif
          If (Abs(Ham_TZ2)   > Zero )  then
             N_Field_type = 1
             DO I = 1,Latt%N
                Ix = Latt%list(I,1)
                Iy = Latt%list(I,2)
                if (mod(Ix + Iy,2) == 0 ) then
                   do n = 1,4
                      nc = nc + 1
                      select case (n)
                      case (1)
                         I1 = I                  ;  n_orientation  = 1
                      case (2)
                         I1 = I                  ;  n_orientation  = 2
                      case (3)
                         I1 = latt%nnlist(I,-1,0);  n_orientation  = 1
                      case (4)
                         I1 = latt%nnlist(I,0,-1);  n_orientation  = 2
                      case default
                         Write(6,*) ' Error in Setup_Ising_action '
                      end select
                      Field_list(I1,n_orientation,N_Field_type) = nc
                      Field_list_inv(nc,1) = I1
                      Field_list_inv(nc,2) = n_orientation
                      Field_list_inv(nc,3) = N_Field_type
                      ! The bond is given by  I1, I1 + a_(n_orientation).
                   enddo
                endif
             Enddo
          Endif

          !Test
          !Do I = 1,Latt%N
          !   Write(6,*)
          !   Write(6,*) Latt%list(I,1), Latt%list(I,2), I
          !   Write(6,*) Field_list(I,1), Field_list(I,2), Field_list( latt%nnlist(I,-1,0),1), Field_list( latt%nnlist(I,0,-1),2)
          !Enddo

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

        End Subroutine Setup_Ising_action_and_field_list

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
          Integer    ::  i, N, Nt
          Character (len=64) ::  Filename
          Character (len=:), allocatable ::  Channel

          ! Scalar observables
          Allocate ( Obs_scal(4) )
          Do I = 1,Size(Obs_scal,1)
             select case (I)
             case (1)
                N = 1;   Filename ="Part"
             case (2)
                N = 2;   Filename ="Flux"
                N = 1;   Filename ="Flux"
                N = 1;   Filename ="X"
             case (4)
                N = 1;   Filename ="Q"
             case default
                Write(6,*) ' Error in Alloc_obs '
             end select
             Call Obser_Vec_make(Obs_scal(I),N,Filename)
          enddo


          ! Equal time correlators
          ! Equal time correlators
          Allocate ( Obs_eq(4) )
          Do I = 1,Size(Obs_eq,1)
             select case (I)
             case (1)
                Filename ="SpinZ"
             case (2)
                Filename ="Den"
             case (3)
                Filename ="Green"
             case (4)
                Filename ="Q"
             case default
                Write(6,*) ' Error in Alloc_obs '
             end select
             Nt = 1
             Channel = '--'
             Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          enddo

          If (Ltau == 1) then
             ! Time-displaced correlators
             Allocate ( Obs_tau(3) )
             Do I = 1,Size(Obs_tau,1)
                select case (I)
                case (1)
                   Channel = 'P' ; Filename ="Green"
                case (2)
                   Channel = 'PH'; Filename ="SpinZ"
                case (3)
                   Channel = 'PH'; Filename ="Den"
                case default
                   Write(6,*) ' Error in Alloc_obs '
                end select
                Nt = Ltrot+1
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
          Complex (Kind=Kind(0.d0)) :: Zrho, ZP,ZS, Z1
          Integer :: I,J, imj, nf, iFlux_tot, no
          Real (Kind=Kind(0.d0)) :: X_ave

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

          ! Compute scalar observables.
          Do I = 1,Size(Obs_scal,1)
             Obs_scal(I)%N         =  Obs_scal(I)%N + 1
             Obs_scal(I)%Ave_sign  =  Obs_scal(I)%Ave_sign + Real(ZS,kind(0.d0))
          Enddo

          Zrho = cmplx(0.d0,0.d0, kind(0.D0))
          Do nf = 1,N_FL
             Do I = 1,Latt%N
                Zrho = Zrho + Grc(i,i,nf)
             enddo
          enddo
          Zrho = Zrho* dble(N_SUN)
          Obs_scal(1)%Obs_vec(1)  =    Obs_scal(1)%Obs_vec(1) + Zrho * ZP*ZS

          If ( abs(Ham_TZ2) > Zero ) then
             iFlux_tot = 0
             Do I = 1, Ndim
                iFlux_tot = iFlux_tot + iFlux(I,Ntau,1)
             Enddo
             Obs_scal(2)%Obs_vec(1)  =   Obs_scal(2)%Obs_vec(1) + cmplx(dble(iFlux_tot),0.d0,kind(0.d0))*ZP*ZS

             X_ave = 0.d0
             Do I = 1,Latt%N
                do no = 1,2
                   X_ave = X_ave + sigma_x(i,no,ntau)
                Enddo
             Enddo
             Obs_scal(3)%Obs_vec(1)  =  Obs_scal(3)%Obs_vec(1) + cmplx(X_ave,0.d0,kind(0.d0)) * ZP*ZS
          Endif

          ! Constraint.
          do I  = 1, Latt%N
             Z1 = cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)
             Z1 = Z1**(N_SUN)
             Z1 = Z1 * cmplx( star_sigma_x(I,ntau) ,0.d0,Kind(0.d0))
             Obs_scal(4)%Obs_vec(1)  =  Obs_scal(4)%Obs_vec(1) + Z1*ZP*ZS
          enddo

          ! Compute spin-spin, Green, and den-den correlation functions
          Call Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(1) )
          Call Predefined_Obs_eq_Den_measure    ( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(2) )
          Call Predefined_Obs_eq_Green_measure  ( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs_eq(3) )

          !  Constraint  correlation
          Obs_eq(4)%N        = Obs_eq(4)%N + 1
          Obs_eq(4)%Ave_sign = Obs_eq(4)%Ave_sign + real(ZS,kind(0.d0))
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj = latt%imj(I,J)
                if ( i == j ) then
                   Z1 = cmplx(1.d0,0.d0,kind(0.d0))
                else
                   Z1 =   (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)) *  &
                        & (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(J,J,1)) +  &
                        &  cmplx(4.d0,0.d0,kind(0.d0)) * GRC(I,J,1)*GR(I,J,1)
                   Z1 = Z1**(N_SUN)
                   Z1 = Z1 * cmplx(star_sigma_x_c(i,j,ntau) ,0.d0,kind(0.d0))
                endif
                Obs_eq(4)%Obs_Latt(imj,1,1,1) =  Obs_eq(4)%Obs_Latt(imj,1,1,1) + Z1*ZP*ZS
             Enddo
             Z1 = cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)
             Z1 = Z1**(N_SUN)
             Z1 = Z1 * cmplx(star_sigma_x(i,ntau),0.d0,kind(0.d0))
             Obs_eq(4)%Obs_Latt0(1)  = Obs_eq(4)%Obs_Latt0(1)  + Z1*ZP*ZS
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
          Complex (Kind=Kind(0.d0)) :: ZP, ZS
          Integer :: NT1

          NT1 = NT
          If (NT == 0 ) NT1 = LTROT
          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))

          ZS = ZS*Mc_step_weight

!!$          If (NT == 0 ) then
!!$             DO I = 1,Size(Obs_tau,1)
!!$                Obs_tau(I)%N = Obs_tau(I)%N + 1
!!$                Obs_tau(I)%Ave_sign = Obs_tau(I)%Ave_sign + Real(ZS,kind(0.d0))
!!$             ENDDO
!!$          endif

          Call Predefined_Obs_tau_Green_measure  ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(1) )
          Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(2) )
          Call Predefined_Obs_tau_Den_measure    ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs_tau(3) )
          
        end Subroutine OBSERT

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Returns the flux on a plaquette. I is the left-bottom corner.
!>
!--------------------------------------------------------------------
      Integer Function  iFlux(I,nt,nb_type)

        Implicit none

        Integer, INTENT(IN) :: I,nt, nb_type

        ! Local
        Integer :: n1,n2,n3,n4

        !   I3  I2
        !   I   I1
        n1  = Field_list(I,1,nb_type)
        n2  = Field_list(Latt%nnlist(I,1,0),2,nb_type)
        n3  = Field_list(Latt%nnlist(I,0,1),1,nb_type)
        n4  = Field_list(I,2,nb_type)
        iFlux =   nsigma%i(n1,nt)*nsigma%i(n2,nt)*nsigma%i(n3,nt)*nsigma%i(n4,nt)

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

        N_ops = size(Field_list_inv,1)

        Allocate  (Initial_field(N_ops, Ltrot) )

        Initial_field = 0.d0
        If ( Abs(Ham_U) > Zero ) then
           do nt = 1,Ltrot
              do I = 1,Latt%N
                 nc = Field_list(I,3,3)
                 Initial_field(nc,nt) = cmplx(1.D0, 0.d0,Kind(0.d0))
                 if ( ranf_wrap()  > 0.5D0 ) Initial_field(nc,nt)  = cmplx(-1.D0,0.d0,Kind(0.d0))
              enddo
           enddo
        endif
        If ( Abs(Ham_TZ2) > Zero ) then
           !  Start with a pi-flux state.
           Do nt = 1,Ltrot
              Do I = 1, Latt%N
                 if (mod( Latt%list(i,1) + latt%list(i,2), 2 ) == 0 ) then
                    Initial_field(Field_list(I,1,1),nt) =  cmplx( 1.d0, 0.d0, Kind(0.d0))
                    Initial_field(Field_list(I,2,1),nt) =  cmplx(-1.d0, 0.d0, Kind(0.d0))
                 else
                    Initial_field(Field_list(I,1,1),nt) =  cmplx(1.d0, 0.d0, Kind(0.d0))
                    Initial_field(Field_list(I,2,1),nt) =  cmplx(1.d0, 0.d0, Kind(0.d0))
                 endif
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
        Nt_sequential_end   = 0
        If (abs(Ham_U  ) > Zero ) Nt_sequential_end = Nt_sequential_end + Latt%N
        If (abs(Ham_TZ2) > Zero ) Nt_sequential_end = Nt_sequential_end + Latt%N*Latt_unit%N_coord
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
        Integer :: F1, F2, nt1, nt2


        sigma_x = 1.d0
        X     = 1.d0
        nt1   = nt + 1
        If (nt == Ltrot )  nt1 = 1
        nt2   = nt + 2
        If (nt2 >  Ltrot )  nt2 = nt2 - Ltrot
        !Write(6,*) 'In sigma_x', nt1, nt2, I, n_orientation
        If  (Abs(Ham_TZ2) > Zero ) then
           X = X *  DW_Ising_tau( nsigma%i(Field_list(I ,n_orientation,1),nt )*nsigma%i(Field_list(I ,n_orientation,1),nt1) )
           if ( n_orientation == 1 ) then
              F1 = iFlux(i                  , nt,1)
              F2 = iFlux(latt%nnlist(i,0,-1), nt,1)
           else
              F1 = iFlux(i                  , nt,1)
              F2 = iFlux(latt%nnlist(i,-1,0), nt,1)
           endif
           X  = X * DW_Ising_Flux(F1,F2)
           sigma_x  = X
        endif
        !Write(6,*) 'Out sigma_x'
        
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
        Integer :: I3, I4, ntp1

        !Write(6,*) 'In star_sigma_x'
        star_sigma_x = 1.d0
        If  (Abs(Ham_TZ2) > Zero ) then
           X     = 1.d0
           ntp1   = nt + 1
           If ( nt == Ltrot )  ntp1 = 1
           !         I2
           !      I3  I  I1
           !         I4
           !
           I3 = Latt%nnlist(I,-1, 0)
           I4 = Latt%nnlist(I, 0,-1)
           X =     DW_Ising_tau  ( nsigma%i(Field_list(I ,1,1),nt)*nsigma%i(Field_list(I ,1,1),ntp1)  ) * &
                &  DW_Ising_tau  ( nsigma%i(Field_list(I ,2,1),nt)*nsigma%i(Field_list(I ,2,1),ntp1)  ) * &
                &  DW_Ising_tau  ( nsigma%i(Field_list(I4,2,1),nt)*nsigma%i(Field_list(I4,2,1),ntp1)  ) * &
                &  DW_Ising_tau  ( nsigma%i(Field_list(I3,1,1),nt)*nsigma%i(Field_list(I3,1,1),ntp1)  )
           ! Flux remains invariant.
           star_sigma_x  = x
        endif
        !Write(6,*) 'Out star_sigma_x'
        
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

        Integer :: I3, I4, J3,J4,  nt1
        Real (Kind=Kind(0.d0)) :: X

        nt1 = nt + 1
        if ( nt == Ltrot ) nt1 = 1

        if ( I == J ) then
           star_sigma_x_c = 1.d0
        elseif ( Abs(Ham_TZ2) < Zero ) then
           star_sigma_x_c = 1.d0
        else
           !      I2
           !  I3  I  I1
           !      I4
           !      J2
           !  J3  J  J1
           !      J4
           I3 = Latt%nnlist(I,-1, 0)
           I4 = Latt%nnlist(I, 0,-1)
           J3 = Latt%nnlist(J,-1, 0)
           J4 = Latt%nnlist(J, 0,-1)
           If (J == Latt%nnlist(I,-1,0) ) then
              !
              !       J2  I2
              !   J3  J   I  I1
              !       J4  I4
              !
              X       = DW_Ising_tau( nsigma%i(Field_list(I ,1,1),nt)*nsigma%i(Field_list(I ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I ,2,1),nt)*nsigma%i(Field_list(I ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I4,2,1),nt)*nsigma%i(Field_list(I4,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,2,1),nt)*nsigma%i(Field_list(J ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J3,1,1),nt)*nsigma%i(Field_list(J3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J4,2,1),nt)*nsigma%i(Field_list(J4,2,1),nt1) )
           elseif (J == Latt%nnlist(I,1,0) ) then
              !
              !       I2  J2
              !   I3  I   J  J1
              !       I4  J4
              !
              X       = DW_Ising_tau( nsigma%i(Field_list(I ,2,1),nt)*nsigma%i(Field_list(I ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I3,1,1),nt)*nsigma%i(Field_list(I3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I4,2,1),nt)*nsigma%i(Field_list(I4,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,1,1),nt)*nsigma%i(Field_list(J ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,2,1),nt)*nsigma%i(Field_list(J ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J4,2,1),nt)*nsigma%i(Field_list(J4,2,1),nt1) )
           elseif (J == Latt%nnlist(I,0,-1) ) then
              !
              !           I3
              !       I2  I  I1
              !       J3  J  J1
              !           J4
              !
              X   =     DW_Ising_tau( nsigma%i(Field_list(I ,1,1),nt)*nsigma%i(Field_list(I ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I ,2,1),nt)*nsigma%i(Field_list(I ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I3,1,1),nt)*nsigma%i(Field_list(I3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,1,1),nt)*nsigma%i(Field_list(J ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J3,1,1),nt)*nsigma%i(Field_list(J3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J4,2,1),nt)*nsigma%i(Field_list(J4,2,1),nt1) )
           elseif (J ==  Latt%nnlist(I,0,1) ) then
              !
              !           J3
              !       J2  J  J1
              !       I3  I  I1
              !           I4
              !
              X   =     DW_Ising_tau( nsigma%i(Field_list(I ,1,1),nt)*nsigma%i(Field_list(I ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I3,1,1),nt)*nsigma%i(Field_list(I3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I4,2,1),nt)*nsigma%i(Field_list(I4,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,1,1),nt)*nsigma%i(Field_list(J ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,2,1),nt)*nsigma%i(Field_list(J ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J3,1,1),nt)*nsigma%i(Field_list(J3,1,1),nt1) )
           else
              X   =     DW_Ising_tau( nsigma%i(Field_list(I ,1,1),nt)*nsigma%i(Field_list(I ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I ,2,1),nt)*nsigma%i(Field_list(I ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I3,1,1),nt)*nsigma%i(Field_list(I3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(I4,2,1),nt)*nsigma%i(Field_list(I4,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,1,1),nt)*nsigma%i(Field_list(J ,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J ,2,1),nt)*nsigma%i(Field_list(J ,2,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J3,1,1),nt)*nsigma%i(Field_list(J3,1,1),nt1) )* &
                   &    DW_Ising_tau( nsigma%i(Field_list(J4,2,1),nt)*nsigma%i(Field_list(J4,2,1),nt1) )
           endif
           star_sigma_x_c = X
        endif
        
      end function star_sigma_x_c


      end submodule ham_Z2_Gauge_smod
