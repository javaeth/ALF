!  Copyright (C) 2016 - 2022 The ALF project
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
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.



!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Delayed (low-rank deferred Sherman-Morrison) updates for the sequential
!> single-field updates on one time slice.
!>
!> @details
!> Accepted flips are not applied to GR immediately. Instead the rank-1
!> corrections are stored as G = GR + U(:,1:L) * Vt(:,1:L)^T, and the required
!> entries of the current Green function are computed on the fly. When L
!> reaches N_delayed, and at the end of the slice, all corrections are applied
!> to GR with one ZGEMM (flush).
!> The Metropolis decisions (formulas and random numbers) are identical to the
!> ones of the sequential update with Upgrade2.
!>
!> Only operators that are diagonal, have N_non_zero == 1 and are of type 1 or 2
!> are supported.
!--------------------------------------------------------------------

module upgrade_delayed_mod
   use runtime_error_mod
   use Hamiltonian_main      ! Op_V, nsigma, ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, reconstruction_needed
   use Fields_mod
   use Random_wrap           ! ranf_wrap
   use Control               ! Control_upgrade, Control_upgrade_eff
   use iso_fortran_env, only: output_unit, error_unit
   implicit none
   private

   logical, public, save :: Delayed_active = .false.
   integer,         save :: N_del = 0
   Complex(Kind=Kind(0.d0)), allocatable, save :: U(:,:,:), Vt(:,:,:)   ! (Ndim, N_del, N_FL)

   public :: Upgrade_delayed_init, Upgrade_delayed_dealloc, Upgrade_delayed_slice

contains

!--------------------------------------------------------------------
!> @brief
!> Activates the delayed updates if want = .true. and checks that all
!> operators n_start..n_end are eligible.
!--------------------------------------------------------------------
   subroutine Upgrade_delayed_init(want, N_d, n_start, n_end)
      implicit none
      logical, intent(in) :: want
      integer, intent(in) :: N_d, n_start, n_end

      integer :: n, nf, nf_eff

      if (.not. want) then
         Delayed_active = .false.
         return
      endif

      do n = n_start, n_end
         do nf_eff = 1, N_FL_eff
            nf = Calc_Fl_map(nf_eff)
            if ( .not. ( Op_V(n,nf)%diag .and. Op_V(n,nf)%N_non_zero == 1 .and. &
                 &       (Op_V(n,nf)%type == 1 .or. Op_V(n,nf)%type == 2) ) ) then
               write(error_unit,*) "Error: Delayed = .True. requires diagonal operators with N_non_zero == 1 and type 1 or 2."
               write(error_unit,*) "       Offending operator: n = ", n, ", nf = ", nf, ", type = ", Op_V(n,nf)%type, &
                    &              ", N_non_zero = ", Op_V(n,nf)%N_non_zero, ", diag = ", Op_V(n,nf)%diag
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
         enddo
      enddo

      N_del = N_d
      allocate( U(Ndim, N_del, N_FL), Vt(Ndim, N_del, N_FL) )
      U  = cmplx(0.d0,0.d0,kind(0.d0))
      Vt = cmplx(0.d0,0.d0,kind(0.d0))
      Delayed_active = .true.

   end subroutine Upgrade_delayed_init

!--------------------------------------------------------------------
   subroutine Upgrade_delayed_dealloc
      implicit none
      if (allocated(U))  deallocate(U)
      if (allocated(Vt)) deallocate(Vt)
      Delayed_active = .false.
   end subroutine Upgrade_delayed_dealloc

!--------------------------------------------------------------------
!> @brief
!> Carries out all sequential updates of the operators n_start..n_end on time
!> slice nt with delayed updates.
!> @details
!> Precondition: every operator n_start..n_end of slice nt is already wrapped
!> into GR with its current field.
!> direction = +1: operators are visited in the order n_start..n_end,
!> direction = -1: operators are visited in the order n_end..n_start.
!> On exit all stored corrections are flushed, i.e. GR is the current Green
!> function.
!--------------------------------------------------------------------
   subroutine Upgrade_delayed_slice(GR, nt, Phase, Propose_S0, n_start, n_end, direction)
      implicit none
      Complex(Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL)
      Integer,                  intent(in)    :: nt, n_start, n_end, direction
      Complex(Kind=Kind(0.d0)), intent(inout) :: Phase
      Logical,                  intent(in)    :: Propose_S0

      Integer, allocatable :: order(:)
      Complex(Kind=Kind(0.d0)), allocatable :: col(:), row(:)

      Type(Fields)              :: nsigma_new
      Complex(Kind=Kind(0.d0))  :: Ratio(N_FL), Delta(N_FL), Dnf(N_FL), G_pp(N_FL)
      Complex(Kind=Kind(0.d0))  :: HS_new, Z1, g_loc, Ratiotot, x, one
      Real   (Kind=Kind(0.d0))  :: S0_ratio, T0_proposal, T0_Proposal_ratio, Weight
      Integer                   :: N_ops, i, n, nf, nf_eff, L, p
      Logical                   :: toggle

      if (n_end < n_start) return

      N_ops = n_end - n_start + 1
      allocate( order(N_ops) )
      if (direction == 1) then
         do i = 1, N_ops
            order(i) = n_start + i - 1
         enddo
      elseif (direction == -1) then
         do i = 1, N_ops
            order(i) = n_end - i + 1
         enddo
      else
         write(error_unit,*) "Error in Upgrade_delayed_slice: direction must be +1 or -1."
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif

      allocate( col(Ndim), row(Ndim) )
      one = cmplx(1.d0,0.d0,kind(0.d0))

      call nsigma_new%make(1,1)
      L = 0
      do i = 1, N_ops
         n = order(i)
         HS_new            = nsigma%flip(n,nt)
         S0_ratio          = ham%S0(n,nt,HS_new)
         T0_proposal       = 1.5D0
         T0_Proposal_ratio = 1.D0
         if ( Propose_S0 .and. Op_V(n,1)%type == 1 ) then
            T0_proposal       = 1.d0 - 1.d0/(1.d0+S0_ratio)
            T0_Proposal_ratio = 1.d0/S0_ratio
         endif
         if ( T0_proposal > ranf_wrap() ) then
            nsigma_new%f(1,1) = HS_new
            nsigma_new%t(1)   = Op_V(n,1)%type
            do nf_eff = 1, N_FL_eff
               nf = Calc_Fl_map(nf_eff)
               p  = Op_V(n,nf)%P(1)
               ! current diagonal element G(p,p) (with the L stored corrections)
               G_pp(nf) = GR(p,p,nf)
               if (L > 0) G_pp(nf) = G_pp(nf) + sum( U(p,1:L,nf)*Vt(p,1:L,nf) )
               g_loc = Op_V(n,nf)%g
               if (Op_V(n,nf)%get_g_t_alloc()) g_loc = Op_V(n,nf)%g_t(nt)
               Z1        = g_loc * ( nsigma_new%Phi(1,1) - nsigma%Phi(n,nt) )
               Delta(nf) = exp( Z1*Op_V(n,nf)%E(1) ) - 1.d0
               Dnf(nf)   = 1.d0 + Delta(nf)*(1.d0 - G_pp(nf))
               Ratio(nf) = Dnf(nf) * exp( Z1*Op_V(n,nf)%alpha )
            enddo
            if (reconstruction_needed) call ham%weight_reconstruction(Ratio)
            Ratiotot = Product(Ratio)
            Ratiotot = (Ratiotot**dble(N_SUN)) * nsigma_new%Gama(1,1)/nsigma%Gama(n,nt)
            Weight   = S0_ratio * T0_Proposal_ratio * &
                 &     abs( real(Phase*Ratiotot,kind(0.d0)) / real(Phase,kind(0.d0)) )
            toggle   = ( Weight > ranf_wrap() )
            if (toggle) then
               Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))
               do nf_eff = 1, N_FL_eff
                  nf = Calc_Fl_map(nf_eff)
                  p  = Op_V(n,nf)%P(1)
                  x  = Delta(nf)/Dnf(nf)
                  ! current column and row of G (with the L stored corrections)
                  col = GR(:,p,nf)
                  row = GR(p,:,nf)
                  if (L > 0) then
                     call ZGEMV('N', Ndim, L, one, U (1,1,nf), Ndim, Vt(p,1,nf), Ndim, one, col, 1)
                     call ZGEMV('N', Ndim, L, one, Vt(1,1,nf), Ndim, U (p,1,nf), Ndim, one, row, 1)
                  endif
                  ! store correction L+1:  G' = G + U(:,L+1) Vt(:,L+1)^T
                  U (:,L+1,nf) = -x * col
                  Vt(:,L+1,nf) = -row
                  Vt(p,L+1,nf) = Vt(p,L+1,nf) + 1.d0
               enddo
               L = L + 1
               nsigma%f(n,nt) = HS_new
               if (L == N_del) call Flush(GR, L)
            endif
            call Control_upgrade(toggle)
            call Control_upgrade_eff(toggle)
         else
            toggle = .false.
            call Control_upgrade_eff(toggle)
         endif
      enddo
      if (L > 0) call Flush(GR, L)

      call nsigma_new%clear()
      deallocate( order, col, row )

   end subroutine Upgrade_delayed_slice

!--------------------------------------------------------------------
!> @brief
!> Applies the L stored corrections to GR:  GR = GR + U(:,1:L) Vt(:,1:L)^T,
!> and resets L = 0.
!--------------------------------------------------------------------
   subroutine Flush(GR, L)
      implicit none
      Complex(Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL)
      Integer,                  intent(inout) :: L
      Complex(Kind=Kind(0.d0)) :: one
      Integer :: nf, nf_eff
      one = cmplx(1.d0,0.d0,kind(0.d0))
      do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         call ZGEMM('N','T', Ndim, Ndim, L, one, U(1,1,nf), Ndim, Vt(1,1,nf), Ndim, one, GR(1,1,nf), Ndim)
      enddo
      L = 0
   end subroutine Flush

end module upgrade_delayed_mod
