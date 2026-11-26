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
!> Submatrix (block-deferred Sherman-Morrison) updates for the sequential
!> single-field updates on one time slice.
!>
!> @details
!> For a block of k operators with distinct sites S = (p_1..p_k) the k x k
!> sub-block g = G(S,S) is copied, all Metropolis decisions and rank-1 updates
!> are carried out on g, and at the end of the block all accepted flips are
!> applied to the full Green function with one rank-m update (ZGEMM).
!> The Metropolis decisions (formulas and random numbers) are identical to the
!> ones of the sequential update with Upgrade2.
!>
!> Only operators that are diagonal, have N_non_zero == 1 and are of type 1 or 2
!> are supported.
!--------------------------------------------------------------------

module upgrade_submatrix_mod
   use runtime_error_mod
   use Hamiltonian_main      ! Op_V, nsigma, ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, reconstruction_needed
   use Fields_mod
   use Random_wrap           ! ranf_wrap
   use Control               ! Control_upgrade, Control_upgrade_eff
   use iso_fortran_env, only: output_unit, error_unit
   implicit none
   private

   logical, public, save :: Submatrix_active = .false.
   integer,         save :: N_block = 0

   public :: Upgrade_submatrix_init, Upgrade_submatrix_dealloc, Upgrade_submatrix_slice

contains

!--------------------------------------------------------------------
!> @brief
!> Activates the submatrix updates if want = .true. and checks that all
!> operators n_start..n_end are eligible.
!--------------------------------------------------------------------
   subroutine Upgrade_submatrix_init(want, N_sub, n_start, n_end)
      implicit none
      logical, intent(in) :: want
      integer, intent(in) :: N_sub, n_start, n_end

      integer :: n, nf, nf_eff

      if (.not. want) then
         Submatrix_active = .false.
         return
      endif

      do n = n_start, n_end
         do nf_eff = 1, N_FL_eff
            nf = Calc_Fl_map(nf_eff)
            if ( .not. ( Op_V(n,nf)%diag .and. Op_V(n,nf)%N_non_zero == 1 .and. &
                 &       (Op_V(n,nf)%type == 1 .or. Op_V(n,nf)%type == 2) ) ) then
               write(error_unit,*) "Error: Submatrix = .True. requires diagonal operators with N_non_zero == 1 and type 1 or 2."
               write(error_unit,*) "       Offending operator: n = ", n, ", nf = ", nf, ", type = ", Op_V(n,nf)%type, &
                    &              ", N_non_zero = ", Op_V(n,nf)%N_non_zero, ", diag = ", Op_V(n,nf)%diag
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
         enddo
      enddo

      N_block          = N_sub
      Submatrix_active = .true.

   end subroutine Upgrade_submatrix_init

!--------------------------------------------------------------------
   subroutine Upgrade_submatrix_dealloc
      implicit none
      Submatrix_active = .false.
   end subroutine Upgrade_submatrix_dealloc

!--------------------------------------------------------------------
!> @brief
!> Carries out all sequential updates of the operators n_start..n_end on time
!> slice nt in blocks.
!> @details
!> Precondition: every operator n_start..n_end of slice nt is already wrapped
!> into GR with its current field.
!> direction = +1: operators are visited in the order n_start..n_end,
!> direction = -1: operators are visited in the order n_end..n_start.
!--------------------------------------------------------------------
   subroutine Upgrade_submatrix_slice(GR, nt, Phase, Propose_S0, n_start, n_end, direction)
      implicit none
      Complex(Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL)
      Integer,                  intent(in)    :: nt, n_start, n_end, direction
      Complex(Kind=Kind(0.d0)), intent(inout) :: Phase
      Logical,                  intent(in)    :: Propose_S0

      Integer, allocatable :: order(:), ops(:), S(:,:)
      Integer :: N_ops, i, k, l, n, nf, nf_eff
      Logical :: stop_block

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
         write(error_unit,*) "Error in Upgrade_submatrix_slice: direction must be +1 or -1."
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif

      allocate( ops(N_block), S(N_block,N_FL) )

      i = 1
      do while (i <= N_ops)
         ! Build one block
         k = 0
         do while (i <= N_ops .and. k < N_block)
            n = order(i)
            stop_block = .false.
            do nf_eff = 1, N_FL_eff
               nf = Calc_Fl_map(nf_eff)
               do l = 1, k
                  if ( S(l,nf) == Op_V(n,nf)%P(1) ) stop_block = .true.
               enddo
            enddo
            if (stop_block) exit
            k = k + 1
            ops(k) = n
            do nf_eff = 1, N_FL_eff
               nf = Calc_Fl_map(nf_eff)
               S(k,nf) = Op_V(n,nf)%P(1)
            enddo
            i = i + 1
         enddo
         call Process_block(GR, nt, Phase, Propose_S0, k, ops, S)
      enddo

      deallocate( order, ops, S )

   end subroutine Upgrade_submatrix_slice

!--------------------------------------------------------------------
!> @brief
!> Processes one block of k operators ops(1:k) with sites S(1:k,nf).
!--------------------------------------------------------------------
   subroutine Process_block(GR, nt, Phase, Propose_S0, k, ops, S)
      implicit none
      Complex(Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL)
      Integer,                  intent(in)    :: nt, k
      Integer,                  intent(in)    :: ops(:), S(:,:)
      Complex(Kind=Kind(0.d0)), intent(inout) :: Phase
      Logical,                  intent(in)    :: Propose_S0

      Complex(Kind=Kind(0.d0)), allocatable :: g(:,:,:), eta(:,:), col(:), row(:)
      Complex(Kind=Kind(0.d0)), allocatable :: Mat(:,:), Gam(:,:), Xcol(:,:), Yrow(:,:), Zmat(:,:)
      Integer,                  allocatable :: A(:), ipiv(:), SA(:)
      Logical,                  allocatable :: acc(:)

      Type(Fields)              :: nsigma_new
      Complex(Kind=Kind(0.d0))  :: Ratio(N_FL), Delta(N_FL), Dnf(N_FL)
      Complex(Kind=Kind(0.d0))  :: HS_new, Z1, g_loc, Ratiotot, x, alpha, beta
      Real   (Kind=Kind(0.d0))  :: S0_ratio, T0_proposal, T0_Proposal_ratio, Weight
      Integer                   :: j, n, nf, nf_eff, m, a1, b1, info
      Logical                   :: toggle

      allocate( g(k,k,N_FL), eta(k,N_FL), col(k), row(k), acc(k) )

      ! 1. Copy the k x k sub-blocks
      do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         g(:,:,nf) = GR(S(1:k,nf), S(1:k,nf), nf)
         eta(:,nf) = cmplx(0.d0,0.d0,kind(0.d0))
      enddo
      ! 2.
      acc = .false.

      call nsigma_new%make(1,1)

      ! 3. Sequential Metropolis decisions on the small blocks
      do j = 1, k
         n = ops(j)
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
               g_loc = Op_V(n,nf)%g
               if (Op_V(n,nf)%get_g_t_alloc()) g_loc = Op_V(n,nf)%g_t(nt)
               Z1        = g_loc * ( nsigma_new%Phi(1,1) - nsigma%Phi(n,nt) )
               Delta(nf) = exp( Z1*Op_V(n,nf)%E(1) ) - 1.d0
               Dnf(nf)   = 1.d0 + Delta(nf)*(1.d0 - g(j,j,nf))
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
                  x      = Delta(nf)/Dnf(nf)
                  col    = g(:,j,nf)
                  row    = -g(j,:,nf)
                  row(j) = row(j) + 1.d0
                  call ZGERU(k, k, -x, col, 1, row, 1, g(1,1,nf), k)
                  eta(j,nf) = Delta(nf)
               enddo
               acc(j) = .true.
               nsigma%f(n,nt) = HS_new
            endif
            call Control_upgrade(toggle)
            call Control_upgrade_eff(toggle)
         else
            toggle = .false.
            call Control_upgrade_eff(toggle)
         endif
      enddo

      call nsigma_new%clear()

      ! 4. Flush: apply all accepted flips to the full Green function
      m = count(acc)
      if (m > 0) then
         allocate( A(m), SA(m), ipiv(m), Mat(m,m), Gam(m,m), Xcol(Ndim,m), Yrow(m,Ndim), Zmat(Ndim,m) )
         A = pack( [(j, j=1,k)], acc )
         do nf_eff = 1, N_FL_eff
            nf = Calc_Fl_map(nf_eff)
            SA = S(A,nf)
            ! Mat(a,b) = delta_ab + eta(A(a)) * ( delta_ab - G0(SA(a),SA(b)) ),  Gam = diag(eta(A))
            Gam = cmplx(0.d0,0.d0,kind(0.d0))
            do b1 = 1, m
               do a1 = 1, m
                  Mat(a1,b1) = - eta(A(a1),nf) * GR(SA(a1),SA(b1),nf)
               enddo
               Mat(b1,b1) = Mat(b1,b1) + 1.d0 + eta(A(b1),nf)
               Gam(b1,b1) = eta(A(b1),nf)
            enddo
            call ZGETRF(m, m, Mat, m, ipiv, info)
            if (info /= 0) then
               write(error_unit,*) "Error in Upgrade_submatrix (flush): ZGETRF info = ", info
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
            call ZGETRS('N', m, m, Mat, m, ipiv, Gam, m, info)
            if (info /= 0) then
               write(error_unit,*) "Error in Upgrade_submatrix (flush): ZGETRS info = ", info
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
            ! Copies (they alias GR)
            Xcol = GR(:, SA, nf)
            Yrow = -GR(SA, :, nf)
            do a1 = 1, m
               Yrow(a1,SA(a1)) = Yrow(a1,SA(a1)) + 1.d0
            enddo
            alpha = cmplx( 1.d0,0.d0,kind(0.d0))
            beta  = cmplx( 0.d0,0.d0,kind(0.d0))
            call ZGEMM('N','N', Ndim, m, m, alpha, Xcol, Ndim, Gam, m, beta, Zmat, Ndim)
            alpha = cmplx(-1.d0,0.d0,kind(0.d0))
            beta  = cmplx( 1.d0,0.d0,kind(0.d0))
            call ZGEMM('N','N', Ndim, Ndim, m, alpha, Zmat, Ndim, Yrow, m, beta, GR(1,1,nf), Ndim)
         enddo
         deallocate( A, SA, ipiv, Mat, Gam, Xcol, Yrow, Zmat )
      endif

      deallocate( g, eta, col, row, acc )

   end subroutine Process_block

end module upgrade_submatrix_mod
