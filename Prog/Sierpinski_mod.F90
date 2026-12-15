!  Copyright (C) 2026 The ALF project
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

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Geometry of the decorated Sierpinski gasket of
!> M. Conte et al., Quantum 8, 1469 (2024).
!>
!> Generation gen consists of the 3**gen smallest up-triangles of a
!> Sierpinski gasket of side 2**gen. Sites are
!>   * sublattice A: the gasket vertices,   N_A = (3**(gen+1)+3)/2, sites 1..N_A
!>   * sublattice B: the triangle centres,  N_B = 3**gen,           sites N_A+1..M
!> Bonds join each centre to the three corners of its triangle
!> (3**(gen+1) bonds, all of length 1). The lattice is bipartite.
!> fam(nb) = 1,2,3 is the direction centre -> corner. A vertex is corner d of
!> at most one triangle, so the bonds of one family commute (checkerboard).
!--------------------------------------------------------------------

module Sierpinski_mod
  implicit none
  private
  public :: Sierpinski_graph, Make_Sierpinski, Sierpinski_N_A

  type Sierpinski_graph
     integer :: gen, M, N_A, N_bonds
     real(kind=kind(0.d0)), allocatable :: pos(:,:)    ! pos(M,2); bond length = 1
     integer,               allocatable :: bond(:,:)   ! bond(N_bonds,2) = (centre, vertex)
     integer,               allocatable :: fam(:)      ! 1..3 = bond direction
     integer,               allocatable :: sublat(:)   ! 1 = A (vertex), 2 = B (centre)
  end type Sierpinski_graph

contains

  !> Number of A (vertex) sites of generation gen; M = N_A + 3**gen.
  pure integer function Sierpinski_N_A(gen)
    integer, intent(in) :: gen
    Sierpinski_N_A = (3**(gen+1) + 3)/2
  end function Sierpinski_N_A

  subroutine Make_Sierpinski(gen, G)
    integer,                intent(in)  :: gen
    type(Sierpinski_graph), intent(out) :: G
    integer, allocatable :: tri(:,:), tmp(:,:), id(:,:)
    integer :: ntri, k, n, i, j, c, v, d, nb, h
    integer, parameter :: di(3) = [0,1,0], dj(3) = [0,0,1]   ! corners of an up-triangle
    real(kind=kind(0.d0)) :: e1(2), e2(2), s3

    s3 = sqrt(3.d0);  e1 = [1.d0, 0.d0];  e2 = [0.5d0, 0.5d0*s3]

    ! 1) lower-left corners (i,j) of the 3**gen smallest triangles: r = i*e1 + j*e2
    allocate(tri(1,2));  tri = 0;  ntri = 1
    do k = gen-1, 0, -1
       h = 2**k
       allocate(tmp(3*ntri,2))
       do n = 1, ntri
          tmp(3*n-2,:) = tri(n,:)
          tmp(3*n-1,:) = tri(n,:) + [h, 0]
          tmp(3*n  ,:) = tri(n,:) + [0, h]
       enddo
       call move_alloc(tmp, tri);  ntri = 3*ntri
    enddo

    ! 2) vertices (sublattice A), deduplicated through an integer grid
    allocate(id(0:2**gen, 0:2**gen));  id = 0;  G%N_A = 0
    do n = 1, ntri
       do d = 1, 3
          i = tri(n,1) + di(d);  j = tri(n,2) + dj(d)
          if (id(i,j) == 0) then
             G%N_A = G%N_A + 1;  id(i,j) = G%N_A
          endif
       enddo
    enddo

    G%gen = gen;  G%M = G%N_A + ntri;  G%N_bonds = 3*ntri
    allocate(G%pos(G%M,2), G%bond(G%N_bonds,2), G%fam(G%N_bonds), G%sublat(G%M))
    do i = 0, 2**gen
       do j = 0, 2**gen
          if (id(i,j) > 0) G%pos(id(i,j),:) = s3*(dble(i)*e1 + dble(j)*e2)
       enddo
    enddo
    G%sublat(1:G%N_A) = 1;  G%sublat(G%N_A+1:) = 2

    ! 3) centres (sublattice B) and bonds
    nb = 0
    do n = 1, ntri
       c = G%N_A + n
       G%pos(c,:) = s3*((dble(tri(n,1))+1.d0/3.d0)*e1 + (dble(tri(n,2))+1.d0/3.d0)*e2)
       do d = 1, 3
          v = id(tri(n,1)+di(d), tri(n,2)+dj(d))
          nb = nb + 1;  G%bond(nb,:) = [c, v];  G%fam(nb) = d
       enddo
    enddo
  end subroutine Make_Sierpinski

end module Sierpinski_mod
