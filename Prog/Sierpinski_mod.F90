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
!>
!> Also the Sierpinski carpet of generation gen (Make_Sierpinski_carpet):
!> site (x,y) of a 3**gen x 3**gen square grid is removed if, at some base-3
!> digit k, x_k = y_k = 1.
!>   * dual (site) carpet: the 8**gen surviving sites (centres of the kept squares)
!>   * vertex carpet:      the corners of the kept squares, (3**gen+1)**2 grid
!> Nearest-neighbour bonds of the square lattice, length 1. Bipartite with
!> sublattice A = (x+y) even, sites 1..N_A, then B; each in row-major order
!> (y outer, x inner). bond(nb,:) = (A site, B site). Four commuting families:
!> fam = 1,2 x-bonds starting at even/odd x, fam = 3,4 y-bonds at even/odd y.
!--------------------------------------------------------------------

module Sierpinski_mod
  implicit none
  private
  public :: Sierpinski_graph, Make_Sierpinski, Sierpinski_N_A, Make_Sierpinski_carpet, &
       &    Make_Sierpinski_lattice, Is_Sierpinski_lattice

  type Sierpinski_graph
     integer :: gen, M, N_A, N_bonds
     real(kind=kind(0.d0)), allocatable :: pos(:,:)    ! pos(M,2); bond length = 1
     integer,               allocatable :: bond(:,:)   ! bond(N_bonds,2) = (centre, vertex)
     integer,               allocatable :: fam(:)      ! checkerboard family (gasket 1..3, carpet 1..4)
     integer,               allocatable :: sublat(:)   ! 1 = A, 2 = B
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

  !> .true. for the Lattice_type names (upper case) of this module.
  pure logical function Is_Sierpinski_lattice(name)
    character(len=*), intent(in) :: name
    Is_Sierpinski_lattice = name == "SIERPINSKI" .or. name == "SIERPINSKI_CARPET" &
         &                  .or. name == "SIERPINSKI_CARPET_VERTEX"
  end function Is_Sierpinski_lattice

  !> Graph of Lattice_type name (upper case) and generation gen.
  subroutine Make_Sierpinski_lattice(name, gen, G)
    character(len=*),       intent(in)  :: name
    integer,                intent(in)  :: gen
    type(Sierpinski_graph), intent(out) :: G
    select case (name)
    case ("SIERPINSKI")
       call Make_Sierpinski(gen, G)
    case ("SIERPINSKI_CARPET")
       call Make_Sierpinski_carpet(gen, .false., G)
    case ("SIERPINSKI_CARPET_VERTEX")
       call Make_Sierpinski_carpet(gen, .true., G)
    case default
       error stop 'Make_Sierpinski_lattice: unknown lattice type'
    end select
  end subroutine Make_Sierpinski_lattice

  !> .true. if square (x,y), 0 <= x,y < 3**gen, survives in the carpet of generation gen.
  pure logical function Carpet_keep(x, y, gen)
    integer, intent(in) :: x, y, gen
    integer :: a, b, k
    a = x;  b = y;  Carpet_keep = .true.
    do k = 1, gen
       if (mod(a,3) == 1 .and. mod(b,3) == 1) then
          Carpet_keep = .false.
          return
       endif
       a = a/3;  b = b/3
    enddo
  end function Carpet_keep

  !> Sierpinski carpet of generation gen; vertex = .false.: dual (site) carpet,
  !> vertex = .true.: corners of the kept squares. See the module header.
  subroutine Make_Sierpinski_carpet(gen, vertex, G)
    integer,                intent(in)  :: gen
    logical,                intent(in)  :: vertex
    type(Sierpinski_graph), intent(out) :: G
    logical, allocatable :: inside(:,:)
    integer, allocatable :: id(:,:)
    integer :: n, L, x, y, s, nb, pass

    n = 3**gen
    if (vertex) then
       L = n + 1
       allocate(inside(0:L-1, 0:L-1));  inside = .false.
       do y = 0, n-1
          do x = 0, n-1
             if (Carpet_keep(x, y, gen)) inside(x:x+1, y:y+1) = .true.
          enddo
       enddo
    else
       L = n
       allocate(inside(0:L-1, 0:L-1))
       do y = 0, n-1
          do x = 0, n-1
             inside(x,y) = Carpet_keep(x, y, gen)
          enddo
       enddo
    endif

    ! Sites: sublattice A ((x+y) even) first, then B, row-major
    allocate(id(0:L-1, 0:L-1));  id = 0
    G%M = 0;  G%N_A = 0
    do s = 0, 1
       do y = 0, L-1
          do x = 0, L-1
             if (inside(x,y) .and. mod(x+y,2) == s) then
                G%M = G%M + 1;  id(x,y) = G%M
             endif
          enddo
       enddo
       if (s == 0) G%N_A = G%M
    enddo

    G%gen = gen
    allocate(G%pos(G%M,2), G%sublat(G%M))
    G%sublat(1:G%N_A) = 1;  G%sublat(G%N_A+1:) = 2
    do y = 0, L-1
       do x = 0, L-1
          if (id(x,y) > 0) G%pos(id(x,y),:) = [dble(x), dble(y)]
       enddo
    enddo

    ! Bonds: pass 1 counts, pass 2 stores
    do pass = 1, 2
       nb = 0
       do y = 0, L-1
          do x = 0, L-1
             if (id(x,y) == 0) cycle
             if (x+1 <= L-1) then
                if (id(x+1,y) > 0) then
                   nb = nb + 1
                   if (pass == 2) call add_bond(nb, id(x,y), id(x+1,y), 1 + mod(x,2))
                endif
             endif
             if (y+1 <= L-1) then
                if (id(x,y+1) > 0) then
                   nb = nb + 1
                   if (pass == 2) call add_bond(nb, id(x,y), id(x,y+1), 3 + mod(y,2))
                endif
             endif
          enddo
       enddo
       if (pass == 1) then
          G%N_bonds = nb
          allocate(G%bond(nb,2), G%fam(nb))
       endif
    enddo

  contains

    subroutine add_bond(nb, i, j, f)
      integer, intent(in) :: nb, i, j, f
      if (G%sublat(i) == 1) then
         G%bond(nb,:) = [i, j]
      else
         G%bond(nb,:) = [j, i]
      endif
      G%fam(nb) = f
    end subroutine add_bond

  end subroutine Make_Sierpinski_carpet

end module Sierpinski_mod
