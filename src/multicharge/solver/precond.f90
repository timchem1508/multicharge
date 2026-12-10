! This file is part of multicharge.
! SPDX-Identifier: Apache-2.0
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.

!> @file multicharge/solver/precond.f90
!> Provides preconditioners for the iterative linear system solvers

!> Preconditioners of the linear system for the conjugate gradient solver.
!>
!> The factorized sparse approximate inverse approximates the inverse of the
!> linear system matrix by M^-1 = G^T G with a sparse triangular factor G.
!> Each row of G is obtained independently from a small dense system in the
!> neighbourhood of an atom, which keeps the setup local and parallel, and the
!> application only requires two sparse matrix-vector products.
!>
!> For a Coulomb matrix with a 1/r tail the local factor misses the long-range
!> coupling, the preconditioned matrix keeps a few large eigenvalues of smooth
!> collective modes (total charge, dipoles, ...) that grow with the size of the
!> molecule. These modes are deflated by a Galerkin projection onto piecewise
!> constant functions on coarse cells in the balancing Neumann-Neumann form,
!> which keeps the number of iterations nearly independent of the system size.
!>
!> L. Yu. Kolotilina and A. Yu. Yeremin, *SIAM J. Matrix Anal. Appl.*,
!> **1993**, 14, 45.
!> DOI: [10.1137/0614004](https://doi.org/10.1137/0614004)
!>
!> J. M. Tang, R. Nabben, C. Vuik and Y. A. Erlangga, *J. Sci. Comput.*,
!> **2009**, 39, 340.
!> DOI: [10.1007/s10915-009-9272-6](https://doi.org/10.1007/s10915-009-9272-6)
module multicharge_solver_precond
   use mctc_csrlist, only : csr_list
   use mctc_env, only : error_type, fatal_error, i8, wp
   use mctc_io, only : structure_type
   use multicharge_blas, only : gemv, symv
   use multicharge_solver_trialprod, only : trialprod
   implicit none
   private

   public :: precond_type, identity_precond, jacobi_precond, fsai_precond
   public :: new_jacobi_precond, new_fsai_precond, precond_kind


   !> Available preconditioners
   type :: enum_precond

      !> Preconditioner preferred by the charge model
      integer :: auto = -1

      !> No preconditioning
      integer :: none = 0

      !> Inverse diagonal of the matrix
      integer :: jacobi = 1

      !> Factorized sparse approximate inverse
      integer :: fsai = 2

   end type enum_precond

   !> Actual enumerator of the preconditioners
   type(enum_precond), parameter :: precond_kind = enum_precond()


   !> Abstract preconditioner, applies an approximate inverse of the matrix
   type, abstract :: precond_type
   contains

      !> Apply the preconditioner to a residual vector
      procedure(apply_precond), deferred :: apply

      !> Name of the preconditioner for printout
      procedure(get_name), deferred :: get_name

   end type precond_type


   abstract interface
      !> Apply the preconditioner to a residual vector
      subroutine apply_precond(self, rvec, zvec)
         import :: precond_type, wp

         !> Preconditioner instance
         class(precond_type), intent(in) :: self

         !> Residual vector
         real(wp), intent(in) :: rvec(:)

         !> Preconditioned residual vector
         real(wp), intent(out) :: zvec(:)

      end subroutine apply_precond

      !> Name of the preconditioner for printout
      pure function get_name(self) result(name)
         import :: precond_type

         !> Preconditioner instance
         class(precond_type), intent(in) :: self

         !> Name of the preconditioner
         character(len=:), allocatable :: name

      end function get_name
   end interface


   !> Identity, leaves the residual unchanged
   type, extends(precond_type) :: identity_precond
   contains

      !> Copy the residual vector
      procedure :: apply => identity_apply

      !> Name of the preconditioner
      procedure :: get_name => identity_get_name

   end type identity_precond


   !> Jacobi preconditioner using the inverse diagonal of the matrix
   type, extends(precond_type) :: jacobi_precond

      !> Inverse diagonal elements
      real(wp), allocatable :: dinv(:)
   contains

      !> Scale the residual by the inverse diagonal
      procedure :: apply => jacobi_apply

      !> Name of the preconditioner
      procedure :: get_name => jacobi_get_name

   end type jacobi_precond


   !> Factorized sparse approximate inverse M^-1 = G^T G with an optional
   !> deflation of the smooth long-range modes
   type, extends(precond_type) :: fsai_precond

      !> Row offsets of the sparse factor G
      integer(i8), allocatable :: gptr(:)

      !> Column indices of the sparse factor G
      integer, allocatable :: gidx(:)

      !> Values of the sparse factor G
      real(wp), allocatable :: gval(:)

      !> Row offsets of the transposed factor G^T
      integer(i8), allocatable :: tptr(:)

      !> Column indices of the transposed factor G^T
      integer, allocatable :: tidx(:)

      !> Values of the transposed factor G^T
      real(wp), allocatable :: tval(:)

      !> Neighbour cutoff of the sparsity pattern in Bohr
      real(wp) :: cutoff = 0.0_wp

      !> Number of coarse cells of the deflation, zero without deflation
      integer :: ncoarse = 0

      !> Coarse cell index of each atom
      integer, allocatable :: cidx(:)

      !> Inverse of the Galerkin matrix E = Z^T A Z
      real(wp), allocatable :: einv(:, :)

      !> Product of the matrix with the coarse basis A Z, atoms x coarse cells
      real(wp), allocatable :: azmat(:, :)
   contains

      !> Apply the preconditioner to the residual vector
      procedure :: apply => fsai_apply

      !> Name of the preconditioner
      procedure :: get_name => fsai_get_name

   end type fsai_precond


   !> Binary space partitioning trees over the atoms of each coarse cell
   type :: cell_tree

      !> Atom indices ordered such that every node covers a contiguous range
      integer, allocatable :: atom(:)

      !> Root node of each coarse cell
      integer, allocatable :: root(:)

      !> First position of each node in the ordered atom indices
      integer, allocatable :: first(:)

      !> Last position of each node in the ordered atom indices
      integer, allocatable :: last(:)

      !> First of the two consecutive children of each node, zero for a leaf
      integer, allocatable :: child(:)

      !> Centroid of the atoms of each node
      real(wp), allocatable :: center(:, :)

      !> Largest distance of an atom of each node from its centroid
      real(wp), allocatable :: radius(:)

      !> Number of nodes
      integer :: nnode = 0

      !> Largest depth of a node below its root
      integer :: depth = 0

   end type cell_tree


   !> Positive number used to prevent division by zero
   real(wp), parameter :: eps = tiny(1.0_wp)

   !> Minimal number of rows to set up the factor in parallel
   integer, parameter :: min_rows_setup = 256

   !> Minimal number of rows to apply the factor in parallel, below the
   !> overhead of a parallel region exceeds the sparse products
   integer, parameter :: min_rows_apply = 4096

   !> Smallest number of atoms for a deflation
   integer, parameter :: min_rows_deflation = 16

   !> Largest number of coarse cells, bounds the storage of A Z
   integer, parameter :: max_coarse_cells = 300

   !> Edge length of the coarse cells relative to the cutoff of the pattern
   real(wp), parameter :: coarse_cell_scale = 1.6_wp

   !> Largest number of atoms in a leaf of the cell trees
   integer, parameter :: leaf_size = 8

   !> Largest ratio of the radius of a tree node and its distance to an atom
   !> for which the node enters the product A Z by its monopole
   real(wp), parameter :: max_node_ratio = 0.5_wp


contains


!> Create a Jacobi preconditioner from the diagonal of the matrix
subroutine new_jacobi_precond(self, tprod, ndim)

   !> Jacobi preconditioner instance
   type(jacobi_precond), intent(out) :: self

   !> Trial product operator representing the linear system matrix
   class(trialprod), intent(in) :: tprod

   !> Dimension of the linear system
   integer, intent(in) :: ndim

   allocate(self%dinv(ndim))
   call tprod%get_diagonal(self%dinv)
   self%dinv(:) = 1.0_wp / (self%dinv + eps)

end subroutine new_jacobi_precond


!> Create a factorized sparse approximate inverse.
!>
!> Row i of the factor G couples atom i with its neighbours j > i in the
!> pattern, its values solve A(J, J) g = e_i normalized to g_i = 1/sqrt(g_i).
!> Rows with a block that is not positive definite fall back to the inverse
!> square root of the diagonal. For a molecule and a matrix with a long-range
!> 1/r tail, the smooth modes are deflated with a Galerkin coarse matrix.
subroutine new_fsai_precond(self, tprod, pattern, error, mol, long_range)

   !> Factorized sparse approximate inverse instance
   type(fsai_precond), intent(out) :: self

   !> Trial product operator representing the linear system matrix
   class(trialprod), intent(in) :: tprod

   !> Neighbour list defining the sparsity pattern of the factor
   type(csr_list), intent(in) :: pattern

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data, required for the deflation
   type(structure_type), intent(in), optional :: mol

   !> Whether the off-diagonal elements decay as the bare Coulomb interaction
   !> 1/r, enables the deflation for molecules, default is false
   logical, intent(in), optional :: long_range

   integer :: ndim, iat, nrow, info, kk
   integer(i8) :: ij
   logical :: deflate
   integer, allocatable :: cnt(:), mark(:), idx(:)
   real(wp), allocatable :: block(:, :), gvec(:), aval(:)

   if (.not. allocated(pattern%inl) .or. .not. allocated(pattern%nlat)) then
      call fatal_error(error, "Sparsity pattern of the FSAI preconditioner "//&
         & "is not initialized.")
      return
   end if
   ndim = size(pattern%inl) - 1
   if (allocated(pattern%cutoff)) self%cutoff = pattern%cutoff

   deflate = .false.
   if (present(mol) .and. present(long_range)) then
      deflate = long_range .and. .not. any(mol%periodic) &
         & .and. self%cutoff > 0.0_wp .and. mol%nat == ndim &
         & .and. ndim >= min_rows_deflation
   end if

   ! Count the unique neighbours of each row, the diagonal comes first
   allocate(cnt(ndim))
   !$omp parallel default(none) shared(pattern, ndim, cnt) &
   !$omp private(iat, mark, idx, nrow) if(ndim >= min_rows_setup)
   allocate(mark(ndim), source=0)
   !$omp do schedule(dynamic, 64)
   do iat = 1, ndim
      call get_row_pattern(pattern, iat, mark, idx, nrow)
      cnt(iat) = nrow
   end do
   !$omp end do
   deallocate(mark)
   if (allocated(idx)) deallocate(idx)
   !$omp end parallel

   allocate(self%gptr(ndim + 1))
   self%gptr(1) = 1_i8
   do iat = 1, ndim
      self%gptr(iat + 1) = self%gptr(iat) + int(cnt(iat), i8)
   end do
   allocate(self%gidx(self%gptr(ndim + 1) - 1), self%gval(self%gptr(ndim + 1) - 1))

   ! The matrix elements in the pattern enter the product with the coarse basis
   if (deflate) then
      allocate(aval(self%gptr(ndim + 1) - 1))
   else
      allocate(aval(0))
   end if

   ! Solve the local systems of each row independently
   !$omp parallel default(none) shared(self, tprod, pattern, ndim, deflate, aval) &
   !$omp private(iat, mark, idx, nrow, block, gvec, info, kk, ij) &
   !$omp if(ndim >= min_rows_setup)
   allocate(mark(ndim), source=0)
   !$omp do schedule(dynamic, 16)
   do iat = 1, ndim
      call get_row_pattern(pattern, iat, mark, idx, nrow)
      if (allocated(block)) then
         if (size(block, 1) < nrow) deallocate(block, gvec)
      end if
      if (.not. allocated(block)) allocate(block(nrow, nrow), gvec(nrow))
      call tprod%get_block(idx(:nrow), block(:nrow, :nrow))
      if (deflate) then
         ij = self%gptr(iat)
         aval(ij:ij + nrow - 1) = block(1, :nrow)
      end if
      gvec(:nrow) = 0.0_wp
      gvec(1) = 1.0_wp
      call solve_spd(block(:nrow, :nrow), gvec(:nrow), info)
      if (info /= 0 .or. .not. gvec(1) > 0.0_wp) then
         call tprod%get_block(idx(:1), block(:1, :1))
         gvec(:nrow) = 0.0_wp
         gvec(1) = 1.0_wp / max(block(1, 1), eps)
      end if
      gvec(:nrow) = gvec(:nrow) / sqrt(gvec(1))
      do kk = 1, nrow
         ij = self%gptr(iat) + int(kk - 1, i8)
         self%gidx(ij) = idx(kk)
         self%gval(ij) = gvec(kk)
      end do
   end do
   !$omp end do
   deallocate(mark)
   if (allocated(idx)) deallocate(idx)
   if (allocated(block)) deallocate(block, gvec)
   !$omp end parallel

   call transpose_factor(self, ndim)
   if (deflate) call setup_deflation(self, mol, ndim, aval)

end subroutine new_fsai_precond


!> Unique neighbours of a row in the pattern, starting with the diagonal and
!> restricted to the upper triangle
subroutine get_row_pattern(pattern, iat, mark, idx, nrow)

   !> Neighbour list defining the sparsity pattern
   type(csr_list), intent(in) :: pattern

   !> Row index
   integer, intent(in) :: iat

   !> Work array marking visited columns with the current row, size ndim
   integer, intent(inout) :: mark(:)

   !> Column indices of the row
   integer, allocatable, intent(inout) :: idx(:)

   !> Number of unique columns in the row
   integer, intent(out) :: nrow

   integer :: jat
   integer(i8) :: ij, nmax

   nmax = pattern%inl(iat + 1) - pattern%inl(iat) + 1_i8
   if (allocated(idx)) then
      if (size(idx, kind=i8) < nmax) deallocate(idx)
   end if
   if (.not. allocated(idx)) allocate(idx(nmax))

   nrow = 1
   idx(1) = iat
   mark(iat) = iat
   do ij = pattern%inl(iat), pattern%inl(iat + 1) - 1
      jat = pattern%nlat(ij)
      if (jat <= iat .or. mark(jat) == iat) cycle
      mark(jat) = iat
      nrow = nrow + 1
      idx(nrow) = jat
   end do

end subroutine get_row_pattern


!> Solve a small symmetric positive definite system by Cholesky factorization
pure subroutine solve_spd(amat, bvec, info)

   !> Matrix, overwritten by its Cholesky factor
   real(wp), intent(inout) :: amat(:, :)

   !> Right-hand side, overwritten by the solution
   real(wp), intent(inout) :: bvec(:)

   !> Zero on success, otherwise the first non-positive pivot
   integer, intent(out) :: info

   integer :: ii, nn

   nn = size(bvec)
   call factorize_spd(amat, info)
   if (info /= 0) return

   ! Forward substitution L y = b
   do ii = 1, nn
      bvec(ii) = (bvec(ii) - dot_product(amat(ii, :ii - 1), bvec(:ii - 1))) &
         & / amat(ii, ii)
   end do

   ! Backward substitution L^T x = y
   do ii = nn, 1, -1
      bvec(ii) = (bvec(ii) - dot_product(amat(ii + 1:, ii), bvec(ii + 1:))) &
         & / amat(ii, ii)
   end do

end subroutine solve_spd


!> Invert a symmetric positive definite matrix by Cholesky factorization
pure subroutine invert_spd(amat, ainv, info)

   !> Matrix, overwritten by its Cholesky factor
   real(wp), intent(inout) :: amat(:, :)

   !> Inverse matrix
   real(wp), intent(out) :: ainv(:, :)

   !> Zero on success, otherwise the first non-positive pivot
   integer, intent(out) :: info

   integer :: ii, jj, nn

   nn = size(amat, 1)
   call factorize_spd(amat, info)
   if (info /= 0) return

   ainv(:, :) = 0.0_wp
   do jj = 1, nn
      ainv(jj, jj) = 1.0_wp
      do ii = jj, nn
         ainv(ii, jj) = (ainv(ii, jj) - dot_product(amat(ii, jj:ii - 1), &
            & ainv(jj:ii - 1, jj))) / amat(ii, ii)
      end do
      do ii = nn, 1, -1
         ainv(ii, jj) = (ainv(ii, jj) - dot_product(amat(ii + 1:, ii), &
            & ainv(ii + 1:, jj))) / amat(ii, ii)
      end do
      ! Keep the inverse exactly symmetric
      ainv(:jj - 1, jj) = ainv(jj, :jj - 1)
   end do

end subroutine invert_spd


!> Cholesky factorization A = L L^T in the lower triangle of the matrix
pure subroutine factorize_spd(amat, info)

   !> Matrix, overwritten by its Cholesky factor
   real(wp), intent(inout) :: amat(:, :)

   !> Zero on success, otherwise the first non-positive pivot
   integer, intent(out) :: info

   integer :: ii, jj, nn
   real(wp) :: piv

   nn = size(amat, 1)
   info = 0
   do jj = 1, nn
      piv = amat(jj, jj) - dot_product(amat(jj, :jj - 1), amat(jj, :jj - 1))
      if (.not. piv > 0.0_wp) then
         info = jj
         return
      end if
      amat(jj, jj) = sqrt(piv)
      do ii = jj + 1, nn
         amat(ii, jj) = (amat(ii, jj) - dot_product(amat(ii, :jj - 1), &
            & amat(jj, :jj - 1))) / amat(jj, jj)
      end do
   end do

end subroutine factorize_spd


!> Store the transposed factor for a gather-only application
subroutine transpose_factor(self, ndim)

   !> Factorized sparse approximate inverse instance
   type(fsai_precond), intent(inout) :: self

   !> Dimension of the linear system
   integer, intent(in) :: ndim

   integer :: iat, jat
   integer(i8) :: ij, pos
   integer(i8), allocatable :: fill(:)

   allocate(self%tptr(ndim + 1), source=0_i8)
   do ij = 1, size(self%gidx, kind=i8)
      jat = self%gidx(ij)
      self%tptr(jat + 1) = self%tptr(jat + 1) + 1_i8
   end do
   self%tptr(1) = 1_i8
   do iat = 1, ndim
      self%tptr(iat + 1) = self%tptr(iat + 1) + self%tptr(iat)
   end do

   allocate(self%tidx(size(self%gidx)), self%tval(size(self%gval)))
   allocate(fill(ndim))
   fill(:) = self%tptr(:ndim)
   do iat = 1, ndim
      do ij = self%gptr(iat), self%gptr(iat + 1) - 1
         jat = self%gidx(ij)
         pos = fill(jat)
         self%tidx(pos) = iat
         self%tval(pos) = self%gval(ij)
         fill(jat) = pos + 1_i8
      end do
   end do

end subroutine transpose_factor


!> Construct the Galerkin deflation of the smooth modes of a molecule.
!>
!> The coarse basis Z holds the indicator functions of the coarse cells. The
!> product W = A Z takes the matrix elements within the cutoff of the pattern
!> and the bare Coulomb interaction 1/r beyond, where the Gaussian damping of
!> the charges has decayed. The Galerkin matrix E = Z^T W is inverted, the
!> deflation is skipped if it is not positive definite.
subroutine setup_deflation(self, mol, ndim, aval)

   !> Factorized sparse approximate inverse instance
   type(fsai_precond), intent(inout) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Dimension of the linear system
   integer, intent(in) :: ndim

   !> Matrix elements in the sparsity pattern of the factor
   real(wp), intent(in) :: aval(:)

   integer :: nc, info
   integer, allocatable :: cidx(:)
   real(wp), allocatable :: azmat(:, :), emat(:, :), einv(:, :)
   type(cell_tree) :: tree

   call get_coarse_cells(mol, coarse_cell_scale * self%cutoff, nc, cidx)
   if (nc == 0) return

   allocate(azmat(ndim, nc), source=0.0_wp)
   call add_near_product(self, cidx, aval, azmat)

   call new_cell_tree(tree, mol%xyz, cidx, nc)
   call add_far_product(tree, mol%xyz, self%cutoff, azmat)

   allocate(emat(nc, nc), einv(nc, nc))
   call get_galerkin_matrix(cidx, azmat, emat)
   call invert_spd(emat, einv, info)
   if (info /= 0) return

   self%ncoarse = nc
   call move_alloc(cidx, self%cidx)
   call move_alloc(azmat, self%azmat)
   call move_alloc(einv, self%einv)

end subroutine setup_deflation


!> Assign the atoms of a molecule to the cells of a regular coarse grid.
!>
!> The grid spans the bounding box of the atoms, empty cells are dropped and
!> the cells are enlarged to bound their number. A single cell returns no grid.
subroutine get_coarse_cells(mol, edge, ncoarse, cidx)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Target edge length of the coarse cells in Bohr
   real(wp), intent(in) :: edge

   !> Number of non-empty coarse cells, zero if no grid is set up
   integer, intent(out) :: ncoarse

   !> Coarse cell index of each atom
   integer, allocatable, intent(out) :: cidx(:)

   integer :: iat, idir, ic, ngrid(3), ix(3)
   integer, allocatable :: map(:)
   real(wp) :: xmin(3), span(3), shrink

   ncoarse = 0
   xmin = minval(mol%xyz, dim=2)
   span = maxval(mol%xyz, dim=2) - xmin
   ngrid = max(1, ceiling(span / edge))
   if (product(ngrid) > max_coarse_cells) then
      shrink = (real(max_coarse_cells, wp) / real(product(ngrid), wp)) &
         & **(1.0_wp / 3.0_wp)
      ngrid = max(1, nint(real(ngrid, wp) * shrink))
   end if
   if (product(ngrid) <= 1) return

   ! Number the non-empty cells in the order of their first atom
   allocate(cidx(mol%nat), map(product(ngrid)), source=0)
   do iat = 1, mol%nat
      do idir = 1, 3
         if (span(idir) > eps) then
            ix(idir) = int((mol%xyz(idir, iat) - xmin(idir)) / span(idir) &
               & * real(ngrid(idir), wp))
         else
            ix(idir) = 0
         end if
      end do
      ix = min(ngrid - 1, max(0, ix))
      ic = 1 + ix(1) + ngrid(1) * (ix(2) + ngrid(2) * ix(3))
      if (map(ic) == 0) then
         ncoarse = ncoarse + 1
         map(ic) = ncoarse
      end if
      cidx(iat) = map(ic)
   end do

   if (ncoarse <= 1) then
      ncoarse = 0
      deallocate(cidx)
   end if

end subroutine get_coarse_cells


!> Add the matrix elements in the pattern to the product A Z, the factor stores
!> each pair once in the row of the smaller index
subroutine add_near_product(self, cidx, aval, azmat)

   !> Factorized sparse approximate inverse instance
   type(fsai_precond), intent(in) :: self

   !> Coarse cell index of each atom
   integer, intent(in) :: cidx(:)

   !> Matrix elements in the sparsity pattern of the factor
   real(wp), intent(in) :: aval(:)

   !> Product of the matrix with the coarse basis
   real(wp), intent(inout) :: azmat(:, :)

   integer :: iat, jat
   integer(i8) :: ij

   do iat = 1, size(cidx)
      do ij = self%gptr(iat), self%gptr(iat + 1) - 1
         jat = self%gidx(ij)
         azmat(iat, cidx(jat)) = azmat(iat, cidx(jat)) + aval(ij)
         if (jat /= iat) azmat(jat, cidx(iat)) = azmat(jat, cidx(iat)) + aval(ij)
      end do
   end do

end subroutine add_near_product


!> Build a binary tree over the atoms of each coarse cell.
!>
!> A node with more than leaf_size atoms is bisected at the midpoint of the
!> longest edge of its bounding box. The children of a node are consecutive
!> and the atoms of every node form a contiguous range of the ordered atoms.
subroutine new_cell_tree(self, xyz, cidx, ncoarse)

   !> Trees over the atoms of the coarse cells
   type(cell_tree), intent(out) :: self

   !> Cartesian coordinates of the atoms
   real(wp), intent(in) :: xyz(:, :)

   !> Coarse cell index of each atom
   integer, intent(in) :: cidx(:)

   !> Number of coarse cells
   integer, intent(in) :: ncoarse

   integer :: nat, iat, ic, inode, ii, jj, axis, tmp, maxnode
   integer, allocatable :: cptr(:), depth(:)
   real(wp) :: lower(3), upper(3), mid

   nat = size(cidx)
   maxnode = 2 * nat
   allocate(self%atom(nat), self%root(ncoarse), self%first(maxnode), &
      & self%last(maxnode), self%child(maxnode), self%center(3, maxnode), &
      & self%radius(maxnode), depth(maxnode))

   ! Sort the atoms by their coarse cell, each cell becomes a root node
   allocate(cptr(ncoarse + 1), source=0)
   do iat = 1, nat
      cptr(cidx(iat) + 1) = cptr(cidx(iat) + 1) + 1
   end do
   cptr(1) = 1
   do ic = 1, ncoarse
      cptr(ic + 1) = cptr(ic + 1) + cptr(ic)
   end do
   do ic = 1, ncoarse
      self%root(ic) = ic
      self%first(ic) = cptr(ic)
      self%last(ic) = cptr(ic) - 1
   end do
   do iat = 1, nat
      ic = cidx(iat)
      self%last(ic) = self%last(ic) + 1
      self%atom(self%last(ic)) = iat
   end do
   self%nnode = ncoarse
   depth(:ncoarse) = 0

   ! Process the nodes in the order of creation, appending their children
   inode = 0
   do while (inode < self%nnode)
      inode = inode + 1
      associate(first => self%first(inode), last => self%last(inode))
         self%center(:, inode) = sum(xyz(:, self%atom(first:last)), dim=2) &
            & / real(last - first + 1, wp)
         self%radius(inode) = 0.0_wp
         lower(:) = huge(1.0_wp)
         upper(:) = -huge(1.0_wp)
         do ii = first, last
            iat = self%atom(ii)
            self%radius(inode) = max(self%radius(inode), &
               & norm2(xyz(:, iat) - self%center(:, inode)))
            lower = min(lower, xyz(:, iat))
            upper = max(upper, xyz(:, iat))
         end do
         self%child(inode) = 0
         if (last - first + 1 <= leaf_size) cycle

         ! Partition the atoms below and above the midpoint of the longest edge
         axis = maxloc(upper - lower, dim=1)
         mid = 0.5_wp * (lower(axis) + upper(axis))
         ii = first
         jj = last
         do while (ii <= jj)
            if (xyz(axis, self%atom(ii)) < mid) then
               ii = ii + 1
            else
               tmp = self%atom(ii)
               self%atom(ii) = self%atom(jj)
               self%atom(jj) = tmp
               jj = jj - 1
            end if
         end do
         ! Coinciding atoms cannot be separated and remain in a leaf
         if (ii == first .or. ii > last) cycle

         self%child(inode) = self%nnode + 1
         self%first(self%nnode + 1) = first
         self%last(self%nnode + 1) = ii - 1
         self%first(self%nnode + 2) = ii
         self%last(self%nnode + 2) = last
      end associate
      depth(self%nnode + 1:self%nnode + 2) = depth(inode) + 1
      self%depth = max(self%depth, depth(inode) + 1)
      self%nnode = self%nnode + 2
   end do

end subroutine new_cell_tree


!> Add the bare Coulomb interaction beyond the cutoff to the product A Z.
!>
!> The tree of each coarse cell is traversed from its root, a node enters by
!> its monopole if it is well separated from the atom and all of its atoms lie
!> beyond the cutoff. The dipole of unit charges vanishes about the centroid,
!> so the monopole is accurate to second order. A distant cell is accepted at
!> its root, such that the cost grows as N log N for a bounded number of cells.
subroutine add_far_product(tree, xyz, cutoff, azmat)

   !> Trees over the atoms of the coarse cells
   type(cell_tree), intent(in) :: tree

   !> Cartesian coordinates of the atoms
   real(wp), intent(in) :: xyz(:, :)

   !> Cutoff of the matrix elements already in the product
   real(wp), intent(in) :: cutoff

   !> Product of the matrix with the coarse basis
   real(wp), intent(inout) :: azmat(:, :)

   integer :: nat, ic, iat, inode, ii, nstack
   integer, allocatable :: stack(:)
   real(wp) :: cutoff2, dist, r2, pot

   nat = size(xyz, 2)
   cutoff2 = cutoff**2

   !$omp parallel default(none) &
   !$omp shared(tree, xyz, cutoff, cutoff2, azmat, nat) &
   !$omp private(ic, iat, inode, ii, nstack, stack, dist, r2, pot) &
   !$omp if(nat >= min_rows_setup)
   allocate(stack(tree%depth + 2))
   !$omp do schedule(dynamic, 1)
   do ic = 1, size(tree%root)
      do iat = 1, nat
         pot = 0.0_wp
         nstack = 1
         stack(1) = tree%root(ic)
         do while (nstack > 0)
            inode = stack(nstack)
            nstack = nstack - 1
            dist = norm2(xyz(:, iat) - tree%center(:, inode))
            if (dist > tree%radius(inode) + cutoff &
               & .and. tree%radius(inode) < max_node_ratio * dist) then
               pot = pot + real(tree%last(inode) - tree%first(inode) + 1, wp) / dist
            else if (tree%child(inode) == 0) then
               do ii = tree%first(inode), tree%last(inode)
                  r2 = sum((xyz(:, iat) - xyz(:, tree%atom(ii)))**2)
                  if (r2 > cutoff2) pot = pot + 1.0_wp / sqrt(r2)
               end do
            else
               stack(nstack + 1) = tree%child(inode)
               stack(nstack + 2) = tree%child(inode) + 1
               nstack = nstack + 2
            end if
         end do
         azmat(iat, ic) = azmat(iat, ic) + pot
      end do
   end do
   !$omp end do
   deallocate(stack)
   !$omp end parallel

end subroutine add_far_product


!> Galerkin matrix E = Z^T W from the product W = A Z, symmetrized against
!> the approximate far field
subroutine get_galerkin_matrix(cidx, azmat, emat)

   !> Coarse cell index of each atom
   integer, intent(in) :: cidx(:)

   !> Product of the matrix with the coarse basis
   real(wp), intent(in) :: azmat(:, :)

   !> Galerkin matrix
   real(wp), intent(out) :: emat(:, :)

   integer :: iat, jc

   !$omp parallel do default(none) shared(cidx, azmat, emat) private(iat, jc) &
   !$omp if(size(cidx) >= min_rows_setup)
   do jc = 1, size(azmat, 2)
      emat(:, jc) = 0.0_wp
      do iat = 1, size(cidx)
         emat(cidx(iat), jc) = emat(cidx(iat), jc) + azmat(iat, jc)
      end do
   end do
   !$omp end parallel do
   emat(:, :) = 0.5_wp * (emat + transpose(emat))

end subroutine get_galerkin_matrix


!> Copy the residual vector
subroutine identity_apply(self, rvec, zvec)

   !> Identity preconditioner instance
   class(identity_precond), intent(in) :: self

   !> Residual vector
   real(wp), intent(in) :: rvec(:)

   !> Preconditioned residual vector
   real(wp), intent(out) :: zvec(:)

   zvec(:) = rvec

end subroutine identity_apply


!> Scale the residual by the inverse diagonal
subroutine jacobi_apply(self, rvec, zvec)

   !> Jacobi preconditioner instance
   class(jacobi_precond), intent(in) :: self

   !> Residual vector
   real(wp), intent(in) :: rvec(:)

   !> Preconditioned residual vector
   real(wp), intent(out) :: zvec(:)

   zvec(:) = self%dinv * rvec

end subroutine jacobi_apply


!> Apply G^T G and the optional deflation to the residual vector.
!>
!> The deflation applies the balancing Neumann-Neumann form
!> (I - Q A) M (I - A Q) + Q with Q = Z E^-1 Z^T, which is symmetric for the
!> approximate product A Z and maps the smooth modes onto the identity.
subroutine fsai_apply(self, rvec, zvec)

   !> Factorized sparse approximate inverse instance
   class(fsai_precond), intent(in) :: self

   !> Residual vector
   real(wp), intent(in) :: rvec(:)

   !> Preconditioned residual vector
   real(wp), intent(out) :: zvec(:)

   integer :: ndim
   real(wp), allocatable :: gres(:), cvec(:), dvec(:), pvec(:)

   ndim = size(self%gptr) - 1
   allocate(gres(ndim))

   if (self%ncoarse == 0) then
      call fsai_raw_apply(self, ndim, rvec, gres, zvec)
      return
   end if

   allocate(cvec(self%ncoarse), dvec(self%ncoarse), pvec(ndim))

   ! Coarse residual Z^T r and the projected residual (I - A Q) r
   call restrict_coarse(self%cidx, rvec, cvec)
   call symv(self%einv, cvec, dvec)
   pvec(:) = rvec
   call gemv(self%azmat, dvec, pvec, alpha=-1.0_wp, beta=1.0_wp)
   call fsai_raw_apply(self, ndim, pvec, gres, zvec)

   ! Coarse solution E^-1 (Z^T r - W^T z) added to z
   call gemv(self%azmat, zvec, cvec, alpha=-1.0_wp, beta=1.0_wp, trans="t")
   call symv(self%einv, cvec, dvec)
   call prolong_coarse(self%cidx, dvec, pvec)
   zvec(:) = zvec + pvec

end subroutine fsai_apply


!> Apply G^T G to a vector
subroutine fsai_raw_apply(self, ndim, rvec, gres, zvec)

   !> Factorized sparse approximate inverse instance
   type(fsai_precond), intent(in) :: self

   !> Dimension of the linear system
   integer, intent(in) :: ndim

   !> Input vector
   real(wp), intent(in) :: rvec(:)

   !> Intermediate vector G * rvec
   real(wp), intent(inout) :: gres(:)

   !> Output vector G^T * gres
   real(wp), intent(out) :: zvec(:)

   integer :: iat
   integer(i8) :: ij
   real(wp) :: tmp

   !$omp parallel default(none) shared(self, rvec, zvec, gres, ndim) &
   !$omp private(iat, ij, tmp) if(ndim >= min_rows_apply)
   !$omp do schedule(static)
   do iat = 1, ndim
      tmp = 0.0_wp
      do ij = self%gptr(iat), self%gptr(iat + 1) - 1
         tmp = tmp + self%gval(ij) * rvec(self%gidx(ij))
      end do
      gres(iat) = tmp
   end do
   !$omp end do
   !$omp do schedule(static)
   do iat = 1, ndim
      tmp = 0.0_wp
      do ij = self%tptr(iat), self%tptr(iat + 1) - 1
         tmp = tmp + self%tval(ij) * gres(self%tidx(ij))
      end do
      zvec(iat) = tmp
   end do
   !$omp end do
   !$omp end parallel

end subroutine fsai_raw_apply


!> Restrict an atomic vector to the coarse cells by summation
pure subroutine restrict_coarse(cidx, fvec, cvec)

   !> Coarse cell index of each atom
   integer, intent(in) :: cidx(:)

   !> Atomic vector
   real(wp), intent(in) :: fvec(:)

   !> Coarse vector
   real(wp), intent(out) :: cvec(:)

   integer :: iat

   cvec(:) = 0.0_wp
   do iat = 1, size(cidx)
      cvec(cidx(iat)) = cvec(cidx(iat)) + fvec(iat)
   end do

end subroutine restrict_coarse


!> Prolongate a coarse vector to the atoms
pure subroutine prolong_coarse(cidx, cvec, fvec)

   !> Coarse cell index of each atom
   integer, intent(in) :: cidx(:)

   !> Coarse vector
   real(wp), intent(in) :: cvec(:)

   !> Atomic vector
   real(wp), intent(out) :: fvec(:)

   fvec(:) = cvec(cidx)

end subroutine prolong_coarse


!> Name of the identity preconditioner
pure function identity_get_name(self) result(name)

   !> Identity preconditioner instance
   class(identity_precond), intent(in) :: self

   !> Name of the preconditioner
   character(len=:), allocatable :: name

   name = "None"

end function identity_get_name


!> Name of the Jacobi preconditioner
pure function jacobi_get_name(self) result(name)

   !> Jacobi preconditioner instance
   class(jacobi_precond), intent(in) :: self

   !> Name of the preconditioner
   character(len=:), allocatable :: name

   name = "Jacobi (Diagonal)"

end function jacobi_get_name


!> Name of the factorized sparse approximate inverse with its cutoff and the
!> number of coarse cells of the deflation
pure function fsai_get_name(self) result(name)

   !> Factorized sparse approximate inverse instance
   class(fsai_precond), intent(in) :: self

   !> Name of the preconditioner
   character(len=:), allocatable :: name

   character(len=32) :: buffer

   write(buffer, "(f0.2)") self%cutoff
   name = "FSAI (cutoff " // trim(buffer) // " Bohr)"
   if (self%ncoarse > 0) then
      write(buffer, "(i0)") self%ncoarse
      name = name // " + deflation (" // trim(buffer) // " cells)"
   end if

end function fsai_get_name


end module multicharge_solver_precond
