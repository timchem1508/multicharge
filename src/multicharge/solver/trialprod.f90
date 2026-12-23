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

!> @file multicharge/solver/trialprod.f90
!> Provides a general base class for the multiplication between
!> a linear system matrix and a trial vector.

!> Abstract operator for the linear system matrix-vector product
module multicharge_solver_trialprod
   use mctc_csrlist, only : csr_list, spsymv_csr
   use mctc_env, only : wp
   use multicharge_blas, only : symv
   use multicharge_model_cache, only : mchrg_cache
   implicit none
   private

   public :: trialprod, dense_trialprod, csr_trialprod


   !> Abstract product of the linear system matrix with a trial vector
   type, abstract :: trialprod

      !> Cache holding the linear system, referenced but not owned
      type(mchrg_cache), pointer :: cache => null()
   contains

      !> Multiply the linear system matrix with a trial vector
      procedure(multiply), deferred :: multiply

      !> Diagonal of the linear system matrix
      procedure(get_diagonal), deferred :: get_diagonal

   end type trialprod


   abstract interface
      !> Multiply the linear system matrix with a trial vector
      subroutine multiply(self, x, y)
         import :: trialprod, wp

         !> Matrix-vector multiplication type
         class(trialprod), intent(in) :: self

         !> Trial vector
         real(wp), intent(in) :: x(:)

         !> Resulting vector
         real(wp), intent(out) :: y(:)

      end subroutine multiply

      !> Extract the diagonal of the linear system matrix
      subroutine get_diagonal(self, diag)
         import :: trialprod, wp

         !> Matrix-vector multiplication type
         class(trialprod), intent(in) :: self

         !> Leading diagonal elements of the matrix
         real(wp), intent(out) :: diag(:)

      end subroutine get_diagonal
   end interface


   !> Trial product with the dense coefficient matrix stored in the cache
   type, extends(trialprod) :: dense_trialprod
   contains

      !> Perform dense matrix-vector multiplication
      procedure :: multiply => dense_multiply

      !> Diagonal of the dense matrix
      procedure :: get_diagonal => dense_diagonal

   end type dense_trialprod


   !> Trial product with the coefficient matrix stored in the sparsity
   !> pattern of a CSR neighbour list
   type, extends(trialprod) :: csr_trialprod

      !> CSR neighbour list defining the sparsity pattern, referenced but not owned
      type(csr_list), pointer :: list => null()
   contains

      !> Perform sparse matrix-vector multiplication
      procedure :: multiply => csr_multiply

      !> Diagonal of the sparse matrix
      procedure :: get_diagonal => csr_diagonal

   end type csr_trialprod


contains


!> Perform dense matrix-vector multiplication with the leading size(x) block
!> of the cached matrix
subroutine dense_multiply(self, x, y)

   !> Dense trial product operator
   class(dense_trialprod), intent(in) :: self

   !> Trial vector
   real(wp), intent(in) :: x(:)

   !> Resulting vector
   real(wp), intent(out) :: y(:)

   call symv(self%cache%amat, x, y, n=size(x))

end subroutine dense_multiply


!> Extract the leading diagonal elements of the cached matrix
subroutine dense_diagonal(self, diag)

   !> Dense trial product operator
   class(dense_trialprod), intent(in) :: self

   !> Leading diagonal elements of the matrix
   real(wp), intent(out) :: diag(:)

   integer :: ic

   do ic = 1, size(diag)
      diag(ic) = self%cache%amat(ic, ic)
   end do

end subroutine dense_diagonal


!> Perform sparse matrix-vector multiplication with the cached CSR matrix
subroutine csr_multiply(self, x, y)

   !> Sparse trial product operator
   class(csr_trialprod), intent(in) :: self

   !> Trial vector
   real(wp), intent(in) :: x(:)

   !> Resulting vector
   real(wp), intent(out) :: y(:)

   ! Each pair is stored at its upper entry, a complete list repeats the pattern of
   ! the lower triangle without using its values
   call spsymv_csr(size(x), self%cache%alist, self%list%inl, self%list%nlat, x, y, &
      & uplo="u")

end subroutine csr_multiply


!> Extract the diagonal of the cached CSR matrix, the first entry of each row
subroutine csr_diagonal(self, diag)

   !> Sparse trial product operator
   class(csr_trialprod), intent(in) :: self

   !> Leading diagonal elements of the matrix
   real(wp), intent(out) :: diag(:)

   integer :: ic

   do ic = 1, size(diag)
      diag(ic) = self%cache%alist(self%list%inl(ic))
   end do

end subroutine csr_diagonal


end module multicharge_solver_trialprod
