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

module test_solver
   use mctc_csrlist, only : csr_list
   use mctc_env, only : wp, i8
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, test_failed
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_solver, only : new_mchrg_solver, trialprod, dense_trialprod
   use multicharge_solver_cg, only : cg_solver, new_cg_solver, cg_input
   use multicharge_solver_direct, only : direct_solver, new_direct_solver, &
      & direct_input
   use multicharge_solver_type, only : mchrg_solver_type, mchrg_solver_input
   implicit none
   private

   public :: collect_solver

   real(wp), parameter :: thr = 100 * epsilon(1.0_wp)
   real(wp), parameter :: thr1 = 1.0e5_wp*epsilon(1.0_wp)
   real(wp), parameter :: thr2 = sqrt(epsilon(1.0_wp))
   real(wp), parameter :: thr_rel = 1.0e-6_wp

   !> Solver input unknown to the solver factory
   type, extends(mchrg_solver_input) :: unknown_input
   end type unknown_input

   !> Matrix-free shifted 1D Laplacian, tridiagonal with 2 + shift and -1
   type, extends(trialprod) :: laplace_trialprod

      !> Diagonal shift keeping the operator positive definite
      real(wp) :: shift = 0.5_wp
   contains

      !> Apply the shifted Laplacian to a trial vector
      procedure :: multiply => laplace_multiply

      !> Diagonal of the shifted Laplacian
      procedure :: get_diagonal => laplace_diagonal

   end type laplace_trialprod


contains


!> Collect all unit tests for the CG solver
subroutine collect_solver(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("cg-identity-2x2", test_cg_identity_2x2), &
      & new_unittest("cg-diagonal-5x5", test_cg_diagonal_5x5), &
      & new_unittest("cg-spd-small", test_cg_spd_small), &
      & new_unittest("cg-spd-large", test_cg_spd_large), &
      & new_unittest("cg-ill-conditioned", test_cg_ill_conditioned), &
      & new_unittest("cg-zero-rhs", test_cg_zero_rhs), &
      & new_unittest("cg-random-spd", test_cg_random_spd), &
      & new_unittest("cg-invalid-input", test_cg_invalid_input), &
      & new_unittest("cg-not-converged", test_cg_not_converged), &
      & new_unittest("cg-breakdown", test_cg_breakdown), &
      & new_unittest("cg-verbosity", test_cg_verbosity), &
      & new_unittest("cg-laplacian", test_cg_laplacian), &
      & new_unittest("cg-matrix-free", test_cg_matrix_free), &
      & new_unittest("cg-preconditioner", test_cg_preconditioner), &
      & new_unittest("cg-small-rhs", test_cg_small_rhs), &
      & new_unittest("direct-inverse", test_direct_inverse), &
      & new_unittest("direct-singular", test_direct_singular), &
      & new_unittest("direct-verbosity", test_direct_verbosity), &
      & new_unittest("solver-factory", test_solver_factory), &
      & new_unittest("solver-factory-unknown", test_solver_factory_unknown), &
      & new_unittest("block-cg-dense", test_block_cg_dense), &
      & new_unittest("block-cg-sparse", test_block_cg_sparse), &
      & new_unittest("cg-invert-dense", test_cg_invert_dense), &
      & new_unittest("cg-invert-list-half", test_cg_invert_list_half), &
      & new_unittest("cg-invert-list-local", test_cg_invert_list_local) &
      & ]

end subroutine collect_solver


!> Solve a linear system given by its dense coefficient matrix
subroutine solve_dense(solver, amat, xvec, vrhs, error, ainv)

   !> Linear system solver
   class(mchrg_solver_type), intent(in) :: solver

   !> Dense coefficient matrix of the linear system
   real(wp), intent(in) :: amat(:, :)

   !> Right-hand side vector
   real(wp), intent(in), contiguous :: xvec(:)

   !> Solution vector
   real(wp), intent(out), contiguous :: vrhs(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional inverse of the coefficient matrix
   real(wp), intent(out), contiguous, optional :: ainv(:, :)

   type(mchrg_cache), target :: cache
   type(dense_trialprod) :: tprod

   cache%amat = amat
   tprod%cache => cache
   call solver%solve(tprod, xvec, vrhs, error, ainv)

end subroutine solve_dense


!> Apply the shifted 1D Laplacian to a trial vector without storing a matrix
subroutine laplace_multiply(self, x, y)

   !> Matrix-free Laplacian operator
   class(laplace_trialprod), intent(in) :: self

   !> Trial vector
   real(wp), intent(in) :: x(:)

   !> Resulting vector
   real(wp), intent(out) :: y(:)

   integer :: i, n

   n = size(x)
   do i = 1, n
      y(i) = (2.0_wp + self%shift) * x(i)
      if (i > 1) y(i) = y(i) - x(i - 1)
      if (i < n) y(i) = y(i) - x(i + 1)
   end do

end subroutine laplace_multiply


!> Diagonal of the shifted 1D Laplacian
subroutine laplace_diagonal(self, diag)

   !> Matrix-free Laplacian operator
   class(laplace_trialprod), intent(in) :: self

   !> Leading diagonal elements of the matrix
   real(wp), intent(out) :: diag(:)

   diag(:) = 2.0_wp + self%shift

end subroutine laplace_diagonal


!> Check that a solution satisfies the linear system
subroutine check_residual(error, amat, xvec, vrhs, message)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Dense coefficient matrix of the linear system
   real(wp), intent(in) :: amat(:, :)

   !> Right-hand side vector
   real(wp), intent(in) :: xvec(:)

   !> Solution vector
   real(wp), intent(in) :: vrhs(:)

   !> Failure message
   character(len=*), intent(in) :: message

   real(wp), allocatable :: res(:)

   res = matmul(amat, vrhs) - xvec
   if (any(abs(res) > thr)) then
      call test_failed(error, message)
      print"(a)", "Residual:"
      print"(3es21.14)", res
   end if

end subroutine check_residual


!> Test: Identity matrix 2x2
subroutine test_cg_identity_2x2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 2
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   real(wp) :: expected(n)

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Identity matrix
   amat = 0.0_wp
   amat(1,1) = 1.0_wp
   amat(2,2) = 1.0_wp

   ! RHS vector
   xvec = [1.0_wp, 2.0_wp]

   ! Initial guess
   vrhs = [0.0_wp, 0.0_wp]

   ! Solve iteratively
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return
   expected = [0.0_wp, 0.0_wp]
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) > thr)) then
      call test_failed(error, "CG solver failed for identity matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_identity_2x2


!> Test: Diagonal matrix 5x5
subroutine test_cg_diagonal_5x5(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 5
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   real(wp) :: expected(n), diag(n)
   integer :: i

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Diagonal matrix with increasing values
   amat = 0.0_wp
   diag = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, 5.0_wp]
   do i = 1, n
      amat(i,i) = diag(i)
   end do

   ! RHS vector
   xvec = [1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp]

   ! Initial guess
   vrhs = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]

   ! Solve
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return
   expected = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) > thr)) then
      call test_failed(error, "CG solver failed for diagonal matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_diagonal_5x5


!> Test: Small SPD matrix
subroutine test_cg_spd_small(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 3
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   real(wp) :: expected(n)

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! SPD matrix
   amat = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
      & 1.0_wp, 3.0_wp, 2.0_wp, &
      & 1.0_wp, 2.0_wp, 4.0_wp], [n, n])

   ! RHS vector
   xvec = [6.0_wp, 6.0_wp, 7.0_wp]

   ! Initial guess
   vrhs = [0.0_wp, 0.0_wp, 0.0_wp]

   ! Solve
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return
   expected = [1.0_wp, 1.0_wp, 1.0_wp]
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) > thr)) then
      call test_failed(error, "CG solver failed for small SPD matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_spd_small


!> Test: Large SPD matrix (1000x1000)
subroutine test_cg_spd_large(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 1000
   real(wp), allocatable :: amat(:,:), xvec(:), vrhs(:)
   real(wp), allocatable :: expected(:), b(:)
   integer :: i, j

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(amat(n,n), xvec(n), vrhs(n), expected(n), b(n))

   ! Create a diagonally dominant SPD matrix
   amat = 0.0_wp
   do i = 1, n
      amat(i,i) = real(n, wp) + real(i, wp)
      do j = 1, n
         if (i /= j) then
            amat(i,j) = 1.0_wp / (abs(i-j) + 1.0_wp)
         end if
      end do
   end do

   ! Create a solution vector
   expected = [(sin(real(i, wp) * 0.1_wp), i=1, n)]

   ! Compute RHS: b = A * expected
   b = 0.0_wp
   do i = 1, n
      do j = 1, n
         b(i) = b(i) + amat(i,j) * expected(j)
      end do
   end do

   ! Initial guess
   vrhs = 0.0_wp
   xvec = b

   ! Solve
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Reference solution
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) / max(1.0_wp, abs(expected)) > thr_rel)) then
      call test_failed(error, "CG solver failed for medium SPD matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_spd_large


!> Test: Ill-conditioned matrix
subroutine test_cg_ill_conditioned(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 8
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   real(wp) :: expected(n), b(n)
   integer :: i

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Create an ill-conditioned diagonal matrix
   amat = 0.0_wp
   do i = 1, n
      amat(i,i) = 10.0_wp ** (-(i-1))
   end do

   ! Solution vector
   expected = [(1.0_wp, i=1, n)]

   ! Compute RHS
   b = 0.0_wp
   do i = 1, n
      b(i) = amat(i,i) * expected(i)
   end do

   ! Initial guess
   vrhs = 0.0_wp
   xvec = b

   ! Solve
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Reference solution
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) / max(1.0_wp, abs(expected)) > thr_rel)) then
      call test_failed(error, "CG solver failed for medium SPD matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_ill_conditioned


!> Test: Zero RHS vector
subroutine test_cg_zero_rhs(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 5
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   real(wp) :: expected(n)
   integer :: i

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Create a simple SPD matrix
   amat = 0.0_wp
   do i = 1, n
      amat(i,i) = real(i, wp)
      if (i > 1) amat(i,i-1) = 0.1_wp
      if (i < n) amat(i,i+1) = 0.1_wp
   end do

   ! Zero RHS
   xvec = 0.0_wp

   ! Expected solution (all zeros)
   expected = 0.0_wp

   ! Solve
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Reference solution
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) / max(1.0_wp, abs(expected)) > thr_rel)) then
      call test_failed(error, "CG solver failed for medium SPD matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_zero_rhs


!> Test: Random SPD matrix
subroutine test_cg_random_spd(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 100
   real(wp), allocatable :: amat(:,:), xvec(:), vrhs(:)
   real(wp), allocatable :: expected(:), b(:), temp(:,:)
   integer :: i, j, k, seed_size
   integer, allocatable :: seed(:)
   real(wp) :: r

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(amat(n,n), xvec(n), vrhs(n), expected(n), b(n), temp(n,n))

   ! Initialize random seed
   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   seed = 12345
   call random_seed(put=seed)

   ! Generate random matrix B
   temp = 0.0_wp
   do i = 1, n
      do j = 1, i
         call random_number(r)
         ! Random values in [-1, 1]
         temp(i,j) = 2.0_wp * r - 1.0_wp
         if (i /= j) then
            ! Make symmetric
            temp(j,i) = temp(i,j)
         end if
      end do
   end do

   ! Create SPD matrix: A = B^T * B + n*I (ensures positive definiteness)
   amat = 0.0_wp
   do i = 1, n
      do j = 1, n
         do k = 1, n
            amat(i,j) = amat(i,j) + temp(k,i) * temp(k,j)
         end do
      end do
      ! Add diagonal dominance
      amat(i,i) = amat(i,i) + real(n, wp)
   end do

   ! Generate random solution vector
   expected = 0.0_wp
   do i = 1, n
      call random_number(r)
      ! Random values in [-1, 1]
      expected(i) = 2.0_wp * r - 1.0_wp
   end do

   ! Compute RHS: b = A * expected
   b = 0.0_wp
   do i = 1, n
      do j = 1, n
         b(i) = b(i) + amat(i,j) * expected(j)
      end do
   end do

   ! Initial guess
   vrhs = 0.0_wp
   xvec = b

   ! Solve
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference direct solver
   deallocate(solver_input)
   deallocate(solver)
   allocate(direct_input :: solver_input)
   select type(solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ! Reference solution
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=expected, error=error)

   ! Check solution
   if (any(abs(vrhs - expected) / max(1.0_wp, abs(expected)) > thr_rel)) then
      call test_failed(error, "CG solver failed for medium SPD matrix")
      print"(a)", "Solution:"
      print"(3es21.14)", vrhs
      print"(a)", "Expected:"
      print"(3es21.14)", expected
   end if

end subroutine test_cg_random_spd


!> Test: Invalid CG settings and requests are rejected
subroutine test_cg_invalid_input(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 3
   real(wp) :: amat(n, n), xvec(n), vrhs(n), ainv(n, n)
   type(cg_input) :: input
   type(cg_solver) :: solver
   type(error_type), allocatable :: solve_error

   amat = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
      & 1.0_wp, 3.0_wp, 2.0_wp, &
      & 1.0_wp, 2.0_wp, 4.0_wp], [n, n])
   xvec = [6.0_wp, 6.0_wp, 7.0_wp]

   input%cgmiter = 0
   call new_cg_solver(solver, input, solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "CG accepted a non-positive iteration limit")
      return
   end if

   deallocate(input%cgmiter)
   input%cgtol = 0.0_wp
   call new_cg_solver(solver, input, solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "CG accepted a non-positive tolerance")
      return
   end if

   deallocate(input%cgtol)
   input%accuracy = -1.0_wp
   call new_cg_solver(solver, input, solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "CG accepted a non-positive accuracy")
      return
   end if

   deallocate(input%accuracy)
   call new_cg_solver(solver, input, error)
   if (allocated(error)) return
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, ainv=ainv, &
      & error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "CG returned an inverse matrix")
      return
   end if

end subroutine test_cg_invalid_input


!> Test: CG reports an error when the iteration limit is exhausted
subroutine test_cg_not_converged(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 3
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   type(cg_input) :: input
   type(cg_solver) :: solver
   type(error_type), allocatable :: solve_error

   amat = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
      & 1.0_wp, 3.0_wp, 2.0_wp, &
      & 1.0_wp, 2.0_wp, 4.0_wp], [n, n])
   xvec = [6.0_wp, 6.0_wp, 7.0_wp]

   input%cgmiter = 1
   call new_cg_solver(solver, input, error)
   if (allocated(error)) return
   vrhs = 0.0_wp
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "CG did not report a missing convergence")
   end if

end subroutine test_cg_not_converged


!> Test: CG reports a breakdown for matrices that are not positive definite
subroutine test_cg_breakdown(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 2
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   type(cg_input) :: input
   type(cg_solver) :: solver
   type(error_type), allocatable :: solve_error

   call new_cg_solver(solver, input, error)
   if (allocated(error)) return

   ! Singular matrix with a right-hand side outside of its range
   amat = reshape([1.0_wp, 1.0_wp, &
      & 1.0_wp, 1.0_wp], [n, n])
   xvec = [1.0_wp, -1.0_wp]
   vrhs = 0.0_wp
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, &
         & "CG did not report a breakdown for a singular matrix")
      return
   end if

   ! Indefinite matrix with negative curvature along the first search direction
   amat = reshape([1.0_wp, 2.0_wp, &
      & 2.0_wp, 1.0_wp], [n, n])
   xvec = [1.0_wp, -1.0_wp]
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, &
         & "CG did not report a breakdown for an indefinite matrix")
   end if

end subroutine test_cg_breakdown


!> Test: CG solves the linear system at every verbosity level
subroutine test_cg_verbosity(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 3
   real(wp) :: amat(n, n), xvec(n), vrhs(n)
   integer :: verbosity, unit
   type(cg_input) :: input
   type(cg_solver) :: solver

   amat = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
      & 1.0_wp, 3.0_wp, 2.0_wp, &
      & 1.0_wp, 2.0_wp, 4.0_wp], [n, n])
   xvec = [6.0_wp, 6.0_wp, 7.0_wp]

   open(newunit=unit, status="scratch")
   do verbosity = 0, 2
      input%verbosity = verbosity
      input%unit = unit
      call new_cg_solver(solver, input, error)
      if (allocated(error)) exit
      call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
      if (allocated(error)) exit
      call check_residual(error, amat, xvec, vrhs, &
         & "CG solution does not satisfy the linear system")
      if (allocated(error)) exit
   end do
   close(unit)
   if (allocated(error)) print '("Verbosity: ", i0)', verbosity

end subroutine test_cg_verbosity


!> Test: CG solves a shifted 1D Laplacian like the direct solver
subroutine test_cg_laplacian(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 50
   real(wp), parameter :: shift = 0.5_wp
   real(wp) :: amat(n, n), xvec(n), vrhs(n), vref(n)
   integer :: i
   type(cg_input) :: input
   type(cg_solver) :: cg
   type(direct_solver) :: direct

   ! Tridiagonal with 2 + shift and -1, positive definite for a positive shift
   amat = 0.0_wp
   do i = 1, n
      amat(i, i) = 2.0_wp + shift
      if (i > 1) amat(i, i - 1) = -1.0_wp
      if (i < n) amat(i, i + 1) = -1.0_wp
      xvec(i) = sin(real(i, wp))
   end do

   input%cgtol = 1.0e-15_wp
   call new_cg_solver(cg, input, error)
   if (allocated(error)) return
   call solve_dense(cg, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference from the direct solver
   call new_direct_solver(direct, direct_input())
   call solve_dense(direct, amat=amat, xvec=xvec, vrhs=vref, error=error)
   if (allocated(error)) return

   call check_residual(error, amat, xvec, vrhs, &
      & "CG solution does not satisfy the linear system")
   if (allocated(error)) return

   if (any(abs(vrhs - vref) > thr1)) then
      call test_failed(error, "CG differs from the direct solution")
      print"(a)", "Difference:"
      print"(5es21.14)", vrhs - vref
   end if

end subroutine test_cg_laplacian


!> Test: CG solves a matrix-free system given only by its trial product
subroutine test_cg_matrix_free(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 50
   real(wp), parameter :: shift = 0.5_wp
   real(wp) :: amat(n, n), xvec(n), vrhs(n), vref(n)
   integer :: i
   type(cg_input) :: input
   type(cg_solver) :: cg
   type(direct_solver) :: direct
   type(laplace_trialprod) :: tprod
   type(error_type), allocatable :: solve_error

   tprod%shift = shift
   do i = 1, n
      xvec(i) = sin(real(i, wp))
   end do

   input%cgtol = 1.0e-15_wp
   call new_cg_solver(cg, input, error)
   if (allocated(error)) return
   call cg%solve(tprod=tprod, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   ! Reference from the direct solver on the equivalent dense matrix
   amat = 0.0_wp
   do i = 1, n
      amat(i, i) = 2.0_wp + shift
      if (i > 1) amat(i, i - 1) = -1.0_wp
      if (i < n) amat(i, i + 1) = -1.0_wp
   end do
   call new_direct_solver(direct, direct_input())
   call solve_dense(direct, amat=amat, xvec=xvec, vrhs=vref, error=error)
   if (allocated(error)) return

   call check_residual(error, amat, xvec, vrhs, &
      & "Matrix-free CG solution does not satisfy the linear system")
   if (allocated(error)) return

   if (any(abs(vrhs - vref) > thr1)) then
      call test_failed(error, "Matrix-free CG differs from the direct solution")
      print"(a)", "Difference:"
      print"(5es21.14)", vrhs - vref
      return
   end if

   ! The direct solver needs an explicitly stored matrix
   call direct%solve(tprod=tprod, xvec=xvec, vrhs=vref, error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, &
         & "Direct solver accepted an operator without a dense matrix")
   end if

end subroutine test_cg_matrix_free


!> Test: The Jacobi preconditioner makes a badly scaled system solvable
!> within a small iteration budget
subroutine test_cg_preconditioner(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 100
   integer, parameter :: maxiter = 80
   real(wp), parameter :: tol = 1.0e-12_wp
   real(wp) :: amat(n, n), xvec(n), vrhs(n), vref(n), scale(n)
   integer :: i
   type(cg_input) :: input
   type(cg_solver) :: cg
   type(direct_solver) :: direct

   ! Well-conditioned tridiagonal matrix with diagonal scaling over six
   ! orders of magnitude, amat = S * B * S
   do i = 1, n
      scale(i) = sqrt(10.0_wp**(-3.0_wp + 6.0_wp * real(i - 1, wp) &
         & / real(n - 1, wp)))
      xvec(i) = cos(real(i, wp))
   end do
   amat = 0.0_wp
   do i = 1, n
      amat(i, i) = 2.5_wp * scale(i)**2
      if (i > 1) amat(i, i - 1) = -scale(i) * scale(i - 1)
      if (i < n) amat(i, i + 1) = -scale(i) * scale(i + 1)
   end do

   ! Reference from the direct solver
   call new_direct_solver(direct, direct_input())
   call solve_dense(direct, amat=amat, xvec=xvec, vrhs=vref, error=error)
   if (allocated(error)) return

   input%cgmiter = maxiter
   input%cgtol = tol
   call new_cg_solver(cg, input, error)
   if (allocated(error)) return

   call solve_dense(cg, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   if (norm2(vrhs - vref) > thr_rel * norm2(vref)) then
      call test_failed(error, "Preconditioned CG differs from the direct solution")
      print '("Relative error: ", es12.4)', norm2(vrhs - vref) / norm2(vref)
   end if

end subroutine test_cg_preconditioner


!> Test: CG converges to the requested relative tolerance for a tiny RHS
!> and exhibits scale-invariant behavior
subroutine test_cg_small_rhs(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 2
   real(wp), parameter :: scale = 1.0e-20_wp
   real(wp), parameter :: tol = 1.0e-12_wp
   real(wp) :: amat(n, n), xvec(n), xvec_small(n)
   real(wp) :: vrhs(n), vrhs_small(n), expected(n), expected_small(n)
   real(wp) :: rel_res, rel_res_small
   type(cg_input) :: input
   type(cg_solver) :: solver

   amat = reshape([2.0_wp, 1.0_wp, &
      & 1.0_wp, 2.0_wp], [n, n])
   xvec = [1.0_wp, 0.0_wp]
   expected = [2.0_wp / 3.0_wp, -1.0_wp / 3.0_wp]

   xvec_small = scale * xvec
   expected_small = scale * expected

   input%cgtol = tol
   call new_cg_solver(solver, input, error)
   if (allocated(error)) return

   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
   if (allocated(error)) return

   rel_res = norm2(matmul(amat, vrhs) - xvec) / norm2(xvec)
   if (rel_res > tol) then
      call test_failed(error, &
         & "CG relative residual exceeds tolerance for normal-sized RHS")
      print '("Relative residual: ", es12.4)', rel_res
      return
   end if

   if (any(abs(vrhs - expected) > thr)) then
      call test_failed(error, "CG solution differs from exact solution")
      print "(a)", "Solution:"
      print "(2es21.14)", vrhs
      print "(a)", "Expected:"
      print "(2es21.14)", expected
      return
   end if

   call solve_dense(solver, amat=amat, xvec=xvec_small, vrhs=vrhs_small, error=error)
   if (allocated(error)) return

   rel_res_small = norm2(matmul(amat, vrhs_small) - xvec_small) &
      & / norm2(xvec_small)
   if (rel_res_small > tol) then
      call test_failed(error, &
         & "CG relative residual exceeds tolerance for small RHS")
      print '("Relative residual: ", es12.4)', rel_res_small
      return
   end if

   if (any(abs(vrhs_small - expected_small) > thr * scale)) then
      call test_failed(error, &
         & "CG solution differs from exact solution for small RHS")
      print "(a)", "Solution:"
      print "(2es21.14)", vrhs_small
      print "(a)", "Expected:"
      print "(2es21.14)", expected_small
      return
   end if

   if (any(abs(vrhs_small - scale * vrhs) > thr * scale)) then
      call test_failed(error, &
         & "CG solution is not scale-invariant with respect to RHS scaling")
      print "(a)", "Scaled solution:"
      print "(2es21.14)", vrhs_small
      print "(a)", "Reference scaled solution:"
      print "(2es21.14)", scale * vrhs
   end if

end subroutine test_cg_small_rhs


!> Test: The direct solver returns the inverse only on request
subroutine test_direct_inverse(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 4
   real(wp) :: amat(n, n), xvec(n), vrhs(n), vref(n), ainv(n, n)
   real(wp) :: unity(n, n)
   integer :: i
   type(direct_input) :: input
   type(direct_solver) :: solver

   ! Constrained system with a zero diagonal element, symmetric indefinite
   amat = reshape([4.0_wp, 1.0_wp, 0.5_wp, 1.0_wp, &
      & 1.0_wp, 3.0_wp, 2.0_wp, 1.0_wp, &
      & 0.5_wp, 2.0_wp, 4.0_wp, 1.0_wp, &
      & 1.0_wp, 1.0_wp, 1.0_wp, 0.0_wp], [n, n])
   xvec = [1.0_wp, -2.0_wp, 0.5_wp, 0.0_wp]

   call new_direct_solver(solver, input)
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vref, error=error)
   if (allocated(error)) return
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, ainv=ainv, error=error)
   if (allocated(error)) return

   unity = matmul(amat, ainv)
   do i = 1, n
      unity(i, i) = unity(i, i) - 1.0_wp
   end do
   if (any(abs(unity) > thr)) then
      call test_failed(error, "Direct solver did not return the inverse matrix")
      print"(a)", "A * ainv - 1:"
      print"(4es21.14)", unity
      return
   end if

   if (any(abs(vrhs - vref) > thr) .or. any(abs(matmul(amat, vref) - xvec) > thr)) then
      call test_failed(error, "Direct solutions with and without inverse differ")
      print"(a)", "Solution:"
      print"(4es21.14)", vrhs
      print"(a)", "Reference:"
      print"(4es21.14)", vref
   end if

end subroutine test_direct_inverse


!> Test: The direct solver reports a failed factorization of a singular matrix
subroutine test_direct_singular(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 2
   real(wp) :: amat(n, n), xvec(n), vrhs(n), ainv(n, n)
   type(direct_input) :: input
   type(direct_solver) :: solver
   type(error_type), allocatable :: solve_error

   amat = reshape([1.0_wp, 1.0_wp, &
      & 1.0_wp, 1.0_wp], [n, n])
   xvec = [1.0_wp, -1.0_wp]

   call new_direct_solver(solver, input)
   vrhs = 0.0_wp
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "Direct solver accepted a singular matrix")
      return
   end if

   vrhs = 0.0_wp
   call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, ainv=ainv, &
      & error=solve_error)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "Direct solver inverted a singular matrix")
   end if

end subroutine test_direct_singular


!> Test: The direct solver solves the linear system at every verbosity level
subroutine test_direct_verbosity(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 4
   real(wp) :: amat(n, n), xvec(n), vrhs(n), ainv(n, n)
   integer :: verbosity, unit
   type(direct_input) :: input
   type(direct_solver) :: solver

   ! Constrained system with a zero diagonal element, symmetric indefinite
   amat = reshape([4.0_wp, 1.0_wp, 0.5_wp, 1.0_wp, &
      & 1.0_wp, 3.0_wp, 2.0_wp, 1.0_wp, &
      & 0.5_wp, 2.0_wp, 4.0_wp, 1.0_wp, &
      & 1.0_wp, 1.0_wp, 1.0_wp, 0.0_wp], [n, n])
   xvec = [1.0_wp, -2.0_wp, 0.5_wp, 0.0_wp]

   open(newunit=unit, status="scratch")
   do verbosity = 0, 2
      input%verbosity = verbosity
      input%unit = unit
      call new_direct_solver(solver, input)
      call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, error=error)
      if (allocated(error)) exit
      call check_residual(error, amat, xvec, vrhs, &
         & "Direct solution does not satisfy the linear system")
      if (allocated(error)) exit

      call solve_dense(solver, amat=amat, xvec=xvec, vrhs=vrhs, ainv=ainv, error=error)
      if (allocated(error)) exit
      call check_residual(error, amat, xvec, vrhs, &
         & "Direct solution with inverse does not satisfy the linear system")
      if (allocated(error)) exit
   end do
   close(unit)
   if (allocated(error)) print '("Verbosity: ", i0)', verbosity

end subroutine test_direct_verbosity


!> Test: The solver factory constructs the solver matching its input
subroutine test_solver_factory(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(cg_input) :: cg_inp
   type(direct_input) :: direct_inp
   class(mchrg_solver_type), allocatable :: solver

   call new_mchrg_solver(solver, cg_inp, error)
   if (allocated(error)) return
   select type (solver)
   type is (cg_solver)
      if (.not. solver%need_uncons) then
         call test_failed(error, &
            & "CG solver must solve the unconstrained systems")
         return
      end if
   class default
      call test_failed(error, "Factory did not construct a CG solver")
      return
   end select

   call new_mchrg_solver(solver, direct_inp, error)
   if (allocated(error)) return
   select type (solver)
   type is (direct_solver)
      if (solver%need_uncons) then
         call test_failed(error, &
            & "Direct solver must solve the bordered system")
      end if
   class default
      call test_failed(error, "Factory did not construct a direct solver")
   end select

end subroutine test_solver_factory


!> Test: The solver factory rejects an unknown solver input
subroutine test_solver_factory_unknown(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(unknown_input) :: input
   class(mchrg_solver_type), allocatable :: solver
   type(error_type), allocatable :: factory_error

   call new_mchrg_solver(solver, input, factory_error)
   if (.not. allocated(factory_error)) then
      call test_failed(error, "Factory accepted an unknown solver input")
      return
   end if
   if (allocated(solver)) then
      call test_failed(error, "Factory constructed a solver for an unknown input")
   end if

end subroutine test_solver_factory_unknown


!> Test: Block CG with a dense matrix, inverting a random SPD matrix block-wise
subroutine test_block_cg_dense(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 150, nrhs = 16
   real(wp), allocatable :: amat(:, :), ainv(:, :), unity(:, :)
   real(wp), allocatable :: xmat(:, :)
   integer :: i, ivec, ncol
   type(cg_solver) :: solver

   call new_cg_solver(solver, cg_input(cgtol=1.0e-12_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return

   call random_spd(n, amat)
   allocate(unity(n, n), source=0.0_wp)
   do i = 1, n
      unity(i, i) = 1.0_wp
   end do

   allocate(ainv(n, n))
   do ivec = 0, n - 1, nrhs
      ncol = min(nrhs, n - ivec)
      allocate(xmat(n, ncol), source=0.0_wp)
      call solver%solve_block(amat=amat, bmat=unity(:, ivec+1:ivec+ncol), &
         & xmat=xmat, error=error)
      if (allocated(error)) return
      ainv(:, ivec+1:ivec+ncol) = xmat
      deallocate(xmat)
   end do

   if (any(abs(matmul(amat, ainv) - unity) > thr_rel)) then
      call test_failed(error, "Block CG failed to invert a dense SPD matrix")
      print "(a, es12.4)", "Max deviation: ", &
         & maxval(abs(matmul(amat, ainv) - unity))
   end if

end subroutine test_block_cg_dense


!> Test: Block CG with a matrix on a sorted complete list
subroutine test_block_cg_sparse(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 120, nrhs = 16, band = 5
   real(wp), allocatable :: amat(:, :), alist(:), bmat(:, :)
   real(wp), allocatable :: xdense(:, :), xsparse(:, :)
   integer :: iat, jat
   type(csr_list) :: list
   type(cg_solver) :: solver

   ! Banded diagonally dominant SPD matrix
   allocate(amat(n, n), source=0.0_wp)
   do iat = 1, n
      amat(iat, iat) = 2.0_wp * band + 1.0_wp + real(iat, wp) / n
      do jat = iat + 1, min(n, iat + band)
         amat(iat, jat) = -1.0_wp / real(jat - iat, wp)
         amat(jat, iat) = amat(iat, jat)
      end do
   end do

   call dense_to_csr(amat, alist, list)

   allocate(bmat(n, nrhs))
   call random_number(bmat)
   allocate(xdense(n, nrhs), xsparse(n, nrhs), source=0.0_wp)

   call new_cg_solver(solver, cg_input(cgtol=1.0e-12_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return
   call solver%solve_block(amat=amat, bmat=bmat, xmat=xdense, error=error)
   if (allocated(error)) return

   call new_cg_solver(solver, cg_input(cgtol=1.0e-12_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return
   call solver%solve_block(alist=alist, bmat=bmat, xmat=xsparse, &
      & list=list, error=error)
   if (allocated(error)) return

   if (any(abs(matmul(amat, xsparse) - bmat) > thr_rel)) then
      call test_failed(error, "Block CG failed for a sparse SPD matrix")
      return
   end if
   if (any(abs(xsparse - xdense) > thr_rel)) then
      call test_failed(error, "Sparse and dense block CG solutions differ")
   end if

end subroutine test_block_cg_sparse


!> Test: Block-CG inversion of a dense random SPD matrix
subroutine test_cg_invert_dense(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 150
   real(wp), allocatable :: amat(:, :), ainv(:, :)
   type(cg_solver) :: solver

   call new_cg_solver(solver, cg_input(cgtol=1.0e-14_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return

   call random_spd(n, amat)
   allocate(ainv(n, n))
   call solver%invert(amat=amat, ainv=ainv, error=error)
   if (allocated(error)) return

   call check_inverse(error, amat, ainv)

end subroutine test_cg_invert_dense


!> Test: Block-CG inversion on a sorted complete list
subroutine test_cg_invert_list_half(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 90, ngroup = 7
   real(wp), allocatable :: amat(:, :), alist(:), adense(:, :), ainvlist(:)
   type(csr_list) :: list
   type(cg_solver) :: solver
   real(wp) :: dev

   call grouped_spd(n, ngroup, amat)
   call dense_to_csr(amat, alist, list)
   allocate(adense(n, n), ainvlist(size(alist)))

   call new_cg_solver(solver, cg_input(cgtol=1.0e-14_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return
   call solver%invert(amat=amat, ainv=adense, error=error)
   if (allocated(error)) return

   call new_cg_solver(solver, cg_input(cgtol=1.0e-14_wp, invtol=1.0e-14_wp, &
      & cgmiter=1000, verbosity=0), error)
   if (allocated(error)) return
   call solver%invert_list(alist, list, ainvlist, error=error)
   if (allocated(error)) return

   dev = list_deviation(list, ainvlist, adense) * maxval(abs(adense))
   if (dev > thr1) then
      call test_failed(error, &
         & "Inverse on the upper triangle differs from the dense inverse")
      print "(a, es12.4)", "Max deviation: ", dev
   end if

end subroutine test_cg_invert_list_half


!> Test: Block-CG inversion on spatial blocks of a shuffled chain
subroutine test_cg_invert_list_local(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: n = 300
   real(wp), parameter :: cutoff = 3.0_wp
   real(wp), parameter :: thr_sub = 1.0e-4_wp
   real(wp), allocatable :: xyz(:, :), amat(:, :), alist(:), adense(:, :), &
      & ainvlist(:)
   type(csr_list) :: list
   type(cg_solver) :: solver
   real(wp) :: dev0

   call chain_spd(n, cutoff, xyz, amat)
   call dense_to_csr(amat, alist, list)
   allocate(adense(n, n), ainvlist(size(alist)))

   call new_cg_solver(solver, cg_input(cgtol=1.0e-14_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return
   call solver%invert(amat=amat, ainv=adense, error=error)
   if (allocated(error)) return

   ! Subsystems of the rows of the block atoms
   call new_cg_solver(solver, cg_input(cgtol=1.0e-14_wp, cgmiter=1000, &
      & verbosity=0), error)
   if (allocated(error)) return
   call solver%invert_list(alist, list, ainvlist, xyz=xyz, error=error)
   if (allocated(error)) return
   dev0 = list_deviation(list, ainvlist, adense)

   if (dev0 > thr_sub) then
      call test_failed(error, "Inverse on the subsystems differs from the dense inverse")
      print "(a, es12.4)", "Max deviation: ", dev0
   end if

end subroutine test_cg_invert_list_local


!> Largest relative deviation of the inverse on the list
function list_deviation(list, ainvlist, adense) result(dev)

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Inverse on the upper triangle of the list
   real(wp), intent(in) :: ainvlist(:)

   !> Dense inverse
   real(wp), intent(in) :: adense(:, :)

   !> Relative deviation
   real(wp) :: dev

   integer :: iat, nlow
   integer(i8) :: kat, nfin

   dev = 0.0_wp
   do iat = 1, size(adense, 1)
      nfin = list%inl(iat + 1) - 1
      nlow = findloc(list%nlat(list%inl(iat) + 1:nfin) < iat, .true., dim=1)
      if (nlow > 0) nfin = list%inl(iat) + nlow - 1
      do kat = list%inl(iat), nfin
         dev = max(dev, abs(ainvlist(kat) - adense(list%nlat(kat), iat)))
      end do
   end do
   dev = dev / maxval(abs(adense))

end function list_deviation


!> Check that a matrix is the symmetric inverse of an SPD matrix
subroutine check_inverse(error, amat, ainv)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> SPD matrix
   real(wp), intent(in) :: amat(:, :)

   !> Approximate inverse of the matrix
   real(wp), intent(in) :: ainv(:, :)

   real(wp), allocatable :: unity(:, :)
   integer :: i

   allocate(unity(size(amat, 1), size(amat, 1)), source=0.0_wp)
   do i = 1, size(amat, 1)
      unity(i, i) = 1.0_wp
   end do

   if (any(abs(matmul(amat, ainv) - unity) > thr1)) then
      call test_failed(error, "Block-CG inverse does not invert the matrix")
      print "(a, es12.4)", "Max deviation: ", &
         & maxval(abs(matmul(amat, ainv) - unity))
      return
   end if
   if (any(abs(ainv - transpose(ainv)) > thr1)) then
      call test_failed(error, "Block-CG inverse is not symmetric")
      print "(a, es12.4)", "Max asymmetry: ", maxval(abs(ainv - transpose(ainv)))
   end if

end subroutine check_inverse


!> SPD matrix for a shuffled chain of atoms
subroutine chain_spd(n, cutoff, xyz, amat)

   !> Number of atoms
   integer, intent(in) :: n

   !> Cutoff distance of the coupling
   real(wp), intent(in) :: cutoff

   !> Cartesian coordinates of the atoms
   real(wp), allocatable, intent(out) :: xyz(:, :)

   !> Chain SPD matrix
   real(wp), allocatable, intent(out) :: amat(:, :)

   integer :: iat, jat
   real(wp) :: dist

   allocate(xyz(3, n), source=0.0_wp)
   do iat = 1, n
      xyz(1, iat) = real(mod(7 * (iat - 1), n), wp)
   end do

   allocate(amat(n, n), source=0.0_wp)
   do iat = 1, n
      do jat = 1, n
         dist = abs(xyz(1, iat) - xyz(1, jat))
         if (jat == iat .or. dist > cutoff) cycle
         amat(jat, iat) = -exp(-dist)
      end do
      amat(iat, iat) = sum(abs(amat(:, iat))) + 10.0_wp
   end do

end subroutine chain_spd


!> SPD matrix coupling only atoms of the same group
subroutine grouped_spd(n, ngroup, amat)

   !> Dimension of the matrix
   integer, intent(in) :: n

   !> Number of groups
   integer, intent(in) :: ngroup

   !> Grouped SPD matrix
   real(wp), allocatable, intent(out) :: amat(:, :)

   integer :: iat, jat

   allocate(amat(n, n), source=0.0_wp)
   do iat = 1, n
      do jat = 1, n
         if (jat == iat .or. mod(iat, ngroup) /= mod(jat, ngroup)) cycle
         amat(jat, iat) = -1.0_wp / real(1 + abs(iat - jat), wp)
      end do
      amat(iat, iat) = sum(abs(amat(:, iat))) + 1.0_wp + real(iat, wp) / n
   end do

end subroutine grouped_spd


!> Sorted complete CSR storage of a symmetric matrix
subroutine dense_to_csr(amat, alist, list)

   !> Dense symmetric matrix
   real(wp), intent(in) :: amat(:, :)

   !> Upper triangle of the matrix on the list
   real(wp), allocatable, intent(out) :: alist(:)

   !> Sorted complete compressed-row index of the matrix
   type(csr_list), intent(out) :: list

   integer :: n, iat, jat, nnz

   n = size(amat, 1)
   nnz = count(abs(amat) > 0.0_wp)
   list%complete = .true.
   allocate(list%inl(n + 1), list%nlat(nnz))
   allocate(alist(nnz), source=0.0_wp)
   nnz = 0
   do iat = 1, n
      list%inl(iat) = nnz + 1
      nnz = nnz + 1
      list%nlat(nnz) = iat
      alist(nnz) = amat(iat, iat)
      do jat = n, iat + 1, -1
         if (.not. abs(amat(jat, iat)) > 0.0_wp) cycle
         nnz = nnz + 1
         list%nlat(nnz) = jat
         alist(nnz) = amat(jat, iat)
      end do
      do jat = iat - 1, 1, -1
         if (.not. abs(amat(jat, iat)) > 0.0_wp) cycle
         nnz = nnz + 1
         list%nlat(nnz) = jat
      end do
   end do
   list%inl(n + 1) = nnz + 1

end subroutine dense_to_csr


!> Generate a well-conditioned random SPD matrix
subroutine random_spd(n, amat)

   !> Dimension of the matrix
   integer, intent(in) :: n

   !> Random SPD matrix
   real(wp), allocatable, intent(out) :: amat(:, :)

   integer :: i

   allocate(amat(n, n))
   call random_number(amat)
   amat = 0.5_wp * (amat + transpose(amat))
   do i = 1, n
      amat(i, i) = amat(i, i) + real(n, wp)
   end do

end subroutine random_spd




end module test_solver
