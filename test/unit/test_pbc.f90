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

module test_pbc
   use iso_fortran_env, only: output_unit
   use mctc_env, only: wp
   use mctc_env_testing, only: new_unittest, unittest_type, error_type, &
   & test_failed
   use mctc_io_structure, only: structure_type, new
   use mctc_cutoff, only: get_lattice_points
   use mstore, only: get_structure
   use multicharge_blas, only: gemv
   use multicharge_model_type, only: mchrg_model_type, new_partial_derivs
   use multicharge_model_eeqbc, only: eeqbc_model
   use multicharge_param, only: new_eeq2019_model, new_eeqbc2025_model
   use multicharge_model_cache, only: mchrg_cache
   use multicharge_solver_type, only: mchrg_solver_type, mchrg_solver_input
   use multicharge_solver_direct, only : direct_solver, new_direct_solver, direct_input
   use multicharge_solver_cg, only : cg_solver, new_cg_solver, cg_input
   implicit none
   private

   public :: collect_pbc

   real(wp), parameter :: thr = 100 * epsilon(1.0_wp)
   real(wp), parameter :: thr1 = 1.0e5_wp*epsilon(1.0_wp)
   real(wp), parameter :: thr2 = sqrt(epsilon(1.0_wp))
   real(wp), parameter :: thr3 = 100*sqrt(epsilon(1.0_wp))


contains


!> Collect all exported unit tests
subroutine collect_pbc(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
   & new_unittest("eeq-charges-cyanamide", test_eeq_q_cyanamide), &
   & new_unittest("eeq-energy-formamide", test_eeq_e_formamide), &
   & new_unittest("eeq-dbdr-co2", test_eeq_dbdr_co2), &
   & new_unittest("eeq-dbdL-co2", test_eeq_dbdL_co2), &
   & new_unittest("eeq-dadr-ice", test_eeq_dadr_ice), &
   & new_unittest("eeq-dadL-ice", test_eeq_dadL_ice), &
   & new_unittest("eeq-gradient-co2", test_eeq_g_co2), &
   & new_unittest("eeq-sigma-ice", test_eeq_s_ice), &
   & new_unittest("eeq-dqdr-urea", test_eeq_dqdr_urea), &
   & new_unittest("eeq-dqdL-oxacb", test_eeq_dqdL_oxacb), &
   & new_unittest("eeq-dfdr-urea", test_eeq_dfdr_urea), &
   & new_unittest("eeq-hess-co2", test_eeq_hess_co2), &
   & new_unittest("eeqbc-dbdr-co2", test_eeqbc_dbdr_co2), &
   & new_unittest("eeqbc-dbdL-co2", test_eeqbc_dbdL_co2), &
   & new_unittest("eeqbc-dadr-ice", test_eeqbc_dadr_ice), &
   & new_unittest("eeqbc-dadL-ice", test_eeqbc_dadL_ice), &
   & new_unittest("eeqbc-gradient-co2", test_eeqbc_g_co2), &
   & new_unittest("eeqbc-sigma-ice", test_eeqbc_s_ice), &
   & new_unittest("eeqbc-dqdr-urea", test_eeqbc_dqdr_urea), &
   & new_unittest("eeqbc-dqdL-oxacb", test_eeqbc_dqdL_oxacb), &
   & new_unittest("eeqbc-dfdr-urea", test_eeqbc_dfdr_urea), &
   & new_unittest("eeqbc-hess-expl-co2", test_eeqbc_hexpl_co2), &
   & new_unittest("eeqbc-hess-co2", test_eeqbc_hess_co2), &
   & new_unittest("eeq-hess-cho", test_eeq_hess_cho), &
   & new_unittest("eeqbc-hess-expl-cho", test_eeqbc_hexpl_cho), &
   & new_unittest("eeqbc-hess-cho", test_eeqbc_hess_cho), &
   & new_unittest("eeqbc-hess-plain-cho", test_eeqbc_hess_plain_cho) &
   & ]

end subroutine collect_pbc

subroutine solver_maker(solver, input, error)
   !> Solver type
   class(mchrg_solver_type), intent(out), allocatable :: solver
   !> Solver input
   class(mchrg_solver_input), intent(in) :: input
   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   select type (input)
    type is (cg_input)
      block
         class(cg_solver), allocatable :: tmp
         allocate(tmp)
         call new_cg_solver(tmp, input)
         call move_alloc(tmp, solver)
      end block
    type is (direct_input)
      block
         class(direct_solver), allocatable :: tmp
         allocate(tmp)
         call new_direct_solver(tmp, input)
         call move_alloc(tmp, solver)
      end block
    class default
      allocate(error)
      return
   end select

end subroutine solver_maker

subroutine gen_test(error, mol, model, qref, eref)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Reference charges
   real(wp), intent(in), optional :: qref(:)

   !> Reference energies
   real(wp), intent(in), optional :: eref(:)

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:)
   real(wp), allocatable :: qvec(:)

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call solver_maker(solver, solver_input, error)

   allocate(cache)

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   if (present(eref)) then
      allocate (energy(mol%nat))
      energy(:) = 0.0_wp
   end if
   if (present(qref)) then
      allocate (qvec(mol%nat))
   end if

   call model%update(mol, cache, trans)
   call model%solve(mol, solver, cache, error, energy=energy, qvec=qvec, &
      & unit=output_unit)
   if (allocated(error)) return

   if (present(qref)) then
      if (any(abs(qvec - qref) > thr)) then
         call test_failed(error, "Partial charges do not match")
         print'(a)', "Charges:"
         print'(3es21.14)', qvec
         print'(a)', "diff:"
         print'(3es21.14)', qvec - qref
      end if
   end if
   if (allocated(error)) return

   if (present(eref)) then
      if (any(abs(energy - eref) > thr)) then
         call test_failed(error, "Energies do not match")
         print'(a)', "Energy:"
         print'(3es21.14)', energy
         print'(a)', "diff:"
         print'(3es21.14)', energy - eref
      end if
   end if

end subroutine gen_test

subroutine test_numgrad(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: numgrad(:, :)
   real(wp) :: er, el
   logical :: grad = .true.

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call solver_maker(solver, solver_input, error)

   allocate(cache)

   allocate (energy(mol%nat), gradient(3, mol%nat), sigma(3, 3), numgrad(3, mol%nat))
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         energy(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, cache, trans)
         call model%solve(mol, solver, cache, error, energy=energy, &
            & unit=output_unit)
         if (allocated(error)) exit lp
         er = sum(energy)

         energy(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step
         call model%update(mol, cache, trans)
         call model%solve(mol, solver, cache, error, energy=energy, &
            & unit=output_unit)
         if (allocated(error)) exit lp
         el = sum(energy)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat) = 0.5_wp*(er - el)/step
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, cache, trans)
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_electrostatic_gradient(mol, cache, &
      & error, gradient, sigma, unit=output_unit)
   if (allocated(error)) return

   if (any(abs(gradient(:, :) - numgrad(:, :)) > thr2)) then
      call test_failed(error, "Derivative of energy does not match")
      print'(a)', "Energy gradient:"
      print'(3es21.14)', gradient
      print'(a)', "numgrad:"
      print'(3es21.14)', numgrad
      print'(a)', "diff:"
      print'(3es21.14)', gradient - numgrad
   end if

end subroutine test_numgrad

subroutine test_numsigma(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer :: verbosity = 0

   integer :: ic, jc, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:), gradient(:, :), lattr(:, :)
   real(wp), allocatable :: xyz(:, :), lattice(:, :)
   real(wp) :: er, el, eps(3, 3), numsigma(3, 3), sigma(3, 3)
   logical :: grad = .true.

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat + 1
   end select
   call solver_maker(solver, solver_input, error)

   allocate(cache)

   allocate (energy(mol%nat), gradient(3, mol%nat), xyz(3, mol%nat), lattice(3, 3))
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         energy(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%solve(mol, solver, cache, error, energy=energy, &
            & unit=output_unit)
         if (allocated(error)) exit lp
         er = sum(energy)

         energy(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%solve(mol, solver, cache, error, energy=energy, &
            & unit=output_unit)
         if (allocated(error)) exit lp
         el = sum(energy)

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         numsigma(jc, ic) = 0.5_wp*(er - el)/step
      end do
   end do lp
   if (allocated(error)) return

   energy(:) = 0.0_wp
   call model%update(mol, cache, trans)
   call model%get_capacitance_matrix(mol, ndim, cache)
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_electrostatic_gradient(mol, cache, &
      & error, gradient, sigma, unit=output_unit)
   if (allocated(error)) return

   if (any(abs(sigma(:, :) - numsigma(:, :)) > thr3)) then
      call test_failed(error, "Derivative of energy does not match")
      print'(a)', "Energy strain:"
      print'(3es21.14)', sigma
      print'(a)', "numsigma:"
      print'(3es21.14)', numsigma
      print'(a)', "diff:"
      print'(3es21.14)', sigma - numsigma
   end if

end subroutine test_numsigma

subroutine test_dbdr(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: dbdr(:, :, :), dbdL(:, :, :)
   real(wp), allocatable :: numgrad(:, :, :), xvecr(:), xvecl(:)
   type(mchrg_cache), allocatable :: cache
   logical :: grad = .true.

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call solver_maker(solver, solver_input, error)

   allocate (cache)

   allocate (xvecr(mol%nat), xvecl(mol%nat), numgrad(3, mol%nat, mol%nat), &
   & dbdr(3, mol%nat, mol%nat), dbdL(3, 3, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         ! Right-hand side
         xvecr(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, cache, trans)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_xvec(mol, ndim, cache)
         xvecr = cache%xvec

         ! Left-hand side
         xvecl(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step
         call model%update(mol, cache, trans)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_xvec(mol, ndim, cache)
         xvecl = cache%xvec

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat, :) = 0.5_wp*(xvecr(:) - xvecl(:))/step
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   ! Solve for the charges to set up the capacitance matrix and xtmp (eeqbc)
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (allocated(error)) return
   call model%get_capacitance_derivs(mol, cache)
   call new_partial_derivs(mol, ndim, cache)
   call model%get_xvec_derivs(mol, ndim, cache, beta=1.0_wp)

   dbdr = cache%dabdr

   if (any(abs(dbdr(:, :, :) - numgrad(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of the b vector does not match")
      print'(a)', "dbdr:"
      print'(3es21.14)', dbdr
      print'(a)', "numgrad:"
      print'(3es21.14)', numgrad
      print'(a)', "diff:"
      print'(3es21.14)', dbdr - numgrad
   end if

end subroutine test_dbdr

subroutine test_dbdL(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: iat, ic, jc, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: dbdr(:, :, :), dbdL(:, :, :)
   real(wp), allocatable :: numsigma(:, :, :), xvecr(:), xvecl(:)
   real(wp), allocatable :: xyz(:, :), lattice(:, :), lattr(:, :)
   real(wp) :: eps(3, 3)
   type(mchrg_cache), allocatable :: cache
   logical :: grad = .true.

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call solver_maker(solver, solver_input, error)

   allocate (cache)

   allocate (xvecr(mol%nat), xvecl(mol%nat), numsigma(3, 3, mol%nat), &
   & dbdr(3, mol%nat, mol%nat), dbdL(3, 3, mol%nat), xyz(3, mol%nat), lattice(3, 3))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   numsigma = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         ! Right-hand side
         xvecr(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_xvec(mol, ndim, cache)
         xvecr = cache%xvec

         ! Left-hand side
         xvecl(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_xvec(mol, ndim, cache)
         xvecl = cache%xvec

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         do iat = 1, mol%nat
            numsigma(jc, ic, iat) = 0.5_wp*(xvecr(iat) - xvecl(iat))/step
         end do
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   ! Solve for the charges to set up the capacitance matrix and xtmp (eeqbc)
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (allocated(error)) return
   call model%get_capacitance_derivs(mol, cache)
   call new_partial_derivs(mol, ndim, cache)
   call model%get_xvec_derivs(mol, ndim, cache, beta=1.0_wp)

   dbdL = cache%dabdL

   if (any(abs(dbdL(:, :, :) - numsigma(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of the b vector does not match")
      print'(a)', "dbdL:"
      print'(3es21.14)', dbdL
      print'(a)', "numsigma:"
      print'(3es21.14)', numsigma
      print'(a)', "diff:"
      print'(3es21.14)', dbdL - numsigma
   end if

end subroutine test_dbdL

subroutine test_dadr(error, mol, model)


   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: iat, ic, jat, kat, ndim
   real(wp) :: thr2_local
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: qvec(:), numgrad(:, :, :),  numtrace(:, :)
   real(wp), allocatable :: amatr1(:, :), amatr2(:, :), amatl1(:, :), amatl2(:, :)
   type(mchrg_cache), allocatable :: cache
   logical :: grad = .true.

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call solver_maker(solver, solver_input, error)

   allocate (cache)

   allocate (amatr1(ndim, ndim), amatl1(ndim, ndim), amatr2(ndim, ndim), amatl2(ndim, &
   & ndim), &
   & numtrace(3, mol%nat), numgrad(3, mol%nat, ndim), qvec(mol%nat))

   ! Set tolerance higher if testing eeqbc model
   select type (model)
    type is (eeqbc_model)
      thr2_local = 3.0_wp*thr2
    class default
      thr2_local = thr2
   end select

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   ! Obtain the vector of charges
   call model%update(mol, cache, trans)
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   ! Contract with a vector apart from the charges in the cache
   do iat = 1, mol%nat
      qvec(iat) = qvec(iat) + 0.1_wp * cos(real(iat, wp))
   end do

   numgrad = 0.0_wp

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         amatr1(:, :) = 0.0_wp
         amatr2(:, :) = 0.0_wp
         amatl1(:, :) = 0.0_wp
         amatl2(:, :) = 0.0_wp

         ! First right-hand side (x+h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, cache, trans)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_coulomb_matrix(mol, ndim, cache)
         amatr1 = cache%amat

         ! Second right-hand side (x+2h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, cache, trans)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_coulomb_matrix(mol, ndim, cache)
         amatr2 = cache%amat

         ! Return to original position before calculating left sides
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step

         ! First left-hand side (x-h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call model%update(mol, cache, trans)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_coulomb_matrix(mol, ndim, cache)
         amatl1 = cache%amat

         ! Second left-hand side (x-2h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call model%update(mol, cache, trans)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_coulomb_matrix(mol, ndim, cache)
         amatl2 = cache%amat

         ! Return to original position
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + 2*step

         do kat = 1, mol%nat
            do jat = 1, mol%nat
               ! Numerical gradient using 4-step central difference formula
               ! f'(x) ≈ [f(x-2h) - 8f(x-h) + 8f(x+h) - f(x+2h)]/(12h)
               numgrad(ic, iat, kat) = numgrad(ic, iat, kat) + &
               & qvec(jat)*(amatl2(kat, jat) - 8.0_wp*amatl1(kat, jat) + &
               & 8.0_wp*amatr1(kat, jat) - amatr2(kat, jat))/(12.0_wp*step)
            end do
         end do
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   call model%get_capacitance_matrix(mol, ndim, cache)
   call model%get_capacitance_derivs(mol, cache)
   call new_partial_derivs(mol, ndim, cache)
   call model%get_coulomb_derivs(mol, ndim, cache, alpha=1.0_wp, p=qvec, &
      & dadr=cache%dabdr, dadL=cache%dabdL)

   if (any(abs(cache%dabdr(:, :, :) - numgrad(:, :, :)) > thr2_local)) then
      call test_failed(error, "Derivative of the A matrix does not match")
      print'(a)', "dadr:"
      print'(3es21.12)', cache%dabdr
      print'(a)', "numgrad:"
      print'(3es21.12)', numgrad
      print'(a)', "diff:"
      print'(3es21.12)', cache%dabdr - numgrad
   end if

end subroutine test_dadr

subroutine test_dadL(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-118_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: ic, jc, iat, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: xyz(:, :), lattice(:, :), lattr(:, :)
   real(wp), allocatable :: qvec(:), numsigma(:, :, :), amatr(:, :), amatl(:, :)
   real(wp) :: eps(3, 3)
   type(mchrg_cache), allocatable :: cache
   logical :: grad = .true.

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call solver_maker(solver, solver_input, error)

   allocate (cache)

   allocate (amatr(ndim, ndim), amatl(ndim, ndim), xyz(3, mol%nat), &
   & numsigma(3, 3, ndim), qvec(mol%nat), lattice(3, 3))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   call model%update(mol, cache, trans)
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   ! Contract with a vector apart from the charges in the cache
   do iat = 1, mol%nat
      qvec(iat) = qvec(iat) + 0.1_wp * cos(real(iat, wp))
   end do

   numsigma = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         amatr(:, :) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_coulomb_matrix(mol, ndim, cache)
         if (allocated(error)) exit lp
         amatr = cache%amat

         amatl(:, :) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%get_capacitance_matrix(mol, ndim, cache)
         call model%get_coulomb_matrix(mol, ndim, cache)
         if (allocated(error)) exit lp
         amatl = cache%amat

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         do iat = 1, mol%nat
            ! Numerical sigma of the a matrix
            numsigma(jc, ic, :) = numsigma(jc, ic, :) + &
            & 0.5_wp*qvec(iat)*(amatr(iat, :) - amatl(iat, :))/step
         end do
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   call model%get_capacitance_matrix(mol, ndim, cache)
   call model%get_capacitance_derivs(mol, cache)
   call new_partial_derivs(mol, ndim, cache)
   call model%get_coulomb_derivs(mol, ndim, cache, alpha=1.0_wp, p=qvec, &
      & dadr=cache%dabdr, dadL=cache%dabdL)
   if (allocated(error)) return

   if (any(abs(cache%dabdL(:, :, :) - numsigma(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of the A matrix does not match")
      print'(a)', "dadL:"
      print'(3es21.12)', cache%dabdL
      print'(a)', "numsigma:"
      print'(3es21.12)', numsigma
      print'(a)', "diff:"
      print'(3es21.12)', cache%dabdL - numsigma
   end if

end subroutine test_dadL

subroutine test_numdqdr(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: ql(:), qr(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: numdr(:, :, :)
   logical :: grad = .true.

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat+1
   end select
   call solver_maker(solver, solver_input, error)

   allocate (cache)

   allocate (ql(mol%nat), qr(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
   & numdr(3, mol%nat, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, cache, trans)
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step
         call model%update(mol, cache, trans)
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numdr(ic, iat, :) = 0.5_wp*(qr - ql)/step
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (allocated(error)) return

   if (any(abs(dqdr(:, :, :) - numdr(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of charges does not match")
      print'(a)', "Charge gradient:"
      print'(3es21.14)', dqdr
      print'(a)', "numgrad:"
      print'(3es21.14)', numdr
      print'(a)', "diff:"
      print'(3es21.14)', dqdr - numdr
   end if

end subroutine test_numdqdr

subroutine test_numdqdL(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer :: verbosity = 0

   integer :: ic, jc, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: qr(:), ql(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: lattr(:, :), xyz(:, :), lattice(:, :), numdL(:, :, :)
   real(wp) :: eps(3, 3)
   logical :: grad = .true.

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat + 1
   end select
   call solver_maker(solver, solver_input, error)

   allocate (cache)

   allocate (qr(mol%nat), ql(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
   & xyz(3, mol%nat), lattice(3, 3), numdL(3, 3, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         qr = 0.0_wp
         ql = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit)
         if (allocated(error)) exit lp

         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, cache, lattr)
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit)
         if (allocated(error)) exit lp

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         numdL(jc, ic, :) = 0.5_wp*(qr - ql)/step
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (allocated(error)) return

   if (any(abs(dqdL(:, :, :) - numdL(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of charges does not match")
      print'(a)', "dqdL:"
      print'(3es21.14)', dqdL
      print'(a)', "numdL:"
      print'(3es21.14)', numdL
      print'(a)', "diff:"
      print'(3es21.14)', dqdL - numdL
   end if

end subroutine test_numdqdL

subroutine test_dfdr(error, mol, dfdq, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Partial f derivatives
   real(wp), intent(in), contiguous :: dfdq(:)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Model cache (required for the get_external_gradient)
   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver_dqdr, solver_dfdr
   class(mchrg_solver_input), allocatable :: solver_dqdr_input, solver_dfdr_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   ! Direct product gradient
   real(wp), allocatable :: dfdr(:, :)

   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: gradient(:, :), sigma(:, :)
   logical :: grad = .true.

   ! Allocate direct solver input for dqdr
   allocate(direct_input :: solver_dqdr_input)
   select type (solver_dqdr_input)
    type is (direct_input)
      solver_dqdr_input%verbosity = verbosity
   end select
   call solver_maker(solver_dqdr, solver_dqdr_input, error)
   if (allocated(error)) return

   ! Allocate CG solver input for gradient
   allocate(cg_input :: solver_dfdr_input)
   select type (solver_dfdr_input)
    type is (cg_input)
      solver_dfdr_input%cgtol = tol
      solver_dfdr_input%cgmiter = maxiter
      solver_dfdr_input%verbosity = verbosity
   end select
   call solver_maker(solver_dfdr, solver_dfdr_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
   & gradient(3, mol%nat), sigma(3, 3), dfdr(3, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   if (size(dfdq) /= mol%nat) then
      call test_failed(error, "Size of dfdq does not match number of atoms")
      return
   end if

   ! Solve with direct solver to get dqdr
   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   call model%solve(mol, solver_dqdr, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver_dqdr, cache, &
      & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (allocated(error)) return

   ! Compute direct product: dfdr = dfdq * dqdr
   dfdr = 0.0_wp
   call gemv(dqdr(:,:,:mol%nat), dfdq(:), dfdr(:,:), alpha=1.0_wp, beta=0.0_wp)

   ! Main solve using the direct solver to check consistency
   deallocate(cache)
   allocate(cache)
   call model%update(mol, cache, trans)
   call model%solve(mol, solver_dfdr, cache, error)
   if (allocated(error)) return
   gradient = 0.0_wp
   ! dfdr solve with CG solve
   call model%get_external_gradient(mol, solver_dfdr, cache, error, dfdq, gradient, sigma)
   if (allocated(error)) return

   ! Compare CG gradient with direct product
   if (any(abs(gradient(:, :) - dfdr(:, :)) > thr2)) then
      call test_failed(error, "Gradient from CG solver does not match direct product")
      print'(a)', "CG gradient:"
      print'(3es21.14)', gradient
      print'(a)', "Direct product (dfdr):"
      print'(3es21.14)', dfdr
      print'(a)', "Difference:"
      print'(3es21.14)', gradient - dfdr
   end if

end subroutine test_dfdr

!> Check the explicit Hessian at fixed p and charges against finite differences
subroutine test_explicit_hessian(error, mol, model, alpha, beta, pvec)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Prefactor of the Coulomb matrix term
   real(wp), intent(in) :: alpha

   !> Prefactor of the electronegativity term
   real(wp), intent(in) :: beta

   !> Contraction vector
   real(wp), intent(in) :: pvec(:)

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   integer :: iat, ic, id, is, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-4_wp
   real(wp) :: xorig, strain(3, 3), vir(3, 3, 4), elst(3, 3, 3, 3), numelst(3, 3, 3, 3)
   real(wp), parameter :: offset(4) = [1.0_wp, 2.0_wp, -1.0_wp, -2.0_wp]
   ! The periodic virial jumps at the 1e-9 level under strain (lattice cutoffs)
   real(wp), parameter :: sstep = 1.0e-3_wp
   real(wp), allocatable :: strans(:, :)
   type(structure_type) :: strained
   real(wp), allocatable :: trans(:, :), qvec(:), hessian(:, :), numhess(:, :)
   real(wp), allocatable :: gr1(:, :), gr2(:, :), gl1(:, :), gl2(:, :)

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   call solver_maker(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(qvec(mol%nat), hessian(ndim, ndim), numhess(ndim, ndim))
   allocate(gr1(3, mol%nat), gr2(3, mol%nat), gl1(3, mol%nat), gl2(3, mol%nat))
   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   ! Charges and cache of the reference structure
   allocate(cache)
   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   hessian(:, :) = 0.0_wp
   elst(:, :, :, :) = 0.0_wp
   call model%get_explicit_hessian(mol, cache, pvec, hessian, error, elst=elst, &
      & alpha=alpha, beta=beta)
   if (allocated(error)) return

   ! Central differences of the analytical gradient at fixed charges
   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call fixed_charge_gradient(mol, model, trans, qvec, pvec, alpha, beta, gr1)
         mol%xyz(ic, iat) = xorig + 2*step
         call fixed_charge_gradient(mol, model, trans, qvec, pvec, alpha, beta, gr2)
         mol%xyz(ic, iat) = xorig - step
         call fixed_charge_gradient(mol, model, trans, qvec, pvec, alpha, beta, gl1)
         mol%xyz(ic, iat) = xorig - 2*step
         call fixed_charge_gradient(mol, model, trans, qvec, pvec, alpha, beta, gl2)
         mol%xyz(ic, iat) = xorig

         ! f'(x) ≈ [f(x-2h) - 8f(x-h) + 8f(x+h) - f(x+2h)]/(12h)
         numhess(:, 3*(iat - 1) + ic) = reshape((gl2 - 8.0_wp*gl1 + 8.0_wp*gr1 &
            & - gr2)/(12.0_wp*step), [ndim])
      end do
   end do

   call check_hessian(error, "Explicit Hessian", hessian, numhess)
   if (allocated(error)) return

   ! Strain Hessian from central differences of the virial at fixed charges
   strained = mol
   do id = 1, 3
      do ic = 1, 3
         do is = 1, 4
            strain(:, :) = 0.0_wp
            do iat = 1, 3
               strain(iat, iat) = 1.0_wp
            end do
            strain(ic, id) = strain(ic, id) + offset(is) * sstep
            strained%xyz(:, :) = matmul(strain, mol%xyz)
            strained%lattice(:, :) = matmul(strain, mol%lattice)
            call get_lattice_points(strained%periodic, strained%lattice, cutoff, strans)
            call fixed_charge_gradient(strained, model, strans, qvec, pvec, alpha, &
               & beta, gr1, vir(:, :, is))
         end do
         numelst(:, :, ic, id) = (vir(:, :, 4) - 8.0_wp*vir(:, :, 3) &
            & + 8.0_wp*vir(:, :, 1) - vir(:, :, 2))/(12.0_wp*sstep)
      end do
   end do
   if (any(abs(elst - numelst) > 1.0e-5_wp * max(1.0_wp, maxval(abs(numelst))))) then
      call test_failed(error, "Explicit strain Hessian does not match")
      print'(es21.12)', maxval(abs(elst - numelst))
      print'(3es21.12)', elst - numelst
      return
   end if

end subroutine test_explicit_hessian


!> Gradient at fixed p and charges for a displaced structure
subroutine fixed_charge_gradient(mol, model, trans, qvec, p, alpha, beta, gradient, &
   & virial)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Lattice points of the coordination numbers
   real(wp), intent(in) :: trans(:, :)

   !> Fixed atomic partial charges
   real(wp), intent(in) :: qvec(:)

   !> Contraction vector
   real(wp), intent(in) :: p(:)

   !> Prefactor of the Coulomb matrix term
   real(wp), intent(in) :: alpha

   !> Prefactor of the electronegativity term
   real(wp), intent(in) :: beta

   !> Gradient of the expression
   real(wp), intent(out) :: gradient(:, :)

   !> Optional virial of the expression
   real(wp), intent(out), optional :: virial(3, 3)

   type(mchrg_cache), allocatable :: cache
   real(wp) :: sigma(3, 3)

   allocate(cache)
   call model%update(mol, cache, trans)
   call model%get_capacitance_matrix(mol, mol%nat, cache)
   call model%get_capacitance_derivs(mol, cache)
   call model%get_coulomb_matrix(mol, mol%nat, cache)
   call model%get_xvec(mol, mol%nat, cache)
   cache%vrhs = qvec

   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%get_grad(mol, cache, p, gradient, sigma, alpha=alpha, beta=beta)
   if (present(virial)) virial(:, :) = sigma

end subroutine fixed_charge_gradient


!> Check the electrostatic energy Hessian against finite differences
subroutine test_hessian(error, mol, model, plain_solve)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Solve only for the charges before the Hessian, as the application does
   logical, intent(in), optional :: plain_solve

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   integer :: iat, ic, id, isgn, ndim, js
   real(wp) :: dmin
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   ! The periodic virial jumps under strain (lattice cutoffs), the stencil of the
   ! two step sizes without a jump is compared
   real(wp), parameter :: sstep(2) = [1.0e-5_wp, 1.0e-3_wp], sthr = 1.0e-5_wp
   real(wp), parameter :: offset(5) = [1.0_wp, 2.0_wp, -1.0_wp, -2.0_wp, 0.0_wp]
   real(wp) :: xorig, sigma(3, 3), shess(3, 3), strain(3, 3), sfd(3, 3, 5)
   real(wp), allocatable :: ghess(:, :), elst(:, :, :, :), numelst(:, :, :, :)
   type(structure_type) :: strained
   real(wp), allocatable :: trans(:, :), energy(:), gr(:, :), gl(:, :)
   real(wp), allocatable :: hessian(:, :), numhess(:, :), dqdr(:, :, :), dqdL(:, :, :)

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = 0
   end select
   call solver_maker(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(energy(mol%nat), gr(3, mol%nat), gl(3, mol%nat), hessian(ndim, ndim), &
      & numhess(ndim, ndim), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)

   ! Central differences of the analytical gradient
   allocate(cache)
   lp: do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         energy(:) = 0.0_wp
         gr(:, :) = 0.0_wp
         mol%xyz(ic, iat) = xorig + step
         call model%update(mol, cache, trans)
         call model%solve(mol, solver, cache, error, energy=energy, &
            & unit=output_unit)
         if (.not. allocated(error)) call model%get_electrostatic_gradient(mol, &
            & cache, error, gr, sigma, unit=output_unit)
         if (allocated(error)) exit lp

         energy(:) = 0.0_wp
         gl(:, :) = 0.0_wp
         mol%xyz(ic, iat) = xorig - step
         call model%update(mol, cache, trans)
         call model%solve(mol, solver, cache, error, energy=energy, &
            & unit=output_unit)
         if (.not. allocated(error)) call model%get_electrostatic_gradient(mol, &
            & cache, error, gl, sigma, unit=output_unit)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = xorig
         numhess(:, 3*(iat - 1) + ic) = reshape(0.5_wp*(gr - gl)/step, [ndim])
      end do
   end do lp
   if (allocated(error)) return

   ! A plain solve leaves the inverse of the augmented matrix to the Hessian
   deallocate(cache)
   allocate(cache)
   call model%update(mol, cache, trans)
   call model%update(mol, cache, trans, qcp=.true.)
   if (present(plain_solve)) then
      if (plain_solve) then
         call model%solve(mol, solver, cache, error)
      else
         call model%solve(mol, solver, cache, error)
         if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, &
            & cache, error, dqdr=dqdr, dqdL=dqdL)
      end if
   else
      call model%solve(mol, solver, cache, error)
      if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
         & error, dqdr=dqdr, dqdL=dqdL)
   end if
   if (allocated(error)) return

   allocate(elst(3, 3, 3, 3), numelst(3, 3, 3, 3), source=0.0_wp)
   allocate(ghess(3, mol%nat), source=0.0_wp)
   shess(:, :) = 0.0_wp
   call model%get_electrostatic_hessian(mol, solver, cache, error, hessian, &
      & elst=elst, gradient=ghess, sigma=shess)
   if (allocated(error)) return

   ! Gradient returned with the Hessian and strain derivatives of the virial
   strained = mol
   deallocate(cache)
   allocate(cache)
   dmin = huge(1.0_wp)
   do js = 1, 2
      do id = 0, 3
         do ic = 1, 3
            do isgn = 1, 5
               if ((id == 0) .neqv. (isgn == 5)) cycle
               strain(:, :) = 0.0_wp
               do iat = 1, 3
                  strain(iat, iat) = 1.0_wp
               end do
               if (id > 0) strain(ic, id) = strain(ic, id) + offset(isgn) * sstep(js)
               strained%xyz(:, :) = matmul(strain, mol%xyz)
               strained%lattice(:, :) = matmul(strain, mol%lattice)
               call get_lattice_points(strained%periodic, strained%lattice, cutoff, trans)
               gr(:, :) = 0.0_wp
               sfd(:, :, isgn) = 0.0_wp
               call model%update(strained, cache, trans)
               call model%solve(strained, solver, cache, error)
               if (.not. allocated(error)) call model%get_electrostatic_gradient( &
                  & strained, cache, error, gr, sfd(:, :, isgn))
               if (allocated(error)) return
            end do
            if (id == 0) exit
            numelst(:, :, ic, id) = (sfd(:, :, 4) - 8.0_wp*sfd(:, :, 3) &
               & + 8.0_wp*sfd(:, :, 1) - sfd(:, :, 2))/(12.0_wp*sstep(js))
         end do
         if (id == 0) then
            if (any(abs(ghess - gr) > thr1) .or. any(abs(shess - sfd(:, :, 5)) > thr1)) &
               & then
               call test_failed(error, "Gradient of the Hessian call does not match")
               print'(2es21.12)', maxval(abs(ghess - gr)), &
                  & maxval(abs(shess - sfd(:, :, 5)))
               return
            end if
         end if
      end do
      dmin = min(dmin, maxval(abs(elst - numelst)))
   end do
   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans)
   if (dmin > sthr * max(1.0_wp, maxval(abs(numelst)))) then
      call test_failed(error, "Strain Hessian does not match")
      print'(es21.12)', dmin
      return
   end if

   call check_hessian(error, "Hessian", hessian, numhess)

end subroutine test_hessian


!> Compare a Hessian with its finite-difference reference, its symmetry, and
!> its translational invariance
subroutine check_hessian(error, label, hessian, numhess)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Name of the Hessian in the messages
   character(len=*), intent(in) :: label

   !> Analytical Hessian
   real(wp), intent(in) :: hessian(:, :)

   !> Finite-difference Hessian
   real(wp), intent(in) :: numhess(:, :)

   integer :: ic

   if (any(abs(hessian - numhess) > thr2)) then
      call test_failed(error, label//" does not match")
      print'(a)', "hessian:"
      print'(3es21.12)', hessian
      print'(a)', "numhess:"
      print'(3es21.12)', numhess
      print'(a)', "diff:"
      print'(3es21.12)', hessian - numhess
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr1)) then
      call test_failed(error, label//" is not symmetric")
      print'(a)', "asymmetry:"
      print'(3es21.12)', hessian - transpose(hessian)
      return
   end if

   ! A rigid translation of all atoms leaves the expression unchanged
   do ic = 1, 3
      if (any(abs(sum(hessian(ic::3, :), dim=1)) > thr1)) then
         call test_failed(error, label//" is not translationally invariant")
         print'(a)', "sum over atoms:"
         print'(3es21.12)', sum(hessian(ic::3, :), dim=1)
         return
      end if
   end do

end subroutine check_hessian


!> CO2 crystal displaced from its symmetric positions
subroutine get_displaced_co2(mol)

   !> Molecular structure data
   type(structure_type), intent(out) :: mol

   integer :: iat

   call get_structure(mol, "X23", "CO2")
   do iat = 1, mol%nat
      mol%xyz(:, iat) = mol%xyz(:, iat) &
         & + 0.1_wp * [sin(real(iat, wp)), cos(real(2*iat, wp)), sin(real(3*iat, wp))]
   end do

end subroutine get_displaced_co2

!> Small orthorhombic C/O/H cell with two pairs on faces of the Wigner-Seitz
!> cell and short lattice vectors
subroutine get_small_cell(mol)

   !> Molecular structure data
   type(structure_type), intent(out) :: mol

   real(wp), parameter :: lattice(3, 3) = reshape([ &
      & 4.2_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 5.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 5.6_wp], [3, 3])
   real(wp), parameter :: xyz(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 2.1_wp, 0.3_wp, 0.2_wp, &
      & 0.4_wp, 2.5_wp, 1.1_wp], [3, 3])

   ! C-O has two images along x, C-H two images along y
   call new(mol, [6, 8, 1], xyz, lattice=lattice)

end subroutine get_small_cell

subroutine test_eeq_q_cyanamide(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(40) = [&
   & 3.47274007973765E-1_wp, 3.47273017259661E-1_wp, 3.47276806231462E-1_wp, &
   & 3.47267235121650E-1_wp, 3.47288751410308E-1_wp, 3.47296840650318E-1_wp, &
   & 3.47299868243747E-1_wp, 3.47299359754750E-1_wp, 3.45885710186856E-1_wp, &
   & 3.45874246032015E-1_wp, 3.45888242047875E-1_wp, 3.45877451600398E-1_wp, &
   & 3.45902365123333E-1_wp, 3.45902162041418E-1_wp, 3.45900336974539E-1_wp, &
   & 3.45903770121699E-1_wp, 3.58996736955583E-1_wp, 3.58987991603151E-1_wp, &
   & 3.59000859720791E-1_wp, 3.58990960169615E-1_wp, 3.58990422147650E-1_wp, &
   & 3.58997842028106E-1_wp, 3.58997124263551E-1_wp, 3.59001728635141E-1_wp, &
   &-5.86637659146611E-1_wp, -5.86601835343945E-1_wp, -5.86625078062709E-1_wp, &
   &-5.86579999312624E-1_wp, -5.86654394920376E-1_wp, -5.86669360667441E-1_wp, &
   &-5.86667481028248E-1_wp, -5.86674873278027E-1_wp, -4.65529092171338E-1_wp, &
   &-4.65527713392387E-1_wp, -4.65546450764424E-1_wp, -4.65540905286785E-1_wp, &
   &-4.65529860758785E-1_wp, -4.65533757413217E-1_wp, -4.65527683275370E-1_wp, &
   &-4.65527691475100E-1_wp]

   call get_structure(mol, "X23", "cyanamide")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)

end subroutine test_eeq_q_cyanamide

subroutine test_eeq_e_formamide(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(24) = [&
   & 4.01878374848219E-1_wp, 4.01885037960589E-1_wp, 4.01836688451934E-1_wp, &
   & 4.01859671045163E-1_wp, 4.30132953863929E-1_wp, 4.30105983289175E-1_wp, &
   & 4.30085942964263E-1_wp, 4.30109219640354E-1_wp, 1.90400204980586E-1_wp, &
   & 1.90401834599994E-1_wp, 1.90404142802719E-1_wp, 1.90407459129534E-1_wp, &
   & 3.33868772616621E-1_wp, 3.33849120047754E-1_wp, 3.33876414748714E-1_wp, &
   & 3.33893467953263E-1_wp, -8.35636285924800E-1_wp, -8.35615627876541E-1_wp, &
   &-8.35543385695692E-1_wp, -8.35590189606616E-1_wp, -6.31079471173685E-1_wp, &
   &-6.31060027005050E-1_wp, -6.31085556003544E-1_wp, -6.31082096115180E-1_wp]

   call get_structure(mol, "X23", "formamide")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, eref=ref)

end subroutine test_eeq_e_formamide

subroutine test_eeq_dbdr_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model)

end subroutine test_eeq_dbdr_co2

subroutine test_eeq_dbdL_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdL(error, mol, model)

end subroutine test_eeq_dbdL_co2

subroutine test_eeq_dadr_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model)

end subroutine test_eeq_dadr_ice

subroutine test_eeq_dadL_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model)

end subroutine test_eeq_dadL_ice

subroutine test_eeq_g_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model)

end subroutine test_eeq_g_co2

subroutine test_eeq_s_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model)

end subroutine test_eeq_s_ice

subroutine test_eeq_dqdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "urea")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model)

end subroutine test_eeq_dqdr_urea

subroutine test_eeq_dqdL_oxacb(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "oxacb")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model)

end subroutine test_eeq_dqdL_oxacb

subroutine test_eeq_dfdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)

   integer :: iat

   call get_structure(mol, "X23", "urea")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeq_dfdr_urea

subroutine test_eeqbc_dbdr_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model)

end subroutine test_eeqbc_dbdr_co2

subroutine test_eeqbc_dbdL_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdL(error, mol, model)

end subroutine test_eeqbc_dbdL_co2

subroutine test_eeqbc_dadr_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model)

end subroutine test_eeqbc_dadr_ice

subroutine test_eeqbc_dadL_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model)

end subroutine test_eeqbc_dadL_ice

subroutine test_eeqbc_g_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model)

end subroutine test_eeqbc_g_co2

subroutine test_eeqbc_s_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model)

end subroutine test_eeqbc_s_ice

subroutine test_eeqbc_dqdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "urea")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model)

end subroutine test_eeqbc_dqdr_urea

subroutine test_eeqbc_dqdL_oxacb(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "oxacb")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model)

end subroutine test_eeqbc_dqdL_oxacb

subroutine test_eeqbc_dfdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)

   integer :: iat

   call get_structure(mol, "X23", "urea")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeqbc_dfdr_urea

subroutine test_eeq_hess_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_displaced_co2(mol)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_eeq_hess_co2

subroutine test_eeqbc_hexpl_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: pvec(:)
   integer :: iat

   call get_displaced_co2(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(pvec(mol%nat))
   do iat = 1, mol%nat
      pvec(iat) = 0.4_wp * cos(real(5*iat, wp)) - 0.1_wp
   end do
   call test_explicit_hessian(error, mol, model, 0.7_wp, -1.3_wp, pvec)

end subroutine test_eeqbc_hexpl_co2

subroutine test_eeqbc_hess_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_displaced_co2(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_eeqbc_hess_co2

subroutine test_eeq_hess_cho(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_small_cell(mol)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_eeq_hess_cho

subroutine test_eeqbc_hexpl_cho(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_small_cell(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_explicit_hessian(error, mol, model, 0.7_wp, -1.3_wp, &
      & [0.3_wp, -0.5_wp, 0.15_wp])

end subroutine test_eeqbc_hexpl_cho

subroutine test_eeqbc_hess_cho(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_small_cell(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_eeqbc_hess_cho

subroutine test_eeqbc_hess_plain_cho(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_small_cell(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model, plain_solve=.true.)

end subroutine test_eeqbc_hess_plain_cho

end module test_pbc
