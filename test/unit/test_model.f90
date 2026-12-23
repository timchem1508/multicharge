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

module test_model
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_cutoff, only: get_lattice_points
   use mctc_env, only: wp
   use mctc_env_testing, only: new_unittest, unittest_type, error_type, test_failed, &
      & check
   use mctc_io_structure, only: structure_type, new
   use mstore, only: get_structure
   use multicharge_blas, only: gemv
   use multicharge_charge, only: get_charges, get_eeq_charges, get_eeqbc_charges, &
      & add_charge_gradient, add_charge_hessian
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_eeqbc, only: eeqbc_model
   use multicharge_model_type, only : hess_index, mchrg_model_type, &
      & new_partial_derivs
   use multicharge_param, only: new_eeq2019_model, new_eeqbc2025_model
   use multicharge_solver, only : new_mchrg_solver
   use multicharge_solver_cg, only : cg_solver, new_cg_solver, cg_input
   use multicharge_solver_direct, only : direct_solver, new_direct_solver, &
      & direct_input
   use multicharge_solver_type, only : mchrg_solver_type, mchrg_solver_input
   implicit none
   private

   public :: collect_model

   real(wp), parameter :: thr = 100*epsilon(1.0_wp)
   real(wp), parameter :: thr1 = 1.0e5_wp*epsilon(1.0_wp)
   real(wp), parameter :: thr2 = sqrt(epsilon(1.0_wp))

   !> Positions of the Zn-O-H test system
   real(wp), parameter :: znoh_xyz(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3])

contains

!> Collect all exported unit tests
subroutine collect_model(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("eeq-dadr-mb01", test_eeq_dadr_mb01), &
      & new_unittest("eeq-dadL-mb01", test_eeq_dadL_mb01), &
      & new_unittest("eeq-dbdr-mb01", test_eeq_dbdr_mb01), &
      & new_unittest("eeq-dbdL-mb01", test_eeq_dbdL_mb01), &
      & new_unittest("eeq-charges-mb01", test_eeq_q_mb01), &
      & new_unittest("eeq-charges-mb02", test_eeq_q_mb02), &
      & new_unittest("eeq-charges-actinides", test_eeq_q_actinides), &
      & new_unittest("eeq-energy-mb03", test_eeq_e_mb03), &
      & new_unittest("eeq-energy-mb04", test_eeq_e_mb04), &
      & new_unittest("eeq-gradient-mb05", test_eeq_g_mb05), &
      & new_unittest("eeq-gradient-mb06", test_eeq_g_mb06), &
      & new_unittest("eeq-sigma-mb07", test_eeq_s_mb07), &
      & new_unittest("eeq-sigma-mb08", test_eeq_s_mb08), &
      & new_unittest("eeq-dqdr-mb09", test_eeq_dqdr_mb09), &
      & new_unittest("eeq-dqdr-mb10", test_eeq_dqdr_mb10), &
      & new_unittest("eeq-dqdL-mb11", test_eeq_dqdL_mb11), &
      & new_unittest("eeq-dqdL-mb12", test_eeq_dqdL_mb12), &
      & new_unittest("gradient-h2plus", test_g_h2plus), &
      & new_unittest("eeq-dadr-znooh", test_eeq_dadr_znooh), &
      & new_unittest("eeq-dbdr-znooh", test_eeq_dbdr_znooh), &
      & new_unittest("gradient-znooh", test_g_znooh), &
      & new_unittest("dqdr-znooh", test_dqdr_znooh), &
      & new_unittest("eeqbc-dadr-mb01", test_eeqbc_dadr_mb01), &
      & new_unittest("eeqbc-response-znoh", test_eeqbc_response_znoh), &
      & new_unittest("eeqbc-dadL-mb01", test_eeqbc_dadL_mb01), &
      & new_unittest("eeqbc-dbdr-mb01", test_eeqbc_dbdr_mb01), &
      & new_unittest("eeqbc-dbdL-mb01", test_eeqbc_dbdL_mb01), &
      & new_unittest("eeqbc-dadr-mb05", test_eeqbc_dadr_mb05), &
      & new_unittest("eeqbc-dadL-mb05", test_eeqbc_dadL_mb05), &
      & new_unittest("eeqbc-dbdr-mb05", test_eeqbc_dbdr_mb05), &
      & new_unittest("eeqbc-charges-mb01", test_eeqbc_q_mb01), &
      & new_unittest("eeqbc-charges-mb02", test_eeqbc_q_mb02), &
      & new_unittest("eeqbc-charges-actinides", test_eeqbc_q_actinides), &
      & new_unittest("eeqbc-energy-mb03", test_eeqbc_e_mb03), &
      & new_unittest("eeqbc-energy-mb04", test_eeqbc_e_mb04), &
      & new_unittest("eeqbc-gradient-mb05", test_eeqbc_g_mb05), &
      & new_unittest("eeqbc-gradient-mb06", test_eeqbc_g_mb06), &
      & new_unittest("eeqbc-sigma-mb07", test_eeqbc_s_mb07), &
      & new_unittest("eeqbc-sigma-mb08", test_eeqbc_s_mb08), &
      & new_unittest("eeqbc-dqdr-mb09", test_eeqbc_dqdr_mb09), &
      & new_unittest("eeqbc-dqdr-mb10", test_eeqbc_dqdr_mb10), &
      & new_unittest("eeqbc-dqdL-mb11", test_eeqbc_dqdL_mb11), &
      & new_unittest("eeqbc-dqdL-mb12", test_eeqbc_dqdL_mb12), &
      & new_unittest("eeq-dfdr-mb06", test_eeq_dfdr_mb06), &
      & new_unittest("eeqbc-dfdr-mb06", test_eeqbc_dfdr_mb06), &
      & new_unittest("eeq-derivs-efield-mb05", test_eeq_derivs_efield_mb05), &
      & new_unittest("eeqbc-derivs-efield-mb05", test_eeqbc_derivs_efield_mb05), &
      & new_unittest("cg-solve-errors", test_cg_solve_errors), &
      & new_unittest("cache-solver-switch", test_cache_solver_switch), &
      & new_unittest("eeqbc-cache-new-geometry", test_eeqbc_cache_new_geometry), &
      & new_unittest("eeq-charge-numgrad-mb01", test_eeq_charge_numgrad_mb01), &
      & new_unittest("eeqbc-charge-numgrad-mb01", test_eeqbc_charge_numgrad_mb01), &
      & new_unittest("charge-derivs-qcp-error", test_charge_derivs_qcp_error, .true.), &
      & new_unittest("eeq-charges-efield-mb03", test_eeq_q_efield_mb03), &
      & new_unittest("hessian-znooh", test_hess_znooh), &
      & new_unittest("eeq-dfdr-mb10", test_eeq_dfdr_mb10), &
      & new_unittest("eeq-hess-expl-mb05", test_eeq_hexpl_mb05), &
      & new_unittest("eeq-hess-mb05", test_eeq_hess_mb05), &
      & new_unittest("eeq-hess-ext-mb05", test_eeq_hext_mb05), &
      & new_unittest("eeq-charge-hess-mb05", test_eeq_qhess_mb05), &
      & new_unittest("eeq-charge-hess-co2", test_eeq_qhess_co2), &
      & new_unittest("eeqbc-charge-hess-mb05", test_eeqbc_qhess_mb05), &
      & new_unittest("eeqbc-charge-hess-co2", test_eeqbc_qhess_co2), &
      & new_unittest("eeqbc-d2adr2-mb01", test_eeqbc_d2adr2_mb01), &
      & new_unittest("eeqbc-d2bdr2-mb01", test_eeqbc_d2bdr2_mb01), &
      & new_unittest("eeqbc-hess-expl-mb05", test_eeqbc_hexpl_mb05), &
      & new_unittest("eeqbc-hess-expl-dfdq-mb06", test_eeqbc_hexpl_dfdq_mb06), &
      & new_unittest("eeqbc-hess-expl-znooh", test_eeqbc_hexpl_znooh), &
      & new_unittest("eeqbc-hess-impl-mb05", test_eeqbc_himpl_mb05), &
      & new_unittest("eeqbc-hess-impl-znooh", test_eeqbc_himpl_znooh), &
      & new_unittest("eeqbc-hess-mb05", test_eeqbc_hess_mb05), &
      & new_unittest("eeqbc-hess-plain-mb05", test_eeqbc_hess_plain_mb05), &
      & new_unittest("eeqbc-hess-cg-znooh", test_eeqbc_hess_cg_znooh), &
      & new_unittest("eeqbc-hess-ext-mb05", test_eeqbc_hext_mb05), &
      & new_unittest("eeqbc-hess-ext-cg-znooh", test_eeqbc_hext_cg_znooh), &
      & new_unittest("eeqbc-dqdr-no-update", test_eeqbc_dqdr_no_update), &
      & new_unittest("eeqbc-charges-efield-mb03", test_eeqbc_q_efield_mb03), &
      & new_unittest("eeqbc-dfdr-mb10", test_eeqbc_dfdr_mb10), &
      & new_unittest("eeq-dqdr-cg-mb09", test_eeq_dqdr_cg_mb09), &
      & new_unittest("eeq-dqdr-cg-lys", test_eeq_dqdr_cg_lys), &
      & new_unittest("eeq-dqdL-cg-mb11", test_eeq_dqdL_cg_mb11), &
      & new_unittest("eeqbc-dqdr-cg-mb09", test_eeqbc_dqdr_cg_mb09), &
      & new_unittest("eeqbc-dqdr-cg-lys", test_eeqbc_dqdr_cg_lys), &
      & new_unittest("eeqbc-dqdL-cg-mb11", test_eeqbc_dqdL_cg_mb11) &
      & ]

end subroutine collect_model

subroutine test_dadr(error, mol, model, thr_in)

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic, jat, kat, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp
   real(wp), allocatable :: qvec(:), numgrad(:, :, :), numtrace(:, :)
   real(wp), allocatable :: amatr1(:, :), amatr2(:, :), amatl1(:, :), amatl2(:, :)
   type(mchrg_cache), allocatable :: cache
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   ! The Coulomb matrix is always bordered by the charge constraint
   ndim = mol%nat + 1
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (amatr1(ndim, ndim), amatl1(ndim, ndim), amatr2(ndim, ndim), &
      & amatl2(ndim, ndim), numtrace(3, mol%nat), numgrad(3, mol%nat, ndim), &
      & qvec(mol%nat))

   ! Obtain the vector of charges
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   numgrad = 0.0_wp

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         amatr1(:, :) = 0.0_wp
         amatr2(:, :) = 0.0_wp
         amatl1(:, :) = 0.0_wp
         amatl2(:, :) = 0.0_wp

         ! First right-hand side (x+h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatr1 = cache%amat

         ! Second right-hand side (x+2h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatr2 = cache%amat

         ! Return to original position before calculating left sides
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step

         ! First left-hand side (x-h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatl1 = cache%amat

         ! Second left-hand side (x-2h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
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
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
   dadr(:, :, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp
   call model%get_coulomb_derivs(mol, cache, 1.0_wp, qvec, dadr=dadr, dadL=dadL)

   if (any(abs(dadr(:, :, :) - numgrad(:, :, :)) > thr_)) then
      call test_failed(error, "Derivative of the A matrix does not match")
      print"(a)", "dadr:"
      print"(3es21.12)", dadr
      print"(a)", "numgrad:"
      print"(3es21.12)", numgrad
      print"(a)", "diff:"
      print"(3es21.12)", dadr - numgrad
   end if

end subroutine test_dadr

subroutine test_dadL(error, mol, model, thr_in)

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: ic, jc, iat, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: xyz(:, :)
   real(wp), allocatable :: qvec(:), numsigma(:, :, :), amatr(:, :), amatl(:, :)
   real(wp) :: eps(3, 3)
   type(mchrg_cache), allocatable :: cache
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   ! The Coulomb matrix is always bordered by the charge constraint
   ndim = mol%nat + 1
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (amatr(ndim, ndim), amatl(ndim, ndim), xyz(3, mol%nat), &
      & numsigma(3, 3, ndim), qvec(mol%nat))

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   numsigma = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lp: do ic = 1, 3
      do jc = 1, 3
         amatr(:, :) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         if (allocated(error)) exit lp
         amatr = cache%amat

         amatl(:, :) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         if (allocated(error)) exit lp
         amatl = cache%amat

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         do iat = 1, mol%nat
            ! Numerical sigma of the a matrix
            numsigma(jc, ic, :) = numsigma(jc, ic, :) + &
               & 0.5_wp*qvec(iat)*(amatr(iat, :) - amatl(iat, :))/step
         end do
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
   dadr(:, :, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp
   call model%get_coulomb_derivs(mol, cache, 1.0_wp, qvec, dadr=dadr, dadL=dadL)
   if (allocated(error)) return

   if (any(abs(dadL(:, :, :) - numsigma(:, :, :)) > thr_)) then
      call test_failed(error, "Derivative of the A matrix does not match")
      print"(a)", "dadL:"
      print"(3es21.12)", dadL
      print"(a)", "numsigma:"
      print"(3es21.12)", numsigma
      print"(a)", "diff:"
      print"(3es21.12)", dadL - numsigma
   end if

end subroutine test_dadL

subroutine test_dbdr(error, mol, model, thr_in)

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp
   real(wp), allocatable :: dbdr(:, :, :), dbdL(:, :, :)
   real(wp), allocatable :: numgrad(:, :, :), xvecr(:), xvecl(:)
   type(mchrg_cache), allocatable :: cache
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (xvecr(mol%nat + 1), xvecl(mol%nat + 1), &
      & numgrad(3, mol%nat, mol%nat), &
      & dbdr(3, mol%nat, mol%nat), dbdL(3, 3, mol%nat))

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         ! Right-hand side
         xvecr(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecr)

         ! Left-hand side
         xvecl(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecl)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat, :) = 0.5_wp*(xvecr(:mol%nat) - xvecl(:mol%nat))/step
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%get_xvec(mol, cache, xvecl) ! need to call this for xtmp in cache (eeqbc)
   call new_partial_derivs(mol, cache)
   call model%get_xvec_derivs(mol, cache, beta=1.0_wp)
   dbdr = cache%dabdr
   dbdL = cache%dabdL

   if (any(abs(dbdr(:, :, :) - numgrad(:, :, :)) > thr_)) then
      call test_failed(error, "Derivative of the b vector does not match")
      print"(a)", "dbdr:"
      print"(3es21.14)", dbdr
      print"(a)", "numgrad:"
      print"(3es21.14)", numgrad
      print"(a)", "diff:"
      print"(3es21.14)", dbdr - numgrad
   end if

end subroutine test_dbdr

subroutine test_dbdL(error, mol, model, thr_in)

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic, jc
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: dbdr(:, :, :), dbdL(:, :, :)
   real(wp), allocatable :: numsigma(:, :, :), xvecr(:), xvecl(:)
   real(wp), allocatable :: xyz(:, :)
   real(wp) :: eps(3, 3)
   type(mchrg_cache), allocatable :: cache
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (xvecr(mol%nat + 1), xvecl(mol%nat + 1), &
      & numsigma(3, 3, mol%nat), &
      & dbdr(3, mol%nat, mol%nat), dbdL(3, 3, mol%nat), xyz(3, mol%nat))

   numsigma = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lp: do ic = 1, 3
      do jc = 1, 3
         ! Right-hand side
         xvecr(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecr)

         ! Left-hand side
         xvecl(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecl)

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         do iat = 1, mol%nat
            numsigma(jc, ic, iat) = 0.5_wp*(xvecr(iat) - xvecl(iat))/step
         end do
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%get_xvec(mol, cache, xvecl) ! need to call this for xtmp in cache (eeqbc)
   call new_partial_derivs(mol, cache)
   call model%get_xvec_derivs(mol, cache, beta=1.0_wp)
   dbdr = cache%dabdr
   dbdL = cache%dabdL

   if (any(abs(dbdL(:, :, :) - numsigma(:, :, :)) > thr_)) then
      call test_failed(error, "Derivative of the b vector does not match")
      print"(a)", "dbdL:"
      print"(3es21.14)", dbdL
      print"(a)", "numsigma:"
      print"(3es21.14)", numsigma
      print"(a)", "diff:"
      print"(3es21.14)", dbdL - numsigma
   end if

end subroutine test_dbdL

subroutine gen_test(error, mol, model, qref, eref, efield, thr_in)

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

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Threshold for the reference values, defaults to thr
   real(wp), intent(in), optional :: thr_in

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: energy(:)
   real(wp), allocatable :: qvec(:)
   real(wp) :: thr_

   thr_ = thr
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(cache)

   if (present(eref)) then
      allocate (energy(mol%nat))
      energy(:) = 0.0_wp
   end if
   if (present(qref)) then
      allocate (qvec(mol%nat))
   end if

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, energy=energy, qvec=qvec, &
      & efield=efield, unit=output_unit)
   if (allocated(error)) return

   if (present(qref)) then
      if (any(abs(qvec - qref) > thr_)) then
         call test_failed(error, "Partial charges do not match")
         print "(a)", "Charges:"
         print "(3es21.14)", qvec
         print "(a)", "diff:"
         print "(3es21.14)", qvec - qref
      end if
   end if
   if (allocated(error)) return

   if (present(eref)) then
      if (any(abs(energy - eref) > thr_)) then
         call test_failed(error, "Energies do not match")
         print "(a)", "Energy:"
         print "(3es21.14)", energy
         print "(a)", "diff:"
         print "(3es21.14)", energy - eref
      end if
   end if

end subroutine gen_test

subroutine test_numgrad(error, mol, model, efield, thr_in)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: numgrad(:, :)
   real(wp) :: er, el
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (energy(mol%nat), gradient(3, mol%nat), sigma(3, 3), numgrad(3, mol%nat))
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         energy(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp
         er = sum(energy)

         energy(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp
         el = sum(energy)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat) = 0.5_wp*(er - el)/step
      end do
   end do lp
   if (allocated(error)) return

   ! dcndr(:, :, :) = 0.0_wp
   ! dcndL(:, :, :) = 0.0_wp
   ! dqlocdr(:, :, :) = 0.0_wp
   ! dqlocdL(:, :, :) = 0.0_wp

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit, efield=efield)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return

   if (any(abs(gradient(:, :) - numgrad(:, :)) > thr_)) then
      call test_failed(error, "Derivative of energy does not match")
      print"(a)", "Energy gradient:"
      print"(3es21.14)", gradient
      print"(a)", "numgrad:"
      print"(3es21.14)", numgrad
      print"(a)", "diff:"
      print"(3es21.14)", gradient - numgrad
   end if

end subroutine test_numgrad

subroutine test_numsigma(error, mol, model, efield, thr_in)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: ic, jc, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp, unity(3, 3) = reshape(&
      & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: energy(:), gradient(:, :)
   real(wp), allocatable :: xyz(:, :)
   real(wp) :: er, el, eps(3, 3), numsigma(3, 3), sigma(3, 3)
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
      ndim = mol%nat
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (energy(mol%nat), gradient(3, mol%nat), xyz(3, mol%nat))
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lp: do ic = 1, 3
      do jc = 1, 3
         energy(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp
         er = sum(energy)

         energy(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp
         el = sum(energy)

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         numsigma(jc, ic) = 0.5_wp*(er - el)/step
      end do
   end do lp
   if (allocated(error)) return

   energy(:) = 0.0_wp
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit, efield=efield)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return

   if (any(abs(sigma(:, :) - numsigma(:, :)) > thr_)) then
      call test_failed(error, "Derivative of energy does not match")
      print"(a)", "Energy strain:"
      print"(3es21.14)", sigma
      print"(a)", "numsigma:"
      print"(3es21.14)", numsigma
      print"(a)", "diff:"
      print"(3es21.14)", sigma - numsigma
   end if

end subroutine test_numsigma

subroutine test_numdqdr(error, mol, model, cg, efield, thr_in)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Use the conjugate-gradient solver instead of the direct solver
   logical, intent(in), optional :: cg

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp
   real(wp), allocatable :: ql(:), qr(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: numdr(:, :, :)
   logical :: grad = .true.
   logical :: use_cg
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat+1
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (ql(mol%nat), qr(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
   & numdr(3, mol%nat, mol%nat))

   allocate(cache)

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2*step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numdr(ic, iat, :) = 0.5_wp*(qr - ql)/step
      end do
   end do lp
   if (allocated(error)) return

   use_cg = .false.
   if (present(cg)) use_cg = cg
   if (use_cg) then
      deallocate(solver, solver_input, cache)
      allocate(cg_input :: solver_input)
      select type (solver_input)
       type is (cg_input)
         solver_input%cgtol = 1.0e-15_wp
         solver_input%cgmiter = 1000
         solver_input%verbosity = verbosity
      end select
      call new_mchrg_solver(solver, solver_input, error)
      if (allocated(error)) return
      allocate(cache)
   end if

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, efield=efield, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (allocated(error)) return

   if (any(abs(dqdr(:, :, :) - numdr(:, :, :)) > thr_)) then
      call test_failed(error, "Derivative of charges does not match")
      print "(a)", "Charge gradient:"
      print "(3es21.14)", dqdr
      print "(a)", "numgrad:"
      print "(3es21.14)", numdr
      print "(a)", "diff:"
      print "(3es21.14)", dqdr - numdr
   end if

end subroutine test_numdqdr

subroutine test_numdqdL(error, mol, model, cg, efield, thr_in)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Use the conjugate-gradient solver instead of the direct solver
   logical, intent(in), optional :: cg

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer :: verbosity = 0

   integer :: ic, jc, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 5.0e-6_wp, unity(3, 3) = reshape(&
      & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: qr(:), ql(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: lattr(:, :), xyz(:, :), numdL(:, :, :)
   real(wp) :: eps(3, 3)
   logical :: grad = .true.
   logical :: use_cg
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat + 1
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (qr(mol%nat), ql(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
   & xyz(3, mol%nat), numdL(3, 3, mol%nat))

   allocate(cache)

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattr = trans
   lp: do ic = 1, 3
      do jc = 1, 3
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp

         eps(jc, ic) = eps(jc, ic) - 2*step
         mol%xyz(:, :) = matmul(eps, xyz)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit, &
            & efield=efield)
         if (allocated(error)) exit lp

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         lattr(:, :) = trans
         numdL(jc, ic, :) = 0.5_wp*(qr - ql)/step
      end do
   end do lp
   if (allocated(error)) return

   use_cg = .false.
   if (present(cg)) use_cg = cg
   if (use_cg) then
      deallocate(solver, solver_input, cache)
      allocate(cg_input :: solver_input)
      select type (solver_input)
       type is (cg_input)
         solver_input%cgtol = 1.0e-15_wp
         solver_input%cgmiter = 1000
         solver_input%verbosity = verbosity
      end select
      call new_mchrg_solver(solver, solver_input, error)
      if (allocated(error)) return
      allocate(cache)
   end if

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, efield=efield, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (allocated(error)) return

   if (any(abs(dqdL(:, :, :) - numdL(:, :, :)) > thr_)) then
      call test_failed(error, "Derivative of charges does not match")
      print "(a)", "Charge gradient:"
      print "(3es21.14)", dqdL
      print "(a)", "numgrad:"
      print "(3es21.14)", numdL
      print "(a)", "diff:"
      print "(3es21.14)", dqdL - numdL
   end if

end subroutine test_numdqdL


subroutine test_eeq_dadr_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model, thr_in=thr1*10)

end subroutine test_eeq_dadr_mb01

subroutine test_eeq_dadL_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   !call get_structure(mol, "ICE10", "gas")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model)

end subroutine test_eeq_dadL_mb01

subroutine test_eeq_dbdr_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model, thr_in=thr1*10)

end subroutine test_eeq_dbdr_mb01

subroutine test_eeq_dbdL_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdL(error, mol, model, thr_in=thr1*10)

end subroutine test_eeq_dbdL_mb01

subroutine test_eeq_q_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
      & 7.73347759615437E-1_wp, 1.07626897257271E-1_wp, -3.66999554268267E-1_wp, &
      & 4.92833775451616E-2_wp, -1.83332153007808E-1_wp, 2.33302084420314E-1_wp, &
      & 6.61837602813735E-2_wp, -5.43944147972069E-1_wp, -2.70264297953247E-1_wp, &
      & 2.66618970100409E-1_wp, 2.62725030332215E-1_wp, -7.15315061940473E-2_wp, &
      &-3.73300836681036E-1_wp, 3.84585142200261E-2_wp, -5.05851076468890E-1_wp, &
      & 5.17677178773158E-1_wp]

   real(wp), allocatable :: qvec(:)

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)
   if (allocated(error)) return

   ! Check wrapper functions
   allocate (qvec(mol%nat), source=0.0_wp)
   call get_charges(model, mol, error, qvec)
   if (allocated(error)) return

   if (any(abs(qvec - ref) > thr)) then
      call test_failed(error, "Partial charges do not match")
      print"(a)", "Charges:"
      print"(3es21.14)", qvec
      print"(a)", "diff:"
      print"(3es21.14)", qvec - ref
   end if
   if (allocated(error)) return

   qvec = 0.0_wp
   call get_eeq_charges(mol, error, qvec)
   if (allocated(error)) return

   if (any(abs(qvec - ref) > thr)) then
      call test_failed(error, "Partial charges do not match")
      print"(a)", "Charges:"
      print"(3es21.14)", qvec
      print"(a)", "diff:"
      print"(3es21.14)", qvec - ref
   end if
   if (allocated(error)) return

end subroutine test_eeq_q_mb01

subroutine test_eeq_q_mb02(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
      & 7.38394752482521E-2_wp, -1.68354859084778E-1_wp, -3.47642846358022E-1_wp, &
      &-7.05489251302223E-1_wp, 7.73548241620680E-1_wp, 2.30207580650128E-1_wp, &
      & 1.02748505731185E-1_wp, 9.47818154871089E-2_wp, 2.44259536057649E-2_wp, &
      & 2.34984928231320E-1_wp, -3.17839956573785E-1_wp, 6.67112952465234E-1_wp, &
      &-4.78119957747208E-1_wp, 6.57536208287042E-2_wp, 1.08259091466373E-1_wp, &
      &-3.58215294268738E-1_wp]

   call get_structure(mol, "MB16-43", "02")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)

end subroutine test_eeq_q_mb02

subroutine test_eeq_q_actinides(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(17) = [&
      & 1.86904766283711E-02_wp, 2.89972818160259E-01_wp, 3.59298070941105E-02_wp, &
      &-4.61256458126589E-02_wp, -7.02605348653647E-02_wp, -7.42052215689073E-02_wp, &
      &-8.21938718945845E-02_wp, 1.64953118841151E-01_wp, 2.10381640633390E-01_wp, &
      &-6.65485355096282E-02_wp, -2.59873890255450E-01_wp, 1.33839147940414E-01_wp, &
      & 7.20768968601809E-02_wp, -3.36652347675997E-03_wp, -1.14546280789657E-01_wp, &
      &-8.55922398441004E-02_wp, -1.23131162140762E-01_wp]

   call get_structure(mol, "f-block", "Fr_to_Lr")

   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)

end subroutine test_eeq_q_actinides

subroutine test_eeq_e_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
      &-2.18698345033562E-1_wp, -1.04793885931268E+0_wp, 4.78963353574572E-2_wp, &
      & 5.76566377591676E-1_wp, 7.37187470977927E-1_wp, 8.06020047053305E-2_wp, &
      &-4.19837955782898E-1_wp, 5.49627510550566E-2_wp, 8.01486728591565E-2_wp, &
      & 1.00618944521776E-1_wp, -6.61715169034150E-1_wp, -3.60531647289563E-1_wp, &
      &-4.87729666337974E-1_wp, 2.48257554279938E-1_wp, 6.96027176590956E-1_wp, &
      & 4.31679925875087E-2_wp]
!      &-1.13826350631987E-1_wp,-5.62509056571450E-1_wp, 2.40314584307323E-2_wp, &
!      & 2.34612384482528E-1_wp, 3.24513111881020E-1_wp, 4.02366323905675E-2_wp, &
!      &-2.17529318207133E-1_wp, 2.75364844977006E-2_wp, 4.02137369467059E-2_wp, &
!      & 5.04840322940993E-2_wp,-3.53634572772168E-1_wp,-1.87985748794416E-1_wp, &
!      &-2.52739835528964E-1_wp, 1.24520645208966E-1_wp, 2.69468093358888E-1_wp, &
!      & 2.15919407508634E-2_wp]

   call get_structure(mol, "MB16-43", "03")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, eref=ref)

end subroutine test_eeq_e_mb03

subroutine test_eeq_e_mb04(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
      & 1.13974214746111E-1_wp, -4.41735365367827E-1_wp, 8.99036489938394E-2_wp, &
      &-2.97539904703271E-1_wp, 8.05174117097006E-3_wp, 1.31105783760276E-1_wp, &
      & 1.54594451996644E-1_wp, 1.19929653841255E-1_wp, 1.26056586309101E-1_wp, &
      & 1.78439005754586E-1_wp, -1.98703462666082E-1_wp, 4.19630120027785E-1_wp, &
      & 7.05569220334930E-2_wp, -4.50925107441869E-1_wp, 1.39289602382354E-1_wp, &
      &-2.67853086061429E-1_wp]
!      & 5.48650497749607E-2_wp,-2.25780913208624E-1_wp, 4.35281631902307E-2_wp, &
!      &-1.57205780814366E-1_wp, 4.09837366864403E-3_wp, 6.31282692438352E-2_wp, &
!      & 7.48306233723622E-2_wp, 5.87730150647742E-2_wp, 6.10308494414398E-2_wp, &
!      & 8.63933930367129E-2_wp,-9.99483536957020E-2_wp, 2.02497843626054E-1_wp, &
!      & 3.47529062386466E-2_wp,-2.37058804560779E-1_wp, 6.74225102943070E-2_wp, &
!      &-1.36552339896561E-1_wp]

   call get_structure(mol, "MB16-43", "04")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, eref=ref)

end subroutine test_eeq_e_mb04

subroutine test_eeq_g_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_g_mb05

subroutine test_eeq_g_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "06")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_g_mb06

subroutine test_eeq_s_mb07(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "07")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_s_mb07

subroutine test_eeq_s_mb08(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "08")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_s_mb08

subroutine test_eeq_dqdr_mb09(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "09")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_dqdr_mb09

subroutine test_eeq_dqdr_mb10(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "10")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_dqdr_mb10

subroutine test_eeq_dqdL_mb11(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "11")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_dqdL_mb11

subroutine test_eeq_dqdL_mb12(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "12")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_dqdL_mb12

subroutine test_g_h2plus(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   integer, parameter :: nat = 2
   real(wp), parameter :: charge = 1.0_wp
   integer, parameter :: num(nat) = [1, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
      & +0.00000000000000_wp, +0.00000000000000_wp, +0.00000000000000_wp, &
      & +1.00000000000000_wp, +0.00000000000000_wp, +0.00000000000000_wp],&
      & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, thr_in=thr1*10)

end subroutine test_g_h2plus

subroutine test_eeq_dadr_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
      & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
      & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
      & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
      & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
      & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model)

end subroutine test_eeq_dadr_znooh

subroutine test_eeq_dbdr_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
      & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
      & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
      & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
      & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
      & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model, thr_in=thr1*10)

end subroutine test_eeq_dbdr_znooh

subroutine test_g_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
      & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
      & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
      & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
      & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
      & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, thr_in=thr1*10)

end subroutine test_g_znooh

subroutine test_dqdr_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
      & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
      & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
      & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
      & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
      & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, thr_in=thr1*100)

end subroutine test_dqdr_znooh


subroutine test_eeqbc_dadr_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dadr_mb01


!> A third atom changes the charge widths of a Coulomb pair through its CN
subroutine test_eeqbc_response_znoh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, [30, 8, 1], reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3]), charge=1.0_wp)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model, thr_in=thr1*100)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, thr_in=thr1*10)

end subroutine test_eeqbc_response_znoh

subroutine test_eeqbc_dadL_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dadL_mb01

subroutine test_eeqbc_dbdr_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dbdr_mb01

subroutine test_eeqbc_dbdL_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dbdL_mb01

subroutine test_eeqbc_dadr_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dadr_mb05

subroutine test_eeqbc_dadL_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dadL_mb05

subroutine test_eeqbc_dbdr_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dbdr_mb05

subroutine test_eeqbc_q_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
   & 6.32665177635486E-1_wp, -7.79000021394748E-3_wp, -7.28560267968198E-1_wp, &
   &-4.10042373033769E-2_wp, -4.60026363641469E-1_wp,  2.20004260276381E-1_wp, &
   &-4.51954034871547E-2_wp, -7.57357565689225E-1_wp, -5.27004217539908E-1_wp, &
   & 3.09566865491112E-1_wp,  2.27494681048596E-1_wp, -3.45550645258975E-1_wp, &
   &-3.99729823174914E-2_wp,  8.48742713551116E-1_wp, -4.49898375805073E-1_wp, &
   & 1.16388636122213E+0_wp]

   real(wp), allocatable :: qvec(:)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)

   ! Check wrapper functions
   allocate (qvec(mol%nat), source=0.0_wp)
   call get_charges(model, mol, error, qvec)
   if (allocated(error)) return

   if (any(abs(qvec - ref) > thr)) then
      call test_failed(error, "Partial charges do not match")
      print "(a)", "Charges:"
      print "(3es21.14)", qvec
      print "(a)", "diff:"
      print "(3es21.14)", qvec - ref
   end if
   if (allocated(error)) return

   qvec = 0.0_wp
   call get_eeqbc_charges(mol, error, qvec)
   if (allocated(error)) return

   if (any(abs(qvec - ref) > thr)) then
      call test_failed(error, "Partial charges do not match")
      print "(a)", "Charges:"
      print "(3es21.14)", qvec
      print "(a)", "diff:"
      print "(3es21.14)", qvec - ref
   end if
   if (allocated(error)) return

end subroutine test_eeqbc_q_mb01

subroutine test_eeqbc_q_mb02(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
   &-1.68706023409942E-2_wp, -4.31585754567721E-1_wp, -5.63457264808067E-3_wp, &
   &-6.88598679593678E-1_wp,  8.95507266279121E-1_wp,  2.70560711967719E-1_wp, &
   & 1.06704514101413E-2_wp, -1.87359068857452E-3_wp,  2.75916162155502E-1_wp, &
   & 2.68351655726932E-1_wp,  4.83228968763888E-3_wp,  5.84779537866739E-1_wp, &
   &-6.15231036823021E-1_wp,  1.47042131652275E-2_wp, -1.44439879995398E-2_wp, &
   &-5.51084063597411E-1_wp]

   call get_structure(mol, "MB16-43", "02")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)



end subroutine test_eeqbc_q_mb02

subroutine test_eeqbc_q_actinides(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(17) = [&
   & 4.80669255571553E-2_wp, -2.23681443476404E-1_wp,  2.95879870118081E-1_wp, &
   & 1.40528551895345E-1_wp,  1.54496956558730E-1_wp, -1.31765078691778E-1_wp, &
   & 6.43024168002473E-2_wp, -3.08519563494370E-1_wp, -2.76459245598841E-1_wp, &
   & 1.78293689441428E-1_wp, -2.11018657500951E-1_wp, -1.03628773361279E-1_wp, &
   &-1.71248308078648E-1_wp,  2.54400229067594E-1_wp, -5.83023049918706E-2_wp, &
   & 2.01328580342047E-1_wp,  1.47326155413513E-1_wp]

   call get_structure(mol, "f-block", "Fr_to_Lr")

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)

end subroutine test_eeqbc_q_actinides

subroutine test_eeqbc_e_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
   &-6.85383909094970E-2_wp, -2.19074341545678E+0_wp, -4.74601764501974E-3_wp, &
   &-7.87937923890688E-1_wp, -3.03527925157768E+0_wp, -2.82220139737265E-1_wp, &
   &-5.40497002004504E-1_wp, -5.41240617940733E-3_wp, -8.05028961511096E-3_wp, &
   &-1.75953554576722E-2_wp, -1.37304680376243E+0_wp, -3.53988490287759E-1_wp, &
   &-9.94227733791934E-1_wp, -1.58035207823740E-1_wp, -1.51308961030806E+0_wp, &
   &-4.01533041771599E-3_wp]

   call get_structure(mol, "MB16-43", "03")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, eref=ref)

end subroutine test_eeqbc_e_mb03

subroutine test_eeqbc_e_mb04(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
   &-3.11006035589390E-3_wp, -5.28599433581519E-2_wp, -9.35709515842972E-5_wp, &
   &-6.16264514697450E-1_wp, -1.87462481346083E+0_wp, -2.21662455395278E-3_wp, &
   &-2.51039203171614E-2_wp, -8.93995363870797E-3_wp, -1.62270805124076E-4_wp, &
   &-9.27331161591396E-4_wp, -4.55713551016470E-1_wp, -1.49805355046533E+0_wp, &
   &-1.06116580759546E-2_wp, -1.45309833473282E+0_wp, -2.30657216723778E-2_wp, &
   & 1.53766210354731E-6_wp]

   call get_structure(mol, "MB16-43", "04")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, eref=ref)

end subroutine test_eeqbc_e_mb04

subroutine test_eeqbc_g_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_g_mb05

subroutine test_eeqbc_g_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "06")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_g_mb06

subroutine test_eeqbc_s_mb07(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "07")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_s_mb07

subroutine test_eeqbc_s_mb08(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "08")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_s_mb08

subroutine test_eeqbc_dqdr_mb09(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "09")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, thr_in=thr1*10)

end subroutine test_eeqbc_dqdr_mb09

subroutine test_eeqbc_dqdr_mb10(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "10")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, thr_in=thr1*10)

end subroutine test_eeqbc_dqdr_mb10

subroutine test_eeqbc_dqdL_mb11(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "11")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dqdL_mb11

subroutine test_eeqbc_dqdL_mb12(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "12")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_dqdL_mb12


!> Compare the adjoint gradient of f(q) from a CG solve with the contraction
!> of the charge derivatives from a direct solve
subroutine test_dfdr(error, mol, dfdq, model, efield, thr_in)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Derivative of the external function w.r.t. the partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   type(mchrg_cache) :: cache
   type(direct_solver) :: direct
   type(cg_solver) :: cg
   type(cg_input) :: input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp) :: sigma(3, 3), sigma_ref(3, 3)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: gradient(:, :), gradient_ref(:, :)
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & gradient(3, mol%nat), gradient_ref(3, mol%nat))

   ! Reference: contract the charge derivatives of the direct solver
   call new_direct_solver(direct, direct_input())
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, direct, cache, error, efield=efield)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, direct, cache, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return
   ! The contributions are added to the arrays
   gradient_ref(:, :) = 0.25_wp
   sigma_ref(:, :) = -0.5_wp
   gradient(:, :) = gradient_ref
   sigma(:, :) = sigma_ref
   call gemv(dqdr, dfdq, gradient_ref, beta=1.0_wp)
   call gemv(dqdL, dfdq, sigma_ref, beta=1.0_wp)

   ! Adjoint gradient from the unconstrained CG systems
   input%cgtol = tol
   input%cgmiter = maxiter
   call new_cg_solver(cg, input, error)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, cg, cache, error, efield=efield)
   if (allocated(error)) return
   call model%get_external_gradient(mol, cg, cache, error, dfdq, &
      & gradient, sigma)
   if (allocated(error)) return

   if (any(abs(gradient - gradient_ref) > thr_)) then
      call test_failed(error, "Adjoint CG gradient does not match dq/dR")
      print"(a)", "CG gradient:"
      print"(3es21.14)", gradient
      print"(a)", "dq/dR contraction:"
      print"(3es21.14)", gradient_ref
      print"(a)", "Difference:"
      print"(3es21.14)", gradient - gradient_ref
      return
   end if
   if (any(abs(sigma - sigma_ref) > thr_)) then
      call test_failed(error, "Adjoint CG strain derivative does not match dq/dL")
      print"(a)", "CG sigma:"
      print"(3es21.14)", sigma
      print"(a)", "dq/dL contraction:"
      print"(3es21.14)", sigma_ref
      print"(a)", "Difference:"
      print"(3es21.14)", sigma - sigma_ref
   end if

end subroutine test_dfdr


subroutine test_eeq_dfdr_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)
   integer :: iat

   call get_structure(mol, "MB16-43", "06")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeq_dfdr_mb06

subroutine test_eeqbc_dfdr_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)
   integer :: iat

   call get_structure(mol, "MB16-43", "06")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeqbc_dfdr_mb06


!> Energy, charge and adjoint derivatives in an external electric field
subroutine test_eeq_derivs_efield_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)
   integer :: iat

   ! Electric field with components along every axis
   real(wp), parameter :: efield(3) = [0.02_wp, -0.03_wp, 0.01_wp]

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, efield=efield, thr_in=thr1*100)
   if (allocated(error)) return
   call test_numsigma(error, mol, model, efield=efield, thr_in=thr1*100)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, efield=efield, thr_in=thr1*100)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, efield=efield, thr_in=thr1*10)
   if (allocated(error)) return

   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model, efield=efield)

end subroutine test_eeq_derivs_efield_mb05


!> Energy, charge and adjoint derivatives in an external electric field
subroutine test_eeqbc_derivs_efield_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)
   integer :: iat

   ! Electric field with components along every axis
   real(wp), parameter :: efield(3) = [0.02_wp, -0.03_wp, 0.01_wp]

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model, efield=efield, thr_in=thr1*100)
   if (allocated(error)) return
   call test_numsigma(error, mol, model, efield=efield, thr_in=thr1*100)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, efield=efield, thr_in=thr1*10)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, efield=efield, thr_in=thr1*10)
   if (allocated(error)) return

   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model, efield=efield)

end subroutine test_eeqbc_derivs_efield_mb05

!> Solver errors reach the caller of the model solve
subroutine test_cg_solve_errors(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(cg_input) :: input
   type(cg_solver) :: solver
   type(error_type), allocatable :: solve_error
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: qvec(:)

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat))

   ! Missing convergence is reported
   input%cgmiter = 1
   call new_cg_solver(solver, input, error)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, solve_error, qvec=qvec)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "Unconverged CG solve was not reported")
      return
   end if

end subroutine test_cg_solve_errors


!> One cache can be reused for both solver formulations
subroutine test_cache_solver_switch(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(cg_input) :: cg_inp
   type(cg_solver) :: cg
   type(direct_input) :: direct_inp
   type(direct_solver) :: direct
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: qvec(:), qref(:)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: dqdr_ref(:, :, :), dqdL_ref(:, :, :)
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: eref(:), gref(:, :), sref(:, :)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat), qref(mol%nat), &
      & dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & dqdr_ref(3, mol%nat, mol%nat), dqdL_ref(3, 3, mol%nat))
   allocate(energy(mol%nat), gradient(3, mol%nat), sigma(3, 3), &
      & eref(mol%nat), gref(3, mol%nat), sref(3, 3))
   call new_cg_solver(cg, cg_inp, error)
   if (allocated(error)) return
   call new_direct_solver(direct, direct_inp)

   call get_charges(model, mol, error, qref, dqdr_ref, dqdL_ref)
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%solve(mol, cg, cache, error, energy=energy, qvec=qvec)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return
   if (any(abs(qvec - qref) > thr1)) then
      call test_failed(error, "CG charges do not match the direct solution")
      return
   end if

   eref(:) = 0.0_wp
   gref(:, :) = 0.0_wp
   sref(:, :) = 0.0_wp
   call model%solve(mol, direct, cache, error, energy=eref, qvec=qvec)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gref, sref)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, direct, cache, error, dqdr, dqdL)
   if (allocated(error)) return
   if (any(abs(qvec - qref) > thr) .or. any(abs(dqdr - dqdr_ref) > thr) &
      & .or. any(abs(dqdL - dqdL_ref) > thr)) then
      call test_failed(error, "Direct solve on a reused cache differs")
      return
   end if
   if (any(abs(energy - eref) > thr1) .or. any(abs(gradient - gref) > thr1) &
      & .or. any(abs(sigma - sref) > thr1)) then
      call test_failed(error, "CG energy derivatives do not match the direct solution")
      return
   end if

   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%solve(mol, cg, cache, error, energy=energy, qvec=qvec)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return
   if (any(abs(qvec - qref) > thr1) .or. any(abs(energy - eref) > thr1) &
      & .or. any(abs(gradient - gref) > thr1) .or. any(abs(sigma - sref) > thr1)) then
      call test_failed(error, "CG solve on a reused cache differs")
      return
   end if
   if (allocated(cache%ainv)) then
      call test_failed(error, "CG solve retains the inverse matrix in the cache")
   end if

end subroutine test_cache_solver_switch


!> CN and local charge derivatives follow a geometry update of the cache
subroutine test_eeqbc_cache_new_geometry(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(direct_input) :: input
   type(direct_solver) :: solver
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: qvec(:), qref(:)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: dqdr_ref(:, :, :), dqdL_ref(:, :, :)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat), qref(mol%nat), &
      & dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & dqdr_ref(3, mol%nat, mol%nat), dqdL_ref(3, 3, mol%nat))
   call new_direct_solver(solver, input)

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return

   mol%xyz(:, 1) = mol%xyz(:, 1) + [0.3_wp, -0.2_wp, 0.1_wp]
   call get_charges(model, mol, error, qref, dqdr_ref, dqdL_ref)
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return

   if (any(abs(qvec - qref) > thr) .or. any(abs(dqdr - dqdr_ref) > thr) &
      & .or. any(abs(dqdL - dqdL_ref) > thr)) then
      call test_failed(error, "Charge derivatives use a stale cache")
      print"(a)", "dqdr diff:"
      print"(3es21.14)", maxval(abs(dqdr - dqdr_ref))
   end if

end subroutine test_eeqbc_cache_new_geometry


!> Fixed, non-uniform weights for the atomic charges
pure function get_weights(nat) result(weights)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Weights of the atomic partial charges
   real(wp) :: weights(nat)

   integer :: iat

   weights = [(sin(real(2 * iat, wp)), iat = 1, nat)]

end function get_weights


!> Compare the weighted charge response with central differences
subroutine check_charge_numgrad(error, mol, model, thr_in)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Charge model
   class(mchrg_model_type), intent(in) :: model

   !> Comparison threshold, defaults to thr1
   real(wp), intent(in), optional :: thr_in

   real(wp), parameter :: step = 5.0e-6_wp
   real(wp), parameter :: unity(3, 3) = reshape([ &
      & 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 1.0_wp], [3, 3])

   integer :: iat, ic, jc
   type(mchrg_cache) :: cache
   real(wp) :: sigma(3, 3), numsigma(3, 3), eps(3, 3), qr, ql
   real(wp), allocatable :: qvec(:), weights(:), gradient(:, :), numgrad(:, :)
   real(wp), allocatable :: xyz(:, :)
   real(wp) :: thr_

   thr_ = thr1
   if (present(thr_in)) thr_ = thr_in

   allocate(qvec(mol%nat), gradient(3, mol%nat), numgrad(3, mol%nat))
   weights = get_weights(mol%nat)

   do iat = 1, mol%nat
      do ic = 1, 3
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call get_charges(model, mol, error, qvec)
         if (allocated(error)) return
         qr = dot_product(weights, qvec)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2 * step
         call get_charges(model, mol, error, qvec)
         if (allocated(error)) return
         ql = dot_product(weights, qvec)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat) = 0.5_wp * (qr - ql) / step
      end do
   end do

   xyz = mol%xyz
   eps(:, :) = unity
   do ic = 1, 3
      do jc = 1, 3
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         call get_charges(model, mol, error, qvec)
         if (allocated(error)) return
         qr = dot_product(weights, qvec)

         eps(jc, ic) = eps(jc, ic) - 2 * step
         mol%xyz(:, :) = matmul(eps, xyz)
         call get_charges(model, mol, error, qvec)
         if (allocated(error)) return
         ql = dot_product(weights, qvec)

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         numsigma(jc, ic) = 0.5_wp * (qr - ql) / step
      end do
   end do

   call get_charges(model, mol, error, qvec, cache=cache)
   if (allocated(error)) return
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call add_charge_gradient(model, mol, error, weights, gradient, sigma, &
      & cache=cache)
   if (allocated(error)) return

   if (any(abs(gradient - numgrad) > thr_) .or. any(abs(sigma - numsigma) > thr_)) then
      call test_failed(error, "Weighted charge gradient differs from finite differences")
      print "(a)", "Gradient difference:"
      print "(3es21.12)", gradient - numgrad
      print "(a)", "Sigma difference:"
      print "(3es21.12)", sigma - numsigma
   end if

end subroutine check_charge_numgrad


subroutine test_eeq_charge_numgrad_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model, thr_in=thr1*100)

end subroutine test_eeq_charge_numgrad_mb01


subroutine test_eeqbc_charge_numgrad_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model, thr_in=thr1*100)

end subroutine test_eeqbc_charge_numgrad_mb01


!> Test error call for charge derivatives from a cache updated without qcp
subroutine test_charge_derivs_qcp_error(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(direct_input) :: solver_input
   type(direct_solver) :: solver
   real(wp), allocatable :: qvec(:), trans(:, :), dqdr(:, :, :), dqdL(:, :, :)

   call new(mol, [30, 8, 1], znoh_xyz, charge=1.0_wp)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call new_direct_solver(solver, solver_input)

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, solver, cache, error, dqdr, dqdL)

end subroutine test_charge_derivs_qcp_error


!> Check the semi-numerical Hessian in both storage layouts
subroutine test_numhess(error, mol, model)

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

   integer :: i, j, ij, jat, jc, ndim
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :), qvec(:)
   real(wp), allocatable :: gr(:, :), gl(:, :), sr(:, :), sl(:, :)
   real(wp), allocatable :: numhess(:, :), hess_packed(:), hess_dense(:, :)
   real(wp), allocatable :: press(:, :, :, :)

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(energy(mol%nat), gradient(3, mol%nat), sigma(3, 3), qvec(mol%nat))
   allocate(gr(3, mol%nat), gl(3, mol%nat), sr(3, 3), sl(3, 3))
   allocate(numhess(ndim, ndim), hess_packed(ndim*(ndim + 1)/2), hess_dense(ndim, ndim))
   allocate(press(3, 3, 3, mol%nat))

   ! Reference Hessian from central differences of the analytical gradient
   lp: do jat = 1, mol%nat
      do jc = 1, 3
         mol%xyz(jc, jat) = mol%xyz(jc, jat) + step
         call displaced_gradient(mol, model, solver, error, gr, sr)
         if (allocated(error)) exit lp

         mol%xyz(jc, jat) = mol%xyz(jc, jat) - 2*step
         call displaced_gradient(mol, model, solver, error, gl, sl)
         if (allocated(error)) exit lp

         mol%xyz(jc, jat) = mol%xyz(jc, jat) + step
         numhess(:, 3*(jat - 1) + jc) = reshape(0.5_wp*(gr - gl)/step, [ndim])
      end do
   end do lp
   if (allocated(error)) return

   ! The packed layout can only hold the symmetric part
   numhess(:, :) = 0.5_wp*(numhess + transpose(numhess))

   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   allocate(cache)
   call model%get_numhess(mol, solver, cache, error, qvec, energy, gradient, sigma, &
   & hess_packed, press, unit=output_unit, verbosity=verbosity)
   if (allocated(error)) return

   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   deallocate(cache)
   allocate(cache)
   call model%get_numhess(mol, solver, cache, error, qvec, energy, gradient, sigma, &
   & hess_dense, press, unit=output_unit, verbosity=verbosity)
   if (allocated(error)) return

   ij = 0
   do i = 1, ndim
      do j = 1, i
         ij = ij + 1
         call check(error, hess_dense(j, i), hess_packed(ij), thr=thr1)
         if (allocated(error)) return
         call check(error, hess_dense(i, j), hess_packed(ij), thr=thr1)
         if (allocated(error)) return
      end do
   end do

   if (any(abs(hess_dense - numhess) > thr2)) then
      call test_failed(error, "Second derivative of energy does not match")
      print "(a)", "Hessian:"
      print "(3es21.14)", hess_dense
      print "(a)", "numhess:"
      print "(3es21.14)", numhess
      print "(a)", "diff:"
      print "(3es21.14)", hess_dense - numhess
   end if

end subroutine test_numhess


!> Analytical gradient and virial of a displaced structure using a fresh cache
subroutine displaced_gradient(mol, model, solver, error, gradient, sigma)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> The solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Energy gradient
   real(wp), intent(out), contiguous :: gradient(:, :)

   !> Virial
   real(wp), intent(out), contiguous :: sigma(:, :)

   type(mchrg_cache), allocatable :: cache
   real(wp), parameter :: trans(3, 1) = 0.0_wp

   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_electrostatic_gradient(mol, cache, &
      & error, gradient, sigma, unit=output_unit)

end subroutine displaced_gradient


!> Check the explicit Hessian against finite differences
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

   !> Contraction vector, the charges are used if absent
   real(wp), intent(in), optional :: pvec(:)

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   real(wp) :: tol = 1.0e-15_wp
   integer :: maxiter = 1000
   integer :: verbosity = 0

   integer :: iat, ic, id, is, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 1.0e-4_wp
   real(wp) :: xorig, strain(3, 3), vir(3, 3, 4), elst(3, 3, 3, 3), numelst(3, 3, 3, 3)
   real(wp), parameter :: offset(4) = [1.0_wp, 2.0_wp, -1.0_wp, -2.0_wp]
   real(wp), allocatable :: xyz(:, :), lat(:, :), strans(:, :)
   type(structure_type) :: strained
   real(wp), allocatable :: qvec(:), p(:), hessian(:, :), numhess(:, :)
   real(wp), allocatable :: gr1(:, :), gr2(:, :), gl1(:, :), gl2(:, :)
   type(mchrg_cache), allocatable :: cache

   allocate(cg_input :: solver_input)
   select type (solver_input)
    type is (cg_input)
      solver_input%cgtol = tol
      solver_input%cgmiter = maxiter
      solver_input%verbosity = verbosity
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(qvec(mol%nat), hessian(ndim, ndim), numhess(ndim, ndim))
   allocate(gr1(3, mol%nat), gr2(3, mol%nat), gl1(3, mol%nat), gl2(3, mol%nat))

   ! Charges and cache of the reference structure
   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return
   if (present(pvec)) then
      p = pvec
   else
      p = qvec
   end if

   hessian(:, :) = 0.0_wp
   elst(:, :, :, :) = 0.0_wp
   call model%get_explicit_hessian(mol, cache, p, hessian, error, elst=elst, &
      & alpha=alpha, beta=beta)
   if (allocated(error)) return

   ! Central differences of the analytical gradient at fixed charges
   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call fixed_charge_gradient(error, mol, model, qvec, p, alpha, beta, gr1)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig + 2*step
         call fixed_charge_gradient(error, mol, model, qvec, p, alpha, beta, gr2)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - step
         call fixed_charge_gradient(error, mol, model, qvec, p, alpha, beta, gl1)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - 2*step
         call fixed_charge_gradient(error, mol, model, qvec, p, alpha, beta, gl2)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig

         ! f'(x) ≈ [f(x-2h) - 8f(x-h) + 8f(x+h) - f(x+2h)]/(12h)
         numhess(:, 3*(iat - 1) + ic) = reshape((gl2 - 8.0_wp*gl1 + 8.0_wp*gr1 &
            & - gr2)/(12.0_wp*step), [ndim])
      end do
   end do

   ! Strain Hessian from central differences of the virial at fixed charges
   xyz = mol%xyz
   do id = 1, 3
      do ic = 1, 3
         do is = 1, 4
            strain(:, :) = 0.0_wp
            do iat = 1, 3
               strain(iat, iat) = 1.0_wp
            end do
            strain(ic, id) = strain(ic, id) + offset(is) * step
            mol%xyz(:, :) = matmul(strain, xyz)
            call fixed_charge_gradient(error, mol, model, qvec, p, alpha, beta, gr1, &
               & vir(:, :, is))
            if (allocated(error)) return
         end do
         numelst(:, :, ic, id) = (vir(:, :, 4) - 8.0_wp*vir(:, :, 3) &
            & + 8.0_wp*vir(:, :, 1) - vir(:, :, 2))/(12.0_wp*step)
      end do
   end do
   mol%xyz(:, :) = xyz
   if (any(abs(elst - numelst) > thr2)) then
      call test_failed(error, "Explicit strain Hessian does not match")
      print "(3es21.12)", elst - numelst
      return
   end if

   if (any(abs(hessian - numhess) > thr2)) then
      call test_failed(error, "Explicit Hessian does not match")
      print "(a)", "hessian:"
      print "(3es21.12)", hessian
      print "(a)", "numhess:"
      print "(3es21.12)", numhess
      print "(a)", "diff:"
      print "(3es21.12)", hessian - numhess
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr1)) then
      call test_failed(error, "Explicit Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

   ! A rigid translation of all atoms leaves the expression unchanged
   do ic = 1, 3
      if (any(abs(sum(hessian(ic::3, :), dim=1)) > thr1)) then
         call test_failed(error, "Explicit Hessian is not translationally invariant")
         print "(a)", "sum over atoms:"
         print "(3es21.12)", sum(hessian(ic::3, :), dim=1)
         return
      end if
   end do

end subroutine test_explicit_hessian


!> Gradient at fixed p and charges for a displaced structure
subroutine fixed_charge_gradient(error, mol, model, qvec, p, alpha, beta, gradient, &
   & virial)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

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
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp) :: sigma(3, 3)
   real(wp), allocatable :: xvec(:)

   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   allocate(xvec(mol%nat + 1))
   call model%get_xvec(mol, cache, xvec)
   cache%vrhs = qvec

   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%get_grad(mol, cache, p, gradient, sigma, error, alpha=alpha, beta=beta)
   if (present(virial)) virial(:, :) = sigma

end subroutine fixed_charge_gradient


!> Check the implicit Hessian against finite differences
subroutine test_implicit_hessian(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   integer :: iat, ic, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp) :: xorig, elst(3, 3, 3, 3), refelst(3, 3, 3, 3)
   real(wp), allocatable :: rc(:, :)
   integer :: jat, ib, id
   real(wp), allocatable :: qr(:), ql(:), gr(:, :), gl(:, :)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :), hessian(:, :), numhess(:, :)

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(qr(mol%nat), ql(mol%nat), gr(3, mol%nat), gl(3, mol%nat))
   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), hessian(ndim, ndim), &
      & numhess(ndim, ndim))

   allocate(cache)
   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig

         call fixed_charge_gradient(error, mol, model, qr, qr, 0.5_wp, -1.0_wp, gr)
         if (allocated(error)) return
         call fixed_charge_gradient(error, mol, model, ql, ql, 0.5_wp, -1.0_wp, gl)
         if (allocated(error)) return
         numhess(:, 3*(iat - 1) + ic) = reshape(0.5_wp*(gr - gl)/step, [ndim])
      end do
   end do

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (allocated(error)) return

   hessian(:, :) = 0.0_wp
   select type (model)
    type is (eeqbc_model)
      elst(:, :, :, :) = 0.0_wp
      call model%get_implicit_hessian(mol, cache, hessian, dqdr, elst=elst, &
         & dqdL=dqdL)
    class default
      call test_failed(error, "Implicit Hessian requires the EEQBC model")
      return
   end select

   ! For a molecule the strain Hessian contracts the Hessian with the positions
   rc = mol%xyz - spread(sum(mol%xyz, dim=2) / mol%nat, 2, mol%nat)
   refelst(:, :, :, :) = 0.0_wp
   do iat = 1, mol%nat
      do jat = 1, mol%nat
         do id = 1, 3
            do ib = 1, 3
               refelst(:, ib, :, id) = refelst(:, ib, :, id) + rc(ib, iat) &
                  & * rc(id, jat) * hessian(3*iat-2:3*iat, 3*jat-2:3*jat)
            end do
         end do
      end do
   end do
   if (any(abs(elst - refelst) > thr1)) then
      call test_failed(error, "Implicit strain Hessian does not match")
      print "(3es21.12)", elst - refelst
      return
   end if

   if (any(abs(hessian - numhess) > thr2)) then
      call test_failed(error, "Implicit Hessian does not match")
      print "(a)", "hessian:"
      print "(3es21.12)", hessian
      print "(a)", "numhess:"
      print "(3es21.12)", numhess
      print "(a)", "diff:"
      print "(3es21.12)", hessian - numhess
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr1)) then
      call test_failed(error, "Implicit Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

   ! A rigid translation of all atoms leaves the charges unchanged
   do ic = 1, 3
      if (any(abs(sum(hessian(ic::3, :), dim=1)) > thr1)) then
         call test_failed(error, "Implicit Hessian is not translationally invariant")
         print "(a)", "sum over atoms:"
         print "(3es21.12)", sum(hessian(ic::3, :), dim=1)
         return
      end if
   end do

end subroutine test_implicit_hessian


!> Check the electrostatic Hessian against finite differences
subroutine test_hessian(error, mol, model, cg, plain_solve)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Use the conjugate-gradient solver instead of the direct solver
   logical, intent(in), optional :: cg

   !> Solve only for the charges before the Hessian, as the application does
   logical, intent(in), optional :: plain_solve

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   integer :: iat, ic, id, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp) :: xorig, sr(3, 3), sl(3, 3), shess(3, 3), strain(3, 3)
   real(wp), allocatable :: gr(:, :), gl(:, :), hessian(:, :), numhess(:, :)
   real(wp), allocatable :: ghess(:, :), xyz(:, :), elst(:, :, :, :), numelst(:, :, :, :)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   logical :: use_cg

   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(gr(3, mol%nat), gl(3, mol%nat), hessian(ndim, ndim), numhess(ndim, ndim))

   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call displaced_gradient(mol, model, solver, error, gr, sr)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - step
         call displaced_gradient(mol, model, solver, error, gl, sl)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig
         numhess(:, 3*(iat - 1) + ic) = reshape(0.5_wp*(gr - gl)/step, [ndim])
      end do
   end do

   use_cg = .false.
   if (present(cg)) use_cg = cg
   if (use_cg) then
      deallocate(solver, solver_input)
      allocate(cg_input :: solver_input)
      select type (solver_input)
       type is (cg_input)
         solver_input%cgtol = 1.0e-15_wp
         solver_input%cgmiter = 1000
         solver_input%verbosity = 0
      end select
      call new_mchrg_solver(solver, solver_input, error)
      if (allocated(error)) return
   end if

   allocate(cache)
   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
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

   ! Gradient returned with the Hessian
   call displaced_gradient(mol, model, solver, error, gr, sr)
   if (allocated(error)) return
   if (any(abs(ghess - gr) > thr1) .or. any(abs(shess - sr) > thr1)) then
      call test_failed(error, "Gradient of the Hessian call does not match")
      print "(2es21.12)", maxval(abs(ghess - gr)), maxval(abs(shess - sr))
      return
   end if

   ! Strain Hessian from central differences of the virial
   xyz = mol%xyz
   do id = 1, 3
      do ic = 1, 3
         strain(:, :) = 0.0_wp
         do iat = 1, 3
            strain(iat, iat) = 1.0_wp
         end do
         strain(ic, id) = strain(ic, id) + step
         mol%xyz(:, :) = matmul(strain, xyz)
         call displaced_gradient(mol, model, solver, error, gr, sr)
         if (allocated(error)) return
         strain(ic, id) = strain(ic, id) - 2*step
         mol%xyz(:, :) = matmul(strain, xyz)
         call displaced_gradient(mol, model, solver, error, gl, sl)
         if (allocated(error)) return
         numelst(:, :, ic, id) = 0.5_wp*(sr - sl)/step
      end do
   end do
   mol%xyz(:, :) = xyz
   if (any(abs(elst - numelst) > thr2)) then
      call test_failed(error, "Strain Hessian does not match")
      print "(3es21.12)", elst - numelst
      return
   end if

   if (any(abs(hessian - numhess) > thr2)) then
      call test_failed(error, "Hessian does not match")
      print "(a)", "hessian:"
      print "(3es21.12)", hessian
      print "(a)", "numhess:"
      print "(3es21.12)", numhess
      print "(a)", "diff:"
      print "(3es21.12)", hessian - numhess
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr1)) then
      call test_failed(error, "Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

   ! A rigid translation of all atoms leaves the energy unchanged
   do ic = 1, 3
      if (any(abs(sum(hessian(ic::3, :), dim=1)) > thr1)) then
         call test_failed(error, "Hessian is not translationally invariant")
         print "(a)", "sum over atoms:"
         print "(3es21.12)", sum(hessian(ic::3, :), dim=1)
         return
      end if
   end do

end subroutine test_hessian


!> Partial derivatives of the external test function
subroutine external_function_derivs(mol, qvec, dfdq, d2fdq2, dfdrdq, dfdr, d2fdr2)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Atomic partial charges
   real(wp), intent(in) :: qvec(:)

   !> Derivative w.r.t. the charges
   real(wp), intent(out) :: dfdq(:)

   !> Second derivative w.r.t. the charges
   real(wp), intent(out) :: d2fdq2(:, :)

   !> Mixed derivative, dfdrdq(:, x, b) = d2f/dR_x dq_b
   real(wp), intent(out) :: dfdrdq(:, :, :)

   !> Derivative w.r.t. positions at fixed charges
   real(wp), intent(out) :: dfdr(:, :)

   !> Second derivative w.r.t. positions at fixed charges
   real(wp), intent(out) :: d2fdr2(:, :)

   real(wp), parameter :: efield(3) = [0.1_wp, -0.2_wp, 0.3_wp]
   real(wp), parameter :: kpot = 0.05_wp
   integer :: iat, jat, ic

   do iat = 1, mol%nat
      do jat = 1, mol%nat
         d2fdq2(jat, iat) = 0.1_wp / (1.0_wp + real(abs(iat - jat), wp))
      end do
   end do

   dfdrdq(:, :, :) = 0.0_wp
   d2fdr2(:, :) = 0.0_wp
   do iat = 1, mol%nat
      dfdq(iat) = dot_product(efield, mol%xyz(:, iat)) &
         & + 0.5_wp * kpot * sum(mol%xyz(:, iat)**2)
      dfdrdq(:, iat, iat) = efield + kpot * mol%xyz(:, iat)
      dfdr(:, iat) = qvec(iat) * dfdrdq(:, iat, iat)
      do ic = 1, 3
         d2fdr2(3*(iat - 1) + ic, 3*(iat - 1) + ic) = kpot * qvec(iat)
      end do
   end do
   dfdq(:) = dfdq + matmul(d2fdq2, qvec)

end subroutine external_function_derivs


!> Gradient of the external test function for a displaced structure
subroutine displaced_external_gradient(mol, model, solver, error, gradient)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> The solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Total gradient of the external function
   real(wp), intent(out) :: gradient(:, :)

   type(mchrg_cache), allocatable :: cache
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp) :: sigma(3, 3)
   real(wp), allocatable :: qvec(:), dfdq(:), d2fdq2(:, :), dfdrdq(:, :, :)
   real(wp), allocatable :: d2fdr2(:, :)

   allocate(qvec(mol%nat), dfdq(mol%nat), d2fdq2(mol%nat, mol%nat), &
      & dfdrdq(3, mol%nat, mol%nat), d2fdr2(3*mol%nat, 3*mol%nat))

   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   ! Partial derivative at fixed charges and the response p^T dB/dR
   call external_function_derivs(mol, qvec, dfdq, d2fdq2, dfdrdq, gradient, &
      & d2fdr2)
   sigma(:, :) = 0.0_wp
   call model%get_external_gradient(mol, solver, cache, error, dfdq, gradient, &
      & sigma)

end subroutine displaced_external_gradient


!> Check the external Hessian against finite differences
subroutine test_external_hessian(error, mol, model, cg)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Use the conjugate-gradient solver instead of the direct solver
   logical, intent(in), optional :: cg

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   integer :: iat, ic, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp) :: xorig
   real(wp), allocatable :: gr(:, :), gl(:, :), hessian(:, :), numhess(:, :)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: qvec(:), dfdq(:), d2fdq2(:, :), dfdrdq(:, :, :)
   real(wp), allocatable :: dfdr(:, :), d2fdr2(:, :), gext(:, :), gref(:, :)
   real(wp) :: sext(3, 3), sref(3, 3)
   logical :: use_cg

   real(wp) :: elst(3, 3, 3, 3)

   elst(:, :, :, :) = 0.0_wp
   allocate(direct_input :: solver_input)
   select type (solver_input)
    type is (direct_input)
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(gr(3, mol%nat), gl(3, mol%nat), hessian(ndim, ndim), numhess(ndim, ndim))
   allocate(qvec(mol%nat), dfdq(mol%nat), d2fdq2(mol%nat, mol%nat), &
      & dfdrdq(3, mol%nat, mol%nat), dfdr(3, mol%nat), d2fdr2(ndim, ndim))

   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call displaced_external_gradient(mol, model, solver, error, gr)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - step
         call displaced_external_gradient(mol, model, solver, error, gl)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig
         numhess(:, 3*(iat - 1) + ic) = reshape(0.5_wp*(gr - gl)/step, [ndim])
      end do
   end do

   ! Derivatives of the external function at the charges of the structure
   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return
   call external_function_derivs(mol, qvec, dfdq, d2fdq2, dfdrdq, dfdr, d2fdr2)
   deallocate(cache)

   use_cg = .false.
   if (present(cg)) use_cg = cg
   if (use_cg) then
      deallocate(solver, solver_input)
      allocate(cg_input :: solver_input)
      select type (solver_input)
       type is (cg_input)
         solver_input%cgtol = 1.0e-15_wp
         solver_input%cgmiter = 1000
         solver_input%verbosity = 0
      end select
      call new_mchrg_solver(solver, solver_input, error)
      if (allocated(error)) return
   end if

   allocate(cache)
   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return
   allocate(gext(3, mol%nat), gref(3, mol%nat), source=0.0_wp)
   sext(:, :) = 0.0_wp
   sref(:, :) = 0.0_wp
   call model%get_external_hessian(mol, solver, cache, error, dfdq, hessian, &
      & d2fdq2=d2fdq2, dfdrdq=dfdrdq, elst=elst, gradient=gext, sigma=sext)
   if (allocated(error)) return

   ! Gradient returned with the Hessian
   deallocate(cache)
   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error)
   if (.not. allocated(error)) call model%get_external_gradient(mol, solver, cache, &
      & error, dfdq, gref, sref)
   if (allocated(error)) return
   if (any(abs(gext - gref) > thr1) .or. any(abs(sext - sref) > thr1)) then
      call test_failed(error, "Gradient of the external Hessian call does not match")
      print "(2es21.12)", maxval(abs(gext - gref)), maxval(abs(sext - sref))
      return
   end if
   hessian(:, :) = hessian + d2fdr2

   if (any(abs(hessian - numhess) > thr2)) then
      call test_failed(error, "External Hessian does not match")
      print "(a)", "hessian:"
      print "(3es21.12)", hessian
      print "(a)", "numhess:"
      print "(3es21.12)", numhess
      print "(a)", "diff:"
      print "(3es21.12)", hessian - numhess
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr1)) then
      call test_failed(error, "External Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

end subroutine test_external_hessian


!> Check add_charge_hessian against finite differences
subroutine test_charge_hessian(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache
   integer :: iat, ic, ndim
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp) :: xorig
   real(wp), allocatable :: qvec(:), weights(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: gr(:, :), gl(:, :), hessian(:, :), numhess(:, :)
   real(wp), allocatable :: d2fdq2(:, :), dfdrdq(:, :, :)

   real(wp) :: elst(3, 3, 3, 3)

   elst(:, :, :, :) = 0.0_wp
   ndim = 3*mol%nat
   allocate(d2fdq2(mol%nat, mol%nat), dfdrdq(3, mol%nat, mol%nat), source=0.0_wp)
   allocate(qvec(mol%nat), weights(mol%nat), dqdr(3, mol%nat, mol%nat), &
      & dqdL(3, 3, mol%nat), gr(3, mol%nat), gl(3, mol%nat), &
      & hessian(ndim, ndim), numhess(ndim, ndim))
   do iat = 1, mol%nat
      weights(iat) = 0.7_wp - 0.3_wp * real(mod(3*iat, 5), wp) / 4.0_wp
   end do

   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call weighted_charge_derivs(mol, model, weights, error, gr)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - step
         call weighted_charge_derivs(mol, model, weights, error, gl)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig
         numhess(:, 3*(iat - 1) + ic) = reshape(0.5_wp*(gr - gl)/step, [ndim])
      end do
   end do

   ! The contraction is added to the Hessian
   hessian(:, :) = 1.0_wp
   allocate(cache)
   call get_charges(model, mol, error, qvec, cache=cache)
   if (allocated(error)) return
   ! f = weights^T q without second and mixed derivatives
   call add_charge_hessian(model, mol, error, weights, hessian, cache, elst=elst)
   if (allocated(error)) return
   hessian(:, :) = hessian - 1.0_wp

   if (any(abs(hessian - numhess) > thr2)) then
      call test_failed(error, "Charge Hessian does not match")
      print "(a)", "hessian:"
      print "(3es21.12)", hessian
      print "(a)", "numhess:"
      print "(3es21.12)", numhess
      print "(a)", "diff:"
      print "(3es21.12)", hessian - numhess
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr1)) then
      call test_failed(error, "Charge Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

end subroutine test_charge_hessian


!> Weighted charge derivatives for a displaced structure
subroutine weighted_charge_derivs(mol, model, weights, error, gradient)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Weights of the atomic partial charges
   real(wp), intent(in) :: weights(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Weighted charge derivatives
   real(wp), intent(out) :: gradient(:, :)

   integer :: iat
   real(wp), allocatable :: qvec(:), dqdr(:, :, :), dqdL(:, :, :)

   allocate(qvec(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call get_charges(model, mol, error, qvec, dqdr, dqdL)
   if (allocated(error)) return

   gradient(:, :) = 0.0_wp
   do iat = 1, mol%nat
      gradient(:, :) = gradient + weights(iat) * dqdr(:, :, iat)
   end do

end subroutine weighted_charge_derivs


subroutine test_eeq_q_efield_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
   &-4.64683071797936E-2_wp, -5.88362906740707E-1_wp, -2.43193732528000E-1_wp, &
   & 3.51507795107742E-1_wp,  1.07024670739935E+0_wp, -1.33168464005268E+0_wp, &
   &-3.16175726821207E-1_wp,  1.00361461209188E-1_wp, -4.01096542813355E-1_wp, &
   & 1.92924990021589E-1_wp,  5.17680704422172E-1_wp, -7.08449332513941E-1_wp, &
   &-6.26659781146154E-1_wp,  2.23247991084403E-1_wp,  1.68482074733023E+0_wp, &
   & 1.21300573221157E-1_wp]

   !> External electric field
   real(wp), parameter :: efield(3) = [0.2_wp, 0.0_wp, 0.0_wp]

   call get_structure(mol, "MB16-43", "03")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref, efield=efield)

end subroutine test_eeq_q_efield_mb03


subroutine test_hess_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
   & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
   & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
   & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
   & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
   & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numhess(error, mol, model)

end subroutine test_hess_znooh


subroutine test_eeq_dfdr_mb10(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)

   integer :: iat

   call get_structure(mol, "MB16-43", "10")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeq_dfdr_mb10


subroutine test_eeqbc_d2adr2_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_explicit_hessian(error, mol, model, alpha=1.0_wp, beta=0.0_wp)

end subroutine test_eeqbc_d2adr2_mb01


subroutine test_eeqbc_d2bdr2_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_explicit_hessian(error, mol, model, alpha=0.0_wp, beta=1.0_wp)

end subroutine test_eeqbc_d2bdr2_mb01


subroutine test_eeqbc_hexpl_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   ! Prefactors of the electrostatic energy
   call test_explicit_hessian(error, mol, model, alpha=0.5_wp, beta=-1.0_wp)

end subroutine test_eeqbc_hexpl_mb05


subroutine test_eeqbc_hexpl_dfdq_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: pvec(:)

   integer :: iat

   call get_structure(mol, "MB16-43", "06")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(pvec(mol%nat))
   do iat = 1, mol%nat
      pvec(iat) = 0.1_wp * sum(mol%xyz(:, iat))
   end do
   ! Prefactors of an external function with the adjoint vector pvec
   call test_explicit_hessian(error, mol, model, alpha=-1.0_wp, beta=1.0_wp, &
      & pvec=pvec)

end subroutine test_eeqbc_hexpl_dfdq_mb06


subroutine test_eeqbc_hexpl_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
   & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
   & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
   & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
   & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
   & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_explicit_hessian(error, mol, model, alpha=0.5_wp, beta=-1.0_wp)

end subroutine test_eeqbc_hexpl_znooh


subroutine test_eeqbc_himpl_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_implicit_hessian(error, mol, model)

end subroutine test_eeqbc_himpl_mb05


subroutine test_eeqbc_himpl_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
   & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
   & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
   & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
   & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
   & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_implicit_hessian(error, mol, model)

end subroutine test_eeqbc_himpl_znooh


subroutine test_eeqbc_hess_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_eeqbc_hess_mb05


subroutine test_eeqbc_hess_plain_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model, plain_solve=.true.)

end subroutine test_eeqbc_hess_plain_mb05


subroutine test_eeqbc_hess_cg_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
   & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
   & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
   & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
   & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
   & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model, cg=.true.)

end subroutine test_eeqbc_hess_cg_znooh


subroutine test_eeq_hexpl_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: pvec(:)

   integer :: iat

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   ! Contraction vector different from the charges
   allocate(pvec(mol%nat))
   do iat = 1, mol%nat
      pvec(iat) = 0.2_wp - 0.05_wp * real(mod(iat, 7), wp)
   end do
   call test_explicit_hessian(error, mol, model, alpha=0.5_wp, beta=-1.0_wp, &
      & pvec=pvec)

end subroutine test_eeq_hexpl_mb05


subroutine test_eeq_hess_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_eeq_hess_mb05


subroutine test_eeq_hext_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_external_hessian(error, mol, model)

end subroutine test_eeq_hext_mb05


subroutine test_eeq_qhess_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_charge_hessian(error, mol, model)

end subroutine test_eeq_qhess_mb05


subroutine test_eeq_qhess_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer :: iat

   ! 3D periodic, displaced from the symmetric positions
   call get_structure(mol, "X23", "CO2")
   do iat = 1, mol%nat
      mol%xyz(:, iat) = mol%xyz(:, iat) &
         & + 0.1_wp * [sin(real(iat, wp)), cos(real(2*iat, wp)), sin(real(3*iat, wp))]
   end do
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_charge_hessian(error, mol, model)

end subroutine test_eeq_qhess_co2


subroutine test_eeqbc_qhess_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_charge_hessian(error, mol, model)

end subroutine test_eeqbc_qhess_mb05


subroutine test_eeqbc_qhess_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer :: iat

   ! 3D periodic, displaced from the symmetric positions
   call get_structure(mol, "X23", "CO2")
   do iat = 1, mol%nat
      mol%xyz(:, iat) = mol%xyz(:, iat) &
         & + 0.1_wp * [sin(real(iat, wp)), cos(real(2*iat, wp)), sin(real(3*iat, wp))]
   end do
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_charge_hessian(error, mol, model)

end subroutine test_eeqbc_qhess_co2


subroutine test_eeqbc_hext_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_external_hessian(error, mol, model)

end subroutine test_eeqbc_hext_mb05


subroutine test_eeqbc_hext_cg_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   integer, parameter :: nat = 4
   real(wp), parameter :: charge = -1.0_wp
   integer, parameter :: num(nat) = [30, 8, 8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([ &
   & -0.30631629283878_wp, -1.11507514203552_wp, +0.00000000000000_wp, &
   & -0.06543072660074_wp, -4.32862093666082_wp, +0.00000000000000_wp, &
   & -0.64012239724097_wp, +2.34966763895920_wp, +0.00000000000000_wp, &
   & +1.01186941668051_wp, +3.09402843973713_wp, +0.00000000000000_wp],&
   & [3, nat])

   call new(mol, num, xyz, charge)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_external_hessian(error, mol, model, cg=.true.)

end subroutine test_eeqbc_hext_cg_znooh


subroutine test_eeqbc_q_efield_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(16) = [&
   &-9.77656344417366E-2_wp, -7.23208027030783E-1_wp, -2.16042671980982E-1_wp, &
   & 2.15695910621611E-1_wp,  1.33432687215416E+0_wp, -7.54000025942417E-1_wp, &
   &-4.31828632235353E-1_wp,  1.06805985793153E-1_wp, -3.31034861875571E-1_wp, &
   & 2.11773287076685E-1_wp,  4.58249586177574E-1_wp, -7.03325216892509E-1_wp, &
   &-1.02212584040853E+0_wp,  2.67199973674787E-1_wp,  1.57262943024298E+0_wp, &
   & 1.12649865066930E-1_wp]

   !> External electric field
   real(wp), parameter :: efield(3) = [0.2_wp, 0.0_wp, 0.0_wp]

   call get_structure(mol, "MB16-43", "03")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref, efield=efield)

end subroutine test_eeqbc_q_efield_mb03


subroutine test_eeqbc_dfdr_mb10(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)

   integer :: iat

   call get_structure(mol, "MB16-43", "10")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeqbc_dfdr_mb10


subroutine test_eeq_dqdr_cg_mb09(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "09")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, cg=.true., thr_in=thr2)

end subroutine test_eeq_dqdr_cg_mb09


subroutine test_eeq_dqdr_cg_lys(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "Amino20x4", "LYS_xao")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, cg=.true., thr_in=thr2)

end subroutine test_eeq_dqdr_cg_lys


subroutine test_eeq_dqdL_cg_mb11(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "11")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, cg=.true., thr_in=thr2)

end subroutine test_eeq_dqdL_cg_mb11


subroutine test_eeqbc_dqdr_cg_mb09(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "09")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, cg=.true., thr_in=thr2)

end subroutine test_eeqbc_dqdr_cg_mb09


subroutine test_eeqbc_dqdr_cg_lys(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "Amino20x4", "LYS_xao")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model, cg=.true., thr_in=thr2)

end subroutine test_eeqbc_dqdr_cg_lys


subroutine test_eeqbc_dqdL_cg_mb11(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "11")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model, cg=.true., thr_in=thr2)

end subroutine test_eeqbc_dqdL_cg_mb11


!> The charge derivatives need the CN derivatives requested in the update
subroutine test_eeqbc_dqdr_no_update(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   type(error_type), allocatable :: solve_error
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   allocate(cg_input :: solver_input)
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   allocate(cache)
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, solve_error, unit=output_unit)
   if (.not. allocated(solve_error)) call model%get_charge_derivs(mol, solver, &
      & cache, solve_error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
   if (.not. allocated(solve_error)) then
      call test_failed(error, "Charge derivatives without CN derivatives did not fail")
   end if

end subroutine test_eeqbc_dqdr_no_update




end module test_model
