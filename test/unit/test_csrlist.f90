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

!> Unit tests for the CSR neighbour list representation of the charge models,
!> validated against the dense representation of the same model
module test_csrlist
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_csrlist, only : csr_list, distance_screening, new_csr_list, &
      & sort_neighborlist, spmm_csr, spsymv_csr
   use mctc_cutoff, only : get_lattice_points
   use mctc_env, only : wp, i8
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, test_failed
   use mctc_io_structure, only : structure_type, new
   use mctc_wignerseitz, only : wignerseitz_cell
   use mstore, only : get_structure
   use multicharge_blas, only : gemv
   use multicharge_charge, only : add_charge_hessian, get_charges, &
      & get_eeqbc_charges
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_eeqbc, only : eeqbc_model
   use multicharge_model_type, only : mchrg_hessian, mchrg_model_type, &
      & get_dqdr_row, new_hessian_blocks, new_partial_derivs, new_trialprod
   use multicharge_param, only : new_eeq2019_model, new_eeqbc2025_model
   use multicharge_solver, only : new_mchrg_solver, trialprod
   use multicharge_solver_cg, only : cg_solver, new_cg_solver, cg_input
   use multicharge_solver_direct, only : direct_solver, new_direct_solver, &
      & direct_input
   use multicharge_solver_type, only : mchrg_solver_type, mchrg_solver_input
   implicit none
   private

   public :: collect_csrlist

   !> Tight tolerance for direct numerical comparisons
   real(wp), parameter :: thr0 = 100*epsilon(1.0_wp)

   !> Tolerance for the matrices and vectors of the linear system
   real(wp), parameter :: thr = 1.0e5_wp*epsilon(1.0_wp)

   !> Tolerance for the solution and its derivatives
   real(wp), parameter :: thr1 = 1.0e-10_wp

   !> Tolerance for numerical derivatives
   real(wp), parameter :: thr2 = sqrt(epsilon(1.0_wp))

   !> Neighbour list cutoff
   real(wp), parameter :: cutoff = 29.0_wp

   !> Cutoff of the periodic lists that store their own images, the capacitances
   !> of all images beyond it are neglected
   real(wp), parameter :: cutoff_images = 45.0_wp

   !> Distance screening of the neighbour lists
   type(distance_screening) :: screen


contains


!> Collect all exported unit tests
subroutine collect_csrlist(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("eeqbc-components-mb01", test_eeqbc_components_mb01), &
      & new_unittest("eeqbc-components-co2", test_eeqbc_components_co2), &
      & new_unittest("eeqbc-energy-mb03", test_eeqbc_e_mb03), &
      & new_unittest("eeqbc-energy-mb04", test_eeqbc_e_mb04), &
      & new_unittest("eeqbc-energy-actinides", test_eeqbc_e_actinides), &
      & new_unittest("eeqbc-energy-co2", test_eeqbc_e_co2), &
      & new_unittest("eeqbc-energy-ice", test_eeqbc_e_ice), &
      & new_unittest("eeqbc-energy-ice-supercell", test_eeqbc_e_ice222), &
      & new_unittest("eeqbc-gradient-mb05", test_eeqbc_g_mb05), &
      & new_unittest("eeqbc-gradient-mb06", test_eeqbc_g_mb06), &
      & new_unittest("eeqbc-gradient-co2", test_eeqbc_g_co2), &
      & new_unittest("eeqbc-gradient-ice", test_eeqbc_g_ice), &
      & new_unittest("eeqbc-external-gradient-mb07", test_eeqbc_eg_mb07), &
      & new_unittest("eeqbc-external-gradient-co2", test_eeqbc_eg_co2), &
      & new_unittest("eeqbc-components-co2-wsc", test_eeqbc_components_co2_wsc), &
      & new_unittest("eeqbc-energy-ice-wsc", test_eeqbc_e_ice_wsc), &
      & new_unittest("eeqbc-gradient-co2-wsc", test_eeqbc_g_co2_wsc), &
      & new_unittest("eeqbc-gradient-ice-wsc", test_eeqbc_g_ice_wsc), &
      & new_unittest("eeqbc-external-gradient-co2-wsc", &
      & test_eeqbc_ext_co2_wsc), &
      & new_unittest("eeqbc-components-single-atom", test_eeqbc_components_atom), &
      & new_unittest("eeqbc-components-single-atom-wsc", &
      & test_eeqbc_components_atom_wsc), &
      & new_unittest("eeqbc-gradient-single-atom-wsc", test_eeqbc_g_atom_wsc), &
      & new_unittest("eeqbc-api-mb01", test_eeqbc_api_mb01), &
      & new_unittest("eeqbc-api-actinides", test_eeqbc_api_actinides), &
      & new_unittest("eeqbc-api-co2", test_eeqbc_api_co2), &
      & new_unittest("eeqbc-cache-new-list", test_eeqbc_cache_new_list), &
      & new_unittest("eeq-list-unsupported", test_eeq_list_error, &
      & should_fail=.true.), &
      & new_unittest("direct-list-unsupported", test_direct_list_error, &
      & should_fail=.true.), &
      & new_unittest("complete-list-unsupported", test_complete_list_error, &
      & should_fail=.true.), &
      & new_unittest("periodic-list-without-wsc", test_periodic_wsc_error, &
      & should_fail=.true.), &
      & new_unittest("api-list-charge-derivatives", test_api_dqdr_error, &
      & should_fail=.true.), &
      & new_unittest("sorted-list-upu23", test_sorted_list_upu23), &
      & new_unittest("sorted-list-ice", test_sorted_list_ice), &
      & new_unittest("eeqbc-gradient-ice-supercell", test_eeqbc_g_ice222), &
      & new_unittest("eeqbc-gradient-mb05-complete", test_eeqbc_g_mb05_complete), &
      & new_unittest("eeqbc-gradient-co2-complete", test_eeqbc_g_co2_complete), &
      & new_unittest("eeqbc-gradient-co2-wsc-complete", &
      & test_eeqbc_g_co2_wsc_complete), &
      & new_unittest("eeqbc-external-gradient-co2-complete", &
      & test_eeqbc_eg_co2_complete), &
      & new_unittest("partial-derivs-co2-images", test_partial_derivs_co2_images), &
      & new_unittest("partial-derivs-half-list", &
      & test_partial_derivs_half_list, should_fail=.true.), &
      & new_unittest("partial-derivs-mb01", test_partial_derivs_mb01), &
      & new_unittest("partial-derivs-co2", test_partial_derivs_co2), &
      & new_unittest("partial-derivs-ice", test_partial_derivs_ice), &
      & new_unittest("explicit-hessian-coulomb-mb01", test_hexpl_coulomb_mb01), &
      & new_unittest("explicit-hessian-en-mb01", test_hexpl_en_mb01), &
      & new_unittest("explicit-hessian-mb05", test_hexpl_mb05), &
      & new_unittest("explicit-hessian-dfdq-mb06", test_hexpl_dfdq_mb06), &
      & new_unittest("explicit-hessian-znooh", test_hexpl_znooh), &
      & new_unittest("explicit-hessian-sparse-upu23", test_hexpl_sparse_upu23), &
      & new_unittest("explicit-hessian-sparse-dfdq-upu23", &
      & test_hexpl_sparse_dfdq_upu23), &
      & new_unittest("implicit-hessian-list-mb05", test_himpl_list_mb05), &
      & new_unittest("implicit-hessian-sparse-list-upu23", &
      & test_himpl_sparse_list_upu23), &
      & new_unittest("hessian-list-mb05", test_hess_list_mb05), &
      & new_unittest("hessian-list-znooh", test_hess_list_znooh), &
      & new_unittest("external-hessian-list-mb05", test_hext_list_mb05), &
      & new_unittest("external-hessian-list-znooh", test_hext_list_znooh), &
      & new_unittest("external-hessian-sparse-list-upu23", &
      & test_hext_sparse_list_upu23), &
      & new_unittest("charge-hessian-list-mb05", test_qhess_list_mb05) &
      & ]

end subroutine collect_csrlist


!> Replicate a structure along each lattice-vector direction
subroutine make_supercell(mol, rep)

   !> Structure to replicate
   type(structure_type), intent(inout) :: mol

   !> Replication factors along the three lattice vectors
   integer, intent(in) :: rep(3)

   real(wp), allocatable :: xyz(:, :), lattice(:, :)
   integer, allocatable :: num(:)
   integer :: i, j, k, c

   num = reshape(spread([mol%num(mol%id)], 2, product(rep)), [product(rep)*mol%nat])
   lattice = reshape(&
      & [rep(1)*mol%lattice(:, 1), rep(2)*mol%lattice(:, 2), rep(3)*mol%lattice(:, 3)], &
      & shape(mol%lattice))
   allocate(xyz(3, product(rep)*mol%nat))
   c = 0
   do i = 0, rep(1) - 1
      do j = 0, rep(2) - 1
         do k = 0, rep(3) - 1
            xyz(:, c+1:c+mol%nat) = mol%xyz &
               & + spread(matmul(mol%lattice, [real(wp) :: i, j, k]), 2, mol%nat)
            c = c + mol%nat
         end do
      end do
   end do

   call new(mol, num, xyz, lattice=lattice)

end subroutine make_supercell


!> Build the neighbour list with its own images or with a Wigner-Seitz cell
subroutine build_list(error, mol, cache, list, use_wsc, list_cutoff, complete)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache receiving the Wigner-Seitz cell of the neighbour list
   type(mchrg_cache), intent(inout) :: cache

   !> CSR neighbour list, upper triangular by default
   type(csr_list), intent(out) :: list

   !> Generate the neighbour list together with a Wigner-Seitz cell
   logical, intent(in), optional :: use_wsc

   !> Cutoff of the neighbour list
   real(wp), intent(in), optional :: list_cutoff

   !> Generate a sorted complete instead of an upper triangular neighbour list
   logical, intent(in), optional :: complete

   logical :: lwsc
   real(wp) :: rcut

   lwsc = .false.
   if (present(use_wsc)) lwsc = use_wsc
   rcut = cutoff
   if (any(mol%periodic) .and. .not. lwsc) rcut = cutoff_images
   if (present(list_cutoff)) rcut = list_cutoff

   if (lwsc) then
      call new_csr_list(list, screen, mol, error, cache%wsc, cutoff=rcut, &
         & complete=complete)
   else
      call new_csr_list(list, screen, mol, error, cutoff=rcut, complete=complete)
   end if
   if (allocated(error)) return

   if (.not. list%complete) return
   if (lwsc) then
      call sort_neighborlist(list, cache%wsc)
   else
      call sort_neighborlist(list)
   end if

end subroutine build_list


!> Update the cache and solve the model with the CG solver
subroutine solve_model(error, mol, model, cache, energy, qvec, gradient, sigma, list)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Charge model
   class(mchrg_model_type), intent(in) :: model

   !> Cache of the model
   type(mchrg_cache), intent(inout) :: cache

   !> Atom-resolved energy
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Atomic partial charges
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Energy gradient
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional CSR neighbour list
   type(csr_list), intent(in), optional :: list

   type(cg_input) :: input
   type(cg_solver) :: solver
   real(wp), allocatable :: trans(:, :)

   call new_cg_solver(solver, input, error)
   if (allocated(error)) return

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans, error)
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, list=list)
   if (allocated(error)) return

   call model%solve(mol, solver, cache, error, energy=energy, qvec=qvec, list=list)
   if (allocated(error)) return

   if (present(gradient) .and. present(sigma)) then
      call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma, list)
   end if

end subroutine solve_model


!> Compare two arrays and report the largest deviation
subroutine check_array(error, label, actual, expected, tol)

   !> Error handling
   type(error_type), allocatable, intent(inout) :: error

   !> Name of the compared quantity
   character(len=*), intent(in) :: label

   !> Neighbour list result
   real(wp), intent(in) :: actual(:)

   !> Dense reference result
   real(wp), intent(in) :: expected(:)

   !> Tolerance of the comparison
   real(wp), intent(in) :: tol

   if (allocated(error)) return
   if (any(abs(actual - expected) > tol)) then
      call test_failed(error, label//" does not match the dense representation")
      print "(a, es12.4)", "Largest deviation:", maxval(abs(actual - expected))
   end if

end subroutine check_array


!> Expand a matrix in the CSR list layout to its dense symmetric form
subroutine expand_list(nat, list, mlist, mat)

   !> Number of atoms
   integer, intent(in) :: nat

   !> CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Matrix in the CSR list layout
   real(wp), intent(in) :: mlist(:)

   !> Dense matrix
   real(wp), allocatable, intent(out) :: mat(:, :)

   integer :: iat, jat
   integer(i8) :: kat

   allocate(mat(nat, nat), source=0.0_wp)
   do iat = 1, nat
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         mat(jat, iat) = mlist(kat)
         mat(iat, jat) = mlist(kat)
      end do
   end do

end subroutine expand_list


!> Compare the capacitance matrix, Coulomb matrix and right-hand side
subroutine gen_test_components(error, mol, use_wsc, list_cutoff)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Generate the neighbour list together with a Wigner-Seitz cell
   logical, intent(in), optional :: use_wsc

   !> Cutoff of the neighbour list
   real(wp), intent(in), optional :: list_cutoff

   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: dense, sparse
   type(csr_list) :: list
   real(wp), allocatable :: cmat(:, :), amat(:, :), xdense(:), xsparse(:)

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call solve_model(error, mol, model, dense)
   if (allocated(error)) return

   call build_list(error, mol, sparse, list, use_wsc, list_cutoff)
   if (allocated(error)) return
   call solve_model(error, mol, model, sparse, list=list)
   if (allocated(error)) return

   call expand_list(mol%nat, list, sparse%clist, cmat)
   call expand_list(mol%nat, list, sparse%alist, amat)

   call check_array(error, "Capacitance matrix", reshape(cmat, [size(cmat)]), &
      & reshape(dense%cmat, [size(dense%cmat)]), thr)
   call check_array(error, "Coulomb matrix", reshape(amat, [size(amat)]), &
      & reshape(dense%amat(:mol%nat, :mol%nat), [size(amat)]), thr)
   ! The right-hand side is not cached, rebuild it from the cached CN and charges
   allocate(xdense(mol%nat + 1), xsparse(mol%nat + 1))
   call model%get_xvec(mol, dense, xdense)
   call model%get_xvec(mol, sparse, xsparse, list)
   call check_array(error, "Electronegativity vector", xsparse, xdense, thr)

end subroutine gen_test_components


!> Compare partial charges and energies
subroutine gen_test_energy(error, mol, use_wsc)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Generate the neighbour list together with a Wigner-Seitz cell
   logical, intent(in), optional :: use_wsc

   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: dense, sparse
   type(csr_list) :: list
   real(wp), allocatable :: eref(:), energy(:), qref(:), qvec(:)

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   allocate(eref(mol%nat), energy(mol%nat), source=0.0_wp)
   allocate(qref(mol%nat), qvec(mol%nat))

   call solve_model(error, mol, model, dense, energy=eref, qvec=qref)
   if (allocated(error)) return

   call build_list(error, mol, sparse, list, use_wsc)
   if (allocated(error)) return
   call solve_model(error, mol, model, sparse, energy=energy, qvec=qvec, list=list)
   if (allocated(error)) return

   call check_array(error, "Partial charges", qvec, qref, thr1)
   call check_array(error, "Energies", energy, eref, thr1)

end subroutine gen_test_energy


!> Compare the energy gradient and strain derivative
subroutine gen_test_gradient(error, mol, use_wsc, complete)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Generate the neighbour list together with a Wigner-Seitz cell
   logical, intent(in), optional :: use_wsc

   !> Generate a sorted complete instead of an upper triangular neighbour list
   logical, intent(in), optional :: complete

   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: dense, sparse
   type(csr_list) :: list
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: gref(:, :), sref(:, :)

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   allocate(energy(mol%nat), source=0.0_wp)
   allocate(gref(3, mol%nat), gradient(3, mol%nat), sref(3, 3), sigma(3, 3), &
      & source=0.0_wp)

   call solve_model(error, mol, model, dense, energy=energy, gradient=gref, sigma=sref)
   if (allocated(error)) return

   call build_list(error, mol, sparse, list, use_wsc, complete=complete)
   if (allocated(error)) return
   call solve_model(error, mol, model, sparse, energy=energy, gradient=gradient, &
      & sigma=sigma, list=list)
   if (allocated(error)) return

   call check_array(error, "Energy gradient", reshape(gradient, [size(gradient)]), &
      & reshape(gref, [size(gref)]), thr1)
   call check_array(error, "Strain derivative", reshape(sigma, [size(sigma)]), &
      & reshape(sref, [size(sref)]), thr1)

end subroutine gen_test_gradient


!> Compare the adjoint gradient of an external function of the charges
subroutine gen_test_external_gradient(error, mol, use_wsc, complete)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Generate the neighbour list together with a Wigner-Seitz cell
   logical, intent(in), optional :: use_wsc

   !> Generate a sorted complete instead of an upper triangular neighbour list
   logical, intent(in), optional :: complete

   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: dense, sparse
   type(csr_list) :: list
   type(cg_input) :: input
   type(cg_solver) :: solver
   integer :: iat
   real(wp), allocatable :: dfdq(:), qvec(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: gref(:, :), sref(:, :)

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call new_cg_solver(solver, input, error)
   if (allocated(error)) return

   allocate(qvec(mol%nat), dfdq(mol%nat))
   allocate(gref(3, mol%nat), gradient(3, mol%nat), sref(3, 3), sigma(3, 3), &
      & source=0.0_wp)
   dfdq(:) = [(0.1_wp * real(modulo(3 * iat, 7) - 3, wp), iat = 1, mol%nat)]

   call solve_model(error, mol, model, dense, qvec=qvec)
   if (allocated(error)) return

   call model%get_external_gradient(mol, solver, dense, error, dfdq, gref, sref)
   if (allocated(error)) return

   call build_list(error, mol, sparse, list, use_wsc, complete=complete)
   if (allocated(error)) return
   call solve_model(error, mol, model, sparse, qvec=qvec, list=list)
   if (allocated(error)) return

   call model%get_external_gradient(mol, solver, sparse, error, dfdq, gradient, &
      & sigma, list=list)
   if (allocated(error)) return

   call check_array(error, "External gradient", reshape(gradient, [size(gradient)]), &
      & reshape(gref, [size(gref)]), thr1)
   call check_array(error, "External strain derivative", reshape(sigma, [size(sigma)]), &
      & reshape(sref, [size(sref)]), thr1)

end subroutine gen_test_external_gradient


!> Compare the charges of the high-level interface
subroutine gen_test_api(error, mol)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   class(mchrg_model_type), allocatable :: model
   type(csr_list) :: list
   real(wp), allocatable :: qref(:), qvec(:)

   allocate(qref(mol%nat), qvec(mol%nat))
   call new_csr_list(list, screen, mol, error, &
      & cutoff=merge(cutoff_images, cutoff, any(mol%periodic)))
   if (allocated(error)) return

   call get_eeqbc_charges(mol, error, qref)
   if (allocated(error)) return

   call get_eeqbc_charges(mol, error, qvec, list=list)
   if (allocated(error)) return
   call check_array(error, "Partial charges", qvec, qref, thr1)
   if (allocated(error)) return

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   qvec(:) = 0.0_wp
   call get_charges(model, mol, error, qvec, list=list)
   if (allocated(error)) return
   call check_array(error, "Partial charges", qvec, qref, thr1)

end subroutine gen_test_api


subroutine test_eeqbc_components_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call gen_test_components(error, mol)

end subroutine test_eeqbc_components_mb01


subroutine test_eeqbc_components_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_components(error, mol)

end subroutine test_eeqbc_components_co2


subroutine test_eeqbc_e_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "03")
   call gen_test_energy(error, mol)

end subroutine test_eeqbc_e_mb03


subroutine test_eeqbc_e_mb04(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "04")
   call gen_test_energy(error, mol)

end subroutine test_eeqbc_e_mb04


subroutine test_eeqbc_e_actinides(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "f-block", "Fr_to_Lr")
   call gen_test_energy(error, mol)

end subroutine test_eeqbc_e_actinides


subroutine test_eeqbc_e_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_energy(error, mol)

end subroutine test_eeqbc_e_co2


subroutine test_eeqbc_e_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call gen_test_energy(error, mol)

end subroutine test_eeqbc_e_ice


subroutine test_eeqbc_e_ice222(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call make_supercell(mol, [2, 2, 2])
   call gen_test_energy(error, mol)

end subroutine test_eeqbc_e_ice222


subroutine test_eeqbc_g_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call gen_test_gradient(error, mol)

end subroutine test_eeqbc_g_mb05


subroutine test_eeqbc_g_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "06")
   call gen_test_gradient(error, mol)

end subroutine test_eeqbc_g_mb06


subroutine test_eeqbc_g_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_gradient(error, mol)

end subroutine test_eeqbc_g_co2


subroutine test_eeqbc_g_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call gen_test_gradient(error, mol)

end subroutine test_eeqbc_g_ice


subroutine test_eeqbc_eg_mb07(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "07")
   call gen_test_external_gradient(error, mol)

end subroutine test_eeqbc_eg_mb07


subroutine test_eeqbc_eg_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_external_gradient(error, mol)

end subroutine test_eeqbc_eg_co2


!> Skewed periodic cell with a single atom
subroutine get_single_atom_cell(mol)

   !> Molecular structure data
   type(structure_type), intent(out) :: mol

   real(wp), parameter :: lattice(3, 3) = reshape([&
      & 0.0_wp, 3.4_wp, 3.4_wp, 3.4_wp, 0.0_wp, 3.4_wp, 3.4_wp, 3.4_wp, 0.0_wp], &
      & [3, 3])

   call new(mol, [29], reshape([0.3_wp, 0.2_wp, 0.1_wp], [3, 1]), lattice=lattice)

end subroutine get_single_atom_cell


subroutine test_eeqbc_components_co2_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_components(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_components_co2_wsc


subroutine test_eeqbc_e_ice_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call gen_test_energy(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_e_ice_wsc


subroutine test_eeqbc_g_co2_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_gradient(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_g_co2_wsc


subroutine test_eeqbc_g_ice_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call gen_test_gradient(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_g_ice_wsc


subroutine test_eeqbc_ext_co2_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_external_gradient(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_ext_co2_wsc


subroutine test_eeqbc_components_atom(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_single_atom_cell(mol)
   ! The capacitances of copper reach beyond the default cutoff
   call gen_test_components(error, mol, list_cutoff=45.0_wp)

end subroutine test_eeqbc_components_atom


subroutine test_eeqbc_components_atom_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_single_atom_cell(mol)
   call gen_test_components(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_components_atom_wsc


subroutine test_eeqbc_g_atom_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_single_atom_cell(mol)
   call gen_test_gradient(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_g_atom_wsc


subroutine test_eeqbc_api_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call gen_test_api(error, mol)

end subroutine test_eeqbc_api_mb01


subroutine test_eeqbc_api_actinides(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "f-block", "Fr_to_Lr")
   call gen_test_api(error, mol)

end subroutine test_eeqbc_api_actinides


subroutine test_eeqbc_api_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_api(error, mol)

end subroutine test_eeqbc_api_co2


!> The long-range EEQ model does not support the neighbour list
subroutine test_eeq_list_error(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(csr_list) :: list
   real(wp), allocatable :: qvec(:)

   call get_structure(mol, "MB16-43", "01")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat))

   call new_csr_list(list, screen, mol, error, cutoff=cutoff)
   if (allocated(error)) return
   call solve_model(error, mol, model, cache, qvec=qvec, list=list)

end subroutine test_eeq_list_error


!> A cache can be updated with neighbour lists of different size and with the
!> dense representation
subroutine test_eeqbc_cache_new_list(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache, fresh
   type(csr_list) :: list
   real(wp), allocatable :: qvec(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: qref(:), gref(:, :), sref(:, :)

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   allocate(qvec(mol%nat), qref(mol%nat))
   allocate(gref(3, mol%nat), gradient(3, mol%nat), sref(3, 3), sigma(3, 3), &
      & source=0.0_wp)
   call solve_model(error, mol, model, fresh, qvec=qref, gradient=gref, sigma=sref)
   if (allocated(error)) return

   ! Short list, dense representation and full list in the same cache
   call build_list(error, mol, cache, list, list_cutoff=5.0_wp)
   if (allocated(error)) return
   call solve_model(error, mol, model, cache, qvec=qvec, list=list)
   if (allocated(error)) return
   call solve_model(error, mol, model, cache, qvec=qvec)
   if (allocated(error)) return
   call check_array(error, "Partial charges", qvec, qref, thr1)
   if (allocated(error)) return

   call build_list(error, mol, cache, list)
   if (allocated(error)) return
   call solve_model(error, mol, model, cache, qvec=qvec, gradient=gradient, &
      & sigma=sigma, list=list)
   if (allocated(error)) return

   call check_array(error, "Partial charges", qvec, qref, thr1)
   call check_array(error, "Energy gradient", reshape(gradient, [size(gradient)]), &
      & reshape(gref, [size(gref)]), thr1)
   call check_array(error, "Strain derivative", reshape(sigma, [size(sigma)]), &
      & reshape(sref, [size(sref)]), thr1)

end subroutine test_eeqbc_cache_new_list


!> The direct solver requires the dense representation
subroutine test_direct_list_error(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(csr_list) :: list
   type(direct_input) :: input
   type(direct_solver) :: solver
   real(wp), allocatable :: qvec(:), trans(:, :)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat))
   call new_direct_solver(solver, input)

   call new_csr_list(list, screen, mol, error, cutoff=cutoff)
   if (allocated(error)) return
   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans, error)
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, list=list)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, list=list)

end subroutine test_direct_list_error


!> The model routines require a sorted neighbour list if it is complete
subroutine test_complete_list_error(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(csr_list) :: list
   real(wp), allocatable :: qvec(:)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat))

   call new_csr_list(list, screen, mol, error, cutoff=cutoff, complete=.true.)
   if (allocated(error)) return
   call solve_model(error, mol, model, cache, qvec=qvec, list=list)

end subroutine test_complete_list_error


!> The cache has to hold the Wigner-Seitz cell of the neighbour list
subroutine test_periodic_wsc_error(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(csr_list) :: list
   type(wignerseitz_cell) :: wsc
   real(wp), allocatable :: qvec(:)

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat))

   call new_csr_list(list, screen, mol, error, wsc, cutoff=cutoff)
   if (allocated(error)) return
   call solve_model(error, mol, model, cache, qvec=qvec, list=list)

end subroutine test_periodic_wsc_error


!> Charge derivatives are not available from the neighbour list interface
subroutine test_api_dqdr_error(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(csr_list) :: list
   real(wp), allocatable :: qvec(:), dqdr(:, :, :), dqdL(:, :, :)

   call get_structure(mol, "MB16-43", "01")
   allocate(qvec(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))

   call new_csr_list(list, screen, mol, error, cutoff=cutoff)
   if (allocated(error)) return
   call get_eeqbc_charges(mol, error, qvec, dqdr, dqdL, list=list)

end subroutine test_api_dqdr_error


!> Sorted complete neighbour list
subroutine get_sorted_list(list, mol, error, lcutoff, wsc, complete)

   !> Sorted neighbour list, complete by default
   type(csr_list), intent(out) :: list

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cutoff of the neighbour list
   real(wp), intent(in) :: lcutoff

   !> Wigner-Seitz cell, receives the images of the entries of a periodic list
   type(wignerseitz_cell), intent(inout), optional :: wsc

   !> Keep both entries of each pair, false for a half list
   logical, intent(in), optional :: complete

   type(distance_screening) :: screen
   logical :: lcomplete

   lcomplete = .true.
   if (present(complete)) lcomplete = complete
   call new_csr_list(list, screen, mol, error, wsc, lcutoff, complete=lcomplete)
   if (allocated(error)) return
   call sort_neighborlist(list, wsc)

end subroutine get_sorted_list


!> Check the sorted complete neighbour list against the complete list
subroutine test_sorted_list(error, mol, lcutoff)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cutoff of the neighbour list
   real(wp), intent(in) :: lcutoff

   type(csr_list) :: ref, list
   type(distance_screening) :: screen
   type(wignerseitz_cell) :: wscref, wsc
   integer :: iat, jat, nimg, nlow
   integer(i8) :: kat, lat, nfin, nhalf
   logical :: periodic
   real(wp), allocatable :: amat(:, :), ahalf(:), xvec(:), yvec(:)
   real(wp), allocatable :: xmat(:, :), ymat(:, :)

   periodic = any(mol%periodic)
   if (periodic) then
      call new_csr_list(ref, screen, mol, error, wscref, lcutoff, complete=.true.)
   else
      call new_csr_list(ref, screen, mol, error, cutoff=lcutoff, complete=.true.)
   end if
   if (allocated(error)) return
   if (size(ref%nlat) >= mol%nat**2) then
      call test_failed(error, "Neighbour list of the test holds all pairs")
      return
   end if
   list = ref
   wsc = wscref
   call sort_neighborlist(list, wsc)

   ! Rows of the sorted list with the same neighbors and images
   do iat = 1, mol%nat
      if (list%inl(iat) /= ref%inl(iat) .or. list%nlat(list%inl(iat)) /= iat) then
         call test_failed(error, "Row of the sorted list does not start with the atom")
         return
      end if
      do kat = list%inl(iat) + 2, list%inl(iat + 1) - 1
         if (list%nlat(kat) >= list%nlat(kat - 1)) then
            call test_failed(error, "Neighbours of the sorted list are not descending")
            return
         end if
      end do
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         lat = findloc(ref%nlat(ref%inl(iat):ref%inl(iat + 1) - 1), list%nlat(kat), 1)
         if (lat == 0) then
            call test_failed(error, "Neighbour of the sorted list missing in the row")
            return
         end if
         lat = lat + ref%inl(iat) - 1
         if (.not. periodic) cycle
         nimg = wsc%nimg_list(kat)
         if (nimg /= wscref%nimg_list(lat)) then
            call test_failed(error, "Number of images of an entry changed")
            return
         end if
         if (any(wsc%tridx_list(wsc%itr_list(kat):wsc%itr_list(kat) + nimg - 1) &
            & /= wscref%tridx_list(wscref%itr_list(lat):wscref%itr_list(lat) &
            & + nimg - 1))) then
            call test_failed(error, "Images of an entry changed")
            return
         end if
      end do
   end do
   if (periodic) then
      do kat = 1, size(list%nlat, kind=i8)
         if (wsc%itr_list(kat + 1) - wsc%itr_list(kat) /= wsc%nimg_list(kat)) then
            call test_failed(error, "Images of the entries are not contiguous")
            return
         end if
      end do
   end if

   ! Upper triangles of the rows, which hold each pair once
   nhalf = 0_i8
   do iat = 1, mol%nat
      nfin = list%inl(iat + 1) - 1
      nlow = findloc(list%nlat(list%inl(iat) + 1:nfin) < iat, .true., dim=1)
      if (nlow > 0) nfin = list%inl(iat) + nlow - 1
      nhalf = nhalf + nfin - list%inl(iat) + 1
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         if ((kat <= nfin) .neqv. (list%nlat(kat) >= iat)) then
            call test_failed(error, "Upper triangle of a row is not its first part")
            return
         end if
      end do
   end do
   if (2 * nhalf /= size(list%nlat, kind=i8) + mol%nat) then
      call test_failed(error, "Upper triangles do not hold each pair once")
      return
   end if

   ! Product of a symmetric matrix on the upper triangle
   allocate(amat(mol%nat, mol%nat), source=0.0_wp)
   allocate(ahalf(size(list%nlat)), source=0.0_wp)
   allocate(xvec(mol%nat), yvec(mol%nat), xmat(mol%nat, 2), ymat(mol%nat, 2))
   do iat = 1, mol%nat
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         amat(jat, iat) = 1.0_wp / real(1 + abs(iat - jat), wp) + 0.1_wp * (iat + jat)
         if (jat >= iat) ahalf(kat) = amat(jat, iat)
      end do
      xvec(iat) = cos(real(iat, wp))
      xmat(iat, :) = [xvec(iat), sin(real(iat, wp))]
   end do
   call spsymv_csr(mol%nat, ahalf, list%inl, list%nlat, xvec, yvec, uplo='U')
   call spmm_csr('N', mol%nat, 2, mol%nat, 1.0_wp, 'SU', ahalf, list%nlat, &
      & list%inl(:mol%nat), list%inl(2:), xmat, mol%nat, 0.0_wp, ymat, mol%nat)
   if (any(abs(yvec - matmul(amat, xvec)) > thr0 * maxval(abs(yvec))) &
      & .or. any(abs(ymat - matmul(amat, xmat)) > thr0 * maxval(abs(ymat)))) then
      call test_failed(error, "Product on the upper triangle differs from the dense one")
      print "(es21.14)", maxval(abs(yvec - matmul(amat, xvec)))
   end if

end subroutine test_sorted_list


subroutine test_sorted_list_upu23(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "UPU23", "0a")
   call test_sorted_list(error, mol, 8.0_wp)

end subroutine test_sorted_list_upu23


subroutine test_sorted_list_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call make_supercell(mol, [2, 2, 2])
   call test_sorted_list(error, mol, 10.0_wp)

end subroutine test_sorted_list_ice


!> Expand partial derivatives on a sorted complete neighbour list
subroutine expand_partial_derivs(mol, list, dlist, dabdr)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Partial derivatives on the list
   real(wp), intent(in) :: dlist(:, :)

   !> Dense partial derivatives
   real(wp), intent(out) :: dabdr(:, :, :)

   integer :: xat
   integer(i8) :: kat

   dabdr(:, :, :) = 0.0_wp
   do xat = 1, mol%nat
      do kat = list%inl(xat), list%inl(xat + 1) - 1
         dabdr(:, xat, list%nlat(kat)) = dlist(:, kat)
      end do
   end do

end subroutine expand_partial_derivs


!> Compare partial and charge derivatives on a list with the dense ones
subroutine test_partial_derivs(error, mol, model, images)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Store the images in the list instead of a Wigner-Seitz cell
   logical, intent(in), optional :: images

   class(mchrg_solver_type), allocatable :: solver, direct
   class(mchrg_solver_input), allocatable :: solver_input, direct_in
   type(mchrg_cache), allocatable :: cache1, cache2, cache3, cache4
   type(csr_list), allocatable :: list
   integer :: ndim, iscale, jat
   logical :: use_wsc
   real(wp), parameter :: scales(2, 3) = reshape([1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, &
      & -1.0_wp, 1.0_wp], [2, 3])
   real(wp), allocatable :: trans(:, :), dabdr(:, :, :), pvec(:)
   real(wp), allocatable :: dqdr1(:, :, :), dqdL1(:, :, :)
   real(wp), allocatable :: dqdr2(:, :, :), dqdL2(:, :, :)
   real(wp), allocatable :: dqdr3(:, :, :), dqdL3(:, :, :)
   real(wp), allocatable :: dqrow(:, :), dqdL4(:, :, :)

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   ndim = mol%nat
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(direct_input :: direct_in)
   select type (direct_in)
   type is (direct_input)
      direct_in%verbosity = 0
   end select
   call new_mchrg_solver(direct, direct_in, error)
   if (allocated(error)) return

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans, error)
   if (allocated(error)) return
   allocate(dabdr(3, mol%nat, ndim))
   allocate(dqdr1(3, mol%nat, mol%nat), dqdL1(3, 3, mol%nat))
   allocate(dqdr2(3, mol%nat, mol%nat), dqdL2(3, 3, mol%nat))
   allocate(dqdr3(3, mol%nat, mol%nat), dqdL3(3, 3, mol%nat))
   allocate(dqrow(3, mol%nat), dqdL4(3, 3, mol%nat))

   ! Dense reference with the block CG solver
   allocate(cache1)
   call model%update(mol, error, cache1, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache1, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache1, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache1, &
      & error, dqdr=dqdr1, dqdL=dqdL1, unit=output_unit)
   if (allocated(error)) return

   ! Dense reference with the direct solver
   allocate(cache3)
   call model%update(mol, error, cache3, trans)
   if (allocated(error)) return
   call model%update(mol, error, cache3, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, direct, cache3, error, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, direct, cache3, &
      & error, dqdr=dqdr3, dqdL=dqdL3, unit=output_unit)
   if (allocated(error)) return

   ! Sorted complete neighbour list, inverse on the pattern of the list
   use_wsc = any(mol%periodic)
   if (present(images)) use_wsc = use_wsc .and. .not. images
   allocate(cache2, list)
   if (use_wsc) then
      call get_sorted_list(list, mol, error, cutoff, cache2%wsc)
   else if (any(mol%periodic)) then
      call get_sorted_list(list, mol, error, cutoff_images)
   else
      call get_sorted_list(list, mol, error, cutoff)
   end if
   if (allocated(error)) return
   call model%update(mol, error, cache2, trans, list=list)
   if (allocated(error)) return
   call model%update(mol, error, cache2, trans, list=list, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache2, error, list=list, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache2, &
      & error, dqdL=dqdL2, list=list, unit=output_unit)
   if (allocated(error)) return
   do jat = 1, mol%nat
      call get_dqdr_row(cache2, list, jat, dqdr2(:, :, jat))
   end do

   if (any(abs(dqdr2 - dqdr1) > thr2) .or. any(abs(dqdr2 - dqdr3) > thr2)) then
      call test_failed(error, "Charge derivatives w.r.t. positions do not match")
      print "(2es21.14)", maxval(abs(dqdr2 - dqdr1)), maxval(abs(dqdr2 - dqdr3))
      return
   end if
   if (any(abs(dqdL2 - dqdL1) > thr2) .or. any(abs(dqdL2 - dqdL3) > thr2)) then
      call test_failed(error, "Charge derivatives w.r.t. strain do not match")
      print "(2es21.14)", maxval(abs(dqdL2 - dqdL1)), maxval(abs(dqdL2 - dqdL3))
      return
   end if

   allocate(cache4)
   cache4%wsc = cache2%wsc
   call move_alloc(cache4, cache2)
   call model%update(mol, error, cache2, trans, list=list)
   if (allocated(error)) return
   call model%update(mol, error, cache2, trans, list=list, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache2, error, list=list, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache2, &
      & error, dqdL=dqdL4, list=list, unit=output_unit)
   if (allocated(error)) return

   do jat = 1, mol%nat
      call get_dqdr_row(cache2, list, jat, dqrow)
      if (any(abs(dqrow - dqdr2(:, :, jat)) > thr)) then
         call test_failed(error, "Compressed charge derivatives do not match")
         print "(es21.14)", maxval(abs(dqrow - dqdr2(:, :, jat)))
         return
      end if
   end do
   if (any(abs(dqdL4 - dqdL2) > thr)) then
      call test_failed(error, "Charge derivatives w.r.t. strain without dqdr differ")
      print "(es21.14)", maxval(abs(dqdL4 - dqdL2))
      return
   end if

   cache2%vrhs(:) = cache1%vrhs
   do iscale = 1, 3
      call new_partial_derivs(mol, cache1)
      call model%get_xvec_derivs(mol, cache1, scales(2, iscale))
      call model%get_coulomb_derivs(mol, cache1, scales(1, iscale), &
         & cache1%vrhs(:mol%nat), dadr=cache1%dabdr, dadL=cache1%dabdL)
      call new_partial_derivs(mol, cache2, list)
      call model%get_xvec_derivs(mol, cache2, scales(2, iscale), list=list)
      call model%get_coulomb_derivs(mol, cache2, scales(1, iscale), &
         & cache2%vrhs(:mol%nat), list=list, dadrlist=cache2%dabdrlist, &
         & dadL=cache2%dabdL)
      call expand_partial_derivs(mol, list, cache2%dabdrlist, dabdr)

      if (any(abs(dabdr - cache1%dabdr) > thr2)) then
         call test_failed(error, "Partial derivatives w.r.t. positions do not match")
         print "(es21.14)", maxval(abs(dabdr - cache1%dabdr))
         return
      end if
      if (any(abs(cache2%dabdL - cache1%dabdL) > thr2)) then
         call test_failed(error, "Partial derivatives w.r.t. strain do not match")
         print "(es21.14)", maxval(abs(cache2%dabdL - cache1%dabdL))
         return
      end if
   end do

   allocate(pvec(mol%nat))
   do jat = 1, mol%nat
      pvec(jat) = cos(real(jat, wp)) - 0.3_wp
   end do
   call new_partial_derivs(mol, cache1, dafdr=.true.)
   call model%get_coulomb_derivs(mol, cache1, 0.5_wp, pvec, &
      & dadr=cache1%dafdr, dadL=cache1%dafdL)
   call new_partial_derivs(mol, cache2, list, dafdr=.true.)
   call model%get_coulomb_derivs(mol, cache2, 0.5_wp, pvec, list=list, &
      & dadrlist=cache2%dafdrlist, dadL=cache2%dafdL)
   call expand_partial_derivs(mol, list, cache2%dafdrlist, dabdr)
   if (any(abs(dabdr - cache1%dafdr) > thr)) then
      call test_failed(error, "Coulomb matrix derivatives times p do not match")
      print "(es21.14)", maxval(abs(dabdr - cache1%dafdr))
      return
   end if
   call expand_partial_derivs(mol, list, cache2%dabdrlist, dabdr)
   if (any(abs(dabdr - cache1%dabdr) > thr2)) then
      call test_failed(error, "Partial derivatives changed by dA/dR*p")
      print "(es21.14)", maxval(abs(dabdr - cache1%dabdr))
      return
   end if

end subroutine test_partial_derivs


!> Charge derivatives on a half neighbour list are rejected
subroutine test_partial_derivs_half_list(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   class(mchrg_solver_type), allocatable :: solver
   type(mchrg_cache) :: cache
   type(csr_list) :: list
   type(distance_screening) :: screen
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: dqdL(:, :, :)

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call new_mchrg_solver(solver, cg_input(), error)
   if (allocated(error)) return
   call new_csr_list(list, screen, mol, error, cutoff=cutoff, complete=.false.)
   if (allocated(error)) return

   allocate(dqdL(3, 3, mol%nat))
   call model%update(mol, error, cache, trans, list=list)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, list=list, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, list=list, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdL=dqdL, list=list, unit=output_unit)

end subroutine test_partial_derivs_half_list


subroutine test_partial_derivs_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_partial_derivs(error, mol, model)

end subroutine test_partial_derivs_mb01


subroutine test_partial_derivs_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_partial_derivs(error, mol, model)

end subroutine test_partial_derivs_co2


subroutine test_partial_derivs_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_partial_derivs(error, mol, model)

end subroutine test_partial_derivs_ice


!> Check the explicit Hessian on a sorted complete neighbour list
subroutine test_explicit_hessian(error, mol, model, alpha, beta, nlcutoff, pvec)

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

   !> Cutoff of the neighbour list
   real(wp), intent(in) :: nlcutoff

   !> Contraction vector, the charges are used if absent
   real(wp), intent(in), optional :: pvec(:)

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   type(csr_list), allocatable :: list
   type(mchrg_hessian), allocatable :: sphess
   integer :: iat, ic, ndim
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), parameter :: step = 1.0e-4_wp
   real(wp) :: xorig, refelst(3, 3, 3, 3), spelst(3, 3, 3, 3)
   real(wp), allocatable :: qvec(:), p(:), hessian(:, :), refhess(:, :), numhess(:, :)
   real(wp), allocatable :: gr1(:, :), gr2(:, :), gl1(:, :), gl2(:, :)

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(qvec(mol%nat), hessian(ndim, ndim), refhess(ndim, ndim), &
      & numhess(ndim, ndim))
   allocate(gr1(3, mol%nat), gr2(3, mol%nat), gl1(3, mol%nat), gl2(3, mol%nat))

   ! Charges of the reference structure without a neighbour list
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

   allocate(list)
   call get_sorted_list(list, mol, error, nlcutoff)
   if (allocated(error)) return

   refhess(:, :) = 0.0_wp
   hessian(:, :) = 0.0_wp
   refelst(:, :, :, :) = 0.0_wp
   spelst(:, :, :, :) = 0.0_wp
   select type (model)
   type is (eeqbc_model)
      ! Dense evaluation from the cache of the charges
      call model%get_explicit_hessian(mol, cache, p, refhess, error, &
         & elst=refelst, alpha=alpha, beta=beta)
      if (allocated(error)) return

      call fixed_charge_cache(error, mol, model, list, qvec, cache)
      if (allocated(error)) return
      call new_list_hessian(list, sphess)
      call model%get_explicit_hessian(mol, cache, p, sphess, error, list, &
         & elst=spelst, alpha=alpha, beta=beta)
      if (allocated(error)) return
      call sphess%expand(hessian)
   class default
      call test_failed(error, "Explicit Hessian requires the EEQBC model")
      return
   end select

   ! Without all pairs in the list the dense evaluation is a different model
   if (size(list%nlat) == mol%nat**2) then
      if (any(abs(hessian - refhess) > thr)) then
         call test_failed(error, "Explicit Hessian does not match the dense one")
         print "(a)", "diff:"
         print "(3es21.12)", hessian - refhess
         return
      end if
      if (any(abs(spelst - refelst) > thr2)) then
         call test_failed(error, "Explicit strain Hessian does not match the dense one")
         print "(3es21.12)", spelst - refelst
         return
      end if
   end if

   ! Central differences of the analytical gradient with the same list
   do iat = 1, mol%nat
      do ic = 1, 3
         xorig = mol%xyz(ic, iat)
         mol%xyz(ic, iat) = xorig + step
         call fixed_charge_gradient(error, mol, model, list, qvec, p, alpha, beta, gr1)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig + 2*step
         call fixed_charge_gradient(error, mol, model, list, qvec, p, alpha, beta, gr2)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - step
         call fixed_charge_gradient(error, mol, model, list, qvec, p, alpha, beta, gl1)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig - 2*step
         call fixed_charge_gradient(error, mol, model, list, qvec, p, alpha, beta, gl2)
         if (allocated(error)) return
         mol%xyz(ic, iat) = xorig

         ! f'(x) ≈ [f(x-2h) - 8f(x-h) + 8f(x+h) - f(x+2h)]/(12h)
         numhess(:, 3*(iat - 1) + ic) = reshape((gl2 - 8.0_wp*gl1 + 8.0_wp*gr1 &
            & - gr2)/(12.0_wp*step), [ndim])
      end do
   end do

   ! The blocks of the second neighbours are dropped
   call mask_hessian(mol, list, numhess)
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

   if (any(abs(hessian - transpose(hessian)) > thr)) then
      call test_failed(error, "Explicit Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

   if (size(list%nlat) == mol%nat**2) then
      do ic = 1, 3
         if (any(abs(sum(hessian(ic::3, :), dim=1)) > thr)) then
            call test_failed(error, "Explicit Hessian is not translationally "// &
               & "invariant")
            print "(a)", "sum over atoms:"
            print "(3es21.12)", sum(hessian(ic::3, :), dim=1)
            return
         end if
      end do
   end if

end subroutine test_explicit_hessian


!> Cache for the neighbour list evaluation at fixed charges
subroutine fixed_charge_cache(error, mol, model, list, qvec, cache)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Sorted complete neighbour list
   type(csr_list), intent(in) :: list

   !> Fixed atomic partial charges
   real(wp), intent(in) :: qvec(:)

   !> Multicharge cache
   type(mchrg_cache), intent(out) :: cache

   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: xvec(:)

   call model%update(mol, error, cache, trans, list=list)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, list=list, qcp=.true.)
   if (allocated(error)) return
   allocate(xvec(mol%nat + 1))
   call model%get_xvec(mol, cache, xvec, list=list)
   cache%vrhs = qvec

end subroutine fixed_charge_cache


!> Gradient at fixed p and charges for a displaced structure
subroutine fixed_charge_gradient(error, mol, model, list, qvec, p, alpha, beta, gradient)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Sorted complete neighbour list
   type(csr_list), intent(in) :: list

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

   type(mchrg_cache), allocatable :: cache
   real(wp) :: sigma(3, 3)

   allocate(cache)
   call fixed_charge_cache(error, mol, model, list, qvec, cache)
   if (allocated(error)) return

   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%get_grad(mol, cache, p, gradient, sigma, error, alpha=alpha, beta=beta, &
      & list=list)

end subroutine fixed_charge_gradient


!> Check the implicit Hessian on a sorted complete neighbour list
subroutine test_implicit_hessian(error, mol, model, nlcutoff)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Cutoff of the neighbour list
   real(wp), intent(in) :: nlcutoff

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache
   type(csr_list), allocatable :: list
   type(mchrg_hessian), allocatable :: sphess
   integer :: jat, ndim, xat, yat, ii, jj
   real(wp) :: refelst(3, 3, 3, 3), spelst(3, 3, 3, 3)
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp) :: blk(3, 3)
   real(wp), allocatable :: dabdr(:, :, :), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: hessian(:, :), refhess(:, :), sparse(:, :)

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(dabdr(3, mol%nat, mol%nat), dqdr(3, mol%nat, mol%nat), &
      & dqdL(3, 3, mol%nat), hessian(ndim, ndim), refhess(ndim, ndim))

   allocate(cache, list)
   call get_sorted_list(list, mol, error, nlcutoff)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, list=list)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, list=list, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, list=list, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdL=dqdL, list=list, unit=output_unit)
   if (allocated(error)) return

   call new_list_hessian(list, sphess)
   select type (model)
   type is (eeqbc_model)
      spelst(:, :, :, :) = 0.0_wp
      call model%get_implicit_hessian(mol, cache, sphess, list, elst=spelst)
   class default
      call test_failed(error, "Implicit Hessian requires the EEQBC model")
      return
   end select
   call sphess%expand(hessian)

   call expand_partial_derivs(mol, list, cache%dabdrlist, dabdr)
   do jat = 1, mol%nat
      call get_dqdr_row(cache, list, jat, dqdr(:, :, jat))
   end do
   refhess(:, :) = -matmul(reshape(dqdr, [ndim, mol%nat]), &
      & transpose(reshape(dabdr, [ndim, mol%nat])))

   do xat = 1, mol%nat
      ii = 3 * (xat - 1)
      blk(:, :) = refhess(ii+1:ii+3, ii+1:ii+3)
      refhess(ii+1:ii+3, ii+1:ii+3) = 0.5_wp * (blk + transpose(blk))
      do yat = xat + 1, mol%nat
         jj = 3 * (yat - 1)
         refhess(jj+1:jj+3, ii+1:ii+3) = transpose(refhess(ii+1:ii+3, jj+1:jj+3))
      end do
   end do

   call mask_hessian(mol, list, refhess)
   sparse = hessian
   call mask_hessian(mol, list, sparse)
   if (any(abs(sparse - refhess) > thr)) then
      call test_failed(error, "Implicit Hessian does not match the expanded product")
      print "(a)", "diff:"
      print "(3es21.12)", sparse - refhess
      return
   end if

   ! Without all pairs in the list the dense evaluation is a different model
   if (size(list%nlat) == mol%nat**2) then
      deallocate(cache)
      allocate(cache)
      call model%update(mol, error, cache, trans)
      if (allocated(error)) return
      call model%update(mol, error, cache, trans, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, cache, error, unit=output_unit)
      if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
         & error, dqdr=dqdr, dqdL=dqdL, unit=output_unit)
      if (allocated(error)) return

      refhess(:, :) = 0.0_wp
      select type (model)
      type is (eeqbc_model)
         refelst(:, :, :, :) = 0.0_wp
         call model%get_implicit_hessian(mol, cache, refhess, dqdr, &
            & elst=refelst, dqdL=dqdL)
      end select

      if (any(abs(hessian - refhess) > thr2)) then
         call test_failed(error, "Implicit Hessian does not match the dense one")
         print "(a)", "diff:"
         print "(3es21.12)", hessian - refhess
         return
      end if
      if (any(abs(spelst - refelst) > thr2)) then
         call test_failed(error, "Implicit strain Hessian does not match the dense one")
         print "(3es21.12)", spelst - refelst
      end if
   end if

end subroutine test_implicit_hessian


!> Check the Hessian on a complete neighbour list against the dense one, with the
!> pair arrays and blocks on the complete list and on the sorted half list
subroutine test_hessian(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache, hcache
   type(csr_list), allocatable :: list, half
   type(mchrg_hessian), allocatable :: sphess, hlhess
   integer :: ndim, iat, jat, pos
   integer(i8) :: kat, hat
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: hessian(:, :), refhess(:, :), hhessian(:, :)
   real(wp), allocatable :: qvec(:), hqvec(:), dcn(:, :), dqloc(:, :)
   real(wp), allocatable :: refgrad(:, :), grad(:, :), hgrad(:, :)
   real(wp), allocatable :: refelst(:, :, :, :), elst(:, :, :, :), helst(:, :, :, :)
   real(wp) :: refsig(3, 3), sig(3, 3), hsig(3, 3)

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   ndim = 3*mol%nat
   allocate(hessian(ndim, ndim), refhess(ndim, ndim), hhessian(ndim, ndim))
   allocate(qvec(mol%nat), hqvec(mol%nat))
   allocate(refgrad(3, mol%nat), grad(3, mol%nat), hgrad(3, mol%nat), source=0.0_wp)
   allocate(refelst(3, 3, 3, 3), elst(3, 3, 3, 3), helst(3, 3, 3, 3), source=0.0_wp)
   refsig(:, :) = 0.0_wp
   sig(:, :) = 0.0_wp
   hsig(:, :) = 0.0_wp

   allocate(list)
   call get_sorted_list(list, mol, error, cutoff)
   if (allocated(error)) return
   if (size(list%nlat) /= mol%nat**2) then
      call test_failed(error, "Neighbour list does not hold all pairs")
      return
   end if

   select type (model)
   type is (eeqbc_model)
      allocate(cache)
      call model%update(mol, error, cache, trans)
      if (allocated(error)) return
      call model%update(mol, error, cache, trans, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, cache, error)
      if (allocated(error)) return
      call model%get_electrostatic_hessian(mol, solver, cache, error, refhess, &
         & elst=refelst, gradient=refgrad, sigma=refsig)
      if (allocated(error)) return

      ! Compressed Hessian on the neighbour list
      deallocate(cache)
      allocate(cache, sphess)
      call model%update(mol, error, cache, trans, list=list)
      if (allocated(error)) return
      call model%update(mol, error, cache, trans, list=list, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, cache, error, qvec=qvec, list=list)
      if (allocated(error)) return
      call model%get_electrostatic_hessian(mol, solver, cache, error, sphess, &
         & list=list, elst=elst, gradient=grad, sigma=sig)
      if (allocated(error)) return

      ! Pair arrays and blocks on the sorted half list, complete rows from list
      allocate(hcache, hlhess, half)
      call get_sorted_list(half, mol, error, cutoff, complete=.false.)
      if (allocated(error)) return
      call model%update(mol, error, hcache, trans, list=half)
      if (allocated(error)) return
      call model%update(mol, error, hcache, trans, list=half, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, hcache, error, qvec=hqvec, list=half)
      if (allocated(error)) return
      call model%get_electrostatic_hessian(mol, solver, hcache, error, hlhess, &
         & list, elst=helst, half=half, gradient=hgrad, sigma=hsig)
      if (allocated(error)) return
   class default
      call test_failed(error, "Analytical Hessian requires the EEQBC model")
      return
   end select
   call sphess%expand(hessian)
   call hlhess%expand(hhessian)

   if (any(abs(hessian - refhess) > thr2)) then
      call test_failed(error, "Hessian does not match the dense one")
      print "(a)", "diff:"
      print "(3es21.12)", hessian - refhess
      return
   end if

   if (any(abs(grad - refgrad) > thr) .or. any(abs(hgrad - refgrad) > thr) &
      & .or. any(abs(sig - refsig) > thr) .or. any(abs(hsig - refsig) > thr)) then
      call test_failed(error, "Gradient of the Hessian call does not match the dense one")
      print "(2es21.12)", maxval(abs(grad - refgrad)), maxval(abs(hgrad - refgrad))
      return
   end if

   if (any(abs(elst - refelst) > thr2) .or. any(abs(helst - refelst) > thr2)) then
      call test_failed(error, "Strain Hessian does not match the dense one")
      print "(2es21.12)", maxval(abs(elst - refelst)), maxval(abs(helst - refelst))
      return
   end if

   if (any(abs(hqvec - qvec) > thr0)) then
      call test_failed(error, "Charges on the half list do not match the complete list")
      print "(3es21.12)", hqvec - qvec
      return
   end if

   ! Each entry of the complete list is held once or as the mirrored entry,
   ! dCN_j/dR_i = -dCN_i/dR_j and dqloc_j/dR_i = dqloc_i/dR_j
   allocate(dcn(3, size(list%nlat)), dqloc(3, size(list%nlat)))
   do iat = 1, mol%nat
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         if (jat >= iat) then
            hat = kat - list%inl(iat) + hcache%hinl(iat)
            dcn(:, kat) = hcache%dcndrlist(:, hcache%cnmap(hat))
            dqloc(:, kat) = hcache%dqlocdrlist(:, hcache%cnmap(hat))
         else
            pos = findloc(hlhess%list%nlat(hlhess%list%inl(jat): &
               & hlhess%list%inl(jat + 1) - 1), iat, dim=1)
            hat = hlhess%list%inl(jat) + pos - 1
            dcn(:, kat) = -hcache%dcndrlist(:, hcache%cnmap(hat))
            dqloc(:, kat) = hcache%dqlocdrlist(:, hcache%cnmap(hat))
         end if
      end do
   end do
   if (any(abs(dcn - cache%dcndrlist(:, cache%cnmap)) > thr0) &
      & .or. any(abs(dqloc - cache%dqlocdrlist(:, cache%cnmap)) > thr0)) then
      call test_failed(error, "CN derivatives on the half list do not mirror "// &
         & "the complete list")
      return
   end if

   if (any(abs(hhessian - hessian) > thr)) then
      call test_failed(error, "Hessian on the half list does not match the "// &
         & "complete list")
      print "(a)", "diff:"
      print "(3es21.12)", hhessian - hessian
      return
   end if

   if (any(abs(hessian - transpose(hessian)) > thr2)) then
      call test_failed(error, "Hessian is not symmetric")
      print "(a)", "asymmetry:"
      print "(3es21.12)", hessian - transpose(hessian)
      return
   end if

end subroutine test_hessian


!> Check the external Hessian on a complete list against the dense one, with the
!> pair arrays and blocks on the complete list and on the sorted half list
subroutine test_external_hessian(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache), allocatable :: cache, hcache
   type(csr_list), allocatable :: list, qlist, rlist, half
   type(mchrg_hessian), allocatable :: sphess, hlhess
   integer :: ndim
   real(wp), allocatable :: dfdq(:), d2fdq2(:, :), dfdrdq(:, :, :), qval(:)
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp), allocatable :: rval(:, :), hessian(:, :), refhess(:, :), hhessian(:, :)

   real(wp) :: elst(3, 3, 3, 3), refsig(3, 3), sig(3, 3), hsig(3, 3)
   real(wp) :: spelst(3, 3, 3, 3), hlelst(3, 3, 3, 3)
   real(wp), allocatable :: refgrad(:, :), grad(:, :), hgrad(:, :)

   elst(:, :, :, :) = 0.0_wp
   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(list, qlist, rlist)
   call get_sorted_list(list, mol, error, cutoff)
   if (allocated(error)) return
   if (size(list%nlat) /= mol%nat**2) then
      call test_failed(error, "Neighbour list does not hold all pairs")
      return
   end if
   call get_sorted_list(qlist, mol, error, 6.0_wp)
   if (allocated(error)) return
   call get_sorted_list(rlist, mol, error, 8.0_wp)
   if (allocated(error)) return
   call get_external_derivs(mol, qlist, rlist, dfdq, d2fdq2, dfdrdq, qval, rval)

   ndim = 3*mol%nat
   allocate(hessian(ndim, ndim), refhess(ndim, ndim), hhessian(ndim, ndim))
   select type (model)
   type is (eeqbc_model)
      allocate(cache)
      call model%update(mol, error, cache, trans)
      if (allocated(error)) return
      call model%update(mol, error, cache, trans, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, cache, error)
      if (allocated(error)) return
      allocate(refgrad(3, mol%nat), grad(3, mol%nat), hgrad(3, mol%nat), source=0.0_wp)
      refsig(:, :) = 0.0_wp
      sig(:, :) = 0.0_wp
      hsig(:, :) = 0.0_wp
      elst(:, :, :, :) = 0.0_wp
      spelst(:, :, :, :) = 0.0_wp
      hlelst(:, :, :, :) = 0.0_wp
      call model%get_external_hessian(mol, solver, cache, error, dfdq, refhess, &
         & d2fdq2=d2fdq2, dfdrdq=dfdrdq, elst=elst, gradient=refgrad, &
         & sigma=refsig)
      if (allocated(error)) return

      ! Compressed Hessian on the neighbour list
      deallocate(cache)
      allocate(cache, sphess)
      call model%update(mol, error, cache, trans, list=list)
      if (allocated(error)) return
      call model%update(mol, error, cache, trans, list=list, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, cache, error, list=list)
      if (allocated(error)) return
      call model%get_external_hessian(mol, solver, cache, error, dfdq, sphess, &
         & list, d2fdq2=qval, d2fdq2_list=qlist, dfdrdq=rval, &
         & dfdrdq_list=rlist, elst=spelst, gradient=grad, sigma=sig)
      if (allocated(error)) return

      ! Pair arrays and blocks on the sorted half list, complete rows from list
      allocate(hcache, hlhess, half)
      call get_sorted_list(half, mol, error, cutoff, complete=.false.)
      if (allocated(error)) return
      call model%update(mol, error, hcache, trans, list=half)
      if (allocated(error)) return
      call model%update(mol, error, hcache, trans, list=half, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, hcache, error, list=half)
      if (allocated(error)) return
      call model%get_external_hessian(mol, solver, hcache, error, dfdq, hlhess, &
         & list, d2fdq2=qval, d2fdq2_list=qlist, dfdrdq=rval, &
         & dfdrdq_list=rlist, elst=hlelst, half=half, gradient=hgrad, sigma=hsig)
      if (allocated(error)) return
   class default
      call test_failed(error, "Analytical Hessian requires the EEQBC model")
      return
   end select
   call sphess%expand(hessian)
   call hlhess%expand(hhessian)

   if (any(abs(grad - refgrad) > thr) .or. any(abs(hgrad - refgrad) > thr) &
      & .or. any(abs(sig - refsig) > thr) .or. any(abs(hsig - refsig) > thr)) then
      call test_failed(error, "Gradient of the external Hessian does not match")
      print "(2es21.12)", maxval(abs(grad - refgrad)), maxval(abs(hgrad - refgrad))
      return
   end if

   if (any(abs(spelst - elst) > thr2) .or. any(abs(hlelst - elst) > thr2)) then
      call test_failed(error, "External strain Hessian does not match the dense one")
      print "(2es21.12)", maxval(abs(spelst - elst)), maxval(abs(hlelst - elst))
      return
   end if

   if (any(abs(hessian - refhess) > thr2)) then
      call test_failed(error, "External Hessian does not match the dense one")
      print "(a)", "diff:"
      print "(3es21.12)", hessian - refhess
      return
   end if

   if (any(abs(hhessian - hessian) > thr)) then
      call test_failed(error, "External Hessian on the half list does not match "// &
         & "the complete list")
      print "(a)", "diff:"
      print "(3es21.12)", hhessian - hessian
   end if

end subroutine test_external_hessian


!> Check add_charge_hessian on a complete list against the dense one
subroutine test_charge_hessian(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache
   type(csr_list), allocatable :: list
   type(mchrg_hessian), allocatable :: sphess
   integer :: iat, ndim
   real(wp), allocatable :: qvec(:), weights(:), hessian(:, :), refhess(:, :)
   real(wp), allocatable :: d2fdq2(:, :), dfdrdq(:, :, :), qval(:), rval(:, :)

   real(wp) :: elst(3, 3, 3, 3), spelst(3, 3, 3, 3)

   elst(:, :, :, :) = 0.0_wp
   spelst(:, :, :, :) = 0.0_wp
   allocate(list)
   call get_sorted_list(list, mol, error, cutoff)
   if (allocated(error)) return
   if (size(list%nlat) /= mol%nat**2) then
      call test_failed(error, "Neighbour list does not hold all pairs")
      return
   end if

   ndim = 3*mol%nat
   allocate(qvec(mol%nat), weights(mol%nat), hessian(ndim, ndim), &
      & refhess(ndim, ndim))
   do iat = 1, mol%nat
      weights(iat) = 0.7_wp - 0.3_wp * real(mod(3*iat, 5), wp) / 4.0_wp
   end do

   allocate(d2fdq2(mol%nat, mol%nat), dfdrdq(3, mol%nat, mol%nat), &
      & qval(size(list%nlat)), rval(3, size(list%nlat)), source=0.0_wp)

   refhess(:, :) = 0.0_wp
   allocate(cache)
   call get_charges(model, mol, error, qvec, cache=cache)
   if (allocated(error)) return
   call add_charge_hessian(model, mol, error, weights, refhess, cache, elst=elst)
   if (allocated(error)) return

   ! Compressed Hessian on the neighbour list
   deallocate(cache)
   allocate(cache, sphess)
   call get_charges(model, mol, error, qvec, list=list, cache=cache)
   if (allocated(error)) return
   call add_charge_hessian(model, mol, error, weights, sphess, list, &
      & cache=cache, elst=spelst)
   if (allocated(error)) return

   call sphess%expand(hessian)
   if (any(abs(spelst - elst) > thr2)) then
      call test_failed(error, "Charge strain Hessian does not match the dense one")
      print "(es21.12)", maxval(abs(spelst - elst))
      return
   end if

   if (.not. all(abs(hessian - refhess) <= thr2)) then
      call test_failed(error, "Charge Hessian does not match the dense one")
      print "(a)", "diff:"
      print "(3es21.12)", hessian - refhess
   end if

end subroutine test_charge_hessian


!> Check the external Hessian on a partial neighbour list
subroutine test_external_hessian_sparse(error, mol, model, nlcutoff, ecutoff)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Cutoff of the neighbour list
   real(wp), intent(in) :: nlcutoff

   !> Cutoff of the lists of the derivatives of the external function
   real(wp), intent(in) :: ecutoff

   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   class(trialprod), allocatable :: tprod
   type(mchrg_cache), allocatable, target :: cache
   type(csr_list), allocatable, target :: list
   type(csr_list), allocatable :: qlist, rlist
   type(mchrg_hessian), allocatable :: sphess
   integer :: xat, yat, bat, cat, ic, nlow
   integer(i8) :: hat, nfin
   real(wp), parameter :: trans(3, 1) = 0.0_wp
   real(wp) :: blk(3, 3), elst(3, 3, 3, 3)
   logical, allocatable :: nbr(:, :)
   real(wp), allocatable :: dfdq(:), d2fdq2(:, :), dfdrdq(:, :, :), qval(:)
   real(wp), allocatable :: rval(:, :), dqdL(:, :, :)
   real(wp), allocatable :: ainv(:, :), dabdr(:, :, :), dqdr(:, :, :)
   real(wp), allocatable :: mvec(:, :), pvec(:, :), fuvec(:), tvec(:), wvec(:, :)

   allocate(cg_input :: solver_input)
   select type (solver_input)
   type is (cg_input)
      solver_input%cgtol = 1.0e-15_wp
      solver_input%cgmiter = 1000
      solver_input%verbosity = 0
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(list, qlist, rlist)
   call get_sorted_list(list, mol, error, nlcutoff)
   if (allocated(error)) return
   call get_sorted_list(qlist, mol, error, ecutoff)
   if (allocated(error)) return
   call get_sorted_list(rlist, mol, error, ecutoff)
   if (allocated(error)) return
   if (size(rlist%nlat) <= size(list%nlat)) then
      call test_failed(error, "Lists of the external derivatives are not longer")
      return
   end if
   call get_external_derivs(mol, qlist, rlist, dfdq, d2fdq2, dfdrdq, qval, rval)
   dfdq(:) = 0.0_wp

   select type (model)
   type is (eeqbc_model)
      allocate(cache, sphess)
      call model%update(mol, error, cache, trans, list=list)
      if (allocated(error)) return
      call model%update(mol, error, cache, trans, list=list, qcp=.true.)
      if (allocated(error)) return
      call model%solve(mol, solver, cache, error, list=list)
      if (allocated(error)) return
      elst(:, :, :, :) = 0.0_wp
      call model%get_external_hessian(mol, solver, cache, error, dfdq, sphess, &
         & list, d2fdq2=qval, d2fdq2_list=qlist, dfdrdq=rval, &
         & dfdrdq_list=rlist, elst=elst)
      if (allocated(error)) return
   class default
      call test_failed(error, "Analytical Hessian requires the EEQBC model")
      return
   end select

   deallocate(cache)
   allocate(cache)
   allocate(dqdL(3, 3, mol%nat))
   call model%update(mol, error, cache, trans, list=list)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans, list=list, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, list=list, unit=output_unit)
   if (.not. allocated(error)) call model%get_charge_derivs(mol, solver, cache, &
      & error, dqdL=dqdL, list=list, unit=output_unit)
   if (allocated(error)) return

   allocate(nbr(mol%nat, mol%nat), source=.false.)
   allocate(ainv(mol%nat, mol%nat), source=0.0_wp)
   do xat = 1, mol%nat
      nfin = list%inl(xat + 1) - 1
      nlow = findloc(list%nlat(list%inl(xat) + 1:nfin) < xat, .true., dim=1)
      if (nlow > 0) nfin = list%inl(xat) + nlow - 1
      do hat = list%inl(xat), nfin
         bat = list%nlat(hat)
         nbr(bat, xat) = .true.
         nbr(xat, bat) = .true.
         ainv(bat, xat) = cache%ainvlist(hat)
         ainv(xat, bat) = cache%ainvlist(hat)
      end do
   end do
   allocate(dabdr(3, mol%nat, mol%nat), dqdr(3, mol%nat, mol%nat))
   call expand_partial_derivs(mol, list, cache%dabdrlist, dabdr)
   call expand_partial_derivs(mol, list, cache%dqdrlist, dqdr)
   do xat = 1, mol%nat
      do bat = 1, mol%nat
         if (.not. nbr(bat, xat)) dfdrdq(:, xat, bat) = 0.0_wp
      end do
   end do

   ! Factor w = G^T u + B^T A^-1 F u of the charge constraint term
   allocate(fuvec(mol%nat), tvec(mol%nat), wvec(3, mol%nat))
   fuvec(:) = matmul(d2fdq2, cache%uvec)
   call new_trialprod(tprod, cache, list)
   call solver%solve(tprod, fuvec, tvec, error)
   if (allocated(error)) return
   do xat = 1, mol%nat
      wvec(:, xat) = matmul(dfdrdq(:, xat, :), cache%uvec) &
         & + matmul(dabdr(:, xat, :), tvec)
   end do
   if (abs(sphess%weight - dot_product(cache%uvec, fuvec)) > thr &
      & .or. any(abs(sphess%wvec - wvec) > thr)) then
      call test_failed(error, "Charge constraint term of the external Hessian "// &
         & "does not match")
      print "(a)", "diff:"
      print "(3es21.12)", sphess%wvec - wvec
      return
   end if

   ! dp_b/dR_x for the neighbours b of x and the blocks (x, y) of y >= x
   allocate(mvec(3, mol%nat), pvec(3, mol%nat))
   do xat = 1, mol%nat
      mvec(:, :) = 0.0_wp
      pvec(:, :) = 0.0_wp
      do cat = 1, mol%nat
         if (.not. nbr(cat, xat)) cycle
         mvec(:, cat) = dfdrdq(:, xat, cat)
         do bat = 1, mol%nat
            if (nbr(bat, xat)) mvec(:, cat) = mvec(:, cat) &
               & + d2fdq2(cat, bat) * dqdr(:, xat, bat)
         end do
      end do
      do bat = 1, mol%nat
         if (.not. nbr(bat, xat)) cycle
         do cat = 1, mol%nat
            if (nbr(cat, xat)) pvec(:, bat) = pvec(:, bat) &
               & + ainv(bat, cat) * mvec(:, cat)
         end do
      end do

      nfin = list%inl(xat + 1) - 1
      nlow = findloc(list%nlat(list%inl(xat) + 1:nfin) < xat, .true., dim=1)
      if (nlow > 0) nfin = list%inl(xat) + nlow - 1
      do hat = list%inl(xat), nfin
         yat = list%nlat(hat)
         blk(:, :) = 0.0_wp
         do bat = 1, mol%nat
            if (.not. nbr(bat, xat)) cycle
            do ic = 1, 3
               blk(:, ic) = blk(:, ic) + dfdrdq(:, yat, bat) * dqdr(ic, xat, bat) &
                  & + dabdr(:, yat, bat) * pvec(ic, bat)
            end do
         end do
         if (yat == xat) blk(:, :) = 0.5_wp * (blk + transpose(blk))
         if (any(abs(sphess%hesslist(:, :, hat) - blk) > thr)) then
            call test_failed(error, "External Hessian block does not match the "// &
               & "restriction to the neighbours")
            print "(a, 2i6)", "block", xat, yat
            print "(3es21.12)", sphess%hesslist(:, :, hat) - blk
            return
         end if
      end do
   end do

end subroutine test_external_hessian_sparse


!> Partial derivatives of an external test function
subroutine get_external_derivs(mol, qlist, rlist, dfdq, d2fdq2, dfdrdq, qval, rval)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete list of the second derivatives w.r.t. the charges
   type(csr_list), intent(in) :: qlist

   !> Sorted complete list of the mixed derivatives
   type(csr_list), intent(in) :: rlist

   !> Derivative w.r.t. the charges
   real(wp), allocatable, intent(out) :: dfdq(:)

   !> Second derivative w.r.t. the charges
   real(wp), allocatable, intent(out) :: d2fdq2(:, :)

   !> Mixed derivative, dfdrdq(:, x, b) = d2f/dR_x dq_b
   real(wp), allocatable, intent(out) :: dfdrdq(:, :, :)

   !> Second derivative w.r.t. the charges on the upper triangle of qlist
   real(wp), allocatable, intent(out) :: qval(:)

   !> Mixed derivative on rlist
   real(wp), allocatable, intent(out) :: rval(:, :)

   real(wp), parameter :: efield(3) = [0.1_wp, -0.2_wp, 0.3_wp]
   real(wp), parameter :: kpot = 0.05_wp
   integer :: iat, jat, xat, bat, nlow
   integer(i8) :: hat, kat, nfin
   real(wp) :: vec(3), r2

   allocate(dfdq(mol%nat), d2fdq2(mol%nat, mol%nat), dfdrdq(3, mol%nat, mol%nat), &
      & rval(3, size(rlist%nlat)))
   allocate(qval(size(qlist%nlat)), source=0.0_wp)

   do iat = 1, mol%nat
      dfdq(iat) = dot_product(efield, mol%xyz(:, iat)) &
         & + 0.5_wp * kpot * sum(mol%xyz(:, iat)**2)
   end do

   d2fdq2(:, :) = 0.0_wp
   do iat = 1, mol%nat
      nfin = qlist%inl(iat + 1) - 1
      nlow = findloc(qlist%nlat(qlist%inl(iat) + 1:nfin) < iat, .true., dim=1)
      if (nlow > 0) nfin = qlist%inl(iat) + nlow - 1
      do hat = qlist%inl(iat), nfin
         jat = qlist%nlat(hat)
         qval(hat) = 0.1_wp / (1.0_wp + norm2(mol%xyz(:, jat) - mol%xyz(:, iat)))
         d2fdq2(jat, iat) = qval(hat)
         d2fdq2(iat, jat) = qval(hat)
      end do
   end do

   ! Different prefactors for the two entries of a pair
   do xat = 1, mol%nat
      do kat = rlist%inl(xat), rlist%inl(xat + 1) - 1
         bat = rlist%nlat(kat)
         vec(:) = mol%xyz(:, xat) - mol%xyz(:, bat)
         r2 = sum(vec**2)
         if (bat == xat) then
            rval(:, kat) = efield + kpot * mol%xyz(:, xat)
         else if (bat < xat) then
            rval(:, kat) = 0.02_wp * (1.0_wp + 0.1_wp * real(bat, wp)) * vec &
               & / (1.0_wp + r2)
         else
            rval(:, kat) = 0.03_wp * (1.0_wp + 0.1_wp * real(bat, wp)) * vec &
               & / (1.0_wp + r2)
         end if
      end do
   end do
   call expand_partial_derivs(mol, rlist, rval, dfdrdq)

end subroutine get_external_derivs


!> Compressed Hessian with zero blocks on a sorted complete neighbour list
subroutine new_list_hessian(list, hessian)

   !> Sorted complete neighbour list
   type(csr_list), intent(in) :: list

   !> Compressed Hessian
   type(mchrg_hessian), allocatable, intent(out) :: hessian

   allocate(hessian)
   call new_hessian_blocks(hessian, list)

end subroutine new_list_hessian


!> Zero the dense Hessian blocks of pairs outside of the list
subroutine mask_hessian(mol, list, dense)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete neighbour list
   type(csr_list), intent(in) :: list

   !> Dense Hessian
   real(wp), intent(inout) :: dense(:, :)

   integer :: xat, yat, ii, jj
   integer(i8) :: kat
   logical, allocatable :: nbr(:, :)

   allocate(nbr(mol%nat, mol%nat), source=.false.)
   do xat = 1, mol%nat
      do kat = list%inl(xat), list%inl(xat + 1) - 1
         nbr(list%nlat(kat), xat) = .true.
      end do
   end do
   do xat = 1, mol%nat
      ii = 3 * (xat - 1)
      do yat = 1, mol%nat
         if (nbr(yat, xat)) cycle
         jj = 3 * (yat - 1)
         dense(jj+1:jj+3, ii+1:ii+3) = 0.0_wp
      end do
   end do

end subroutine mask_hessian


subroutine test_hexpl_coulomb_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_explicit_hessian(error, mol, model, alpha=1.0_wp, beta=0.0_wp, &
      & nlcutoff=cutoff)

end subroutine test_hexpl_coulomb_mb01


subroutine test_hexpl_en_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "01")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_explicit_hessian(error, mol, model, alpha=0.0_wp, beta=1.0_wp, &
      & nlcutoff=cutoff)

end subroutine test_hexpl_en_mb01


subroutine test_hexpl_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   ! Prefactors of the electrostatic energy
   call test_explicit_hessian(error, mol, model, alpha=0.5_wp, beta=-1.0_wp, &
      & nlcutoff=cutoff)

end subroutine test_hexpl_mb05


subroutine test_hexpl_dfdq_mb06(error)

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
      & nlcutoff=cutoff, pvec=pvec)

end subroutine test_hexpl_dfdq_mb06


subroutine test_hexpl_znooh(error)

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
   call test_explicit_hessian(error, mol, model, alpha=0.5_wp, beta=-1.0_wp, &
      & nlcutoff=cutoff)

end subroutine test_hexpl_znooh


subroutine test_hexpl_sparse_upu23(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "UPU23", "0a")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   ! Short cutoff, the list only holds part of the pairs
   call test_explicit_hessian(error, mol, model, alpha=0.5_wp, beta=-1.0_wp, &
      & nlcutoff=12.0_wp)

end subroutine test_hexpl_sparse_upu23


subroutine test_hexpl_sparse_dfdq_upu23(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: pvec(:)

   integer :: iat

   call get_structure(mol, "UPU23", "0a")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(pvec(mol%nat))
   do iat = 1, mol%nat
      pvec(iat) = 0.1_wp * sum(mol%xyz(:, iat))
   end do
   ! Short cutoff, the list only holds part of the pairs
   call test_explicit_hessian(error, mol, model, alpha=-1.0_wp, beta=1.0_wp, &
      & nlcutoff=12.0_wp, pvec=pvec)

end subroutine test_hexpl_sparse_dfdq_upu23


subroutine test_himpl_list_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_implicit_hessian(error, mol, model, nlcutoff=cutoff)

end subroutine test_himpl_list_mb05


subroutine test_himpl_sparse_list_upu23(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "UPU23", "0a")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   ! Short cutoff, the list only holds part of the pairs
   call test_implicit_hessian(error, mol, model, nlcutoff=12.0_wp)

end subroutine test_himpl_sparse_list_upu23


subroutine test_hess_list_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_hess_list_mb05


subroutine test_hess_list_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_znooh(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_hessian(error, mol, model)

end subroutine test_hess_list_znooh


subroutine test_hext_list_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_external_hessian(error, mol, model)

end subroutine test_hext_list_mb05


subroutine test_qhess_list_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_charge_hessian(error, mol, model)

end subroutine test_qhess_list_mb05


subroutine test_hext_list_znooh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_znooh(mol)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_external_hessian(error, mol, model)

end subroutine test_hext_list_znooh


subroutine test_hext_sparse_list_upu23(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "UPU23", "0a")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   ! The lists of the external derivatives are longer than the neighbour list
   call test_external_hessian_sparse(error, mol, model, nlcutoff=12.0_wp, &
      & ecutoff=16.0_wp)

end subroutine test_hext_sparse_list_upu23


!> Charged ZnOOH molecule
subroutine get_znooh(mol)

   !> Molecular structure data
   type(structure_type), intent(out) :: mol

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

end subroutine get_znooh





subroutine test_eeqbc_g_ice222(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "ICE10", "vi")
   call make_supercell(mol, [2, 2, 2])
   call gen_test_gradient(error, mol, use_wsc=.true.)

end subroutine test_eeqbc_g_ice222


subroutine test_eeqbc_g_mb05_complete(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call gen_test_gradient(error, mol, complete=.true.)

end subroutine test_eeqbc_g_mb05_complete


subroutine test_eeqbc_g_co2_complete(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_gradient(error, mol, complete=.true.)

end subroutine test_eeqbc_g_co2_complete


subroutine test_eeqbc_g_co2_wsc_complete(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_gradient(error, mol, use_wsc=.true., &
      & complete=.true.)

end subroutine test_eeqbc_g_co2_wsc_complete


subroutine test_eeqbc_eg_co2_complete(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call gen_test_external_gradient(error, mol, complete=.true.)

end subroutine test_eeqbc_eg_co2_complete


subroutine test_partial_derivs_co2_images(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call test_partial_derivs(error, mol, model, images=.true.)

end subroutine test_partial_derivs_co2_images

end module test_csrlist
