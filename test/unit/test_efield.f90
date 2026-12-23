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

!> Unit tests for the derivatives of the charge models in an external electric field
module test_efield
   use mctc_csrlist, only : csr_list, distance_screening, new_csr_list, &
      & sort_neighborlist
   use mctc_env, only : wp
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, test_failed
   use mctc_io_structure, only : structure_type, new
   use mstore, only : get_structure
   use multicharge_charge, only : add_charge_gradient, add_charge_hessian, &
      & get_charge_derivatives, get_charges, get_electrostatic_gradient, &
      & get_electrostatic_hessian
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_type, only : get_dqdr_row, mchrg_hessian, mchrg_model_type
   use multicharge_param, only : mchrg_model, new_eeq2019_model, new_eeqbc2025_model
   use multicharge_solver_cg, only : cg_input, cg_solver, new_cg_solver
   use multicharge_solver_direct, only : direct_input, direct_solver, &
      & new_direct_solver
   implicit none
   private

   public :: collect_efield

   !> Tolerance for finite differences of energies and charges
   real(wp), parameter :: thr_num = 1.0e-7_wp

   !> Tolerance for finite differences of gradients
   real(wp), parameter :: thr_hess = 1.0e-6_wp

   !> Tolerance for the comparison of list and dense results
   real(wp), parameter :: thr_list = 1.0e-9_wp

   !> Neighbour list cutoff
   real(wp), parameter :: cutoff = 37.0_wp

   !> External electric field with components along every axis
   real(wp), parameter :: efield(3) = [0.02_wp, -0.03_wp, 0.01_wp]

   integer, parameter :: num_tri(3) = [30, 8, 1]
   real(wp), parameter :: xyz_tri(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3])
   real(wp), parameter :: lat_3d(3, 3) = reshape([ &
      & 5.1_wp, 0.0_wp, 0.0_wp, &
      & 0.4_wp, 6.2_wp, 0.0_wp, &
      & 0.2_wp, 0.7_wp, 7.1_wp], [3, 3])
   real(wp), parameter :: lat_slab(3, 3) = reshape([ &
      & 5.2_wp,  0.1_wp, 0.3_wp, &
      & 0.0_wp,  0.0_wp, 0.0_wp, &
      & 0.5_wp, -0.2_wp, 6.1_wp], [3, 3])


contains


!> Collect all exported unit tests
subroutine collect_efield(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("eeq-gradient", test_eeq_gradient), &
      & new_unittest("eeq-gradient-2d", test_eeq_gradient_2d), &
      & new_unittest("eeq-gradient-3d", test_eeq_gradient_3d), &
      & new_unittest("eeqbc-gradient", test_eeqbc_gradient), &
      & new_unittest("eeqbc-gradient-2d", test_eeqbc_gradient_2d), &
      & new_unittest("eeqbc-gradient-3d", test_eeqbc_gradient_3d), &
      & new_unittest("eeqbc-list", test_eeqbc_list), &
      & new_unittest("eeqbc-list-co2", test_eeqbc_list_co2), &
      & new_unittest("eeq-hessian", test_eeq_hessian), &
      & new_unittest("eeq-hessian-2d", test_eeq_hessian_2d), &
      & new_unittest("eeq-hessian-3d", test_eeq_hessian_3d), &
      & new_unittest("eeqbc-hessian", test_eeqbc_hessian), &
      & new_unittest("eeqbc-hessian-2d", test_eeqbc_hessian_2d), &
      & new_unittest("eeqbc-hessian-3d", test_eeqbc_hessian_3d), &
      & new_unittest("eeqbc-hessian-list", test_eeqbc_hessian_list), &
      & new_unittest("eeqbc-hessian-list-co2", test_eeqbc_hessian_list_co2), &
      & new_unittest("field-of-last-solve", test_field_of_last_solve) &
      & ]

end subroutine collect_efield


!> Cell with three atoms, periodic along the given directions
subroutine get_cell(mol, periodic, charge)

   !> Molecular structure data
   type(structure_type), intent(out) :: mol

   !> Periodic directions
   logical, intent(in) :: periodic(3)

   !> Total charge, the EEQ stress is only defined for neutral cells
   real(wp), intent(in) :: charge

   if (all(periodic)) then
      call new(mol, num_tri, xyz_tri, charge=charge, lattice=lat_3d, &
         & periodic=periodic)
   else
      call new(mol, num_tri, xyz_tri, charge=charge, lattice=lat_slab, &
         & periodic=periodic)
   end if

end subroutine get_cell


!> Construct the requested charge model
subroutine get_model(mol, model_id, model, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Identifier of the charge model
   integer, intent(in) :: model_id

   !> Electronegativity equilibration model
   class(mchrg_model_type), allocatable, intent(out) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   if (model_id == mchrg_model%eeq2019) then
      call new_eeq2019_model(mol, model, error)
   else
      call new_eeqbc2025_model(mol, model, error)
   end if

end subroutine get_model


!> Report the largest deviation between two sets of values
subroutine check_values(error, label, actual, expected, tol)

   !> Error handling
   type(error_type), allocatable, intent(inout) :: error

   !> Name of the compared quantity
   character(len=*), intent(in) :: label

   !> Values to check
   real(wp), intent(in) :: actual(:)

   !> Reference values
   real(wp), intent(in) :: expected(:)

   !> Tolerance of the comparison
   real(wp), intent(in) :: tol

   character(len=100) :: message

   if (allocated(error)) return
   if (maxval(abs(actual - expected)) > tol) then
      write(message, "(a, es12.4)") label//" differs from the reference: ", &
         & maxval(abs(actual - expected))
      call test_failed(error, trim(message))
   end if

end subroutine check_values


!> Shift a coordinate or, for iat = 0, apply the strain eps(ic, jc)
subroutine displace(mol, ref, ic, jc, iat, step)

   !> Displaced structure
   type(structure_type), intent(inout) :: mol

   !> Reference structure
   type(structure_type), intent(in) :: ref

   !> Cartesian direction, first index of the strain
   integer, intent(in) :: ic

   !> Second index of the strain
   integer, intent(in) :: jc

   !> Displaced atom
   integer, intent(in) :: iat

   !> Size of the displacement
   real(wp), intent(in) :: step

   mol%xyz(:, :) = ref%xyz
   mol%lattice = ref%lattice
   if (iat > 0) then
      mol%xyz(ic, iat) = ref%xyz(ic, iat) + step
   else
      mol%xyz(ic, :) = ref%xyz(ic, :) + step * ref%xyz(jc, :)
      if (any(ref%periodic)) then
         mol%lattice(ic, :) = ref%lattice(ic, :) + step * ref%lattice(jc, :)
      end if
   end if

end subroutine displace


!> Check the energy gradient, the charge derivatives, and the gradient of a
!> function of the charges against central differences
subroutine check_gradient(error, mol, model_id)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Identifier of the charge model
   integer, intent(in) :: model_id

   real(wp), parameter :: step = 1.0e-5_wp
   class(mchrg_model_type), allocatable :: model
   type(structure_type) :: moved
   integer :: iat, ic, jc
   real(wp) :: sigma(3, 3), numsigma(3, 3), dfdL(3, 3)
   real(wp), allocatable :: gradient(:, :), numgrad(:, :), dfdr(:, :), weights(:)
   real(wp), allocatable :: ep(:), em(:), qp(:), qm(:)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :), numdr(:, :, :), numdL(:, :, :)

   call get_model(mol, model_id, model, error)
   if (allocated(error)) return

   allocate(gradient(3, mol%nat), dfdr(3, mol%nat), source=0.0_wp)
   allocate(numgrad(3, mol%nat), ep(mol%nat), em(mol%nat), qp(mol%nat), qm(mol%nat))
   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   allocate(numdr(3, mol%nat, mol%nat), numdL(3, 3, mol%nat))
   weights = [(sin(real(2 * iat, wp)), iat = 1, mol%nat)]
   sigma(:, :) = 0.0_wp
   dfdL(:, :) = 0.0_wp

   call get_electrostatic_gradient(model, mol, error, gradient, sigma, efield=efield)
   if (allocated(error)) return

   call get_charge_derivatives(model, mol, error, dqdr=dqdr, dqdL=dqdL, &
      & efield=efield)
   if (allocated(error)) return

   call add_charge_gradient(model, mol, error, weights, dfdr, dfdL, efield=efield)
   if (allocated(error)) return

   moved = mol
   do iat = 0, mol%nat
      do ic = 1, 3
         do jc = 1, merge(3, 1, iat == 0)
            ep(:) = 0.0_wp
            em(:) = 0.0_wp
            call displace(moved, mol, ic, jc, iat, step)
            call get_charges(model, moved, error, qp, energy=ep, efield=efield)
            if (allocated(error)) return

            call displace(moved, mol, ic, jc, iat, -step)
            call get_charges(model, moved, error, qm, energy=em, efield=efield)
            if (allocated(error)) return

            if (iat == 0) then
               numsigma(ic, jc) = 0.5_wp * sum(ep - em) / step
               numdL(ic, jc, :) = 0.5_wp * (qp - qm) / step
            else
               numgrad(ic, iat) = 0.5_wp * sum(ep - em) / step
               numdr(ic, iat, :) = 0.5_wp * (qp - qm) / step
            end if
         end do
      end do
   end do

   call check_values(error, "Gradient", [gradient], [numgrad], thr_num)
   call check_values(error, "Virial", [sigma], [numsigma], thr_num)
   call check_values(error, "Charge derivative", [dqdr], [numdr], thr_num)
   call check_values(error, "Charge strain derivative", [dqdL], [numdL], thr_num)
   call check_values(error, "External gradient", [dfdr], &
      & matmul(reshape(numdr, [3 * mol%nat, mol%nat]), weights), thr_num)
   call check_values(error, "External virial", [dfdL], &
      & matmul(reshape(numdL, [9, mol%nat]), weights), thr_num)

end subroutine check_gradient


!> Check all first derivatives on a complete list against the dense ones
subroutine check_list(error, mol)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   type(csr_list) :: list
   type(distance_screening) :: screen
   integer :: iat
   real(wp) :: sigma(3, 3), refsigma(3, 3), dfdL(3, 3), refdL(3, 3)
   real(wp), allocatable :: gradient(:, :), refgrad(:, :), dfdr(:, :), refdr(:, :)
   real(wp), allocatable :: weights(:), qvec(:), refq(:), energy(:), refe(:)
   real(wp), allocatable :: row(:, :), dqdL(:, :, :), refdqdr(:, :, :), refdqdL(:, :, :)

   call get_model(mol, mchrg_model%eeqbc2025, model, error)
   if (allocated(error)) return

   allocate(gradient(3, mol%nat), refgrad(3, mol%nat), dfdr(3, mol%nat), &
      & refdr(3, mol%nat), energy(mol%nat), refe(mol%nat), source=0.0_wp)
   allocate(qvec(mol%nat), refq(mol%nat), row(3, mol%nat), dqdL(3, 3, mol%nat))
   allocate(refdqdr(3, mol%nat, mol%nat), refdqdL(3, 3, mol%nat))
   weights = [(sin(real(2 * iat, wp)), iat = 1, mol%nat)]
   sigma(:, :) = 0.0_wp
   refsigma(:, :) = 0.0_wp
   dfdL(:, :) = 0.0_wp
   refdL(:, :) = 0.0_wp

   call get_electrostatic_gradient(model, mol, error, refgrad, refsigma, &
      & energy=refe, qvec=refq, efield=efield)
   if (allocated(error)) return

   call add_charge_gradient(model, mol, error, weights, refdr, refdL, efield=efield)
   if (allocated(error)) return

   call get_charge_derivatives(model, mol, error, dqdr=refdqdr, dqdL=refdqdL, &
      & efield=efield)
   if (allocated(error)) return

   call new_csr_list(list, screen, mol, error, cutoff=cutoff, complete=.true.)
   if (allocated(error)) return

   call sort_neighborlist(list)

   call get_electrostatic_gradient(model, mol, error, gradient, sigma, &
      & energy=energy, qvec=qvec, list=list, efield=efield, cache=cache)
   if (allocated(error)) return

   call add_charge_gradient(model, mol, error, weights, dfdr, dfdL, list=list, &
      & cache=cache)
   if (allocated(error)) return

   call get_charge_derivatives(model, mol, error, dqdL=dqdL, list=list, cache=cache)
   if (allocated(error)) return

   call check_values(error, "Energy", energy, refe, thr_list)
   call check_values(error, "Charges", qvec, refq, thr_list)
   call check_values(error, "Gradient", [gradient], [refgrad], thr_list)
   call check_values(error, "Virial", [sigma], [refsigma], thr_list)
   call check_values(error, "External gradient", [dfdr], [refdr], thr_list)
   call check_values(error, "External virial", [dfdL], [refdL], thr_list)
   call check_values(error, "Charge strain derivative", [dqdL], [refdqdL], thr_list)
   do iat = 1, mol%nat
      call get_dqdr_row(cache, list, iat, row)
      call check_values(error, "Charge derivative", [row], [refdqdr(:, :, iat)], &
         & thr_list)
   end do

end subroutine check_list


!> Check the Hessians of the energy and of a function of the charges against
!> central differences of their gradients
subroutine check_hessian(error, mol, model_id)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Identifier of the charge model
   integer, intent(in) :: model_id

   real(wp), parameter :: step = 1.0e-5_wp
   class(mchrg_model_type), allocatable :: model
   type(structure_type) :: moved
   integer :: iat, ic, jc, ndim, col, side
   real(wp) :: dsigmadL(3, 3, 3, 3), numdsigmadL(3, 3, 3, 3), sigma(3, 3)
   real(wp) :: extdsigmadL(3, 3, 3, 3), numextdsigmadL(3, 3, 3, 3)
   real(wp), allocatable :: hessian(:, :), numhess(:, :), exthess(:, :)
   real(wp), allocatable :: numexthess(:, :), gradient(:, :), weights(:)

   call get_model(mol, model_id, model, error)
   if (allocated(error)) return

   ndim = 3 * mol%nat
   allocate(hessian(ndim, ndim), numhess(ndim, ndim), exthess(ndim, ndim), &
      & numexthess(ndim, ndim), gradient(3, mol%nat), source=0.0_wp)
   weights = [(sin(real(2 * iat, wp)), iat = 1, mol%nat)]

   ! Hessian of the electrostatic energy
   dsigmadL(:, :, :, :) = 0.0_wp
   call get_electrostatic_hessian(model, mol, error, hessian, dsigmadL, efield=efield)
   if (allocated(error)) return

   ! Hessian of a function of the charges
   extdsigmadL(:, :, :, :) = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, exthess, extdsigmadL, &
      & efield=efield)
   if (allocated(error)) return

   ! Central differences w.r.t. the strain (iat = 0) and the positions
   numdsigmadL(:, :, :, :) = 0.0_wp
   numextdsigmadL(:, :, :, :) = 0.0_wp
   moved = mol
   do iat = 0, mol%nat
      do ic = 1, 3
         do jc = 1, merge(3, 1, iat == 0)
            do side = -1, 1, 2
               call displace(moved, mol, ic, jc, iat, side * step)
               col = 3 * (iat - 1) + ic

               gradient(:, :) = 0.0_wp
               sigma(:, :) = 0.0_wp
               call get_electrostatic_gradient(model, moved, error, gradient, sigma, &
                  & efield=efield)
               if (allocated(error)) return

               if (iat == 0) then
                  numdsigmadL(:, :, ic, jc) = numdsigmadL(:, :, ic, jc) &
                     & + side * 0.5_wp * sigma / step
               else
                  numhess(:, col) = numhess(:, col) + side * 0.5_wp * [gradient] / step
               end if

               gradient(:, :) = 0.0_wp
               sigma(:, :) = 0.0_wp
               call add_charge_gradient(model, moved, error, weights, gradient, sigma, &
                  & efield=efield)
               if (allocated(error)) return

               if (iat == 0) then
                  numextdsigmadL(:, :, ic, jc) = numextdsigmadL(:, :, ic, jc) &
                     & + side * 0.5_wp * sigma / step
               else
                  numexthess(:, col) = numexthess(:, col) &
                     & + side * 0.5_wp * [gradient] / step
               end if
            end do
         end do
      end do
   end do

   call check_values(error, "Hessian", [hessian], [numhess], thr_hess)
   call check_values(error, "Strain derivative", [dsigmadL], [numdsigmadL], thr_hess)
   call check_values(error, "External Hessian", [exthess], [numexthess], thr_hess)
   call check_values(error, "External strain derivative", [extdsigmadL], &
      & [numextdsigmadL], thr_hess)

end subroutine check_hessian


!> EEQ first derivatives of a molecule in the field
subroutine test_eeq_gradient(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call check_gradient(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_gradient


!> EEQ first derivatives of a neutral slab in the field
subroutine test_eeq_gradient_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .false., .true.], charge=0.0_wp)
   call check_gradient(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_gradient_2d


!> EEQ first derivatives of a neutral 3D cell in the field
subroutine test_eeq_gradient_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .true., .true.], charge=0.0_wp)
   call check_gradient(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_gradient_3d


!> EEQBC first derivatives of a molecule in the field
subroutine test_eeqbc_gradient(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call check_gradient(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_gradient


!> EEQBC first derivatives of a charged slab in the field
subroutine test_eeqbc_gradient_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .false., .true.], charge=1.0_wp)
   call check_gradient(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_gradient_2d


!> EEQBC first derivatives of a charged 3D cell in the field
subroutine test_eeqbc_gradient_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .true., .true.], charge=1.0_wp)
   call check_gradient(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_gradient_3d


!> EEQBC first derivatives of a molecule in the field on a neighbour list
subroutine test_eeqbc_list(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call check_list(error, mol)

end subroutine test_eeqbc_list


!> EEQBC first derivatives of a crystal in the field on a neighbour list
subroutine test_eeqbc_list_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call check_list(error, mol)

end subroutine test_eeqbc_list_co2


!> EEQ Hessians of a molecule in the field
subroutine test_eeq_hessian(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_hessian


!> EEQ Hessians of a neutral slab in the field
subroutine test_eeq_hessian_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .false., .true.], charge=0.0_wp)
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_hessian_2d


!> EEQ Hessians of a neutral 3D cell in the field
subroutine test_eeq_hessian_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .true., .true.], charge=0.0_wp)
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_hessian_3d


!> EEQBC Hessians of a molecule in the field
subroutine test_eeqbc_hessian(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_hessian


!> EEQBC Hessians of a charged slab in the field
subroutine test_eeqbc_hessian_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .false., .true.], charge=1.0_wp)
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_hessian_2d


!> EEQBC Hessians of a charged 3D cell in the field
subroutine test_eeqbc_hessian_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_cell(mol, [.true., .true., .true.], charge=1.0_wp)
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_hessian_3d


!> EEQBC Hessians of a molecule in the field on a list
subroutine test_eeqbc_hessian_list(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "05")
   call check_hessian_list(error, mol)

end subroutine test_eeqbc_hessian_list


!> EEQBC Hessians of a crystal in the field on a list
subroutine test_eeqbc_hessian_list_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "CO2")
   call check_hessian_list(error, mol)

end subroutine test_eeqbc_hessian_list_co2


!> Compare EEQBC Hessians in the field on a list against the dense ones
subroutine check_hessian_list(error, mol)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   class(mchrg_model_type), allocatable :: model
   type(cg_solver) :: solver
   type(csr_list) :: list
   type(distance_screening) :: screen
   type(mchrg_hessian) :: blocks
   integer :: iat, ndim
   real(wp) :: dsigmadL(3, 3, 3, 3), dsigmadL_ref(3, 3, 3, 3)
   real(wp), allocatable :: hessian(:, :), refhess(:, :), weights(:)

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call new_cg_solver(solver, cg_input(cgtol=1.0e-13_wp, invtol=1.0e-13_wp), error)
   if (allocated(error)) return

   call new_csr_list(list, screen, mol, error, cutoff=cutoff, complete=.true.)
   if (allocated(error)) return

   call sort_neighborlist(list)

   ndim = 3 * mol%nat
   allocate(hessian(ndim, ndim), refhess(ndim, ndim))
   weights = [(sin(real(2 * iat, wp)), iat = 1, mol%nat)]

   dsigmadL(:, :, :, :) = 0.0_wp
   dsigmadL_ref(:, :, :, :) = 0.0_wp
   call get_electrostatic_hessian(model, mol, error, refhess, dsigmadL_ref, efield=efield)
   if (allocated(error)) return

   call get_electrostatic_hessian(model, mol, error, blocks, dsigmadL, list, &
      & solver=solver, efield=efield)
   if (allocated(error)) return

   call blocks%expand(hessian)
   call check_values(error, "Hessian", [hessian], [refhess], thr_list)
   call check_values(error, "Strain derivative", [dsigmadL], [dsigmadL_ref], thr_list)
   if (allocated(error)) return

   refhess(:, :) = 0.0_wp
   dsigmadL(:, :, :, :) = 0.0_wp
   dsigmadL_ref(:, :, :, :) = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, refhess, dsigmadL_ref, &
      & efield=efield)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, error, weights, blocks, dsigmadL, list, &
      & solver=solver, efield=efield)
   if (allocated(error)) return

   call blocks%expand(hessian)
   call check_values(error, "External Hessian", [hessian], [refhess], thr_list)
   call check_values(error, "External strain derivative", [dsigmadL], [dsigmadL_ref], &
      & thr_list)

end subroutine check_hessian_list


!> The derivatives use the field of the last solve in the cache
subroutine test_field_of_last_solve(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(direct_solver) :: solver
   type(mchrg_cache) :: cache
   real(wp) :: sigma(3, 3), refsigma(3, 3)
   real(wp), allocatable :: gradient(:, :), refgrad(:, :)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call new_direct_solver(solver, direct_input())
   allocate(gradient(3, mol%nat), refgrad(3, mol%nat), source=0.0_wp)
   sigma(:, :) = 0.0_wp
   refsigma(:, :) = 0.0_wp
   call get_electrostatic_gradient(model, mol, error, refgrad, refsigma)
   if (allocated(error)) return

   ! A solve with a field must not leave it to the next solve without one
   call get_electrostatic_gradient(model, mol, error, gradient, sigma, &
      & efield=efield, cache=cache)
   if (allocated(error)) return

   call model%solve(mol, solver, cache, error)
   if (allocated(error)) return

   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%get_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return

   call check_values(error, "Gradient", [gradient], [refgrad], thr_list)
   call check_values(error, "Virial", [sigma], [refsigma], thr_list)
   if (allocated(error)) return

   call cache%reset
   if (allocated(cache%vrhs) .or. allocated(cache%cn)) then
      call test_failed(error, "Cache still holds results after its reset")
   end if

end subroutine test_field_of_last_solve


end module test_efield
