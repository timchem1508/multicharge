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

!> @file multicharge/charge.f90
!> High-level API routines for charge models (new per-quantity API and legacy HEAD API)

!> High-level interface to the charge models
module multicharge_charge
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_env, only : error_type, fatal_error, wp
   use mctc_io, only : structure_type
   use mctc_csrlist, only : csr_list
   use multicharge_hessian, only : mchrg_hessian
   use multicharge_model_type, only : mchrg_model_type
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_eeqbc, only : eeqbc_model
   use multicharge_solver_type, only : mchrg_solver_type
   use multicharge_solver_cg, only : cg_solver, new_cg_solver, cg_input
   use multicharge_solver_direct, only : direct_solver, new_direct_solver, direct_input
   use multicharge_param, only : new_eeq2019_model, new_eeqbc2025_model
   implicit none
   private

   public :: cache_container
   public :: get_charges, get_charges_legacy, get_eeq_charges, get_eeqbc_charges, &
      & get_electrostatic_gradient, get_charge_derivatives, add_charge_gradient, &
      & add_charge_hessian, add_charge_hessian_legacy, get_electrostatic_hessian

   !> Legacy cache container for grimme-lab multicharge HEAD API compatibility
   type :: cache_container

      !> Underlying charge model cache
      type(mchrg_cache) :: cache

      !> Optional charge-response data, refreshed by legacy get_charges
      real(wp), allocatable :: qvec(:), ainv(:, :), dqdr(:, :, :)
   end type cache_container

   !> Atomic partial charges and optional energy/derivatives (new and legacy HEAD)
   interface get_charges
      module procedure :: get_charges_new
      module procedure :: get_charges_cache_legacy
   end interface get_charges

   !> Analytical Hessian of the electrostatic energy (dense or on a neighborlist)
   interface get_electrostatic_hessian
      module procedure :: get_electrostatic_hessian_dense_api
      module procedure :: get_electrostatic_hessian_list_api
   end interface get_electrostatic_hessian

   !> Add the Hessian of an external function of the charges (legacy HEAD, dense, or list)
   interface add_charge_hessian
      module procedure :: add_charge_hessian_legacy
      module procedure :: add_charge_hessian_dense
      module procedure :: add_charge_hessian_list
   end interface add_charge_hessian


contains


!> Select a caller-supplied solver or construct an appropriate default solver
subroutine resolve_solver(active_solver, use_nlist, error, solver, cache)

   !> Resolved solver instance
   class(mchrg_solver_type), allocatable, intent(out) :: active_solver

   !> Whether a neighborlist is used
   logical, intent(in) :: use_nlist

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional caller-supplied solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional existing cache used to match CG vs direct solver automatically
   type(mchrg_cache), intent(in), optional :: cache

   logical :: prefer_cg
   type(cg_solver), allocatable :: cg
   type(direct_solver), allocatable :: direct

   if (present(solver)) then
      allocate(active_solver, source=solver)
      return
   end if

   prefer_cg = use_nlist
   if (.not. prefer_cg .and. present(cache)) then
      prefer_cg = allocated(cache%uvec)
   end if

   if (prefer_cg) then
      allocate(cg)
      call new_cg_solver(cg, cg_input(), error)
      if (allocated(error)) return

      call move_alloc(cg, active_solver)
   else
      allocate(direct)
      call new_direct_solver(direct, direct_input())
      call move_alloc(direct, active_solver)
   end if

end subroutine resolve_solver


!> Update the cache unless it already holds the quantities of the structure
subroutine prepare_cache(mchrg_model, mol, error, cache, qcp, list)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Charge model cache
   type(mchrg_cache), intent(inout) :: cache

   !> Whether the derivatives for the charge response are required
   logical, intent(in) :: qcp

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), optional :: list

   logical :: updated
   real(wp), allocatable :: trans(:, :)

   updated = allocated(cache%cn) .and. allocated(cache%trans)
   if (updated .and. qcp) then
      if (present(list)) then
         updated = allocated(cache%dcndrlist)
      else
         updated = allocated(cache%dcndr)
      end if
   end if
   if (updated) return

   call mchrg_model%get_trans(mol, trans, error, list)
   if (allocated(error)) return

   call mchrg_model%update(mol, error, cache, trans, qcp=qcp, list=list)

end subroutine prepare_cache


!> Check whether the cache already holds a solved system matching dense/list mode
pure function cache_has_solve(cache, use_nlist) result(has_solve)

   !> Charge model cache
   type(mchrg_cache), intent(in) :: cache

   !> Whether a neighborlist representation is required
   logical, intent(in) :: use_nlist

   !> True when charges and coefficient matrix are already in the cache
   logical :: has_solve

   if (.not. allocated(cache%vrhs)) then
      has_solve = .false.
   else if (use_nlist) then
      has_solve = allocated(cache%alist)
   else
      has_solve = allocated(cache%amat)
   end if

end function cache_has_solve


!> Classical electronegativity equilibration charges (and optional energy/derivatives)
subroutine get_charges_new(mchrg_model, mol, error, qvec, dqdr, dqdL, energy, &
   & list, efield, cache, solver, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Optional derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Optional derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Optional atomic electrostatic energies, added to
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional sorted neighborlist (complete when requesting charge derivatives)
   type(csr_list), intent(in), optional :: list

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   logical :: qderiv, need_solve
   integer :: print_unit

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   qderiv = present(dqdr) .or. present(dqdL)
   if (present(list)) then
      if (qderiv .and. .not. list%complete) then
         call fatal_error(error, "Neighborlist must be sorted and complete "//&
            & "when computing charge gradients")
         return
      end if
   end if

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, present(list), error, solver, work)
   if (allocated(error)) return

   need_solve = .not. cache_has_solve(work, present(list)) .or. present(energy)
   if (need_solve) then
      call prepare_cache(mchrg_model, mol, error, work, qcp=.false., list=list)
      if (allocated(error)) return

      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, list=list, efield=efield, unit=print_unit, &
         & verbosity=verbosity)
      if (allocated(error)) return
   else
      qvec(:) = work%vrhs(:mol%nat)
   end if

   if (.not. qderiv) return

   call prepare_cache(mchrg_model, mol, error, work, qcp=.true., list=list)
   if (allocated(error)) return

   call mchrg_model%get_charge_derivs(mol, active_solver, work, error, &
      & dqdr=dqdr, dqdL=dqdL, list=list, unit=print_unit, verbosity=verbosity)

end subroutine get_charges_new


!> Generic dispatch overload for legacy get_charges with cache_container
subroutine get_charges_cache_legacy(mchrg_model, mol, error, qvec, dqdr, dqdL, &
   & cache)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Retained charge-response container for legacy add_charge_hessian
   type(cache_container), intent(inout) :: cache

   call get_charges_legacy(mchrg_model, mol, error, qvec, dqdr, dqdL, cache)

end subroutine get_charges_cache_legacy


!> Legacy get_charges matching grimme-lab multicharge HEAD
subroutine get_charges_legacy(mchrg_model, mol, error, qvec, dqdr, dqdL, cache)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Retain the solution and Cartesian response for legacy add_charge_hessian
   type(cache_container), intent(inout), optional :: cache

   logical :: grad
   type(mchrg_cache) :: work
   type(cache_container) :: empty_cache
   type(direct_solver) :: solver
   real(wp), allocatable :: trans(:, :)

   grad = (present(dqdr) .and. present(dqdL)) .or. present(cache)

   call new_direct_solver(solver, direct_input())

   call mchrg_model%get_trans(mol, trans, error)
   if (allocated(error)) return

   call mchrg_model%update(mol, error, work, trans, qcp=grad)
   if (allocated(error)) return

   call mchrg_model%solve(mol, solver, work, error, qvec=qvec)
   if (allocated(error)) return

   if (grad) then
      if (present(cache)) then
         cache = empty_cache
         allocate(cache%dqdr(3, mol%nat, mol%nat))
         call mchrg_model%get_charge_derivs(mol, solver, work, error, &
            & dqdr=cache%dqdr, dqdL=dqdL)
         if (allocated(error)) return

         if (present(dqdr)) dqdr(:, :, :) = cache%dqdr
         cache%qvec = work%vrhs
         cache%ainv = work%ainv
         cache%cache = work
      else
         call mchrg_model%get_charge_derivs(mol, solver, work, error, &
            & dqdr=dqdr, dqdL=dqdL)
         if (allocated(error)) return
      end if
   end if

end subroutine get_charges_legacy


!> Electrostatic energy gradient and virial (reuses cached solve when available)
subroutine get_electrostatic_gradient(mchrg_model, mol, error, gradient, sigma, &
   & energy, qvec, solver, list, efield, cache, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Electrostatic energy gradient, added to
   real(wp), intent(inout), contiguous :: gradient(:, :)

   !> Electrostatic energy virial, added to
   real(wp), intent(inout), contiguous :: sigma(:, :)

   !> Optional atomic electrostatic energies, added to
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional atomic partial charges
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional sorted neighborlist
   type(csr_list), intent(in), optional :: list

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   integer :: print_unit
   logical :: need_solve

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   need_solve = .not. allocated(work%vrhs) .or. present(energy)
   if (need_solve) then
      call resolve_solver(active_solver, present(list), error, solver, work)
      if (allocated(error)) return

      call prepare_cache(mchrg_model, mol, error, work, qcp=.false., list=list)
      if (allocated(error)) return

      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, list=list, efield=efield, unit=print_unit, &
         & verbosity=verbosity)
      if (allocated(error)) return
   else if (present(qvec)) then
      qvec(:) = work%vrhs(:mol%nat)
   end if

   call mchrg_model%get_electrostatic_gradient(mol, work, error, gradient, &
      & sigma, list=list, unit=print_unit, verbosity=verbosity)

end subroutine get_electrostatic_gradient


!> Derivatives of atomic partial charges w.r.t. positions and strain
subroutine get_charge_derivatives(mchrg_model, mol, error, dqdr, dqdL, &
   & dqdrlist, dlambdadr, qvec, solver, list, efield, cache, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional charge derivatives w.r.t. positions, dense matrices only
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Optional charge derivatives w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Optional compressed charge derivatives w.r.t. positions on a neighborlist
   real(wp), allocatable, intent(out), optional :: dqdrlist(:, :)

   !> Optional position derivatives of the Lagrange multiplier on a neighborlist
   real(wp), allocatable, intent(out), optional :: dlambdadr(:, :)

   !> Optional atomic partial charges
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional sorted complete neighborlist
   type(csr_list), intent(in), optional :: list

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   integer :: print_unit

   if (present(list)) then
      if (.not. list%complete) then
         call fatal_error(error, "Neighborlist must be sorted and complete "//&
            & "when computing charge derivatives")
         return
      end if
   end if

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, present(list), error, solver, work)
   if (allocated(error)) return

   if (.not. cache_has_solve(work, present(list))) then
      call prepare_cache(mchrg_model, mol, error, work, qcp=.false., list=list)
      if (allocated(error)) return

      call mchrg_model%solve(mol, active_solver, work, error, qvec=qvec, &
         & list=list, efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   else if (present(qvec)) then
      qvec(:) = work%vrhs(:mol%nat)
   end if

   call prepare_cache(mchrg_model, mol, error, work, qcp=.true., list=list)
   if (allocated(error)) return

   call mchrg_model%get_charge_derivs(mol, active_solver, work, error, &
      & dqdr=dqdr, dqdL=dqdL, dqdrlist=dqdrlist, dlambdadr=dlambdadr, &
      & list=list, unit=print_unit, verbosity=verbosity)

end subroutine get_charge_derivatives


!> Add the adjoint gradient of an external function of the charges
subroutine add_charge_gradient(mchrg_model, mol, error, dfdq, dfdr, dfdL, &
   & solver, list, efield, cache, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external objective w.r.t. atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> External gradient w.r.t. atomic positions, added to
   real(wp), intent(inout) :: dfdr(:, :)

   !> External gradient w.r.t. strain deformations, added to
   real(wp), intent(inout) :: dfdL(:, :)

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional sorted neighborlist
   type(csr_list), intent(in), optional :: list

   !> Optional external electric field (used if solving fresh)
   real(wp), intent(in), optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   integer :: print_unit

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, present(list), error, solver, work)
   if (allocated(error)) return

   if (.not. cache_has_solve(work, present(list))) then
      call prepare_cache(mchrg_model, mol, error, work, qcp=.false., list=list)
      if (allocated(error)) return

      call mchrg_model%solve(mol, active_solver, work, error, list=list, &
         & efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   end if

   call mchrg_model%get_external_gradient(mol, active_solver, work, error, &
      & dfdq, dfdr, dfdL, list=list, unit=print_unit, verbosity=verbosity)

end subroutine add_charge_gradient


!> Analytical Hessian of the electrostatic energy (dense)
subroutine get_electrostatic_hessian_dense_api(mchrg_model, mol, error, hessian, &
   & dsigmadL, energy, qvec, gradient, sigma, solver, efield, cache, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular nuclear Hessian of shape (3*nat, 3*nat)
   real(wp), intent(out) :: hessian(:, :)

   !> Strain derivative dsigma_ab/deps_cd of the virial (3, 3, 3, 3)
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Optional atomic electrostatic energies, added to
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional atomic partial charges
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional electrostatic energy gradient, added to
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional electrostatic energy virial, added to
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   integer :: print_unit
   logical :: need_solve

   if (present(gradient) .neqv. present(sigma)) then
      call fatal_error(error, "gradient and sigma must be passed together")
      return
   end if

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, .false., error, solver, work)
   if (allocated(error)) return

   call prepare_cache(mchrg_model, mol, error, work, qcp=.true.)
   if (allocated(error)) return

   need_solve = .not. cache_has_solve(work, .false.) .or. present(energy)
   if (need_solve) then
      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   else if (present(qvec)) then
      qvec(:) = work%vrhs(:mol%nat)
   end if

   call mchrg_model%get_electrostatic_hessian(mol, active_solver, work, error, &
      & hessian, dsigmadL, gradient=gradient, sigma=sigma, unit=print_unit, &
      & verbosity=verbosity)

end subroutine get_electrostatic_hessian_dense_api


!> Analytical Hessian of the electrostatic energy on a neighborlist (complete or half)
subroutine get_electrostatic_hessian_list_api(mchrg_model, mol, error, hessian, &
   & dsigmadL, list, half, energy, qvec, gradient, sigma, solver, efield, cache, &
   & unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Compressed nuclear Hessian
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial (3, 3, 3, 3)
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Sorted complete neighborlist
   type(csr_list), intent(in), target :: list

   !> Optional sorted half list holding the cache pair arrays and Hessian blocks
   type(csr_list), intent(in), optional, target :: half

   !> Optional atomic electrostatic energies, added to
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional atomic partial charges
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional electrostatic energy gradient, added to
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional electrostatic energy virial, added to
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional linear solver (defaults to CG with neighborlist)
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   type(csr_list), pointer :: ulist
   integer :: print_unit
   logical :: need_solve

   if (present(gradient) .neqv. present(sigma)) then
      call fatal_error(error, "gradient and sigma must be passed together")
      return
   end if

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(half)) then
      ulist => half
   else
      ulist => list
   end if

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, .true., error, solver, work)
   if (allocated(error)) return

   call prepare_cache(mchrg_model, mol, error, work, qcp=.true., list=ulist)
   if (allocated(error)) return

   need_solve = .not. cache_has_solve(work, .true.) .or. present(energy)
   if (need_solve) then
      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, list=ulist, efield=efield, unit=print_unit, &
         & verbosity=verbosity)
      if (allocated(error)) return
   else if (present(qvec)) then
      qvec(:) = work%vrhs(:mol%nat)
   end if

   call mchrg_model%get_electrostatic_hessian(mol, active_solver, work, error, &
      & hessian, dsigmadL, list, half=half, gradient=gradient, sigma=sigma, &
      & unit=print_unit, verbosity=verbosity)

end subroutine get_electrostatic_hessian_list_api


!> Legacy add_charge_hessian matching grimme-lab multicharge HEAD
subroutine add_charge_hessian_legacy(mchrg_model, mol, error, weights, hessian, &
   & cache)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Weights of the atomic partial charges, df/dq
   real(wp), intent(in) :: weights(:)

   !> Nuclear Hessian of shape (3*nat, 3*nat), the contraction is added
   real(wp), intent(inout) :: hessian(:, :)

   !> Legacy cache retained by get_charges
   type(cache_container), intent(inout) :: cache

   integer :: nat
   type(direct_solver) :: solver
   real(wp) :: dsigmadL(3, 3, 3, 3)
   real(wp), allocatable :: whess(:, :)

   nat = mol%nat
   if (size(weights) /= nat .or. any(shape(hessian) /= 3 * nat)) then
      call fatal_error(error, "Invalid dimensions for charge Hessian contraction")
      return
   end if
   if (.not. allocated(cache%cache%vrhs) .or. .not. allocated(cache%cache%dcndr)) then
      call fatal_error(error, "Charge Hessian requires a response cache from get_charges")
      return
   end if
   if (size(cache%cache%vrhs) /= nat + 1 &
      & .or. any(shape(cache%cache%dcndr) /= [3, nat, nat])) then
      call fatal_error(error, "Charge response cache has incompatible dimensions")
      return
   end if

   call new_direct_solver(solver, direct_input())

   ! The strain derivative is not part of the legacy interface
   allocate(whess(3 * nat, 3 * nat))
   call mchrg_model%get_external_hessian(mol, solver, cache%cache, error, &
      & dfdq=weights, hessian=whess, dsigmadL=dsigmadL)
   if (allocated(error)) return

   hessian(:, :) = hessian + whess

end subroutine add_charge_hessian_legacy


!> Add the Hessian of an external function of the charges (dense)
subroutine add_charge_hessian_dense(mchrg_model, mol, error, weights, hessian, &
   & dsigmadL, cache, d2fdq2, dfdrdq, gradient, sigma, solver, efield, unit, &
   & verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Weights of the atomic partial charges, df/dq
   real(wp), intent(in) :: weights(:)

   !> Nuclear Hessian of shape (3*nat, 3*nat), the contraction is added
   real(wp), intent(inout) :: hessian(:, :)

   !> Strain derivative dsigma_ab/deps_cd of the virial (3, 3, 3, 3), added to
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional second derivative of the external function w.r.t. atomic charges
   real(wp), intent(in), optional :: d2fdq2(:, :)

   !> Optional mixed derivative of the external function w.r.t. positions and charges
   real(wp), intent(in), optional :: dfdrdq(:, :, :)

   !> Optional gradient of the external function, added to
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional virial of the external function, added to
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional external electric field (used if solving fresh)
   real(wp), intent(in), optional :: efield(:)

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   real(wp) :: wdsigmadL(3, 3, 3, 3)
   real(wp), allocatable :: whess(:, :)
   class(mchrg_solver_type), allocatable :: active_solver
   integer :: print_unit

   if (any(shape(hessian) /= 3 * mol%nat) &
      & .or. any(shape(dsigmadL) /= 3)) then
      call fatal_error(error, "Invalid dimensions for charge Hessian contraction")
      return
   end if
   if (present(gradient) .neqv. present(sigma)) then
      call fatal_error(error, "gradient and sigma must be passed together")
      return
   end if

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, .false., error, solver, work)
   if (allocated(error)) return

   call prepare_cache(mchrg_model, mol, error, work, qcp=.true.)
   if (allocated(error)) return

   if (.not. cache_has_solve(work, .false.)) then
      call mchrg_model%solve(mol, active_solver, work, error, efield=efield, &
         & unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   end if

   allocate(whess(3 * mol%nat, 3 * mol%nat))
   call mchrg_model%get_external_hessian(mol, active_solver, work, error, &
      & weights, whess, wdsigmadL, d2fdq2=d2fdq2, dfdrdq=dfdrdq, &
      & gradient=gradient, sigma=sigma, unit=print_unit, verbosity=verbosity)
   if (allocated(error)) return

   hessian(:, :) = hessian + whess
   dsigmadL(:, :, :, :) = dsigmadL + wdsigmadL

end subroutine add_charge_hessian_dense


!> Add the Hessian of an external function of the charges on a list
subroutine add_charge_hessian_list(mchrg_model, mol, error, weights, hessian, &
   & dsigmadL, list, cache, d2fdq2, d2fdq2_list, dfdrdq, dfdrdq_list, half, &
   & gradient, sigma, solver, efield, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Weights of the atomic partial charges, df/dq
   real(wp), intent(in) :: weights(:)

   !> Nuclear Hessian in compressed storage on the neighborlist, replaced
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial (3, 3, 3, 3), replaced
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Sorted complete neighborlist, see sort_neighborlist
   type(csr_list), intent(in), target :: list

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional second derivative of the external function w.r.t. atomic charges
   real(wp), intent(in), contiguous, optional :: d2fdq2(:)

   !> Optional sorted complete list of the second derivative w.r.t. atomic charges
   type(csr_list), intent(in), optional :: d2fdq2_list

   !> Optional mixed derivative of the external function w.r.t. positions and charges
   real(wp), intent(in), optional :: dfdrdq(:, :)

   !> Optional sorted complete list of the mixed derivative w.r.t. positions and charges
   type(csr_list), intent(in), optional :: dfdrdq_list

   !> Optional sorted half list holding the cache pair arrays and Hessian blocks
   type(csr_list), intent(in), optional, target :: half

   !> Optional gradient of the external function, added to
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional virial of the external function, added to
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional linear solver (defaults to CG with neighborlist)
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional external electric field (used if solving fresh)
   real(wp), intent(in), optional :: efield(:)

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   type(csr_list), pointer :: ulist
   integer :: print_unit

   if (present(gradient) .neqv. present(sigma)) then
      call fatal_error(error, "gradient and sigma must be passed together")
      return
   end if

   select type (mchrg_model)
   class is (eeqbc_model)
   class default
      call fatal_error(error, "Charge Hessian on a neighborlist is only "//&
         & "available for the EEQBC model")
      return
   end select

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(half)) then
      ulist => half
   else
      ulist => list
   end if

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, .true., error, solver, work)
   if (allocated(error)) return

   call prepare_cache(mchrg_model, mol, error, work, qcp=.true., list=ulist)
   if (allocated(error)) return

   if (.not. cache_has_solve(work, .true.)) then
      call mchrg_model%solve(mol, active_solver, work, error, list=ulist, &
         & efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   end if

   call mchrg_model%get_external_hessian(mol, active_solver, work, error, &
      & weights, hessian, dsigmadL, list, d2fdq2=d2fdq2, &
      & d2fdq2_list=d2fdq2_list, dfdrdq=dfdrdq, dfdrdq_list=dfdrdq_list, half=half, &
      & gradient=gradient, sigma=sigma, unit=print_unit, verbosity=verbosity)

end subroutine add_charge_hessian_list


!> Obtain charges from electronegativity equilibration model
subroutine get_eeq_charges(mol, error, qvec, dqdr, dqdL, efield)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   class(mchrg_model_type), allocatable :: eeq_model

   call new_eeq2019_model(mol, eeq_model, error)
   if (allocated(error)) return

   call get_charges(eeq_model, mol, error, qvec, dqdr, dqdL, efield=efield)

end subroutine get_eeq_charges


!> Obtain charges from bond capacity electronegativity equilibration model
subroutine get_eeqbc_charges(mol, error, qvec, dqdr, dqdL, list, efield)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Optional neighborlist
   type(csr_list), intent(in), optional :: list

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   class(mchrg_model_type), allocatable :: model

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, qvec, dqdr, dqdL, list=list, efield=efield)

end subroutine get_eeqbc_charges


end module multicharge_charge
