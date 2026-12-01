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
   use iso_fortran_env, only : output_unit
   use mctc_env, only : error_type, fatal_error, wp
   use mctc_io, only : structure_type
   use mctc_cutoff, only : get_lattice_points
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
subroutine resolve_solver(active_solver, use_nlist, solver, cache)

   !> Resolved solver instance
   class(mchrg_solver_type), allocatable, intent(out) :: active_solver

   !> Whether a neighborlist is used
   logical, intent(in) :: use_nlist

   !> Optional caller-supplied solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional existing cache used to match CG vs direct solver automatically
   type(mchrg_cache), intent(in), optional :: cache

   logical :: prefer_cg

   if (present(solver)) then
      allocate(active_solver, source=solver)
      return
   end if

   prefer_cg = use_nlist
   if (.not. prefer_cg .and. present(cache)) then
      prefer_cg = allocated(cache%uvec)
   end if

   if (prefer_cg) then
      block
         type(cg_solver), allocatable :: tmp
         type(cg_input) :: inp
         inp%use_nlist = use_nlist
         inp%verbosity = 0
         allocate(tmp)
         call new_cg_solver(tmp, inp)
         call move_alloc(tmp, active_solver)
      end block
   else
      block
         type(direct_solver), allocatable :: tmp
         type(direct_input) :: inp
         inp%verbosity = 0
         allocate(tmp)
         call new_direct_solver(tmp, inp)
         call move_alloc(tmp, active_solver)
      end block
   end if

end subroutine resolve_solver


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
   real(wp), intent(in), contiguous, optional :: efield(:)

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
   real(wp), allocatable :: trans(:, :)
   integer :: print_unit

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   qderiv = present(dqdr) .or. present(dqdL)
   if (present(list)) then
      if (qderiv .and. .not. list%complete) then
         call fatal_error(error, "Neighborlist must be sorted and complete "// &
            & "when computing charge gradients")
         return
      end if
   end if

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, present(list), solver, work)

   need_solve = .not. cache_has_solve(work, present(list)) .or. present(energy)
   if (need_solve) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans, list)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, list=list, efield=efield, unit=print_unit, &
         & verbosity=verbosity)
      if (allocated(error)) return
   else
      qvec(:) = work%vrhs(:mol%nat)
   end if

   if (.not. qderiv) return

   if (present(list)) then
      if (.not. allocated(work%dcndrlist)) then
         trans = work%trans
         call mchrg_model%update(mol, work, trans, list, qcp=.true.)
      end if
   else if (.not. allocated(work%dcndr)) then
      trans = work%trans
      call mchrg_model%update(mol, work, trans, qcp=.true.)
   end if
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
   type(direct_input) :: solver_input
   real(wp), allocatable :: trans(:, :)

   grad = (present(dqdr) .and. present(dqdL)) .or. present(cache)

   solver_input%verbosity = 0
   call new_direct_solver(solver, solver_input)

   call get_lattice_points(mol%periodic, mol%lattice, mchrg_model%ncoord%cutoff, &
      & trans)

   call mchrg_model%update(mol, work, trans)
   call mchrg_model%solve(mol, solver, work, error, qvec=qvec)
   if (allocated(error)) return

   if (grad) then
      call mchrg_model%update(mol, work, trans, qcp=.true.)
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
   real(wp), intent(in), contiguous, optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   real(wp), allocatable :: trans(:, :)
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
      call resolve_solver(active_solver, present(list), solver, work)
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans, list)
      end if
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
   real(wp), intent(in), contiguous, optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   real(wp), allocatable :: trans(:, :)
   integer :: print_unit

   if (present(list)) then
      if (.not. list%complete) then
         call fatal_error(error, "Neighborlist must be sorted and complete "// &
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

   call resolve_solver(active_solver, present(list), solver, work)

   if (.not. cache_has_solve(work, present(list))) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans, list)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, qvec=qvec, &
         & list=list, efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   else if (present(qvec)) then
      qvec(:) = work%vrhs(:mol%nat)
   end if

   if (present(list)) then
      if (.not. allocated(work%dcndrlist)) then
         trans = work%trans
         call mchrg_model%update(mol, work, trans, list, qcp=.true.)
      end if
   else if (.not. allocated(work%dcndr)) then
      trans = work%trans
      call mchrg_model%update(mol, work, trans, qcp=.true.)
   end if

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
   real(wp), intent(in), contiguous, optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   real(wp), allocatable :: trans(:, :)
   integer :: print_unit

   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(cache)) then
      work => cache
   else
      work => local_cache
   end if

   call resolve_solver(active_solver, present(list), solver, work)

   if (.not. cache_has_solve(work, present(list))) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans, list)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, list=list, &
         & efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   end if

   call mchrg_model%get_external_gradient(mol, active_solver, work, error, &
      & dfdq, dfdr, dfdL, list=list, unit=print_unit, verbosity=verbosity)

end subroutine add_charge_gradient


!> Analytical Hessian of the electrostatic energy (dense)
subroutine get_electrostatic_hessian_dense_api(mchrg_model, mol, error, hessian, &
   & elst, energy, qvec, gradient, sigma, solver, efield, cache, unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular nuclear Hessian of shape (3*nat, 3*nat)
   real(wp), intent(out) :: hessian(:, :)

   !> Optional strain Hessian of shape (3, 3, 3, 3), added to
   real(wp), intent(inout), optional :: elst(:, :, :, :)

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
   real(wp), intent(in), contiguous, optional :: efield(:)

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   class(mchrg_solver_type), allocatable :: active_solver
   real(wp), allocatable :: trans(:, :)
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

   call resolve_solver(active_solver, .false., solver, work)

   need_solve = .not. cache_has_solve(work, .false.) .or. present(energy)
   if (need_solve) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans)
      else
         trans = work%trans
      end if
      if (.not. allocated(work%dcndr)) then
         call mchrg_model%update(mol, work, trans, qcp=.true.)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   else
      if (present(qvec)) qvec(:) = work%vrhs(:mol%nat)
      if (.not. allocated(work%dcndr)) then
         trans = work%trans
         call mchrg_model%update(mol, work, trans, qcp=.true.)
      end if
   end if

   call mchrg_model%get_electrostatic_hessian(mol, active_solver, work, error, &
      & hessian, elst=elst, gradient=gradient, sigma=sigma, unit=print_unit, &
      & verbosity=verbosity)

end subroutine get_electrostatic_hessian_dense_api


!> Analytical Hessian of the electrostatic energy on a neighborlist (complete or half)
subroutine get_electrostatic_hessian_list_api(mchrg_model, mol, error, hessian, &
   & list, elst, half, energy, qvec, gradient, sigma, solver, efield, cache, &
   & unit, verbosity)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Compressed nuclear Hessian
   type(mchrg_hessian), intent(inout) :: hessian

   !> Sorted complete neighborlist
   type(csr_list), intent(in), target :: list

   !> Optional strain Hessian of shape (3, 3, 3, 3), added to
   real(wp), intent(inout), optional :: elst(:, :, :, :)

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
   real(wp), intent(in), contiguous, optional :: efield(:)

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
   real(wp), allocatable :: trans(:, :)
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

   call resolve_solver(active_solver, .true., solver, work)

   need_solve = .not. cache_has_solve(work, .true.) .or. present(energy)
   if (need_solve) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans, list=ulist)
      else
         trans = work%trans
      end if
      if (.not. allocated(work%dcndrlist)) then
         call mchrg_model%update(mol, work, trans, list=ulist, qcp=.true.)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, energy=energy, &
         & qvec=qvec, list=ulist, efield=efield, unit=print_unit, &
         & verbosity=verbosity)
      if (allocated(error)) return
   else
      if (present(qvec)) qvec(:) = work%vrhs(:mol%nat)
      if (.not. allocated(work%dcndrlist)) then
         trans = work%trans
         call mchrg_model%update(mol, work, trans, list=ulist, qcp=.true.)
      end if
   end if

   call mchrg_model%get_electrostatic_hessian(mol, active_solver, work, error, &
      & hessian, list, elst=elst, half=half, gradient=gradient, sigma=sigma, &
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
   type(direct_input) :: solver_input
   real(wp), allocatable :: whess(:, :)

   nat = mol%nat
   if (any(mol%periodic) .and. .not. all(mol%periodic)) then
      call fatal_error(error, "Analytical charge Hessian requires molecular "// &
         & "or 3D periodic boundary conditions")
      return
   end if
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

   solver_input%verbosity = 0
   call new_direct_solver(solver, solver_input)

   allocate(whess(3 * nat, 3 * nat))
   call mchrg_model%get_external_hessian(mol, solver, cache%cache, error, &
      & dfdq=weights, hessian=whess)
   if (allocated(error)) return

   hessian(:, :) = hessian + whess

end subroutine add_charge_hessian_legacy


!> Add the Hessian of an external function of the charges (dense)
subroutine add_charge_hessian_dense(mchrg_model, mol, error, weights, hessian, &
   & cache, d2fdq2, dfdrdq, elst, gradient, sigma, solver, efield, unit, &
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

   !> Optional reusable cache; existing solve is reused unless cleared by the caller
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Optional second derivative of the external function w.r.t. atomic charges
   real(wp), intent(in), optional :: d2fdq2(:, :)

   !> Optional mixed derivative of the external function w.r.t. positions and charges
   real(wp), intent(in), optional :: dfdrdq(:, :, :)

   !> Optional strain Hessian of shape (3, 3, 3, 3), the contraction is added
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Optional gradient of the external function, added to
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional virial of the external function, added to
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional linear solver
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional external electric field (used if solving fresh)
   real(wp), intent(in), contiguous, optional :: efield(:)

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   real(wp), allocatable :: whess(:, :), trans(:, :)
   class(mchrg_solver_type), allocatable :: active_solver
   integer :: print_unit

   if (any(shape(hessian) /= 3 * mol%nat)) then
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

   call resolve_solver(active_solver, .false., solver, work)

   if (.not. cache_has_solve(work, .false.)) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans)
      else
         trans = work%trans
      end if
      if (.not. allocated(work%dcndr)) then
         call mchrg_model%update(mol, work, trans, qcp=.true.)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, efield=efield, &
         & unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   else if (.not. allocated(work%dcndr)) then
      trans = work%trans
      call mchrg_model%update(mol, work, trans, qcp=.true.)
   end if

   allocate(whess(3 * mol%nat, 3 * mol%nat))
   call mchrg_model%get_external_hessian(mol, active_solver, work, error, &
      & weights, whess, d2fdq2=d2fdq2, dfdrdq=dfdrdq, elst=elst, &
      & gradient=gradient, sigma=sigma, unit=print_unit, verbosity=verbosity)
   if (allocated(error)) return

   hessian(:, :) = hessian + whess

end subroutine add_charge_hessian_dense


!> Add the Hessian of an external function of the charges on a list
subroutine add_charge_hessian_list(mchrg_model, mol, error, weights, hessian, &
   & list, cache, d2fdq2, d2fdq2_list, dfdrdq, dfdrdq_list, elst, half, &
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

   !> Optional strain Hessian, added to
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Optional sorted half list holding the cache pair arrays and Hessian blocks
   type(csr_list), intent(in), optional, target :: half

   !> Optional gradient of the external function, added to
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional virial of the external function, added to
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional linear solver (defaults to CG with neighborlist)
   class(mchrg_solver_type), intent(in), optional :: solver

   !> Optional external electric field (used if solving fresh)
   real(wp), intent(in), contiguous, optional :: efield(:)

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional verbosity level
   integer, intent(in), optional :: verbosity

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: work
   real(wp), allocatable :: trans(:, :)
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
      call fatal_error(error, "Charge Hessian on a neighborlist is only "// &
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

   call resolve_solver(active_solver, .true., solver, work)

   if (.not. cache_has_solve(work, .true.)) then
      if (.not. allocated(work%cn) .or. .not. allocated(work%trans)) then
         call get_lattice_points(mol%periodic, mol%lattice, &
            & mchrg_model%ncoord%cutoff, trans)
         call mchrg_model%update(mol, work, trans, list=ulist)
      else
         trans = work%trans
      end if
      if (.not. allocated(work%dcndrlist)) then
         call mchrg_model%update(mol, work, trans, list=ulist, qcp=.true.)
      end if
      call mchrg_model%solve(mol, active_solver, work, error, list=ulist, &
         & efield=efield, unit=print_unit, verbosity=verbosity)
      if (allocated(error)) return
   else if (.not. allocated(work%dcndrlist)) then
      trans = work%trans
      call mchrg_model%update(mol, work, trans, list=ulist, qcp=.true.)
   end if

   call mchrg_model%get_external_hessian(mol, active_solver, work, error, &
      & weights, hessian, list, d2fdq2=d2fdq2, d2fdq2_list=d2fdq2_list, &
      & dfdrdq=dfdrdq, dfdrdq_list=dfdrdq_list, elst=elst, half=half, &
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
   real(wp), intent(in), contiguous, optional :: efield(:)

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
   real(wp), intent(in), contiguous, optional :: efield(:)

   class(mchrg_model_type), allocatable :: model

   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, qvec, dqdr, dqdL, list=list, efield=efield)

end subroutine get_eeqbc_charges


end module multicharge_charge
