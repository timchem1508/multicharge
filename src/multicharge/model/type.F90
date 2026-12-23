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

!> @file multicharge/model/type.F90
!> Provides a general base class for charge models

#ifndef IK
#define IK i4
#endif

!> Abstract base type and shared operations for charge models
module multicharge_model_type
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_csrlist, only : csr_list, find_lower_start, spsymv_csr, spmm_csr
   use mctc_cutoff, only : get_lattice_points
   use mctc_env, only : timer_type, format_time, error_type, fatal_error, wp, i8, &
      & ik => IK
   use mctc_io, only : structure_type
   use mctc_io_structure_atomsort, only : get_spatial_order
   use mctc_ncoord, only : ncoord_type
   use multicharge_blas, only : gemv, gemm
   use multicharge_hessian, only : mchrg_hessian
   use multicharge_linal, only : max_group, add_transposed_product, &
      & gather_group_list, multiply_group_list
   use multicharge_model_cache, only : mchrg_cache, clear_solve_derivs
   use multicharge_ncoord, only : get_local_charge => local_charge
   use multicharge_solver_cg, only : cg_solver
   use multicharge_solver_trialprod, only : trialprod, dense_trialprod, csr_trialprod
   use multicharge_solver_type, only : mchrg_solver_type
   implicit none
   private

   public :: mchrg_model_type, mchrg_hessian, check_list, get_dqdr_row, &
      & new_partial_derivs, new_trialprod


   !> Abstract multicharge model type
   type, abstract :: mchrg_model_type

      !> Label identifying this charge model
      character(len=:), allocatable :: label

      !> Electronegativity
      real(wp), allocatable :: chi(:)

      !> Charge width
      real(wp), allocatable :: rad(:)

      !> Chemical hardness
      real(wp), allocatable :: eta(:)

      !> CN scaling factor for electronegativity
      real(wp), allocatable :: kcnchi(:)

      !> Local charge scaling factor for electronegativity
      real(wp), allocatable :: kqchi(:)

      !> Local charge scaling factor for chemical hardness
      real(wp), allocatable :: kqeta(:)

      !> CN scaling factor for charge width
      real(wp), allocatable :: kcnrad(:)

      !> Scaling factor for the external electric field
      real(wp) :: efield_scale = 1.0_wp

      !> Coordination number
      class(ncoord_type), allocatable :: ncoord

      !> Electronegativity weighted CN for local charge
      class(ncoord_type), allocatable :: ncoord_en
   contains

      !> Solve linear equations for the charge model
      procedure :: solve

      !> Calculate the gradient of the electrostatic energy
      procedure :: get_electrostatic_gradient

      !> Alternative name of the electrostatic energy gradient
      generic :: get_gradient => get_electrostatic_gradient

      !> Get external gradient
      procedure :: get_external_gradient

      !> Calculate the derivatives of the charges w.r.t. positions and strain
      procedure :: get_charge_derivs

      !> Alternative name of the charge derivatives
      generic :: get_charge_response => get_charge_derivs

      !> Calculate the analytical Hessian of an external function (molecular)
      procedure :: get_external_hessian_dense

      !> Calculate the analytical Hessian of an external function on a list
      procedure :: get_external_hessian_list

      !> Calculate the analytical Hessian of an external function of the charges
      generic :: get_external_hessian => get_external_hessian_dense, &
         & get_external_hessian_list

      !> Calculate the analytical Hessian of the electrostatic energy (molecular)
      procedure :: get_electrostatic_hessian_dense

      !> Calculate the analytical Hessian of the electrostatic energy on a list
      procedure :: get_electrostatic_hessian_list

      !> Calculate the analytical Hessian of the electrostatic energy
      generic :: get_electrostatic_hessian => get_electrostatic_hessian_dense, &
         & get_electrostatic_hessian_list

      !> Calculate the implicit Hessian (molecular)
      procedure :: get_implicit_hessian_dense

      !> Calculate the implicit Hessian on a list (molecular)
      procedure :: get_implicit_hessian_list

      !> Calculate the implicit Hessian from the response of the charges
      generic :: get_implicit_hessian => get_implicit_hessian_dense, &
         & get_implicit_hessian_list

      !> Calculate local charges from electronegativity weighted CN
      procedure :: local_charge

      !> Lattice translations of the lattice sums
      procedure :: get_trans

      !> Update cache
      procedure(update), deferred :: update

      !> Calculate right-hand side (electronegativity)
      procedure(get_xvec), deferred :: get_xvec

      !> Add the electronegativity vector derivatives, beta * dX/dR
      procedure(get_xvec_derivs), deferred :: get_xvec_derivs

      !> Calculate Coulomb matrix
      procedure(get_coulomb_matrix), deferred :: get_coulomb_matrix

      !> Add the Coulomb matrix derivatives contracted with a vector
      procedure(get_coulomb_derivs), deferred :: get_coulomb_derivs

      !> Contract the explicit system derivatives with a charge-like vector
      procedure(get_grad), deferred :: get_grad

      !> Calculate the explicit Hessian at fixed p and q (molecular)
      procedure(get_explicit_hessian_dense), deferred :: get_explicit_hessian_dense

      !> Calculate the explicit Hessian at fixed p and q on a list (molecular)
      procedure(get_explicit_hessian_list), deferred :: get_explicit_hessian_list

      !> Calculate the explicit Hessian at fixed p and q
      generic :: get_explicit_hessian => get_explicit_hessian_dense, &
         & get_explicit_hessian_list

   end type mchrg_model_type

   abstract interface
      !> Update the cache for a structure, the derivatives for the charge response are
      !> only formed with qcp, a plain update drops those of a previous structure
      subroutine update(self, mol, error, cache, trans, qcp, list)
         import :: mchrg_model_type, structure_type, error_type, mchrg_cache, wp, &
            & csr_list

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Lattice vectors
         real(wp), intent(in) :: trans(:, :)

         !> Prepare the charge response, dq/dR and the charge Hessian
         logical, intent(in), optional :: qcp

         !> Optional CSR neighbour list, selects the sparse matrix representation
         type(csr_list), intent(in), optional :: list
      end subroutine update

      !> Coulomb interaction matrix (A-matrix) construction
      subroutine get_coulomb_matrix(self, mol, cache, list)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp, &
            & csr_list

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache holding the Coulomb matrix, bordered by the charge constraint
         type(mchrg_cache), intent(inout) :: cache

         !> Optional CSR neighbour list, selects the sparse matrix representation
         type(csr_list), intent(in), optional :: list
      end subroutine get_coulomb_matrix

      !> Coulomb matrix derivatives contracted with a vector, added as alpha * dA/dR*p
      subroutine get_coulomb_derivs(self, mol, cache, alpha, p, list, dadr, &
         & dadrlist, dadL)
         import :: mchrg_model_type, structure_type, mchrg_cache, csr_list, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> dA/dR*p multiplier
         real(wp), intent(in) :: alpha

         !> Vector contracted with the Coulomb matrix derivatives
         real(wp), intent(in) :: p(:)

         !> Optional sorted complete CSR neighbour list
         type(csr_list), intent(in), optional :: list

         !> Derivatives w.r.t. positions, dadr(:, x, b) of component b w.r.t. atom x
         real(wp), intent(inout), optional :: dadr(:, :, :)

         !> Derivatives w.r.t. positions on the neighbour list
         real(wp), intent(inout), optional :: dadrlist(:, :)

         !> Derivatives w.r.t. lattice vectors
         real(wp), intent(inout) :: dadL(:, :, :)
      end subroutine get_coulomb_derivs

      !> Electronegativity vector construction
      subroutine get_xvec(self, mol, cache, xvec, list)
         import :: mchrg_model_type, mchrg_cache, structure_type, wp, &
            & csr_list

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, capacitance data, and the
         !> external electric field
         type(mchrg_cache), intent(inout) :: cache

         !> Electronegativity vector, total charge in the last entry
         real(wp), intent(out) :: xvec(:)

         !> Optional CSR neighbour list, selects the sparse matrix representation
         type(csr_list), intent(in), optional :: list
      end subroutine get_xvec

      !> Derivatives of the electronegativity vector, beta * dx/dR is added to the
      !> partial derivatives of the cache
      subroutine get_xvec_derivs(self, mol, cache, beta, list)
         import :: mchrg_model_type, structure_type, mchrg_cache, csr_list, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache holding the partial derivatives
         type(mchrg_cache), intent(inout) :: cache

         !> Multiplier of the electronegativity vector derivatives
         real(wp), intent(in) :: beta

         !> Optional sorted complete CSR neighbour list
         type(csr_list), intent(in), optional :: list
      end subroutine get_xvec_derivs

      !> Add alpha p^T (dA/dR q) + beta p^T dx/dR at the cached charges q
      subroutine get_grad(self, mol, cache, pvec, gradient, sigma, error, &
         & alpha, beta, list)
         import :: mchrg_model_type, structure_type, mchrg_cache, error_type, wp, &
            & csr_list

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with the charges and the derivative data
         type(mchrg_cache), intent(in) :: cache

         !> Charge-like contraction vector
         real(wp), intent(in) :: pvec(:)

         !> Cartesian gradient, the contraction is added to it
         real(wp), intent(inout) :: gradient(:, :)

         !> Strain derivative, the contraction is added to it
         real(wp), intent(inout) :: sigma(:, :)

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Scaling factor of the Coulomb matrix derivatives
         real(wp), intent(in) :: alpha

         !> Scaling factor of the electronegativity derivatives
         real(wp), intent(in) :: beta

         !> Optional CSR neighbour list, selects the sparse matrix representation
         type(csr_list), intent(in), optional :: list
      end subroutine get_grad

      !> Explicit part of the molecular nuclear Hessian at fixed p and charges q
      subroutine get_explicit_hessian_dense(self, mol, cache, p, hessian, &
         & dsigmadL, error, alpha, beta)
         import :: mchrg_model_type, structure_type, mchrg_cache, error_type, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache
         type(mchrg_cache), intent(inout) :: cache

         !> Charge-like contraction vector
         real(wp), intent(in) :: p(:)

         !> Molecular nuclear Hessian
         real(wp), intent(inout) :: hessian(:, :)

         !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d),
         !> added to
         real(wp), intent(inout) :: dsigmadL(:, :, :, :)

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Optional Coulomb matrix prefactor
         real(wp), intent(in), optional :: alpha

         !> Optional electronegativity prefactor
         real(wp), intent(in), optional :: beta
      end subroutine get_explicit_hessian_dense

      !> Explicit part of the molecular nuclear Hessian on a sorted complete list
      subroutine get_explicit_hessian_list(self, mol, cache, p, hessian, &
         & dsigmadL, error, list, alpha, beta)
         import :: mchrg_model_type, structure_type, mchrg_cache, csr_list, &
            & mchrg_hessian, error_type, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache
         type(mchrg_cache), intent(inout) :: cache

         !> Charge-like contraction vector
         real(wp), intent(in) :: p(:)

         !> Molecular nuclear Hessian in compressed storage
         type(mchrg_hessian), intent(inout) :: hessian

         !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d),
         !> added to
         real(wp), intent(inout) :: dsigmadL(:, :, :, :)

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Multicharge neighborlist type (sorted complete)
         type(csr_list), intent(in) :: list

         !> Optional Coulomb matrix prefactor
         real(wp), intent(in), optional :: alpha

         !> Optional electronegativity prefactor
         real(wp), intent(in), optional :: beta
      end subroutine get_explicit_hessian_list

   end interface

   !> Smallest positive working-precision number
   real(wp), parameter :: eps = tiny(1.0_wp)


contains


!> Solve the charge model equations for the system prepared in the cache
subroutine solve(self, mol, solver, cache, error, energy, qvec, &
   & list, efield, verbosity, unit)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache prepared by the model update
   type(mchrg_cache), intent(inout), target :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional electrostatic energy result
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional atomic partial charges result
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional CSR neighbour list, must be the one used to update the cache
   type(csr_list), intent(in), target, optional :: list

   !> Optional external electric field
   real(wp), intent(in), optional :: efield(:)

   !> Optional print verbosity level
   integer, intent(in), optional :: verbosity

   !> Optional output unit
   integer, intent(in), optional :: unit

   integer :: print_level, print_unit
   real(wp) :: lambda
   real(wp), allocatable :: xvec(:), ones(:), qchi(:), avec(:)
   class(trialprod), allocatable :: tprod
   type(timer_type) :: tmr

   print_level = 0
   if (present(verbosity)) print_level = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(list)) then
      if (.not. solver%need_uncons) then
         call fatal_error(error, "The neighbour list representation requires "//&
            & "the iterative CG solver")
         return
      end if
   end if

   ! New matrices and charges invalidate their inverse and derivatives
   call clear_solve_derivs(cache)
   if (allocated(cache%vrhs)) then
      if (size(cache%vrhs) /= mol%nat + 1) deallocate(cache%vrhs)
   end if
   if (.not. allocated(cache%vrhs)) allocate(cache%vrhs(mol%nat + 1))

   ! Keep the external electric field for the derivatives
   if (allocated(cache%efield)) deallocate(cache%efield)
   if (present(efield)) allocate(cache%efield, source=efield)

   call tmr%push("total")

   ! Setup the linear system
   call tmr%push("setup")
   call self%get_coulomb_matrix(mol, cache, list)
   allocate(xvec(mol%nat + 1))
   call self%get_xvec(mol, cache, xvec, list)
   call new_trialprod(tprod, cache, list)
   call tmr%pop

   call tmr%push("solve")
   if (solver%need_uncons) then
      ! Solvers of the unconstrained systems apply the charge constraint afterwards
      allocate(ones(mol%nat), qchi(mol%nat))
      ones(:) = 1.0_wp

      ! Response to a uniform unit potential, kept for the adjoint: A*uvec = 1
      if (allocated(cache%uvec)) then
         if (size(cache%uvec) /= mol%nat) deallocate(cache%uvec)
      end if
      if (.not. allocated(cache%uvec)) allocate(cache%uvec(mol%nat))
      call solver%solve(tprod, ones, cache%uvec, error)
      if (allocated(error)) return

      ! Response to the electronegativities: A*qchi = x
      call solver%solve(tprod, xvec(:mol%nat), qchi, error)
      if (allocated(error)) return

      ! Lagrange multiplier enforcing the total charge
      lambda = (sum(qchi) - mol%charge) / (sum(cache%uvec) + tiny(1.0_wp))
      cache%vrhs(:mol%nat) = qchi - lambda * cache%uvec
      cache%vrhs(mol%nat + 1) = lambda
   else
      if (allocated(cache%uvec)) deallocate(cache%uvec)
      call solver%solve(tprod, xvec, cache%vrhs, error)
      if (allocated(error)) return
   end if
   call tmr%pop

   ! Partial charges if present
   if (present(qvec)) then
      qvec(:) = cache%vrhs(:mol%nat)
   end if

   ! Electrostatic energy
   if (present(energy)) then
      call tmr%push("energy")
      allocate(avec(mol%nat))
      call tprod%multiply(cache%vrhs(:mol%nat), avec)
      energy(:) = energy(:) + cache%vrhs(:mol%nat) &
         & * (0.5_wp * avec - xvec(:mol%nat))
      call tmr%pop
   end if

   call tmr%pop
   if (print_level > 1) call write_timings(print_unit, tmr)

end subroutine solve


!> Gradient and virial of the electrostatic energy at the charges of a solve
subroutine get_electrostatic_gradient(self, mol, cache, error, gradient, sigma, &
   & list, unit, verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache handling
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Gradient of the electrostatic energy, added to
   real(wp), intent(inout), contiguous :: gradient(:, :)

   !> Virial of the electrostatic energy, added to
   real(wp), intent(inout), contiguous :: sigma(:, :)

   !> Optional sorted neighborlist of the update
   type(csr_list), intent(in), optional :: list

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   integer :: print_unit, verbosity_grad
   type(timer_type) :: timer

   verbosity_grad = 0
   if (present(verbosity)) verbosity_grad = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   call timer%push("gradient")
   call self%get_grad(mol, cache, cache%vrhs(:mol%nat), gradient, sigma, error, &
      & alpha=0.5_wp, beta=-1.0_wp, list=list)
   call timer%pop
   if (allocated(error)) return

   call print_gradient_time(print_unit, verbosity_grad, timer%get("gradient"))

end subroutine get_electrostatic_gradient


!> Derivatives of the charges w.r.t. atomic positions and lattice vectors
subroutine get_charge_derivs(self, mol, solver, cache, error, dqdr, dqdL, &
   & dqdrlist, dlambdadr, list, unit, verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> The solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(inout), target :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional charge derivatives w.r.t. positions, dense matrices only
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Optional charge derivatives w.r.t. lattice vectors
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Optional charge derivatives w.r.t. positions on the list
   real(wp), allocatable, intent(out), optional :: dqdrlist(:, :)

   !> Optional position derivatives of the Lagrange multiplier on the list
   real(wp), allocatable, intent(out), optional :: dlambdadr(:, :)

   !> Optional sorted complete neighborlist of the update
   type(csr_list), intent(in), optional :: list

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   integer :: jat, ndim, print_unit, verbosity_q
   real(wp) :: scale, uvecsum
   real(wp), allocatable :: rhs(:), vtmp(:), dlam(:, :)
   type(dense_trialprod) :: tprod
   type(timer_type) :: timer

   if (present(list)) then
      if (.not. list%complete) then
         call fatal_error(error, "The charge derivatives require a sorted "// &
            & "complete list, see sort_neighborlist")
         return
      end if
   end if
   if (present(list) .and. present(dqdr)) then
      call fatal_error(error, "Dense charge derivatives require dense matrices, "// &
         & "use dqdrlist on a neighborlist")
      return
   end if

   verbosity_q = 0
   if (present(verbosity)) verbosity_q = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   ! Right-hand sides of the response equations, dX/dR - dA/dR*q
   call timer%push("total")
   call timer%push("partial")
   call ensure_partial_derivs(self, mol, cache, list)
   call timer%pop
   call print_gradient_header(print_unit, verbosity_q, timer%get("partial"))

   if (present(list)) then
      call timer%push("inverse")
      select type (solver)
      class is (cg_solver)
         call get_inverse_list(mol, solver, cache, list, error)
      end select
      call timer%pop
      if (allocated(error)) return

      call timer%push("product")
      call get_dqdr_list(mol, cache, list)
      call get_constraint_factors(mol, cache, list, dlam)
      call move_alloc(dlam, cache%dlambdadr)
      if (present(dqdL)) call get_dqdL_list(mol, cache, list, dqdL)
      call timer%pop
      if (present(dqdrlist)) dqdrlist = cache%dqdrlist
      if (present(dlambdadr)) dlambdadr = cache%dlambdadr

      if (verbosity_q > 0) then
         write(print_unit, '(a, t34, ":", a)') &
            & "Inverse on the neighborlist", format_time(timer%get("inverse"))
         write(print_unit, '(a, t34, ":", a)') &
            & "Charge derivatives S*dB/dR", format_time(timer%get("product"))
         write(print_unit, "(a)") ''
      end if
   else
      ! Projected inverse P J^-1 in ainv(:nat, :nat) for both solvers
      if (.not. allocated(cache%ainv)) then
         select type (solver)
         class is (cg_solver)
            allocate(cache%ainv(mol%nat, mol%nat))
            call solver%invert(cache%amat(:mol%nat, :mol%nat), cache%ainv, error)
            if (.not. allocated(error)) then
               ! (P J^-1)^T = J^-1 - u*u^T/sum(u)
               uvecsum = sum(cache%uvec)
               !$omp parallel do default(none) schedule(runtime) &
               !$omp shared(mol, cache, uvecsum) private(jat, scale)
               do jat = 1, mol%nat
                  scale = cache%uvec(jat) / (uvecsum + eps)
                  cache%ainv(:, jat) = cache%ainv(:, jat) - scale * cache%uvec
               end do
            end if
         class default
            ! Inverse of the bordered matrix
            ndim = mol%nat + 1
            allocate(cache%ainv(ndim, ndim), rhs(ndim), vtmp(ndim))
            rhs(:) = 0.0_wp
            tprod%cache => cache
            call solver%solve(tprod, rhs, vtmp, error, cache%ainv)
         end select
         if (allocated(error)) then
            deallocate(cache%ainv)
            return
         end if
      end if

      if (present(dqdr)) call gemm(cache%dabdr, cache%ainv(:mol%nat, :mol%nat), dqdr)
      if (present(dqdL)) call gemm(cache%dabdL, cache%ainv(:mol%nat, :mol%nat), dqdL)
   end if

   call timer%pop
   call print_gradient_time(print_unit, verbosity_q, timer%get("total"))

end subroutine get_charge_derivs


!> Partial derivatives dX/dR - dA/dR*q, formed only if not in the cache
subroutine ensure_partial_derivs(self, mol, cache, list)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the charges and the CN derivatives
   type(mchrg_cache), intent(inout) :: cache

   !> Optional sorted complete neighborlist
   type(csr_list), intent(in), optional :: list

   if (present(list)) then
      if (allocated(cache%dabdrlist)) return
   else if (allocated(cache%dabdr)) then
      return
   end if

   call new_partial_derivs(mol, cache, list)
   call self%get_xvec_derivs(mol, cache, beta=1.0_wp, list=list)
   call self%get_coulomb_derivs(mol, cache, alpha=-1.0_wp, &
      & p=cache%vrhs(:mol%nat), list=list, dadr=cache%dabdr, &
      & dadrlist=cache%dabdrlist, dadL=cache%dabdL)

end subroutine ensure_partial_derivs


!> Inverse of the coefficient matrix on a sorted neighborlist, kept if in the cache
subroutine get_inverse_list(mol, solver, cache, list, error, half)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Conjugate-gradient solver with the tolerance of the inverse
   class(cg_solver), intent(in) :: solver

   !> Cache with the coefficient matrix on the list, receives the inverse
   type(mchrg_cache), intent(inout) :: cache

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Sorted list of the update holding the matrix and the inverse on its upper
   !> triangle, absent for the complete list
   type(csr_list), intent(in), optional :: half

   integer(i8) :: nnz

   if (present(half)) then
      nnz = size(half%nlat, kind=i8)
   else
      nnz = size(list%nlat, kind=i8)
   end if
   if (allocated(cache%ainvlist)) then
      if (size(cache%ainvlist, kind=i8) == nnz) return
      deallocate(cache%ainvlist)
   end if
   allocate(cache%ainvlist(nnz))
   call solver%invert_list(cache%alist, list, cache%ainvlist, error, xyz=mol%xyz, &
      & half=half)

end subroutine get_inverse_list


!> Position derivatives of the charges on a sorted complete neighborlist
subroutine get_dqdr_list(mol, cache, list)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the inverse and the partial derivatives on the list
   type(mchrg_cache), intent(inout) :: cache

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   integer :: igrp, ngrp, nbmax, x0, ng, nb, n, i
   integer(i8) :: kat
   integer, allocatable :: order(:), bloc(:), blist(:)
   integer(i8), allocatable :: ufin(:), qpos(:, :)
   real(wp), allocatable :: pan(:, :), qcol(:, :)

   call get_spatial_order(mol%xyz, order)
   ngrp = (mol%nat + max_group - 1) / max_group
   nbmax = min(mol%nat, max_group &
      & * int(maxval(list%inl(2:mol%nat + 1) - list%inl(:mol%nat))))

   allocate(ufin(mol%nat))
   do i = 1, mol%nat
      ufin(i) = find_lower_start(list, i) - 1_i8
   end do

   if (allocated(cache%dqdrlist)) deallocate(cache%dqdrlist)
   allocate(cache%dqdrlist(3, size(list%nlat, kind=i8)), source=0.0_wp)

   ! Only the group of atom x writes the derivatives w.r.t. R_x in the row of x
   !$omp parallel default(none) &
   !$omp shared(mol, cache, list, ufin, order, ngrp, nbmax) &
   !$omp private(igrp, x0, ng, nb, n, i, kat, bloc, blist, qpos, pan, qcol)
   allocate(bloc(mol%nat), source=0)
   allocate(blist(nbmax), qpos(max_group, nbmax), pan(3 * max_group, nbmax), &
      & qcol(3 * max_group, nbmax))
   !$omp do schedule(runtime)
   do igrp = 1, ngrp
      x0 = max_group * (igrp - 1)
      ng = min(max_group, mol%nat - x0)
      call get_group_dqdr(cache, list, list, ufin, order(x0 + 1:x0 + ng), nb, &
         & bloc, blist, qpos, pan, qcol)
      do n = 1, nb
         do i = 1, ng
            kat = qpos(i, n)
            if (kat > 0) cache%dqdrlist(:, kat) = qcol(3 * i - 2:3 * i, n)
         end do
         bloc(blist(n)) = 0
      end do
   end do
   !$omp end do
   deallocate(bloc, blist, qpos, pan, qcol)
   !$omp end parallel

end subroutine get_dqdr_list


!> Charge constraint factors of the position derivatives of the charges
subroutine get_constraint_factors(mol, cache, list, dlambdadr)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the partial derivatives and the constraint response
   type(mchrg_cache), intent(in) :: cache

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Position derivatives of the Lagrange multiplier
   real(wp), allocatable, intent(out) :: dlambdadr(:, :)

   allocate(dlambdadr(3, mol%nat), source=0.0_wp)
   call add_transposed_product(list, cache%dabdrlist, cache%uvec, dlambdadr)
   dlambdadr(:, :) = dlambdadr / (sum(cache%uvec) + eps)

end subroutine get_constraint_factors


!> Derivatives of the charges w.r.t. the lattice vectors on a list
subroutine get_dqdL_list(mol, cache, list, dqdL)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the inverse and the strain derivatives
   type(mchrg_cache), intent(in) :: cache

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Derivative of the atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out) :: dqdL(:, :, :)

   integer :: iat, jat
   real(wp) :: uvecsum, scale
   real(wp) :: wlat(3, 3)
   real(wp), allocatable :: dabdL(:, :), sdabdL(:, :)

   uvecsum = sum(cache%uvec)
   wlat(:, :) = 0.0_wp
   do iat = 1, mol%nat
      wlat(:, :) = wlat + cache%dabdL(:, :, iat) * cache%uvec(iat)
   end do

   ! The nine strain components of the atoms are the columns of the product
   dabdL = transpose(reshape(cache%dabdL(:, :, :mol%nat), [9, mol%nat]))
   allocate(sdabdL(mol%nat, 9))
   call spmm_csr("N", mol%nat, 9, mol%nat, 1.0_wp, 'SU', cache%ainvlist, list%nlat, &
      & list%inl(:mol%nat), list%inl(2:), dabdL, mol%nat, 0.0_wp, sdabdL, mol%nat)
   do jat = 1, mol%nat
      scale = cache%uvec(jat) / (uvecsum + eps)
      dqdL(:, :, jat) = reshape(sdabdL(jat, :), [3, 3]) - scale * wlat
   end do

end subroutine get_dqdL_list


!> Charge derivatives of a group of atoms for the union of their neighbors
subroutine get_group_dqdr(cache, list, half, hfin, group, nb, bloc, blist, qpos, &
   & pan, qcol)

   !> Cache with the inverse and the partial derivatives on the list
   type(mchrg_cache), intent(in) :: cache

   !> Sorted complete neighborlist of the partial derivatives
   type(csr_list), intent(in) :: list

   !> Sorted list of the update with the inverse on its upper triangle
   type(csr_list), intent(in) :: half

   !> End of the upper triangle in each row of the list of the inverse
   integer(i8), intent(in), contiguous :: hfin(:)

   !> Atoms of the group
   integer, intent(in), contiguous :: group(:)

   !> Number of atoms in the union of the neighbors of the group
   integer, intent(out) :: nb

   !> Index of each atom in the union, zero outside
   integer, intent(inout), contiguous :: bloc(:)

   !> Atoms of the union
   integer, intent(inout), contiguous :: blist(:)

   !> Position of the entry of b in the row of x, zero if not a neighbor
   integer(i8), intent(inout), contiguous :: qpos(:, :)

   !> Partial derivatives dB_c/dR_x of the union in the layout of qcol
   real(wp), intent(inout), contiguous :: pan(:, :)

   !> Charge derivatives dq_b/dR_x of the union
   real(wp), intent(inout), contiguous :: qcol(:, :)

   integer :: n, i

   call gather_group_list(list, cache%dabdrlist, group, nb, bloc, blist, qpos, pan)
   call multiply_group_list(half, hfin, cache%ainvlist, nb, bloc, blist, pan, qcol)
   do n = 1, nb
      do i = 1, size(group)
         if (qpos(i, n) == 0) qcol(3 * i - 2:3 * i, n) = 0.0_wp
      end do
   end do

end subroutine get_group_dqdr


!> Allocate the partial derivatives in the cache and set them to zero
subroutine new_partial_derivs(mol, cache, list, dafdr)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(inout) :: cache

   !> Multicharge neighborlist type (sorted complete)
   type(csr_list), intent(in), optional :: list

   !> Allocate dafdr for an external vector instead of the partial derivatives
   logical, intent(in), optional :: dafdr

   logical :: ext
   integer(i8) :: nnz

   ext = .false.
   if (present(dafdr)) ext = dafdr

   if (present(list)) then
      nnz = size(list%nlat, kind=i8)
      if (ext) then
         if (allocated(cache%dafdrlist)) deallocate(cache%dafdrlist)
         allocate(cache%dafdrlist(3, nnz), source=0.0_wp)
      else
         if (allocated(cache%dabdrlist)) deallocate(cache%dabdrlist)
         allocate(cache%dabdrlist(3, nnz), source=0.0_wp)
      end if
   else if (ext) then
      if (allocated(cache%dafdr)) deallocate(cache%dafdr)
      allocate(cache%dafdr(3, mol%nat, mol%nat), source=0.0_wp)
   else
      if (allocated(cache%dabdr)) deallocate(cache%dabdr)
      allocate(cache%dabdr(3, mol%nat, mol%nat), source=0.0_wp)
   end if
   if (ext) then
      if (allocated(cache%dafdL)) deallocate(cache%dafdL)
      allocate(cache%dafdL(3, 3, mol%nat), source=0.0_wp)
   else
      if (allocated(cache%dabdL)) deallocate(cache%dabdL)
      allocate(cache%dabdL(3, 3, mol%nat), source=0.0_wp)
   end if

end subroutine new_partial_derivs


!> Position derivatives of the charge of one atom
subroutine get_dqdr_row(cache, list, jat, dqdr)

   !> Cache with the compressed position derivatives
   type(mchrg_cache), intent(in) :: cache

   !> Sorted complete neighborlist of the charge derivatives
   type(csr_list), intent(in) :: list

   !> Atom of the charge
   integer, intent(in) :: jat

   !> Derivatives dq_j/dR_i for all atoms i, dimension (3, nat)
   real(wp), intent(out) :: dqdr(:, :)

   integer :: iat
   integer(i8) :: kat, pos

   do iat = 1, size(dqdr, 2)
      dqdr(:, iat) = -cache%dlambdadr(:, iat) * cache%uvec(jat)
   end do

   ! dq_j/dR_i is held at the entry of jat in the row of each neighbor iat
   do kat = list%inl(jat), list%inl(jat + 1) - 1
      iat = list%nlat(kat)
      do pos = list%inl(iat), list%inl(iat + 1) - 1
         if (list%nlat(pos) == jat) then
            dqdr(:, iat) = dqdr(:, iat) + cache%dqdrlist(:, pos)
            exit
         end if
      end do
   end do

end subroutine get_dqdr_row


!> External gradient calculation using the adjoint state method
subroutine get_external_gradient(self, mol, solver, cache, error, &
   & dfdq, dfdr, dfdL, list, unit, verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(inout), target :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the objective w.r.t. atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> External gradient w.r.t. positions
   real(wp), intent(inout) :: dfdr(:, :)

   !> External gradient w.r.t. lattice vectors
   real(wp), intent(inout) :: dfdL(:, :)

   !> Neighborlist optional type
   type(csr_list), intent(in), target, optional :: list

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   real(wp), allocatable :: padj(:)
   integer :: print_unit, verbosity_solve
   type(timer_type) :: timer

   verbosity_solve = 0
   if (present(verbosity)) verbosity_solve = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   call timer%push("external_gradient")
   call get_adjoint_vector(mol, solver, cache, error, dfdq, padj, list)
   if (allocated(error)) return

   ! External gradient by adjoint contraction
   call self%get_grad(mol, cache, padj(:mol%nat), dfdr, dfdL, error, &
      & alpha=-1.0_wp, beta=1.0_wp, list=list)
   if (allocated(error)) return

   ! pop dfdr timer
   call timer%pop
   call print_gradient_time(print_unit, verbosity_solve, &
      & timer%get("external_gradient"))

end subroutine get_external_gradient


!> Solve the adjoint system A^T p = (df/dq, 0) with the cached Coulomb matrix
subroutine get_adjoint_vector(mol, solver, cache, error, dfdq, padj, list)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver for the adjoint system
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve
   type(mchrg_cache), intent(inout), target :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. the atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Adjoint vector and Lagrange multiplier
   real(wp), allocatable, intent(out) :: padj(:)

   !> Optional CSR neighbour list, must be the one used to update the cache
   type(csr_list), intent(in), target, optional :: list

   real(wp), allocatable :: rhs(:), yvec(:), ones(:)
   class(trialprod), allocatable :: tprod

   allocate(padj(mol%nat + 1))

   ! The bordered inverse acts on (df/dq, 0) through its atomic block only, the
   ! inverse of the iterative solver is already projected and has no border
   if (allocated(cache%ainv) .and. .not. present(list)) then
      padj(mol%nat + 1) = 0.0_wp
      call gemv(cache%ainv(:, :mol%nat), dfdq, padj(:size(cache%ainv, 1)))
      return
   end if

   call new_trialprod(tprod, cache, list)

   ! One bordered solve, the atomic block alone may be singular
   if (.not. solver%need_uncons) then
      allocate(rhs(mol%nat + 1))
      rhs(:mol%nat) = dfdq
      rhs(mol%nat + 1) = 0.0_wp
      call solver%solve(tprod, rhs, padj, error)
      return
   end if

   ! Unconstrained system on the atomic block: A*y = df/dq
   allocate(yvec(mol%nat))
   call solver%solve(tprod, dfdq, yvec, error)
   if (allocated(error)) return

   ! Response to a uniform unit potential, A*u = 1, unless kept by the solve
   if (.not. allocated(cache%uvec)) then
      allocate(cache%uvec(mol%nat), ones(mol%nat))
      ones(:) = 1.0_wp
      call solver%solve(tprod, ones, cache%uvec, error)
      if (allocated(error)) then
         deallocate(cache%uvec)
         return
      end if
   end if

   ! Project out the total charge constraint
   padj(mol%nat + 1) = sum(yvec) / (sum(cache%uvec) + tiny(1.0_wp))
   padj(:mol%nat) = yvec - padj(mol%nat + 1) * cache%uvec

end subroutine get_adjoint_vector


!> Trial product operator for the dense or the CSR representation of the matrix
subroutine new_trialprod(tprod, cache, list)

   !> Trial product operator
   class(trialprod), allocatable, intent(out) :: tprod

   !> Multicharge cache holding the Coulomb matrix
   type(mchrg_cache), intent(in), target :: cache

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), target, optional :: list

   type(csr_trialprod), allocatable :: csr_tprod

   if (present(list)) then
      allocate(csr_tprod)
      csr_tprod%list => list
      call move_alloc(csr_tprod, tprod)
   else
      allocate(dense_trialprod :: tprod)
   end if
   tprod%cache => cache

end subroutine new_trialprod


!> Check that a CSR neighbour list is sorted and holds the images of its pairs
subroutine check_list(mol, list, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   if (list%complete .and. .not. is_sorted_list(mol%nat, list)) then
      call fatal_error(error, "The charge model requires an upper triangular or a "//&
         & "sorted complete neighbour list, see sort_neighborlist")
      return
   end if
   if (.not. any(mol%periodic)) return

   ! The lattice sums run over the images of each pair stored in the list
   if (.not. allocated(list%inltr) .or. .not. allocated(list%nltr)) then
      call fatal_error(error, "Periodic neighbour list has to provide the "//&
         & "lattice translations of its pairs, generate it without a "//&
         & "Wigner-Seitz cell")
      return
   end if

end subroutine check_list


!> Lattice translations of the lattice sums, a neighbour list already holds them
subroutine get_trans(self, mol, trans, error, list)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations, only the origin for molecules
   real(wp), allocatable, intent(out) :: trans(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional CSR neighbour list
   type(csr_list), intent(in), optional :: list

   if (present(list)) then
      if (allocated(list%trans)) then
         trans = list%trans
         return
      end if
   end if

   call get_lattice_points(mol%periodic, mol%lattice, self%ncoord%cutoff, trans, &
      & error)

end subroutine get_trans


!> Whether each row holds its diagonal followed by the neighbors in descending
!> order, i.e. the upper triangle precedes the lower one
pure function is_sorted_list(nat, list) result(sorted)

   !> Number of rows
   integer, intent(in) :: nat

   !> CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Whether all rows are sorted
   logical :: sorted

   integer :: iat
   integer(i8) :: kat

   sorted = .true.
   do iat = 1, nat
      if (list%nlat(list%inl(iat)) /= iat) sorted = .false.
      do kat = list%inl(iat) + 2, list%inl(iat + 1) - 1
         if (list%nlat(kat) > list%nlat(kat - 1)) sorted = .false.
      end do
      if (.not. sorted) return
   end do

end function is_sorted_list


!> Local charges from the electronegativity weighted CN
subroutine local_charge(self, mol, trans, qloc, dqlocdr, dqlocdL, list)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice points
   real(wp), intent(in) :: trans(:, :)

   !> Local atomic partial charges
   real(wp), intent(out) :: qloc(:)

   !> Optional derivative of local atomic partial charges w.r.t. atomic positions
   real(wp), intent(out), optional :: dqlocdr(:, :, :)

   !> Optional derivative of local atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out), optional :: dqlocdL(:, :, :)

   !> Optional CSR neighbour list for the electronegativity weighted CN
   type(csr_list), intent(in), optional :: list

   call get_local_charge(self%ncoord_en, mol, trans, qloc, dqlocdr, dqlocdL, list)

end subroutine local_charge


!> Write the timings of the charge model solve
subroutine write_timings(unit, timer)

   !> Output unit
   integer, intent(in) :: unit

   !> Timer holding the accumulated times of all steps
   type(timer_type), intent(in) :: timer

   character(len=*), parameter :: labels(*) = [character(len=20) :: &
      & "setup", "solve", "energy", "derivatives", "gradient", "charge derivatives"]
   integer :: it
   real(wp) :: ttime, stime

   ttime = timer%get("total")
   write(unit, "(a)") "Timings"
   write(unit, "(1x, a, 16x, a)") "total:", format_time(ttime)
   do it = 1, size(labels)
      stime = timer%get(trim(labels(it)))
      if (stime <= epsilon(0.0_wp)) cycle
      write(unit, "(1x, '- ', a, a, ' (', i3, '%)')") labels(it), format_time(stime), &
         & int(stime / ttime * 100)
   end do
   write(unit, "(a)")

end subroutine write_timings


!> Print header for gradient calculations
subroutine print_gradient_header(unit, verbosity, timer)
   !> Output unit
   integer, intent(in) :: unit

   !> Verbosity level
   integer, intent(in) :: verbosity

   !> Elapsed gradient setup time
   real(wp), intent(in) :: timer

   if (verbosity > 0) then
      write(unit, '(54("-"))')
      write(unit, '(17x, a)') "Gradient Calculations"
      write(unit, '(54("-"))')
      write(unit, "(a)") ''
      if (verbosity > 1) then
         write(unit, '(a, 1x, a)') "Gradient setup time : ", format_time(timer)
         write(unit, "(a)") ''
      end if
   end if
end subroutine print_gradient_header


!> Print gradient calculation time
subroutine print_gradient_time(unit, verbosity, timer)
   !> Output unit
   integer, intent(in) :: unit

   !> Verbosity level
   integer, intent(in) :: verbosity

   !> Elapsed gradient calculation time
   real(wp), intent(in) :: timer

   if (verbosity > 1) then
      write(unit, '(a, 1x, a)') "Gradient calculation time : ", format_time(timer)
      write(unit, "(a)") ''
   end if
end subroutine print_gradient_time


!> Compute the nuclear Hessian of the electrostatic energy
subroutine get_electrostatic_hessian_dense(self, mol, solver, cache, &
   & error, hessian, dsigmadL, gradient, sigma, unit, verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular nuclear Hessian
   real(wp), intent(out) :: hessian(:, :)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Optional gradient of the energy, added to
   real(wp), intent(inout), optional, contiguous :: gradient(:, :)

   !> Optional virial of the energy, added to
   real(wp), intent(inout), optional, contiguous :: sigma(:, :)

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)

   if (present(gradient) .and. present(sigma)) then
      call self%get_electrostatic_gradient(mol, cache, error, gradient, sigma, &
         & unit=unit, verbosity=verbosity)
      if (allocated(error)) return
   end if

   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call self%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, dqdL=dqdL, &
      & unit=unit, verbosity=verbosity)
   if (allocated(error)) return

   ! Second derivatives of 0.5 * q^T A q - q^T X at fixed charges
   hessian(:, :) = 0.0_wp
   dsigmadL(:, :, :, :) = 0.0_wp
   call self%get_explicit_hessian(mol, cache, cache%vrhs(:mol%nat), hessian, &
      & dsigmadL, error, alpha=0.5_wp, beta=-1.0_wp)
   if (allocated(error)) return

   call self%get_implicit_hessian(mol, cache, hessian, dsigmadL, dqdr, dqdL)
   deallocate(dqdr, dqdL, cache%dabdr, cache%dabdL, cache%ainv)

end subroutine get_electrostatic_hessian_dense


!> Compute the molecular nuclear Hessian of the electrostatic energy on a list
subroutine get_electrostatic_hessian_list(self, mol, solver, cache, &
   & error, hessian, dsigmadL, list, half, gradient, sigma, unit, verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular nuclear Hessian in compressed storage, its blocks are formed on
   !> half (if given), on hessian%list (if already set), or on list
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Sorted complete neighborlist, walked along the complete rows
   type(csr_list), intent(in) :: list

   !> Optional sorted half list of the update holding the pair arrays and blocks
   type(csr_list), intent(in), optional :: half

   !> Optional gradient of the energy, added to
   real(wp), intent(inout), optional, contiguous :: gradient(:, :)

   !> Optional virial of the energy, added to
   real(wp), intent(inout), optional, contiguous :: sigma(:, :)

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   real(wp) :: tgroup(2)
   type(timer_type) :: timer
   integer :: print_unit, verbosity_hess

   ! Select the block list: explicit half list, pre-assigned list, or complete list
   if (present(half)) then
      hessian%list = half
   else if (.not. allocated(hessian%list)) then
      hessian%list = list
   end if
   call check_hessian_setup(self, mol, list, error)
   if (allocated(error)) return

   print_unit = output_unit
   if (present(unit)) print_unit = unit
   verbosity_hess = 0
   if (present(verbosity)) verbosity_hess = verbosity

   ! The pair arrays of the gradient live on the list of the update
   if (present(gradient) .and. present(sigma)) then
      call self%get_electrostatic_gradient(mol, cache, error, gradient, sigma, &
         & hessian%list, unit, verbosity)
      if (allocated(error)) return
   end if

   call timer%push("total")

   ! Partial derivatives dX/dR - dA/dR*q and the inverse on the list
   call print_hessian_header(print_unit, verbosity_hess)
   call timer%push("dabdr")
   call ensure_partial_derivs(self, mol, cache, list)
   call timer%pop
   if (allocated(cache%tpos)) deallocate(cache%tpos)
   call timer%push("inverse")
   select type (solver)
   class is (cg_solver)
      call get_inverse_list(mol, solver, cache, list, error, hessian%list)
   end select
   call timer%pop
   if (allocated(error)) return
   deallocate(cache%alist)

   call hessian%init()
   dsigmadL(:, :, :, :) = 0.0_wp

   ! Response of the charges, -(dX/dR - dA/dR*q)^T dq/dR
   call timer%push("implicit")
   call self%get_implicit_hessian(mol, cache, hessian, dsigmadL, list, &
      & times=tgroup)
   call timer%pop
   deallocate(cache%ainvlist, cache%dabdrlist, cache%dabdL)

   ! Second derivatives of 0.5 * q^T A q - q^T X at fixed charges
   call timer%push("explicit")
   call self%get_explicit_hessian(mol, cache, cache%vrhs(:mol%nat), hessian, &
      & dsigmadL, error, list, alpha=0.5_wp, beta=-1.0_wp)
   call timer%pop
   call timer%pop
   if (allocated(error)) return

   if (verbosity_hess > 0) call print_hessian_stages(print_unit, timer, tgroup)

end subroutine get_electrostatic_hessian_list


!> Check that the complete list and the model suit the Hessian on a neighborlist
subroutine check_hessian_setup(self, mol, list, error)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   ! With a half list for the update, the complete list was not checked before
   call check_list(mol, list, error)
   if (allocated(error)) return

   if (.not. list%complete) then
      call fatal_error(error, "The Hessian on a neighborlist requires a sorted "// &
         & "complete list, see sort_neighborlist")
      return
   end if

   ! The mirrored CN derivatives of the pair arrays hold only without CN cap
   if (self%ncoord%cut > 0.0_wp .or. self%ncoord_en%cut > 0.0_wp) then
      call fatal_error(error, "The Hessian on a neighborlist requires the "// &
         & "coordination numbers without cap")
   end if

end subroutine check_hessian_setup


!> Compute the implicit Hessian of the electrostatic energy
subroutine get_implicit_hessian_dense(self, mol, cache, hessian, &
   & dsigmadL, dqdr, dqdL)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache handling
   type(mchrg_cache), intent(in) :: cache

   !> Molecular nuclear Hessian
   real(wp), intent(inout) :: hessian(:, :)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d),
   !> added to
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Derivatives of the charges w.r.t. positions, dqdr(:, x, b) = dq_b/dR_x
   real(wp), intent(in) :: dqdr(:, :, :)

   !> Derivatives of the charges w.r.t. strain
   real(wp), intent(in) :: dqdL(:, :, :)

   real(wp) :: hess9(9, 9)

   call gemm(reshape(cache%dabdr(:, :, :mol%nat), [3 * mol%nat, mol%nat]), &
      & reshape(dqdr, [3 * mol%nat, mol%nat]), hessian, transb='t', &
      & alpha=-1.0_wp, beta=1.0_wp)

   ! Strain response of the charges, -dB/deps^T dq/deps
   call gemm(reshape(cache%dabdL(:, :, :mol%nat), [9, mol%nat]), &
      & reshape(dqdL, [9, mol%nat]), hess9, transb='t')
   dsigmadL(:, :, :, :) = dsigmadL - reshape(hess9, [3, 3, 3, 3])

end subroutine get_implicit_hessian_dense


!> Compute the implicit Hessian of the electrostatic energy on a list
subroutine get_implicit_hessian_list(self, mol, cache, hessian, &
   & dsigmadL, list, times)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache handling
   type(mchrg_cache), intent(in) :: cache

   !> Molecular nuclear Hessian in compressed storage
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d),
   !> added to
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Multicharge neighborlist type (sorted complete)
   type(csr_list), intent(in) :: list

   !> Times of the group derivatives and their contraction
   real(wp), intent(out), optional :: times(2)

   real(wp) :: tgroup(2), hess9(9, 9)
   integer, allocatable :: order(:)
   real(wp), allocatable :: dqdL(:, :, :)

   call get_spatial_order(mol%xyz, order)
   call add_implicit_blocks_list(mol, cache, hessian, list, order, tgroup)
   if (present(times)) times(:) = tgroup

   ! Strain response of the charges with the inverse on the list of the blocks
   allocate(dqdL(3, 3, mol%nat))
   call get_dqdL_list(mol, cache, hessian%list, dqdL)
   call gemm(reshape(cache%dabdL(:, :, :mol%nat), [9, mol%nat]), &
      & reshape(dqdL, [9, mol%nat]), hess9, transb='t')
   dsigmadL(:, :, :, :) = dsigmadL - reshape(hess9, [3, 3, 3, 3])

   call get_constraint_factors(mol, cache, list, hessian%dlambda)
   hessian%weight = sum(cache%uvec)
   if (allocated(hessian%wvec)) deallocate(hessian%wvec)

end subroutine get_implicit_hessian_list


!> Add the implicit blocks for groups of atoms on a sorted complete list
subroutine add_implicit_blocks_list(mol, cache, hessian, list, order, times, &
   & external, d2fdq2, d2fdq2_list)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the inverse, partial and mixed derivatives
   type(mchrg_cache), intent(in) :: cache

   !> Molecular nuclear Hessian with allocated blocks on its list, the list of
   !> the update with the inverse on its upper triangle
   type(mchrg_hessian), intent(inout) :: hessian

   !> Sorted complete neighborlist of the partial derivatives
   type(csr_list), intent(in) :: list

   !> Atoms in the spatial order of the groups
   integer, intent(in), contiguous :: order(:)

   !> Times of the group derivatives and their contraction
   real(wp), intent(out) :: times(2)

   !> Whether to assemble the implicit blocks for an external function of the charges
   logical, intent(in), optional :: external

   !> Optional second derivatives of an external function w.r.t. the charges
   real(wp), intent(in), contiguous, optional :: d2fdq2(:)

   !> Optional sorted complete list of the second derivatives w.r.t. the charges
   type(csr_list), intent(in), optional :: d2fdq2_list

   integer :: igrp, ngrp, nbmax, numax, x0, ng, i, a, na, xat, yat, nb, nu, n, u
   integer :: act(max_group)
   integer(i8) :: hat, tick(3), rate
   real(wp) :: scale, tpan, tcon
   real(wp) :: blk(3, 3, max_group)
   logical :: ext, has_d2f
   integer, allocatable :: bloc(:), hloc(:), blist(:), ulist(:)
   integer(i8), allocatable :: hfin(:), ufin_d2f(:), qpos(:, :), jmap(:, :)
   real(wp), allocatable :: pan(:, :), qcol(:, :), pcol(:, :)

   times(:) = 0.0_wp
   ngrp = (mol%nat + max_group - 1) / max_group
   if (ngrp < 1) return
   nbmax = min(mol%nat, max_group &
      & * int(maxval(list%inl(2:mol%nat + 1) - list%inl(:mol%nat))))
   numax = nbmax
   has_d2f = present(d2fdq2) .and. present(d2fdq2_list)
   ext = has_d2f
   if (present(external)) ext = external
   scale = -1.0_wp
   if (ext) scale = 1.0_wp

   ! Rows of the blocks and of the inverse
   allocate(hfin(mol%nat))
   do i = 1, mol%nat
      hfin(i) = find_lower_start(hessian%list, i) - 1_i8
   end do
   if (has_d2f) then
      allocate(ufin_d2f(mol%nat))
      do i = 1, mol%nat
         ufin_d2f(i) = find_lower_start(d2fdq2_list, i) - 1_i8
      end do
   end if

   ! bloc and hloc hold the position of each atom in the unions of the group
   tpan = 0.0_wp
   tcon = 0.0_wp
   !$omp parallel default(none) &
   !$omp shared(mol, cache, hessian, list, hfin, ufin_d2f, order, ngrp, nbmax) &
   !$omp shared(numax, ext, has_d2f, scale, d2fdq2, d2fdq2_list) &
   !$omp private(igrp, x0, ng, i, a, na, act, xat, yat, nb, nu, n, u, hat, tick, rate) &
   !$omp private(bloc, hloc, blist, ulist, qpos, jmap, pan, qcol, pcol, blk) &
   !$omp reduction(+:tpan, tcon)
   allocate(bloc(mol%nat), hloc(mol%nat), source=0)
   allocate(blist(nbmax), ulist(numax), qpos(max_group, nbmax), &
      & jmap(max_group, numax), pan(3 * max_group, nbmax), &
      & qcol(3 * max_group, nbmax))
   if (ext) allocate(pcol(3 * max_group, nbmax))
   !$omp do schedule(runtime)
   do igrp = 1, ngrp
      call system_clock(tick(1), rate)
      x0 = max_group * (igrp - 1)
      ng = min(max_group, mol%nat - x0)

      call get_group_dqdr(cache, list, hessian%list, hfin, order(x0 + 1:x0 + ng), &
         & nb, bloc, blist, qpos, pan, qcol)
      if (ext) then
         if (has_d2f) then
            call get_group_dpdr(cache, hessian%list, hfin, ng, nb, bloc, blist, &
               & qpos, qcol, pan, pcol, d2fdq2, d2fdq2_list, ufin_d2f)
         else
            call get_group_dpdr(cache, hessian%list, hfin, ng, nb, bloc, blist, &
               & qpos, qcol, pan, pcol)
         end if
      end if
      call system_clock(tick(2))

      nu = 0
      do i = 1, ng
         xat = order(x0 + i)
         do hat = hessian%list%inl(xat), hfin(xat)
            yat = hessian%list%nlat(hat)
            if (hloc(yat) == 0) then
               nu = nu + 1
               hloc(yat) = nu
               ulist(nu) = yat
               jmap(:ng, nu) = 0
            end if
            jmap(i, hloc(yat)) = hat
         end do
      end do

      do u = 1, nu
         yat = ulist(u)
         hloc(yat) = 0
         na = 0
         do i = 1, ng
            hat = jmap(i, u)
            if (hat == 0) cycle
            na = na + 1
            act(na) = i
         end do
         if (ext) then
            call add_column_products_ext(list, cache%dabdrlist, cache%dafdrlist, &
               & yat, bloc, pcol, qcol, na, act, blk)
         else
            call add_column_products(list, cache%dabdrlist, yat, bloc, qcol, &
               & na, act, blk)
         end if
         do a = 1, na
            i = act(a)
            hat = jmap(i, u)
            if (yat == order(x0 + i)) then
               hessian%hesslist(:, :, hat) = hessian%hesslist(:, :, hat) &
                  & + 0.5_wp * scale * (blk(:, :, a) + transpose(blk(:, :, a)))
            else
               hessian%hesslist(:, :, hat) = hessian%hesslist(:, :, hat) &
                  & + scale * blk(:, :, a)
            end if
         end do
      end do
      do n = 1, nb
         bloc(blist(n)) = 0
      end do
      call system_clock(tick(3))
      tpan = tpan + real(tick(2) - tick(1), wp) / real(rate, wp)
      tcon = tcon + real(tick(3) - tick(2), wp) / real(rate, wp)
   end do
   !$omp end do
   deallocate(bloc, hloc, blist, ulist, qpos, jmap, pan, qcol)
   if (ext) deallocate(pcol)
   !$omp end parallel
   times(:) = [tpan, tcon]

end subroutine add_implicit_blocks_list


!> Derivatives of the adjoint vector for a group of atoms
subroutine get_group_dpdr(cache, half, hfin, ng, nb, bloc, blist, qpos, qcol, &
   & pan, pcol, d2fdq2, d2fdq2_list, ufin_d2f)

   !> Cache with the inverse and the mixed derivatives on the list
   type(mchrg_cache), intent(in) :: cache

   !> Sorted list of the update with the inverse on its upper triangle
   type(csr_list), intent(in) :: half

   !> End of the upper triangle in each row of the list of the inverse
   integer(i8), intent(in), contiguous :: hfin(:)

   !> Number of atoms in the group
   integer, intent(in) :: ng

   !> Number of atoms in the union of the neighbors of the group
   integer, intent(in) :: nb

   !> Index of each atom in the union, zero outside
   integer, intent(in), contiguous :: bloc(:)

   !> Atoms of the union
   integer, intent(in), contiguous :: blist(:)

   !> Position of the entry of each union atom in the row of x
   integer(i8), intent(in), contiguous :: qpos(:, :)

   !> Charge derivatives dq_b/dR_x of the union
   real(wp), intent(in), contiguous :: qcol(:, :)

   !> Workspace for G + d2f/dq2 dq/dR of the union
   real(wp), intent(inout), contiguous :: pan(:, :)

   !> Derivatives dp_b/dR_x of the adjoint vector of the union
   real(wp), intent(inout), contiguous :: pcol(:, :)

   !> Optional second derivatives w.r.t. the charges on the upper triangle of their list
   real(wp), intent(in), contiguous, optional :: d2fdq2(:)

   !> Optional sorted complete list of the second derivatives w.r.t. the charges
   type(csr_list), intent(in), optional :: d2fdq2_list

   !> Optional end of the upper triangle in each row of d2fdq2_list
   integer(i8), intent(in), contiguous, optional :: ufin_d2f(:)

   integer :: n, i
   integer(i8) :: kat

   ! G + d2f/dq2 dq/dR on the neighbors of x
   if (present(d2fdq2) .and. present(d2fdq2_list) .and. present(ufin_d2f)) then
      call multiply_group_list(d2fdq2_list, ufin_d2f, d2fdq2, nb, bloc, blist, &
         & qcol, pan)
      do n = 1, nb
         do i = 1, ng
            kat = qpos(i, n)
            if (kat > 0) then
               pan(3 * i - 2:3 * i, n) = pan(3 * i - 2:3 * i, n) &
                  & + cache%dafdrlist(:, kat)
            else
               pan(3 * i - 2:3 * i, n) = 0.0_wp
            end if
         end do
      end do
   else
      do n = 1, nb
         do i = 1, ng
            kat = qpos(i, n)
            if (kat > 0) then
               pan(3 * i - 2:3 * i, n) = cache%dafdrlist(:, kat)
            else
               pan(3 * i - 2:3 * i, n) = 0.0_wp
            end if
         end do
      end do
   end if

   ! Product with the inverse on the neighbors of x
   call multiply_group_list(half, hfin, cache%ainvlist, nb, bloc, blist, pan, &
      & pcol)
   do n = 1, nb
      do i = 1, ng
         if (qpos(i, n) == 0) pcol(3 * i - 2:3 * i, n) = 0.0_wp
      end do
   end do

end subroutine get_group_dpdr


!> Compute the products of a column of partial derivatives with group derivatives
pure subroutine add_column_products(list, dlist, yat, bloc, col, na, act, blk)

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Partial derivatives on the list, the row of y holds the column y
   real(wp), intent(in), contiguous :: dlist(:, :)

   !> Atom of the column
   integer, intent(in) :: yat

   !> Index of each atom in the union, zero outside
   integer, intent(in), contiguous :: bloc(:)

   !> Derivatives of the group for the union with leading dimension 3 * max_group
   real(wp), intent(in) :: col(3 * max_group, *)

   !> Number of group atoms with an upper-triangle block with y
   integer, intent(in) :: na

   !> Indices of the active group atoms
   integer, intent(in) :: act(max_group)

   !> 3x3 blocks for the active group atoms
   real(wp), intent(out) :: blk(3, 3, max_group)

   integer :: a, ic, n
   integer(i8) :: kat
   real(wp) :: dy(3)

   blk(:, :, :na) = 0.0_wp
   if (na == max_group) then
      do kat = list%inl(yat), list%inl(yat + 1) - 1
         n = bloc(list%nlat(kat))
         if (n == 0) cycle
         dy(:) = dlist(:, kat)
         do a = 1, max_group
            ic = 3 * (a - 1)
            blk(:, 1, a) = blk(:, 1, a) + dy * col(ic + 1, n)
            blk(:, 2, a) = blk(:, 2, a) + dy * col(ic + 2, n)
            blk(:, 3, a) = blk(:, 3, a) + dy * col(ic + 3, n)
         end do
      end do
   else
      do kat = list%inl(yat), list%inl(yat + 1) - 1
         n = bloc(list%nlat(kat))
         if (n == 0) cycle
         dy(:) = dlist(:, kat)
         do a = 1, na
            ic = 3 * (act(a) - 1)
            blk(:, 1, a) = blk(:, 1, a) + dy * col(ic + 1, n)
            blk(:, 2, a) = blk(:, 2, a) + dy * col(ic + 2, n)
            blk(:, 3, a) = blk(:, 3, a) + dy * col(ic + 3, n)
         end do
      end do
   end if

end subroutine add_column_products


!> Compute the fused products of two columns of partial derivatives with group derivatives
pure subroutine add_column_products_ext(list, dlist1, dlist2, yat, bloc, col1, &
   & col2, na, act, blk)

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> First partial derivatives on the list
   real(wp), intent(in), contiguous :: dlist1(:, :)

   !> Second partial derivatives on the list
   real(wp), intent(in), contiguous :: dlist2(:, :)

   !> Atom of the column
   integer, intent(in) :: yat

   !> Index of each atom in the union, zero outside
   integer, intent(in), contiguous :: bloc(:)

   !> First derivatives of the group for the union
   real(wp), intent(in) :: col1(3 * max_group, *)

   !> Second derivatives of the group for the union
   real(wp), intent(in) :: col2(3 * max_group, *)

   !> Number of group atoms with an upper-triangle block with y
   integer, intent(in) :: na

   !> Indices of the active group atoms
   integer, intent(in) :: act(max_group)

   !> 3x3 blocks for the active group atoms
   real(wp), intent(out) :: blk(3, 3, max_group)

   integer :: a, ic, n
   integer(i8) :: kat
   real(wp) :: dy1(3), dy2(3)

   blk(:, :, :na) = 0.0_wp
   do kat = list%inl(yat), list%inl(yat + 1) - 1
      n = bloc(list%nlat(kat))
      if (n == 0) cycle
      dy1(:) = dlist1(:, kat)
      dy2(:) = dlist2(:, kat)
      do a = 1, na
         ic = 3 * (act(a) - 1)
         blk(:, 1, a) = blk(:, 1, a) + dy1 * col1(ic + 1, n) + dy2 * col2(ic + 1, n)
         blk(:, 2, a) = blk(:, 2, a) + dy1 * col1(ic + 2, n) + dy2 * col2(ic + 2, n)
         blk(:, 3, a) = blk(:, 3, a) + dy1 * col1(ic + 3, n) + dy2 * col2(ic + 3, n)
      end do
   end do

end subroutine add_column_products_ext


!> Compute the nuclear Hessian of an external function of the charges
subroutine get_external_hessian_dense(self, mol, solver, cache, &
   & error, dfdq, hessian, dsigmadL, d2fdq2, dfdrdq, gradient, sigma, unit, &
   & verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. atomic charges
   real(wp), intent(in) :: dfdq(:)

   !> Nuclear Hessian of the external function without d2f/dR2
   real(wp), intent(out) :: hessian(:, :)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Optional second derivative of the external function w.r.t. atomic charges
   real(wp), intent(in), optional :: d2fdq2(:, :)

   !> Optional mixed derivative of the external function w.r.t. positions and charges
   real(wp), intent(in), optional :: dfdrdq(:, :, :)

   !> Optional gradient of the external function, added to
   real(wp), intent(inout), optional, contiguous :: gradient(:, :)

   !> Optional virial of the external function, added to
   real(wp), intent(inout), optional, contiguous :: sigma(:, :)

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :), padj(:)
   real(wp), allocatable :: gmat(:, :), dqmat(:, :), work9(:, :), hess9(:, :)
   integer :: ndim

   ndim = 3 * mol%nat

   call get_adjoint_vector(mol, solver, cache, error, dfdq, padj)
   if (allocated(error)) return

   ! External gradient by adjoint contraction
   if (present(gradient) .and. present(sigma)) then
      call self%get_grad(mol, cache, padj(:mol%nat), gradient, sigma, error, &
         & alpha=-1.0_wp, beta=1.0_wp)
      if (allocated(error)) return
   end if

   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   call self%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, dqdL=dqdL, &
      & unit=unit, verbosity=verbosity)
   if (allocated(error)) return

   ! Mixed derivatives of the Lagrangian, G^T = d2f/dRdq - dA/dR*p
   call new_partial_derivs(mol, cache, dafdr=.true.)
   call self%get_coulomb_derivs(mol, cache, alpha=-1.0_wp, &
      & p=padj(:mol%nat), dadr=cache%dafdr, dadL=cache%dafdL)
   if (present(dfdrdq)) cache%dafdr = cache%dafdr + dfdrdq

   call gemm(reshape(cache%dafdr, [ndim, mol%nat]), &
      & reshape(dqdr, [ndim, mol%nat]), hessian, transb='t')
   if (present(d2fdq2)) call gemm(dqdr, d2fdq2, cache%dafdr, beta=1.0_wp)
   call gemm(reshape(dqdr, [ndim, mol%nat]), &
      & reshape(cache%dafdr, [ndim, mol%nat]), hessian, transb='t', &
      & beta=1.0_wp)
   deallocate(cache%dafdr)

   ! Strain derivative from the same terms, G = -dA/deps*p, strain responses dq/deps
   gmat = reshape(cache%dafdL(:, :, :mol%nat), [9, mol%nat])
   dqmat = reshape(dqdL, [9, mol%nat])
   allocate(work9(9, mol%nat), hess9(9, 9))
   work9(:, :) = gmat
   if (present(d2fdq2)) call gemm(dqmat, d2fdq2, work9, beta=1.0_wp)
   call gemm(gmat, dqmat, hess9, transb='t')
   call gemm(dqmat, work9, hess9, transb='t', beta=1.0_wp)
   dsigmadL(:, :, :, :) = reshape(hess9, [3, 3, 3, 3])
   deallocate(cache%dafdL)

   ! Second derivatives of p^T (X - A*q) at fixed charges and adjoint vector
   call self%get_explicit_hessian(mol, cache, padj(:mol%nat), hessian, dsigmadL, &
      & error, alpha=-1.0_wp, beta=1.0_wp)

end subroutine get_external_hessian_dense


!> Compute the nuclear Hessian of an external function on a list
subroutine get_external_hessian_list(self, mol, solver, cache, &
   & error, dfdq, hessian, dsigmadL, list, d2fdq2, d2fdq2_list, &
   & dfdrdq, dfdrdq_list, half, gradient, sigma, unit, verbosity)

   !> Electronegativity-equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. atomic charges
   real(wp), intent(in) :: dfdq(:)

   !> Molecular nuclear Hessian in compressed storage
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(out) :: dsigmadL(:, :, :, :)

   !> Neighborlist type (sorted complete)
   type(csr_list), intent(in) :: list

   !> Optional second derivative of the external function w.r.t. atomic charges
   real(wp), intent(in), contiguous, optional :: d2fdq2(:)

   !> Sorted complete list of the second derivative w.r.t. atomic charges
   type(csr_list), intent(in), optional :: d2fdq2_list

   !> Optional mixed derivative of the external function w.r.t. positions and charges
   real(wp), intent(in), optional :: dfdrdq(:, :)

   !> Sorted complete list of the mixed derivative w.r.t. positions and charges
   type(csr_list), intent(in), optional :: dfdrdq_list

   !> Optional sorted half list of the update holding the pair arrays and blocks
   type(csr_list), intent(in), optional :: half

   !> Optional gradient of the external function, added to
   real(wp), intent(inout), optional, contiguous :: gradient(:, :)

   !> Optional virial of the external function, added to
   real(wp), intent(inout), optional, contiguous :: sigma(:, :)

   !> Output unit
   integer, intent(in), optional :: unit

   !> Verbosity level
   integer, intent(in), optional :: verbosity

   integer :: print_unit, verbosity_hess, kat0, lat
   integer(i8) :: kat
   real(wp) :: tgroup(2), hess9(9, 9)
   integer, allocatable :: order(:)
   real(wp), allocatable :: padj(:), fuvec(:), tvec(:), dqdL(:, :, :), gmat(:, :)
   real(wp), allocatable :: work9(:, :)
   type(timer_type) :: timer
   logical :: has_d2f, has_dfdr

   ! Select the block list: explicit half list, pre-assigned list, or complete list
   if (present(half)) then
      hessian%list = half
   else if (.not. allocated(hessian%list)) then
      hessian%list = list
   end if
   call check_hessian_setup(self, mol, list, error)
   if (allocated(error)) return

   has_d2f = present(d2fdq2)
   has_dfdr = present(dfdrdq)

   print_unit = output_unit
   if (present(unit)) print_unit = unit
   verbosity_hess = 0
   if (present(verbosity)) verbosity_hess = verbosity

   call timer%push("total")

   ! Adjoint vector p = S df/dq and optional response of the charge constraint
   call timer%push("adjoint")
   ! The solves with J only read its upper triangle on the list of the update
   call get_adjoint_vector(mol, solver, cache, error, dfdq, padj, hessian%list)
   if (.not. allocated(error) .and. has_d2f) then
      call get_constraint_response(mol, solver, cache, hessian%list, d2fdq2, &
         & d2fdq2_list, fuvec, tvec, error)
   end if
   call timer%pop
   if (allocated(error)) return

   ! External gradient by adjoint contraction on the list of the update
   if (present(gradient) .and. present(sigma)) then
      call self%get_grad(mol, cache, padj(:mol%nat), gradient, sigma, error, &
         & alpha=-1.0_wp, beta=1.0_wp, list=hessian%list)
      if (allocated(error)) return
   end if

   call print_hessian_header(print_unit, verbosity_hess)
   call timer%push("dabdr")
   call ensure_partial_derivs(self, mol, cache, list)
   call new_partial_derivs(mol, cache, list, dafdr=.true.)
   call self%get_coulomb_derivs(mol, cache, alpha=-1.0_wp, p=padj(:mol%nat), &
      & list=list, dadrlist=cache%dafdrlist, dadL=cache%dafdL)
   if (has_dfdr) call add_list_derivs(mol%nat, list, cache%dafdrlist, &
      & dfdrdq_list, dfdrdq)
   call timer%pop
   if (allocated(cache%tpos)) deallocate(cache%tpos)
   call timer%push("inverse")
   select type (solver)
   class is (cg_solver)
      call get_inverse_list(mol, solver, cache, list, error, hessian%list)
   end select
   call timer%pop
   if (allocated(error)) return
   deallocate(cache%alist)

   ! Strain derivative of the response, G Q^T + Q (G + F Q^T)^T with G = dafdL
   allocate(dqdL(3, 3, mol%nat))
   call get_dqdL_list(mol, cache, hessian%list, dqdL)
   gmat = reshape(cache%dafdL(:, :, :mol%nat), [9, mol%nat])
   work9 = gmat
   if (has_d2f) then
      ! F is symmetric on the upper triangle of its list
      do kat0 = 1, mol%nat
         do kat = d2fdq2_list%inl(kat0), find_lower_start(d2fdq2_list, kat0) - 1
            lat = d2fdq2_list%nlat(kat)
            work9(:, kat0) = work9(:, kat0) &
               & + d2fdq2(kat) * reshape(dqdL(:, :, lat), [9])
            if (lat /= kat0) work9(:, lat) = work9(:, lat) &
               & + d2fdq2(kat) * reshape(dqdL(:, :, kat0), [9])
         end do
      end do
   end if
   call gemm(gmat, reshape(dqdL, [9, mol%nat]), hess9, transb='t')
   call gemm(reshape(dqdL, [9, mol%nat]), work9, hess9, transb='t', beta=1.0_wp)
   dsigmadL(:, :, :, :) = reshape(hess9, [3, 3, 3, 3])
   deallocate(cache%dafdL)

   call hessian%init()
   if (has_d2f) then
      call get_external_constraint_factors(mol, cache, list, hessian, &
         & fuvec=fuvec, tvec=tvec)
   else
      call get_external_constraint_factors(mol, cache, list, hessian)
   end if

   call timer%push("implicit")
   call get_spatial_order(mol%xyz, order)
   if (has_d2f) then
      call add_implicit_blocks_list(mol, cache, hessian, list, order, tgroup, &
         & external=.true., d2fdq2=d2fdq2, d2fdq2_list=d2fdq2_list)
   else
      call add_implicit_blocks_list(mol, cache, hessian, list, order, tgroup, &
         & external=.true.)
   end if
   call timer%pop
   deallocate(cache%ainvlist, cache%dabdrlist, cache%dafdrlist)

   ! Second derivatives of p^T (X - A*q) at fixed charges and adjoint vector
   call timer%push("explicit")
   call self%get_explicit_hessian(mol, cache, padj(:mol%nat), hessian, dsigmadL, &
      & error, list, alpha=-1.0_wp, beta=1.0_wp)
   call timer%pop
   call timer%pop
   if (allocated(error)) return

   if (verbosity_hess > 0) call print_hessian_stages(print_unit, timer, tgroup, &
      & adjoint=.true.)

end subroutine get_external_hessian_list


!> Add partial derivatives on another sorted complete list
subroutine add_list_derivs(nat, list, dlist, plist, pval)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Partial derivatives on the neighborlist
   real(wp), intent(inout) :: dlist(:, :)

   !> Sorted complete list of the added partial derivatives
   type(csr_list), intent(in) :: plist

   !> Added partial derivatives on their list
   real(wp), intent(in) :: pval(:, :)

   integer :: xat
   integer(i8) :: kat, pat
   integer(i8), allocatable :: loc(:)

   ! loc holds the position of each atom in the row of the neighborlist
   !$omp parallel default(none) shared(nat, list, dlist, plist, pval) &
   !$omp private(xat, kat, pat, loc)
   allocate(loc(nat), source=0_i8)
   !$omp do schedule(runtime)
   do xat = 1, nat
      do kat = list%inl(xat), list%inl(xat + 1) - 1
         loc(list%nlat(kat)) = kat
      end do
      do pat = plist%inl(xat), plist%inl(xat + 1) - 1
         kat = loc(plist%nlat(pat))
         if (kat == 0) cycle
         dlist(:, kat) = dlist(:, kat) + pval(:, pat)
      end do
      do kat = list%inl(xat), list%inl(xat + 1) - 1
         loc(list%nlat(kat)) = 0
      end do
   end do
   !$omp end do
   deallocate(loc)
   !$omp end parallel

end subroutine add_list_derivs


!> Response of the charge constraint to an external function
subroutine get_constraint_response(mol, solver, cache, list, d2fdq2, &
   & d2fdq2_list, fuvec, tvec, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache with the coefficient matrix on the list and the constraint response
   type(mchrg_cache), intent(in), target :: cache

   !> Sorted list of the update with the coefficient matrix on its upper triangle
   type(csr_list), intent(in), target :: list

   !> Second derivative w.r.t. atomic charges on the upper triangle of its list
   real(wp), intent(in), contiguous :: d2fdq2(:)

   !> Sorted complete list of the second derivative w.r.t. atomic charges
   type(csr_list), intent(in) :: d2fdq2_list

   !> Product F u
   real(wp), allocatable, intent(out) :: fuvec(:)

   !> Response t = A^-1 F u
   real(wp), allocatable, intent(out) :: tvec(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   class(trialprod), allocatable :: tprod

   allocate(fuvec(mol%nat), tvec(mol%nat))
   call spsymv_csr(mol%nat, d2fdq2, d2fdq2_list%inl, d2fdq2_list%nlat, cache%uvec, &
         & fuvec, uplo="u")

   call new_trialprod(tprod, cache, list)
   call solver%solve(tprod, fuvec, tvec, error)

end subroutine get_constraint_response


!> Charge constraint factors of the Hessian of an external function
subroutine get_external_constraint_factors(mol, cache, list, hessian, fuvec, &
   & tvec)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the partial and mixed derivatives
   type(mchrg_cache), intent(in) :: cache

   !> Sorted complete neighborlist
   type(csr_list), intent(in) :: list

   !> Molecular nuclear Hessian, receives the factors
   type(mchrg_hessian), intent(inout) :: hessian

   !> Optional product F u of the second derivatives w.r.t. the charges
   real(wp), intent(in), optional :: fuvec(:)

   !> Optional response t = A^-1 F u
   real(wp), intent(in), optional :: tvec(:)

   call get_constraint_factors(mol, cache, list, hessian%dlambda)
   if (allocated(hessian%wvec)) deallocate(hessian%wvec)
   allocate(hessian%wvec(3, mol%nat), source=0.0_wp)
   call add_transposed_product(list, cache%dafdrlist, cache%uvec, hessian%wvec)
   if (present(tvec)) then
      call add_transposed_product(list, cache%dabdrlist, tvec, hessian%wvec)
   end if
   if (present(fuvec)) then
      hessian%weight = dot_product(cache%uvec, fuvec)
   else
      hessian%weight = 0.0_wp
   end if

end subroutine get_external_constraint_factors


!> Print header for the analytical Hessian
subroutine print_hessian_header(unit, verbosity)
   !> Output unit
   integer, intent(in) :: unit

   !> Verbosity level
   integer, intent(in) :: verbosity

   if (verbosity > 0) then
      write(unit, '(54("-"))')
      write(unit, '(18x, a)') "Analytical Hessian"
      write(unit, '(54("-"))')
      write(unit, '(a)') ''
   end if
end subroutine print_hessian_header


!> Print the elapsed time of the stages of the Hessian on a neighborlist
subroutine print_hessian_stages(unit, timer, tgroup, adjoint)
   !> Output unit
   integer, intent(in) :: unit

   !> Timer of the stages
   type(timer_type), intent(in) :: timer

   !> Times of the group derivatives and their contraction
   real(wp), intent(in) :: tgroup(2)

   !> Print the stage of the adjoint solves of an external function
   logical, intent(in), optional :: adjoint

   if (present(adjoint)) then
      if (adjoint) write(unit, '(a, t34, ":", a)') "Adjoint vector", &
         & format_time(timer%get("adjoint"))
   end if
   write(unit, '(a, t34, ":", a)') &
      & "Partial derivatives dB/dR", format_time(timer%get("dabdr")), &
      & "Inverse on the neighborlist", format_time(timer%get("inverse")), &
      & "Implicit Hessian", format_time(timer%get("implicit"))
   write(unit, '(a, t34, ":", 2(1x, f0.3))') &
      & "  S*dB/dR/contraction (thread s)", tgroup
   write(unit, '(a, t34, ":", a)') &
      & "Explicit Hessian", format_time(timer%get("explicit")), &
      & "Total Hessian", format_time(timer%get("total"))
   write(unit, '(a)') ''
end subroutine print_hessian_stages


end module multicharge_model_type
