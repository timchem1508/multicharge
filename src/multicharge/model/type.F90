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

!> @file multicharge/model/type.f90
!> Provides a general base class for the charge models

#ifndef IK
#define IK i4
#endif

!> General charge model
module multicharge_model_type

   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_env, only : timer_type, format_time, error_type, fatal_error, wp, ik => IK
   use mctc_io, only: structure_type
   use mctc_ncoord, only: ncoord_type
   use multicharge_blas, only: symv, gemm
   use multicharge_model_cache, only : mchrg_cache, clear_solve_derivs
   use multicharge_model_hessian, only : add_symmetric_product
   use multicharge_solver_type, only : mchrg_solver_type
   implicit none
   private

   public :: mchrg_model_type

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
      real(wp), allocatable :: kcnrad
      !> Coordination number
      class(ncoord_type), allocatable :: ncoord
      !> Electronegativity weighted CN for local charge
      class(ncoord_type), allocatable :: ncoord_en
   contains
      !> Solve linear equations for the charge model
      procedure :: solve
      !> Gradient of the electrostatic energy at the charges of a solve
      procedure :: get_electrostatic_gradient
      !> Derivatives of the charges w.r.t. positions and lattice vectors
      procedure :: get_charge_derivs
      !> Adjoint gradient of an external function of the charges
      procedure :: get_external_gradient
      !> Contract the second charge response with fixed atomic weights
      procedure :: add_charge_hessian
      !> Model-specific explicit Hessian
      procedure :: add_model_hessian
      !> Calculate local charges from electronegativity weighted CN
      procedure :: local_charge
      !> Update cache
      procedure(update), deferred :: update
      !> Calculate right-hand side (electronegativity)
      procedure(get_xvec), deferred :: get_xvec
      !> Calculate xvec Gradients
      procedure(get_xvec_derivs), deferred :: get_xvec_derivs
      !> Calculate Coulomb matrix
      procedure(get_coulomb_matrix), deferred :: get_coulomb_matrix
      !> Calculate Coulomb matrix derivatives
      procedure(get_coulomb_derivs), deferred :: get_coulomb_derivs
      !> Contract the explicit system derivatives with a charge-like vector
      procedure(get_grad), deferred :: get_grad
   end type mchrg_model_type


   abstract interface

      !> Update the cache for a structure, dropping all derivatives of a previous update
      subroutine update(self, mol, error, cache, trans, qcp)
         import :: mchrg_model_type, structure_type, error_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Multicharge cache with CN, local charges, and Wigner-Seitz cell
         type(mchrg_cache), intent(inout) :: cache

         !> Lattice vectors
         real(wp), intent(in) :: trans(:, :)

         !> Prepare the charge response, dq/dR and the charge Hessian
         logical, intent(in), optional :: qcp
      end subroutine update

      !> Coulomb interaction matrix (A-matrix) construction
      subroutine get_coulomb_matrix(self, mol, cache)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache holding the Coulomb matrix, bordered by the charge constraint
         type(mchrg_cache), intent(inout) :: cache
      end subroutine get_coulomb_matrix

      !> Coulomb matrix derivatives contracted with charges
      subroutine get_coulomb_derivs(self, mol, cache, qvec, dadr, dadL)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Charges contracted with the Coulomb-matrix derivatives
         real(wp), intent(in) :: qvec(:)

         !> Coulomb matrix derivatives w.r.t positions
         real(wp), intent(out), contiguous :: dadr(:, :, :)

         !> Coulomb matrix derivatives w.r.t lattice vectors
         real(wp), intent(out), contiguous :: dadL(:, :, :)
      end subroutine get_coulomb_derivs

      !> Electronegativity vector construction
      subroutine get_xvec(self, mol, cache, xvec)
         import :: mchrg_model_type, mchrg_cache, structure_type, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Electronegativity vector, total charge in the last entry
         real(wp), intent(out) :: xvec(:)
      end subroutine get_xvec

      !> Derivatives of electronegativity vector
      subroutine get_xvec_derivs(self, mol, cache, dxdr, dxdL)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Electronegativity derivatives w.r.t positions
         real(wp), intent(out), contiguous :: dxdr(:, :, :)

         !> Electronegativity derivatives w.r.t lattice vectors
         real(wp), intent(out), contiguous :: dxdL(:, :, :)
      end subroutine get_xvec_derivs

      !> Add alpha p^T (dA/dR q) + beta p^T dx/dR at the cached charges q
      subroutine get_grad(self, mol, cache, pvec, gradient, sigma, error, &
         & alpha, beta)
         import :: mchrg_model_type, structure_type, mchrg_cache, error_type, wp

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

         !> Scaling factor of the Coulomb matrix derivatives (default 1)
         real(wp), intent(in), optional :: alpha

         !> Scaling factor of the electronegativity derivatives (default 1)
         real(wp), intent(in), optional :: beta
      end subroutine get_grad
   end interface

contains

!> Solve the charge model equations for the system prepared in the cache
subroutine solve(self, mol, solver, cache, error, energy, qvec, verbosity, unit)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache prepared by the model update
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional electrostatic energy result
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional atomic partial charges result
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional print verbosity level
   integer, intent(in), optional :: verbosity

   !> Optional output unit
   integer, intent(in), optional :: unit

   integer :: print_level, print_unit
   real(wp) :: lambda
   real(wp), allocatable :: xvec(:), ones(:), qchi(:)
   type(timer_type) :: tmr

   print_level = 0
   if (present(verbosity)) print_level = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   ! New matrices and charges invalidate their inverse
   call clear_solve_derivs(cache)

   call tmr%push("total")

   ! Setup the linear system
   call tmr%push("setup")
   call self%get_coulomb_matrix(mol, cache)
   allocate(xvec(mol%nat + 1))
   call self%get_xvec(mol, cache, xvec)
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
      call solver%solve(cache%amat, ones, cache%uvec, error)
      if (allocated(error)) return

      ! Response to the electronegativities: A*qchi = x
      call solver%solve(cache%amat, xvec(:mol%nat), qchi, error)
      if (allocated(error)) return

      ! Lagrange multiplier enforcing the total charge
      lambda = (sum(qchi) - mol%charge) / (sum(cache%uvec) + tiny(1.0_wp))
      cache%vrhs(:mol%nat) = qchi - lambda * cache%uvec
      cache%vrhs(mol%nat + 1) = lambda
   else
      if (allocated(cache%uvec)) deallocate(cache%uvec)
      call solver%solve(cache%amat, xvec, cache%vrhs, error)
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
      call symv(cache%amat, cache%vrhs, xvec, alpha=0.5_wp, beta=-1.0_wp, &
         & uplo="l", n=mol%nat)
      energy(:) = energy(:) + cache%vrhs(:mol%nat) * xvec(:mol%nat)
      call tmr%pop
   end if

   call tmr%pop
   if (print_level > 1) call write_timings(print_unit, tmr)

end subroutine solve


!> Add the gradient and virial of the electrostatic energy at the charges of a solve,
!> q^T (dA/dR q / 2 - dx/dR)
subroutine get_electrostatic_gradient(self, mol, cache, error, gradient, sigma)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache from a previous solve
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cartesian gradient of the electrostatic energy, added to
   real(wp), intent(inout), contiguous :: gradient(:, :)

   !> Strain derivative of the electrostatic energy, added to
   real(wp), intent(inout), contiguous :: sigma(:, :)

   call check_solved(mol, cache, error)
   if (allocated(error)) return

   call self%get_grad(mol, cache, cache%vrhs(:mol%nat), gradient, sigma, error, &
      & alpha=0.5_wp, beta=-1.0_wp)

end subroutine get_electrostatic_gradient


!> Derivatives of the charges w.r.t. atomic positions and lattice vectors,
!> dq/dR = (dx/dR - dA/dR q) A^-1
subroutine get_charge_derivs(self, mol, solver, cache, error, dqdr, dqdL)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver, a direct solver provides the inverse
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve, updated with qcp
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the atomic partial charges w.r.t. atomic positions
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   integer :: iat, ndim
   real(wp), allocatable :: rhs(:), vtmp(:)
   real(wp), allocatable :: dxdr(:, :, :), dxdL(:, :, :), dadr(:, :, :), dadL(:, :, :)

   call check_solved(mol, cache, error)
   if (allocated(error)) return
   if (.not. allocated(cache%dcndr)) then
      call fatal_error(error, "Charge derivatives require the CN derivatives, "//&
         & "update the cache with qcp")
      return
   end if
   if (solver%need_uncons) then
      call fatal_error(error, "Charge derivatives require the inverse "//&
         & "matrix, which is not available with an iterative solver")
      return
   end if
   ndim = mol%nat + 1

   ! Inverse of the bordered matrix, kept until the next solve
   if (.not. allocated(cache%ainv)) then
      allocate(cache%ainv(ndim, ndim), rhs(ndim), vtmp(ndim))
      rhs(:) = 0.0_wp
      call solver%solve(cache%amat, rhs, vtmp, error, cache%ainv)
      if (allocated(error)) then
         deallocate(cache%ainv)
         return
      end if
   end if

   ! Right-hand sides of the response equations, dx/dR - dA/dR q
   allocate(dxdr(3, mol%nat, ndim), dxdL(3, 3, ndim))
   call self%get_xvec_derivs(mol, cache, dxdr, dxdL)
   allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
   call self%get_coulomb_derivs(mol, cache, cache%vrhs, dadr, dadL)
   do iat = 1, mol%nat
      dxdr(:, :, iat) = dxdr(:, :, iat) - dadr(:, :, iat)
      dxdL(:, :, iat) = dxdL(:, :, iat) - dadL(:, :, iat)
   end do
   dxdr(:, :, ndim) = 0.0_wp
   dxdL(:, :, ndim) = 0.0_wp

   if (present(dqdr)) call gemm(dxdr, cache%ainv(:, :mol%nat), dqdr)
   if (present(dqdL)) call gemm(dxdL, cache%ainv(:, :mol%nat), dqdL)

end subroutine get_charge_derivs


!> Check that the cache holds the charges of a solve for this structure
subroutine check_solved(mol, cache, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache from a previous solve
   type(mchrg_cache), intent(in) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   if (.not. allocated(cache%amat) .or. .not. allocated(cache%vrhs)) then
      call fatal_error(error, "Charges are not in the cache, solve first")
      return
   end if
   if (any(shape(cache%amat) /= mol%nat + 1) .or. size(cache%vrhs) /= mol%nat + 1) then
      call fatal_error(error, &
         & "Coulomb matrix in the cache does not match the structure")
      return
   end if

end subroutine check_solved


!> Add the adjoint gradient of an external function f(q) of the cached charges:
!> A^T p = (df/dq, 0) and df/dR = p^T (dx/dR - dA/dR q)
subroutine get_external_gradient(self, mol, solver, cache, error, &
   & dfdq, dfdr, dfdL)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver for the adjoint system
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. the atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Cartesian gradient, the external contribution is added to it
   real(wp), intent(inout) :: dfdr(:, :)

   !> Strain derivative, the external contribution is added to it
   real(wp), intent(inout) :: dfdL(:, :)

   real(wp), allocatable :: padj(:)

   if (size(dfdq) /= mol%nat) then
      call fatal_error(error, &
         & "Derivative w.r.t. the partial charges has the wrong size")
      return
   end if
   if (any(shape(dfdr) /= [3, mol%nat]) .or. any(shape(dfdL) /= [3, 3])) then
      call fatal_error(error, "Invalid dimensions for the external gradient")
      return
   end if

   call check_solved(mol, cache, error)
   if (allocated(error)) return

   allocate(padj(mol%nat))
   call get_adjoint(mol, solver, cache, error, dfdq, padj)
   if (allocated(error)) return

   call self%get_grad(mol, cache, padj, dfdr, dfdL, error, &
      & alpha=-1.0_wp, beta=1.0_wp)

end subroutine get_external_gradient


!> Solve the adjoint system A^T p = (df/dq, 0) with the cached Coulomb matrix
subroutine get_adjoint(mol, solver, cache, error, dfdq, padj)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver for the adjoint system
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve
   type(mchrg_cache), intent(in) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. the atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Adjoint vector, restricted to the atoms
   real(wp), intent(out) :: padj(:)

   real(wp), allocatable :: rhs(:), yvec(:)

   if (solver%need_uncons) then
      if (.not. allocated(cache%uvec)) then
         call fatal_error(error, "External gradient with an iterative solver "//&
            & "requires a cache solved with an iterative solver")
         return
      end if

      ! Unconstrained system: A*y = df/dq, on the leading block of the matrix
      allocate(yvec(mol%nat))
      call solver%solve(cache%amat, dfdq, yvec, error)
      if (allocated(error)) return

      ! Project out the total charge constraint
      padj(:) = yvec - sum(yvec) / (sum(cache%uvec) + tiny(1.0_wp)) * cache%uvec
   else
      ! Bordered system: A*y = (df/dq, 0)
      allocate(rhs(mol%nat + 1), yvec(mol%nat + 1))
      rhs(:mol%nat) = dfdq
      rhs(mol%nat + 1) = 0.0_wp
      if (allocated(cache%ainv)) then
         call symv(cache%ainv, rhs, yvec, uplo="l")
      else
         call solver%solve(cache%amat, rhs, yvec, error)
         if (allocated(error)) return
      end if
      padj(:) = yvec(:mol%nat)
   end if

end subroutine get_adjoint


!> Add H_ab = u^T (x_ab - A_ab q - A_a q_b - A_b q_a) with A^T u = (weights, 0)
subroutine add_charge_hessian(self, mol, error, weights, hessian, cache)

   !> Multicharge model type
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic weights contracted with the second charge response
   real(wp), intent(in) :: weights(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   !> Response cache retained by get_charges
   type(mchrg_cache), intent(inout) :: cache

   integer :: nat
   real(wp), allocatable :: adj(:), rhs(:)
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)

   nat = mol%nat
   allocate(adj(nat + 1), rhs(nat + 1))
   rhs(:nat) = weights
   rhs(nat + 1) = 0.0_wp
   call symv(cache%ainv, rhs, adj, uplo="l")
   ! Explicit Hessian: second derivatives of x and A at fixed adjoint and charges
   call self%add_model_hessian(mol, error, cache, adj, hessian)
   if (allocated(error)) return

   ! Implicit Hessian: response of the charges to the geometry, dq/dr,
   ! contracted with the adjoint derivative
   allocate(dadr(3, nat, nat + 1), dadL(3, 3, nat + 1))
   call self%get_coulomb_derivs(mol, cache, adj, dadr, dadL)
   call add_symmetric_product(reshape(dadr(:, :, :nat), [3 * nat, nat]), &
      & reshape(cache%dqdr, [3 * nat, nat]), hessian, alpha=-1.0_wp)

end subroutine add_charge_hessian


!> Model-specific explicit Hessian, unsupported by default
subroutine add_model_hessian(self, mol, error, cache, adj, hessian)

   !> Multicharge model type
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Response cache retained by get_charges
   type(mchrg_cache), intent(inout) :: cache

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   call fatal_error(error, &
      & "Analytical charge Hessian is not implemented for this model")

end subroutine add_model_hessian


subroutine local_charge(self, mol, trans, qloc, dqlocdr, dqlocdL)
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

   qloc = 0.0_wp
   if (present(dqlocdr) .and. present(dqlocdL)) then
      dqlocdr = 0.0_wp
      dqlocdL = 0.0_wp
   end if
   ! Get the electronegativity weighted CN for local charge
   ! Derivatives depend only in this CN
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%get_coordination_number(mol, trans, qloc, dqlocdr, dqlocdL)
   end if

   ! Distribute the total charge equally
   qloc = qloc + mol%charge / real(mol%nat, wp)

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

end module multicharge_model_type
