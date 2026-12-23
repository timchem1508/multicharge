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
   use multicharge_hessian, only : mchrg_hessian, new_hessian_blocks, hess_index
   use multicharge_linal, only : max_group, add_transposed_product, &
      & gather_group_list, multiply_group_list
   use multicharge_model_cache, only : mchrg_cache, clear_solve_derivs
   use multicharge_ncoord, only : get_local_charge => local_charge
   use multicharge_solver_cg, only : cg_solver
   use multicharge_solver_trialprod, only : trialprod, dense_trialprod, csr_trialprod
   use multicharge_solver_type, only : mchrg_solver_type
   implicit none
   private

   public :: mchrg_model_type, mchrg_hessian, check_list, csr_matvec, hess_index, &
      & get_dqdr_row, new_partial_derivs, new_hessian_blocks

   ! Used by the Hessian submodule, gfortran does not link private procedures
   public :: get_inverse_list, get_constraint_factors, get_group_dqdr, &
      & get_max_neighbors, get_adjoint_vector, print_stage_time, &
      & ensure_partial_derivs, get_dqdL_list, new_trialprod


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

      !> Calculate semi-numerical Hessian in packed lower-triangle storage
      procedure, private :: get_numhess_packed

      !> Calculate semi-numerical Hessian in dense symmetric storage
      procedure, private :: get_numhess_dense

      !> Calculate semi-numerical Hessian and pressure tensor
      generic :: get_numhess => get_numhess_packed, get_numhess_dense

      !> Calculate local charges from electronegativity weighted CN
      procedure :: local_charge

      !> Whether the model supports the CSR neighbour list representation
      procedure :: supports_list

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
      subroutine get_explicit_hessian_dense(self, mol, cache, p, hessian, error, &
         & elst, alpha, beta)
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

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

         !> Optional Coulomb matrix prefactor
         real(wp), intent(in), optional :: alpha

         !> Optional electronegativity prefactor
         real(wp), intent(in), optional :: beta
      end subroutine get_explicit_hessian_dense

      !> Explicit part of the molecular nuclear Hessian on a sorted complete list
      subroutine get_explicit_hessian_list(self, mol, cache, p, hessian, error, &
         & list, elst, alpha, beta)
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

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Multicharge neighborlist type (sorted complete)
         type(csr_list), intent(in) :: list

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

         !> Optional Coulomb matrix prefactor
         real(wp), intent(in), optional :: alpha

         !> Optional electronegativity prefactor
         real(wp), intent(in), optional :: beta
      end subroutine get_explicit_hessian_list

   end interface

   interface
      !> Compute the nuclear Hessian of the electrostatic energy
      module subroutine get_electrostatic_hessian_dense(self, mol, solver, cache, &
         & error, hessian, elst, gradient, sigma, unit, verbosity)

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

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

         !> Optional gradient of the energy, added to
         real(wp), intent(inout), optional, contiguous :: gradient(:, :)

         !> Optional virial of the energy, added to
         real(wp), intent(inout), optional, contiguous :: sigma(:, :)

         !> Output unit
         integer, intent(in), optional :: unit

         !> Verbosity level
         integer, intent(in), optional :: verbosity
      end subroutine get_electrostatic_hessian_dense

      !> Compute the molecular nuclear Hessian of the electrostatic energy on a list
      module subroutine get_electrostatic_hessian_list(self, mol, solver, cache, &
         & error, hessian, list, elst, half, gradient, sigma, unit, verbosity)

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

         !> Sorted complete neighborlist, walked along the complete rows
         type(csr_list), intent(in) :: list

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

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
      end subroutine get_electrostatic_hessian_list

      !> Compute the implicit Hessian of the electrostatic energy
      module subroutine get_implicit_hessian_dense(self, mol, cache, hessian, &
         & dqdr, elst, dqdL)

         !> Electronegativity-equilibration model
         class(mchrg_model_type), intent(in) :: self

         !> Molecular structure data
         type(structure_type), intent(in) :: mol

         !> Cache handling
         type(mchrg_cache), intent(in) :: cache

         !> Molecular nuclear Hessian
         real(wp), intent(inout) :: hessian(:, :)

         !> Derivatives of the charges w.r.t. positions, dqdr(:, x, b) = dq_b/dR_x
         real(wp), intent(in) :: dqdr(:, :, :)

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

         !> Optional derivatives of the charges w.r.t. strain (required when elst is given)
         real(wp), intent(in), optional :: dqdL(:, :, :)
      end subroutine get_implicit_hessian_dense

      !> Compute the implicit Hessian of the electrostatic energy on a list
      module subroutine get_implicit_hessian_list(self, mol, cache, hessian, &
         & list, elst, times)

         !> Electronegativity-equilibration model
         class(mchrg_model_type), intent(in) :: self

         !> Molecular structure data
         type(structure_type), intent(in) :: mol

         !> Cache handling
         type(mchrg_cache), intent(in) :: cache

         !> Molecular nuclear Hessian in compressed storage
         type(mchrg_hessian), intent(inout) :: hessian

         !> Multicharge neighborlist type (sorted complete)
         type(csr_list), intent(in) :: list

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

         !> Times of the group derivatives and their contraction
         real(wp), intent(out), optional :: times(2)
      end subroutine get_implicit_hessian_list

      !> Compute the nuclear Hessian of an external function of the charges
      module subroutine get_external_hessian_dense(self, mol, solver, cache, &
         & error, dfdq, hessian, d2fdq2, dfdrdq, elst, gradient, sigma, unit, &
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

         !> Optional second derivative of the external function w.r.t. atomic charges
         real(wp), intent(in), optional :: d2fdq2(:, :)

         !> Optional mixed derivative of the external function w.r.t. positions and charges
         real(wp), intent(in), optional :: dfdrdq(:, :, :)

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

         !> Optional gradient of the external function, added to
         real(wp), intent(inout), optional, contiguous :: gradient(:, :)

         !> Optional virial of the external function, added to
         real(wp), intent(inout), optional, contiguous :: sigma(:, :)

         !> Output unit
         integer, intent(in), optional :: unit

         !> Verbosity level
         integer, intent(in), optional :: verbosity
      end subroutine get_external_hessian_dense

      !> Compute the nuclear Hessian of an external function on a list
      module subroutine get_external_hessian_list(self, mol, solver, cache, &
         & error, dfdq, hessian, list, d2fdq2, d2fdq2_list, dfdrdq, &
         & dfdrdq_list, elst, half, gradient, sigma, unit, verbosity)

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

         !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
         real(wp), intent(inout), optional :: elst(:, :, :, :)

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
      end subroutine get_external_hessian_list

      !> Semi-numerical Hessian and pressure tensor
      module subroutine get_numhess_packed(self, mol, solver, cache, error, &
         & qvec, energy, grad, sigma, hess, press, list, unit, verbosity, &
         & efield)

         !> Electronegativity-equilibration model
         class(mchrg_model_type), intent(in) :: self

         !> Molecular structure data
         type(structure_type), intent(in) :: mol

         !> The solver instance
         class(mchrg_solver_type), intent(in) :: solver

         !> Cache handling for the unperturbed system
         type(mchrg_cache), intent(inout) :: cache

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Atomic partial charges of the unperturbed system
         real(wp), intent(out), contiguous :: qvec(:)

         !> Electrostatic energy of the unperturbed system
         real(wp), intent(inout), contiguous :: energy(:)

         !> Energy gradient of the unperturbed system
         real(wp), intent(inout), contiguous :: grad(:, :)

         !> Virial of the unperturbed system
         real(wp), intent(inout), contiguous :: sigma(:, :)

         !> Hessian matrix d2E/dR2 in packed lower-triangle storage
         real(wp), intent(out) :: hess(:)

         !> Virial derivatives w.r.t. strain (3, 3, 3, 3)
         real(wp), intent(out) :: press(:, :, :, :)

         !> neighborlist optional type
         type(csr_list), intent(in), optional :: list

         !> Output unit
         integer, intent(in), optional :: unit

         !> Verbosity level
         integer, intent(in), optional :: verbosity

         !> Optional external electric field
         real(wp), intent(in), optional :: efield(:)
      end subroutine get_numhess_packed

      !> Semi-numerical Hessian in dense symmetric storage
      module subroutine get_numhess_dense(self, mol, solver, cache, error, &
         & qvec, energy, grad, sigma, hess, press, list, unit, verbosity, &
         & efield)

         !> Electronegativity-equilibration model
         class(mchrg_model_type), intent(in) :: self

         !> Molecular structure data
         type(structure_type), intent(in) :: mol

         !> The solver instance
         class(mchrg_solver_type), intent(in) :: solver

         !> Cache handling for the unperturbed system
         type(mchrg_cache), intent(inout) :: cache

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Atomic partial charges of the unperturbed system
         real(wp), intent(out), contiguous :: qvec(:)

         !> Electrostatic energy of the unperturbed system
         real(wp), intent(inout), contiguous :: energy(:)

         !> Energy gradient of the unperturbed system
         real(wp), intent(inout), contiguous :: grad(:, :)

         !> Virial of the unperturbed system
         real(wp), intent(inout), contiguous :: sigma(:, :)

         !> Hessian matrix d2E/dR2
         real(wp), intent(out) :: hess(:, :)

         !> Virial derivatives w.r.t. positions (3, 3, 3, nat) or strain (3, 3, 3, 3)
         real(wp), intent(out) :: press(:, :, :, :)

         !> neighborlist optional type
         type(csr_list), intent(in), optional :: list

         !> Output unit
         integer, intent(in), optional :: unit

         !> Verbosity level
         integer, intent(in), optional :: verbosity

         !> Optional external electric field
         real(wp), intent(in), optional :: efield(:)
      end subroutine get_numhess_dense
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
      call check_list(self, mol, cache, list, error)
      if (allocated(error)) return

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

   if (.not. allocated(cache%vrhs)) then
      call fatal_error(error, "Charges are not in the cache, solve first")
      return
   end if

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

   call check_charge_derivs(mol, solver, cache, error, list)
   if (allocated(error)) return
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
         call print_stage_time(print_unit, "Inverse on the neighborlist", &
            & timer%get("inverse"))
         call print_stage_time(print_unit, "Charge derivatives S*dB/dR", &
            & timer%get("product"))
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


!> Check the cache and the setup of the charge derivatives
subroutine check_charge_derivs(mol, solver, cache, error, list)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> The solver instance
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache handling
   type(mchrg_cache), intent(in) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional sorted complete neighborlist of the update
   type(csr_list), intent(in), optional :: list

   logical :: same_list

   if (.not. allocated(cache%vrhs)) then
      call fatal_error(error, "Charges are not in the cache, solve first")
      return
   end if

   if (.not. present(list)) then
      if (.not. allocated(cache%dcndr)) then
         call fatal_error(error, "Charge derivatives require the CN derivatives, "// &
            & "update the cache with qcp")
      end if
      return
   end if

   if (.not. list%complete) then
      call fatal_error(error, "The charge derivatives require a sorted "// &
         & "complete list, see sort_neighborlist")
      return
   end if
   select type (solver)
   class is (cg_solver)
   class default
      call fatal_error(error, "Charge derivatives on a neighborlist require "// &
         & "the CG solver")
      return
   end select
   if (.not. allocated(cache%dcndrlist)) then
      call fatal_error(error, "Charge derivatives require the CN derivatives "// &
         & "on the neighborlist, update the cache with qcp")
      return
   end if
   same_list = size(cache%hinl) == size(list%inl)
   if (same_list) same_list = all(cache%hinl == list%inl)
   if (.not. same_list) then
      call fatal_error(error, "The cache was updated with a different neighborlist")
      return
   end if
   if (size(list%inl) /= mol%nat + 1) then
      call fatal_error(error, "The neighborlist does not match the structure")
   end if

end subroutine check_charge_derivs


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
   nbmax = min(mol%nat, max_group * get_max_neighbors(mol%nat, list))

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


!> Largest number of entries of a row of a complete neighborlist
function get_max_neighbors(nat, list) result(kmax)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Complete neighborlist
   type(csr_list), intent(in) :: list

   !> Largest number of neighbors
   integer :: kmax

   kmax = 0
   if (nat > 0) kmax = int(maxval(list%inl(2:nat + 1) - list%inl(:nat)))

end function get_max_neighbors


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

   if (size(dfdq) /= mol%nat) then
      call fatal_error(error, "External partial derivative is wrong size")
      return
   end if
   if (present(list)) then
      call check_list(self, mol, cache, list, error)
      if (allocated(error)) return
   end if

   if (.not. allocated(cache%vrhs)) then
      call fatal_error(error, "Charges are not in the cache, solve first")
      return
   end if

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

   if (present(list)) then
      if (.not. allocated(cache%alist)) then
         call fatal_error(error, "External gradient requires a cache from a "//&
            & "previous solve with the neighbour list")
         return
      end if
      if (size(cache%alist) /= size(list%nlat)) then
         call fatal_error(error, &
            & "Coulomb matrix in the cache was built for a different neighbour list")
         return
      end if
   else if (.not. allocated(cache%amat)) then
      call fatal_error(error, "Coefficient matrix is not in the cache, solve again")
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


!> Whether the model implements the CSR neighbour list representation of the
!> linear system, not supported by default
pure function supports_list(self) result(supported)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Neighbour list support
   logical :: supported

   supported = .false.

end function supports_list


!> Check that a CSR neighbour list can be used with the model and the structure
subroutine check_list(self, mol, cache, list, error)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Multicharge cache, holds the Wigner-Seitz cell of the list if there is one
   type(mchrg_cache), intent(in) :: cache

   !> CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   if (.not. self%supports_list()) then
      call fatal_error(error, "The neighbour list representation is not "//&
         & "supported by this charge model")
      return
   end if
   if (.not. allocated(list%inl) .or. .not. allocated(list%nlat)) then
      call fatal_error(error, "Neighbour list is not initialized")
      return
   end if
   if (size(list%inl) /= mol%nat + 1) then
      call fatal_error(error, "Neighbour list was built for a different structure")
      return
   end if
   if (list%complete .and. .not. is_sorted_list(mol%nat, list)) then
      call fatal_error(error, "The charge model requires an upper triangular or a "//&
         & "sorted complete neighbour list, see sort_neighborlist")
      return
   end if
   if (.not. any(mol%periodic)) return

   ! The images of each pair are either stored in the list itself or in the
   ! Wigner-Seitz cell generated together with the list
   if (allocated(list%inltr) .and. allocated(list%nltr)) return

   if (.not. allocated(cache%wsc%itr_list)) then
      call fatal_error(error, "Periodic neighbour list has to provide the "//&
         & "lattice translations of its pairs or has to be generated together "//&
         & "with the Wigner-Seitz cell of the cache")
      return
   end if
   if (size(cache%wsc%itr_list) /= size(list%nlat) + 1) then
      call fatal_error(error, "Wigner-Seitz cell of the cache does not match "//&
         & "the neighbour list")
      return
   end if

end subroutine check_list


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


!> Product of a symmetric matrix in the CSR list layout with a vector
subroutine csr_matvec(nat, mat, list, xvec, yvec)

   !> Number of rows
   integer, intent(in) :: nat

   !> Matrix values on the upper triangle of the CSR list
   real(wp), intent(in) :: mat(:)

   !> CSR neighbour list, half or sorted complete
   type(csr_list), intent(in) :: list

   !> Input vector
   real(wp), intent(in) :: xvec(:)

   !> Matrix-vector product
   real(wp), intent(inout) :: yvec(:)

   call spsymv_csr(nat, mat, list%inl, list%nlat, xvec, yvec, uplo="u")

end subroutine csr_matvec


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




!> Print the elapsed time of a stage of a calculation
subroutine print_stage_time(unit, label, time)
   !> Output unit
   integer, intent(in) :: unit

   !> Name of the stage
   character(len=*), intent(in) :: label

   !> Elapsed time in seconds
   real(wp), intent(in) :: time

   write(unit, '(a, t34, ":", a)') label, format_time(time)
end subroutine print_stage_time


end module multicharge_model_type
