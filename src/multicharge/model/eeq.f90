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

!> @file multicharge/model/eeq.f90
!> Provides implementation of the electronegativity equilibration model (EEQ)

!> Electronegativity equilibration charge model published in
!>
!> E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C. Bannwarth
!> and S. Grimme, *J. Chem. Phys.*, **2019**, 150, 154122.
!> DOI: [10.1063/1.5090222](https://dx.doi.org/10.1063/1.5090222)
module multicharge_model_eeq
   use mctc_csrlist, only : csr_list
   use mctc_env, only : error_type, fatal_error, wp
   use mctc_io, only : structure_type
   use mctc_io_constants, only : pi
   use mctc_io_math, only : outerprod
   use mctc_ncoord, only : new_ncoord, cn_count
   use multicharge_blas, only : gemm
   use multicharge_ewald, only : ewald_data, ewald_work, get_ewald_setup, &
      & prepare_amat_rec, prepare_damat_rec, prepare_hess_rec, &
      & get_amat_rec, get_damat_rec, get_hess_rec, add_strain_hess_rec
   use multicharge_hessian, only : mchrg_hessian, coulomb_kernel, &
      & radial_hessian, add_pair_hessian, add_pair_block, add_radial_strain, &
      & expand_strain
   use multicharge_linal, only : add_strain_virial
   use multicharge_model_cache, only : mchrg_cache, clear_cache_derivs
   use multicharge_model_type, only : mchrg_model_type, new_partial_derivs
   implicit none
   private

   public :: eeq_model, new_eeq_model


   !> Electronegativity equilibration model
   type, extends(mchrg_model_type) :: eeq_model
   contains

      !> Update and allocate cache
      procedure :: update

      !> Calculate Coulomb matrix
      procedure :: get_coulomb_matrix

      !> Calculate derivatives of Coulomb matrix
      procedure :: get_coulomb_derivs

      !> Calculate right-hand side (electronegativity vector)
      procedure :: get_xvec

      !> Calculate EN vector derivatives
      procedure :: get_xvec_derivs

      !> Contract the explicit derivatives with a charge-like vector
      procedure :: get_grad

      !> Explicit Hessian at fixed adjoint and charges
      procedure :: get_explicit_hessian_dense

      !> Explicit Hessian on a neighbour list, not available for this model
      procedure :: get_explicit_hessian_list

   end type eeq_model


   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp/pi)
   real(wp), parameter :: zero(3) = 0.0_wp

   !> Label of the electronegativity equilibration model
   character(len=*), parameter :: label_eeq = "EEQ-2019"

   !> Threshold for skipping the self-image in direct-space lattice sums
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))

   !> Regularization of the square root CN dependence of the electronegativity
   real(wp), parameter :: reg = 1.0e-14_wp

   !> Default scaling factor for the external electric field
   real(wp), parameter :: default_efield_scale = 1.0_wp


contains


!> Create a new electronegativity equilibration model
subroutine new_eeq_model(self, mol, error, chi, rad, eta, kcnchi, &
   & cutoff, cn_exp, rcov, cn_max, efield_scale)

   !> Electronegativity equilibration model
   type(eeq_model), intent(out) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Electronegativity
   real(wp), intent(in) :: chi(:)

   !> Exponent gaussian charge
   real(wp), intent(in) :: rad(:)

   !> Chemical hardness
   real(wp), intent(in) :: eta(:)

   !> CN scaling factor for electronegativity
   real(wp), intent(in) :: kcnchi(:)

   !> Cutoff radius for coordination number
   real(wp), intent(in), optional :: cutoff

   !> Steepness of the CN counting function
   real(wp), intent(in), optional :: cn_exp

   !> Covalent radii for CN
   real(wp), intent(in), optional :: rcov(:)

   !> Maximum CN cutoff for CN
   real(wp), intent(in), optional :: cn_max

   !> Scaling factor for the external electric field
   real(wp), intent(in), optional :: efield_scale

   self%label = label_eeq
   self%chi = chi
   self%rad = rad
   self%eta = eta
   self%kcnchi = kcnchi

   if (present(efield_scale)) then
      self%efield_scale = efield_scale
   else
      self%efield_scale = default_efield_scale
   end if

   call new_ncoord(self%ncoord, mol, cn_count%erf, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, cut=cn_max)

end subroutine new_eeq_model


!> Store the coordination numbers and set up the periodic environment
subroutine update(self, mol, error, cache, trans, qcp, list)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice translations within the coordination number cutoff
   real(wp), intent(in) :: trans(:, :)

   !> Prepare the charge response with the CN derivatives
   logical, intent(in), optional :: qcp

   !> Optional CSR neighbour list, not supported by this model
   type(csr_list), intent(in), optional :: list

   logical :: deriv

   if (present(list)) then
      call fatal_error(error, "The neighbour list representation is not "//&
         & "supported by the EEQ model")
      return
   end if

   deriv = .false.
   if (present(qcp)) deriv = qcp

   ! A plain update starts over for a new structure
   if (.not. deriv) call clear_cache_derivs(cache)

   if (.not. allocated(cache%cn)) allocate(cache%cn(mol%nat))

   if (deriv) then
      if (.not. allocated(cache%dcndr)) allocate(cache%dcndr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dcndL)) allocate(cache%dcndL(3, 3, mol%nat))
      call self%ncoord%get_coordination_number(mol, trans, cache%cn, &
         & cache%dcndr, cache%dcndL)
   else
      call self%ncoord%get_coordination_number(mol, trans, cache%cn)
   end if

   ! Keep the lattice points of the coordination number for the gradient
   cache%cntrans = trans

   if (any(mol%periodic)) then
      if (.not. all(mol%periodic) .and. abs(mol%charge) > eps) then
         call fatal_error(error, &
            & "Charged 1D and 2D periodic systems are not supported by EEQ")
         return
      end if

      call get_ewald_setup(mol, get_gam_min(self), cache%ewald, error)
      if (allocated(error)) return
   else
      cache%ewald = ewald_data()
   end if

end subroutine update


!> Evaluate the right-hand side (electronegativity vector)
subroutine get_xvec(self, mol, cache, xvec, list)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Electronegativity vector, total charge in the last entry
   real(wp), intent(out) :: xvec(:)

   !> Optional CSR neighbour list, not supported by this model
   type(csr_list), intent(in), optional :: list

   integer :: iat, izp
   real(wp) :: tmp

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, self, xvec, cache) private(iat, izp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      tmp = self%kcnchi(izp) / sqrt(cache%cn(iat) + reg)
      xvec(iat) = -self%chi(izp) + tmp * cache%cn(iat)
   end do
   xvec(mol%nat + 1) = mol%charge

   ! Add the external electric field to the right-hand side if present
   if (allocated(cache%efield)) then
      !$omp parallel do default(none) schedule(runtime) &
      !$omp shared(mol, self, xvec, cache) private(iat)
      do iat = 1, mol%nat
         xvec(iat) = xvec(iat) + self%efield_scale &
            & * dot_product(mol%xyz(:, iat), cache%efield)
      end do
   end if

end subroutine get_xvec


!> Add beta * dx/dR of the electronegativity vector to the partial derivatives
subroutine get_xvec_derivs(self, mol, cache, beta, list)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model, holds the partial derivatives
   type(mchrg_cache), intent(inout) :: cache

   !> Multiplier of the electronegativity vector derivatives
   real(wp), intent(in) :: beta

   !> Optional CSR neighbour list, not supported by this model
   type(csr_list), intent(in), optional :: list

   integer :: iat, izp
   real(wp) :: tmp, field(3)

   if (.not. allocated(cache%dabdr)) call new_partial_derivs(mol, cache)

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, self, cache, beta) private(iat, izp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      tmp = beta * self%kcnchi(izp) * (0.5_wp*cache%cn(iat) + reg) &
         & / (cache%cn(iat) + reg)**1.5_wp
      cache%dabdr(:, :, iat) = cache%dabdr(:, :, iat) + tmp * cache%dcndr(:, :, iat)
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) + tmp * cache%dcndL(:, :, iat)
   end do

   ! External electric field acting on the position of each atom
   if (allocated(cache%efield)) then
      field(:) = beta * self%efield_scale * cache%efield
      do iat = 1, mol%nat
         cache%dabdr(:, iat, iat) = cache%dabdr(:, iat, iat) + field
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
            & + outerprod(field, mol%xyz(:, iat))
      end do
   end if

end subroutine get_xvec_derivs


!> Evaluate the Coulomb matrix
subroutine get_coulomb_matrix(self, mol, cache, list)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Optional CSR neighbour list, not supported by this model
   type(csr_list), intent(in), optional :: list

   ! Bordered by the total charge constraint
   if (.not. allocated(cache%amat)) then
      allocate(cache%amat(mol%nat + 1, mol%nat + 1))
   end if

   if (any(mol%periodic)) then
      call get_amat_pbc(self, mol, cache%ewald, cache%amat)
   else
      call get_amat_0d(self, mol, cache%amat)
   end if

   ! Border the matrix with the total charge constraint
   cache%amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
   cache%amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
   cache%amat(mol%nat + 1, mol%nat + 1) = 0.0_wp

end subroutine get_coulomb_matrix


!> Coulomb matrix of Gaussian charges for a molecular structure
subroutine get_amat_0d(self, mol, amat)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Coulomb matrix, bordered by the charge constraint
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, tmp

   ! Every matrix element belongs to one pair; no thread-local matrix is needed.
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(amat, mol, self) &
   !$omp private(iat, jat, izp, jzp, gam, vec, r2, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / (self%rad(izp)**2 + self%rad(jzp)**2)
         tmp = erf(sqrt(r2 * gam)) / sqrt(r2)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
      amat(iat, iat) = self%eta(izp) + sqrt2pi / self%rad(izp)
   end do
   !$omp end parallel do

end subroutine get_amat_0d


!> Smallest Gaussian charge exponent of any pair, set by the widest charge
pure function get_gam_min(self) result(gam)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Smallest pair exponent 1/sqrt(rad_i**2 + rad_j**2)
   real(wp) :: gam

   gam = 1.0_wp / (sqrt(2.0_wp) * maxval(self%rad))

end function get_gam_min


!> Coulomb matrix of Gaussian charges for a 1D, 2D, or 3D periodic structure (Ewald sum)
subroutine get_amat_pbc(self, mol, ewald, amat)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Coulomb matrix, bordered by the charge constraint
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), gam, dtmp, rtmp, rself, tmp
   real(wp), allocatable :: self_diag(:)
   type(ewald_work) :: work

   call prepare_amat_rec(ewald, work, rself)

   ! Self-interaction depends only on species; precompute once per unique element
   allocate(self_diag(mol%nid))
   do izp = 1, mol%nid
      gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
      call get_amat_dir(zero, gam, ewald%alpha, ewald%dtrans, dtmp)
      self_diag(izp) = dtmp + rself - 2.0_wp * ewald%alpha / sqrtpi &
         & + (self%eta(izp) + sqrt2pi / self%rad(izp))
   end do

   ! Every matrix element belongs to one pair; no thread-local matrix is needed.
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(amat, mol, self, ewald, work, self_diag) &
   !$omp private(iat, jat, izp, jzp, gam, rij, dtmp, rtmp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_amat_dir(rij, gam, ewald%alpha, ewald%dtrans, dtmp)
         call get_amat_rec(ewald, work, rij, rtmp)
         tmp = dtmp + rtmp
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
      amat(iat, iat) = self_diag(izp)
   end do
   !$omp end parallel do

end subroutine get_amat_pbc


!> Direct-space Ewald contribution to the Coulomb matrix
pure subroutine get_amat_dir(rij, gam, alp, trans, amat)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Direct-space Coulomb matrix element contribution
   real(wp), intent(out) :: amat

   integer :: itr
   real(wp) :: vec(3), r1, tmp

   amat = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      tmp = (erf(gam * r1) - erf(alp * r1)) / r1
      amat = amat + tmp
   end do

end subroutine get_amat_dir


!> Add alpha * dA/dR*p of the Coulomb matrix contracted with a charge vector
subroutine get_coulomb_derivs(self, mol, cache, alpha, p, list, dadr, dadrlist, &
   & dadL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Multiplier of the Coulomb matrix derivatives
   real(wp), intent(in) :: alpha

   !> Vector contracted with the Coulomb matrix derivatives
   real(wp), intent(in) :: p(:)

   !> Optional CSR neighbour list, not supported by this model
   type(csr_list), intent(in), optional :: list

   !> Derivative w.r.t. atomic positions, the contraction is added to it
   real(wp), intent(inout), optional :: dadr(:, :, :)

   !> Derivative on the neighbour list, not supported by this model
   real(wp), intent(inout), optional :: dadrlist(:, :)

   !> Derivative w.r.t. lattice strain, the contraction is added to it
   real(wp), intent(inout) :: dadL(:, :, :)

   if (.not. present(dadr)) return

   if (any(mol%periodic)) then
      call get_damat_pbc(self, mol, cache%ewald, alpha * p(:mol%nat), dadr, dadL)
   else
      call get_damat_0d(self, mol, alpha * p(:mol%nat), dadr, dadL)
   end if

end subroutine get_coulomb_derivs


!> Add the Coulomb matrix derivatives for a molecular structure
subroutine get_damat_0d(self, mol, qvec, dadr, dadL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(inout) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(inout) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, dG(3), dS(3, 3)
   real(wp), allocatable :: dadL_local(:, :, :), diag_local(:, :)

   ! Pair blocks have unique owners; atom-wise sums go to thread-local buffers
   !$omp parallel default(none) shared(dadr, dadL, mol, self, qvec) &
   !$omp private(iat, jat, izp, jzp, gam, r2, vec, dG, dS, dtmp, arg) &
   !$omp private(dadL_local, diag_local)
   allocate(dadL_local(3, 3, mol%nat), source=0.0_wp)
   allocate(diag_local(3, mol%nat), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         dG = dtmp * vec
         dS = outerprod(vec, dG)
         dadr(:, iat, jat) = dadr(:, iat, jat) - dG * qvec(iat)
         dadr(:, jat, iat) = dadr(:, jat, iat) + dG * qvec(jat)
         diag_local(:, jat) = diag_local(:, jat) + dG * qvec(iat)
         diag_local(:, iat) = diag_local(:, iat) - dG * qvec(jat)
         dadL_local(:, :, jat) = dadL_local(:, :, jat) + dS * qvec(iat)
         dadL_local(:, :, iat) = dadL_local(:, :, iat) + dS * qvec(jat)
      end do
   end do
   !$omp end do nowait
   !$omp critical (eeq_get_damat_0d_)
   do iat = 1, mol%nat
      dadr(:, iat, iat) = dadr(:, iat, iat) + diag_local(:, iat)
   end do
   dadL(:, :, :mol%nat) = dadL(:, :, :mol%nat) + dadL_local
   !$omp end critical (eeq_get_damat_0d_)
   deallocate(dadL_local, diag_local)
   !$omp end parallel

end subroutine get_damat_0d


!> Add the Coulomb matrix derivatives for a 1D, 2D, or 3D periodic structure
subroutine get_damat_pbc(self, mol, ewald, qvec, dadr, dadL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(inout) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(inout) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: gam, rij(3), ds_self(3, 3)
   real(wp) :: dg(3), ds(3, 3), dgd(3), dsd(3, 3), dgr(3), dsr(3, 3)
   real(wp), allocatable :: self_strain(:, :, :), dadL_local(:, :, :)
   real(wp), allocatable :: diag_local(:, :)
   type(ewald_work) :: work

   call prepare_damat_rec(ewald, work, ds_self)

   ! Self-image strain depends only on species; precompute once per unique element
   allocate(self_strain(3, 3, mol%nid))
   do izp = 1, mol%nid
      gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
      call get_damat_dir(zero, gam, ewald%alpha, ewald%dtrans, dgd, dsd)
      self_strain(:, :, izp) = dsd + ds_self
   end do

   ! Pair blocks have unique owners; atom-wise sums go to thread-local buffers
   !$omp parallel default(none) &
   !$omp shared(dadr, dadL, mol, self, ewald, work, self_strain, qvec) &
   !$omp private(iat, jat, izp, jzp, gam, rij, &
   !$omp& dg, ds, dgd, dsd, dgr, dsr) &
   !$omp private(dadL_local, diag_local)
   allocate(dadL_local(3, 3, mol%nat), source=0.0_wp)
   allocate(diag_local(3, mol%nat), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_damat_dir(rij, gam, ewald%alpha, ewald%dtrans, dgd, dsd)
         call get_damat_rec(ewald, work, rij, dgr, dsr)
         dg = dgd + dgr
         ds = dsd + dsr
         dadr(:, iat, jat) = dadr(:, iat, jat) - dg * qvec(iat)
         dadr(:, jat, iat) = dadr(:, jat, iat) + dg * qvec(jat)
         diag_local(:, jat) = diag_local(:, jat) + dg * qvec(iat)
         diag_local(:, iat) = diag_local(:, iat) - dg * qvec(jat)
         dadL_local(:, :, jat) = dadL_local(:, :, jat) + ds * qvec(iat)
         dadL_local(:, :, iat) = dadL_local(:, :, iat) + ds * qvec(jat)
      end do
      dadL_local(:, :, iat) = dadL_local(:, :, iat) &
         & + self_strain(:, :, izp) * qvec(iat)
   end do
   !$omp end do nowait
   !$omp critical (eeq_get_damat_pbc_)
   do iat = 1, mol%nat
      dadr(:, iat, iat) = dadr(:, iat, iat) + diag_local(:, iat)
   end do
   dadL(:, :, :mol%nat) = dadL(:, :, :mol%nat) + dadL_local
   !$omp end critical (eeq_get_damat_pbc_)
   deallocate(dadL_local, diag_local)
   !$omp end parallel

end subroutine get_damat_pbc


!> Direct-space Ewald derivatives of the Coulomb matrix
pure subroutine get_damat_dir(rij, gam, alp, trans, dg, ds)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Position derivative contribution
   real(wp), intent(out) :: dg(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: ds(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, r2, inv_r, inv_r2, gtmp, atmp, dtmp
   real(wp) :: gam2, alp2, fac_g, fac_a

   dg(:) = 0.0_wp
   ds(:, :) = 0.0_wp

   gam2 = gam * gam
   alp2 = alp * alp
   fac_g = (2.0_wp / sqrtpi) * gam
   fac_a = (2.0_wp / sqrtpi) * alp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      r2 = r1 * r1
      inv_r = 1.0_wp / r1
      inv_r2 = inv_r * inv_r
      gtmp = fac_g * exp(-r2 * gam2) - erf(r1 * gam) * inv_r
      atmp = erf(r1 * alp) * inv_r - fac_a * exp(-r2 * alp2)
      dtmp = (gtmp + atmp) * inv_r2
      dg(:) = dg + dtmp * vec
      ds(:, :) = ds + dtmp * outerprod(vec, vec)
   end do

end subroutine get_damat_dir


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR at the cached charges q
subroutine get_grad(self, mol, cache, pvec, gradient, sigma, error, alpha, beta, &
   & list)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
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

   !> Optional CSR neighbour list, not supported by this model
   type(csr_list), intent(in), optional :: list

   integer :: iat, izp
   real(wp) :: dG(3)
   real(wp), allocatable :: cnacc(:), gtmp(:, :), stmp(:, :)

   if (present(list)) then
      call fatal_error(error, "The neighbour list representation is not "//&
         & "supported by the EEQ model")
      return
   end if

   ! Coulomb matrix derivatives
   if (any(mol%periodic)) then
      call get_grad_pbc(self, mol, cache%ewald, cache%vrhs, pvec, &
         & alpha, gradient, sigma)
   else
      call get_grad_0d(self, mol, cache%vrhs, pvec, alpha, gradient, sigma)
   end if

   ! Electronegativity derivatives through the coordination number
   allocate(cnacc(mol%nat))
   do iat = 1, mol%nat
      izp = mol%id(iat)
      cnacc(iat) = pvec(iat) * self%kcnchi(izp) * (0.5_wp*cache%cn(iat) + reg) &
         & / (cache%cn(iat) + reg)**1.5_wp
   end do
   allocate(gtmp(3, mol%nat), stmp(3, 3), source=0.0_wp)
   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, cnacc, &
      & gtmp, stmp)
   gradient(:, :) = gradient + beta * gtmp
   sigma(:, :) = sigma + beta * stmp

   ! External electric field acting on the position of each atom
   if (allocated(cache%efield)) then
      do iat = 1, mol%nat
         dG(:) = beta * self%efield_scale * pvec(iat) * cache%efield
         gradient(:, iat) = gradient(:, iat) + dG
         sigma(:, :) = sigma + outerprod(dG, mol%xyz(:, iat))
      end do
   end if

end subroutine get_grad


!> Add alpha p^T (dA/dR q) for a molecular structure
subroutine get_grad_0d(self, mol, qvec, pvec, alpha, gradient, sigma)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Charge-like contraction vector
   real(wp), intent(in) :: pvec(:)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in) :: alpha

   !> Cartesian gradient, the contraction is added to it
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative, the contraction is added to it
   real(wp), intent(inout) :: sigma(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, wij, dG(3)
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)

   !$omp parallel default(none) shared(mol, self, qvec, pvec, alpha, gradient, sigma) &
   !$omp private(iat, jat, izp, jzp, vec, r2, gam, arg, dtmp, wij, dG) &
   !$omp private(gradient_local, sigma_local)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         wij = alpha * (pvec(iat) * qvec(jat) + pvec(jat) * qvec(iat))
         dG = dtmp * wij * vec
         gradient_local(:, iat) = gradient_local(:, iat) - dG
         gradient_local(:, jat) = gradient_local(:, jat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, vec)
      end do
   end do
   !$omp end do
   !$omp critical (eeq_get_grad_0d_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   !$omp end critical (eeq_get_grad_0d_)
   deallocate(gradient_local, sigma_local)
   !$omp end parallel

end subroutine get_grad_0d


!> Add alpha p^T (dA/dR q) for a 1D, 2D, or 3D periodic structure (Ewald sum)
subroutine get_grad_pbc(self, mol, ewald, qvec, pvec, alpha, gradient, sigma)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Charge-like contraction vector
   real(wp), intent(in) :: pvec(:)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in) :: alpha

   !> Cartesian gradient, the contraction is added to it
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative, the contraction is added to it
   real(wp), intent(inout) :: sigma(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: gam, wij, rij(3), ds_self(3, 3)
   real(wp) :: dg(3), ds(3, 3), dgd(3), dsd(3, 3), dgr(3), dsr(3, 3)
   real(wp), allocatable :: self_strain(:, :, :), gradient_local(:, :), sigma_local(:, :)
   type(ewald_work) :: work

   call prepare_damat_rec(ewald, work, ds_self)

   ! Self-image strain depends only on species; precompute once per unique element
   allocate(self_strain(3, 3, mol%nid))
   do izp = 1, mol%nid
      gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
      call get_damat_dir(zero, gam, ewald%alpha, ewald%dtrans, dgd, dsd)
      self_strain(:, :, izp) = dsd + ds_self
   end do

   !$omp parallel default(none) &
   !$omp shared(mol, self, ewald, work, self_strain, qvec, pvec, alpha) &
   !$omp shared(gradient, sigma) &
   !$omp private(iat, jat, izp, jzp, gam, wij, rij, &
   !$omp& dg, ds, dgd, dsd, dgr, dsr) &
   !$omp private(gradient_local, sigma_local)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_damat_dir(rij, gam, ewald%alpha, ewald%dtrans, dgd, dsd)
         call get_damat_rec(ewald, work, rij, dgr, dsr)
         wij = alpha * (pvec(iat) * qvec(jat) + pvec(jat) * qvec(iat))
         dg = (dgd + dgr) * wij
         ds = (dsd + dsr) * wij
         gradient_local(:, iat) = gradient_local(:, iat) - dg
         gradient_local(:, jat) = gradient_local(:, jat) + dg
         sigma_local(:, :) = sigma_local + ds
      end do
      sigma_local(:, :) = sigma_local + self_strain(:, :, izp) &
         & * alpha * pvec(iat) * qvec(iat)
   end do
   !$omp end do
   !$omp critical (eeq_get_grad_pbc_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   !$omp end critical (eeq_get_grad_pbc_)
   deallocate(gradient_local, sigma_local)
   !$omp end parallel

end subroutine get_grad_pbc


!> Add the explicit Hessian alpha p^T d2A/dR2 q + beta p^T d2x/dR2 at the cached
!> charges q
subroutine get_explicit_hessian_dense(self, mol, cache, p, hessian, error, elst, &
   & alpha, beta)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Optional scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in), optional :: alpha

   !> Optional scaling factor of the electronegativity derivatives
   real(wp), intent(in), optional :: beta

   integer :: iat, izp, nat, ii, ic, jc
   real(wp) :: alp, bet, c, weight, elst_cn(3, 3, 3, 3), sigma(3, 3)
   real(wp), allocatable :: dEdcn(:), dcndr(:, :), work(:, :), diagonal(:, :, :)

   alp = 1.0_wp
   if (present(alpha)) alp = alpha
   bet = 1.0_wp
   if (present(beta)) bet = beta

   if (.not. allocated(cache%vrhs) .or. .not. allocated(cache%dcndr)) then
      call fatal_error(error, "Charges and CN derivatives are not in the cache, "//&
         & "solve and update the cache with qcp first")
      return
   end if

   ! Coordination number contribution through the electronegativity vector
   nat = mol%nat
   allocate(dEdcn(nat), work(3 * nat, nat))
   elst_cn(:, :, :, :) = 0.0_wp
   dcndr = reshape(cache%dcndr, [3 * nat, nat])
   do iat = 1, nat
      izp = mol%id(iat)
      c = cache%cn(iat)
      dEdcn(iat) = bet * p(iat) * self%kcnchi(izp) * (0.5_wp * c + reg) &
         & / (c + reg)**1.5_wp
      weight = -bet * p(iat) * self%kcnchi(izp) * (0.25_wp * c + reg) &
         & / (c + reg)**2.5_wp
      work(:, iat) = weight * dcndr(:, iat)
      if (.not. present(elst)) cycle
      do jc = 1, 3
         do ic = 1, 3
            elst_cn(:, :, ic, jc) = elst_cn(:, :, ic, jc) &
               & + weight * cache%dcndL(ic, jc, iat) * cache%dcndL(:, :, iat)
         end do
      end do
   end do
   call self%ncoord%add_coordination_number_hessian(mol, cache%cntrans, dEdcn, &
      & hessian, elst_cn)
   call gemm(work, dcndr, hessian, transb="t", beta=1.0_wp)
   if (present(elst)) elst(:, :, :, :) = elst + elst_cn

   ! The external electric field is linear in the positions, only its virial
   ! contributes to the strain Hessian
   if (present(elst) .and. allocated(cache%efield)) then
      sigma(:, :) = 0.0_wp
      do iat = 1, nat
         sigma(:, :) = sigma + bet * self%efield_scale * p(iat) &
            & * outerprod(cache%efield, mol%xyz(:, iat))
      end do
      call add_strain_virial(sigma, elst)
   end if

   ! Coulomb contribution, diagonal blocks are accumulated separately
   allocate(diagonal(3, 3, nat), source=0.0_wp)
   if (any(mol%periodic)) then
      call add_coulomb_hessian_pbc(self, mol, cache%ewald, cache%vrhs(:nat), &
         & alp * p(:nat), hessian, diagonal, elst)
   else
      call add_coulomb_hessian_0d(self, mol, cache%vrhs(:nat), alp * p(:nat), &
         & hessian, diagonal, elst)
   end if

   !$omp parallel do default(none) schedule(static) &
   !$omp shared(nat, hessian, diagonal) private(ii)
   do iat = 1, nat
      ii = 3 * (iat - 1)
      hessian(ii + 1:ii + 3, ii + 1:ii + 3) = &
         & hessian(ii + 1:ii + 3, ii + 1:ii + 3) + diagonal(:, :, iat)
   end do
   !$omp end parallel do

end subroutine get_explicit_hessian_dense


!> The explicit Hessian on a neighbour list is not available for the EEQ model
subroutine get_explicit_hessian_list(self, mol, cache, p, hessian, error, list, &
   & elst, alpha, beta)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Nuclear Hessian in compressed storage
   type(mchrg_hessian), intent(inout) :: hessian

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Optional scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in), optional :: alpha

   !> Optional scaling factor of the electronegativity derivatives
   real(wp), intent(in), optional :: beta

   call fatal_error(error, "The neighbour list representation is not "//&
      & "supported by the EEQ model")

end subroutine get_explicit_hessian_list


!> Coulomb Hessian blocks for a molecular structure
subroutine add_coulomb_hessian_0d(self, mol, qvec, adj, hessian, diagonal, elst)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Off-diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: hessian(:, :)

   !> Diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: diagonal(:, :, :)

   !> Optional second strain derivative
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r, gam, val, dr, drr, weight, virial(6), quartic(6, 6)
   real(wp), allocatable :: diagonal_local(:, :, :), virial_local(:), quartic_local(:, :)
   logical :: lstrain

   lstrain = present(elst)
   virial(:) = 0.0_wp
   quartic(:, :) = 0.0_wp

   ! Pairs own their off-diagonal blocks, so only the diagonal is thread-local
   !$omp parallel default(none) &
   !$omp shared(self, mol, qvec, adj, hessian, lstrain) &
   !$omp private(iat, jat, izp, jzp, vec, r, gam, val, dr, drr, weight) &
   !$omp shared(diagonal, virial, quartic) &
   !$omp private(diagonal_local, virial_local, quartic_local)
   allocate(diagonal_local(3, 3, mol%nat), source=0.0_wp)
   allocate(virial_local(6), quartic_local(6, 6), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, iat) - mol%xyz(:, jat)
         r = norm2(vec)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         call coulomb_kernel(r, gam, val, dr, drr)
         weight = adj(iat) * qvec(jat) + adj(jat) * qvec(iat)
         call add_pair_hessian(iat, jat, vec, weight * dr, weight * drr, hessian, &
            & diagonal_local)
         if (lstrain) then
            call add_radial_strain(vec, weight * dr, weight * drr, &
               & virial_local, quartic_local)
         end if
      end do
   end do
   !$omp end do
   !$omp critical (eeq_add_coulomb_hessian_0d_)
   diagonal(:, :, :) = diagonal + diagonal_local
   virial(:) = virial + virial_local
   quartic(:, :) = quartic + quartic_local
   !$omp end critical (eeq_add_coulomb_hessian_0d_)
   deallocate(diagonal_local, virial_local, quartic_local)
   !$omp end parallel
   if (lstrain) call expand_strain(virial, quartic, elst)

end subroutine add_coulomb_hessian_0d


!> Coulomb Hessian blocks for a 1D, 2D, or 3D periodic structure (Ewald sum)
subroutine add_coulomb_hessian_pbc(self, mol, ewald, qvec, adj, hessian, &
   & diagonal, elst)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Off-diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: hessian(:, :)

   !> Diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: diagonal(:, :, :)

   !> Optional second strain derivative
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), dbox(3, 3), rbox(3, 3)
   real(wp) :: gam, weight, virial(6), quartic(6, 6)
   real(wp), allocatable :: diagonal_local(:, :, :), virial_local(:), quartic_local(:, :)
   logical :: lstrain
   type(ewald_work) :: work

   lstrain = present(elst)
   virial(:) = 0.0_wp
   quartic(:, :) = 0.0_wp
   call prepare_hess_rec(ewald, work)

   ! Pairs own their off-diagonal blocks, so only the diagonal is thread-local
   !$omp parallel default(none) &
   !$omp shared(self, mol, ewald, work, qvec, adj, hessian, lstrain) &
   !$omp private(iat, jat, izp, jzp, rij, dbox, rbox, gam, weight) &
   !$omp shared(diagonal, virial, quartic) &
   !$omp private(diagonal_local, virial_local, quartic_local)
   allocate(diagonal_local(3, 3, mol%nat), source=0.0_wp)
   allocate(virial_local(6), quartic_local(6, 6), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         weight = adj(iat) * qvec(jat) + adj(jat) * qvec(iat)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_hess_dir(rij, gam, ewald%alpha, ewald%dtrans, dbox)
         call get_hess_rec(ewald, work, rij, rbox)
         call add_pair_block(iat, jat, weight * (dbox + rbox), hessian, &
            & diagonal_local)
         if (lstrain) then
            call add_strain_dir(rij, gam, ewald%alpha, ewald%dtrans, weight, &
               & virial_local, quartic_local)
         end if
      end do
      ! Self-images move rigidly with the atom, but respond to the strain
      if (lstrain) then
         gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
         call add_strain_dir(zero, gam, ewald%alpha, ewald%dtrans, &
            & adj(iat) * qvec(iat), virial_local, quartic_local)
      end if
   end do
   !$omp end do
   !$omp critical (eeq_add_coulomb_hessian_pbc_)
   diagonal(:, :, :) = diagonal + diagonal_local
   virial(:) = virial + virial_local
   quartic(:, :) = quartic + quartic_local
   !$omp end critical (eeq_add_coulomb_hessian_pbc_)
   deallocate(diagonal_local, virial_local, quartic_local)
   !$omp end parallel

   if (lstrain) then
      call expand_strain(virial, quartic, elst)
      call add_strain_hess_rec(ewald, mol%xyz, adj, qvec, elst)
   end if

end subroutine add_coulomb_hessian_pbc


!> Direct-space Ewald pair Hessian block
pure subroutine get_hess_dir(rij, gam, alp, trans, dbox)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Direct-space Hessian block
   real(wp), intent(out) :: dbox(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, val, dr_g, drr_g, dr_a, drr_a

   dbox = 0.0_wp

   do itr = 1, size(trans, 2)
      vec = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      call coulomb_kernel(r1, gam, val, dr_g, drr_g)
      call coulomb_kernel(r1, alp, val, dr_a, drr_a)
      dbox = dbox + radial_hessian(vec, dr_g - dr_a, drr_g - drr_a)
   end do

end subroutine get_hess_dir


!> Direct-space Ewald contribution to the radial strain sums
pure subroutine add_strain_dir(rij, gam, alp, trans, weight, virial, quartic)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Weight of the pair
   real(wp), intent(in) :: weight

   !> Accumulated second-order sum
   real(wp), intent(inout) :: virial(6)

   !> Accumulated fourth-order sum
   real(wp), intent(inout) :: quartic(6, 6)

   integer :: itr
   real(wp) :: vec(3), r1, val, dr_g, drr_g, dr_a, drr_a

   do itr = 1, size(trans, 2)
      vec = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      call coulomb_kernel(r1, gam, val, dr_g, drr_g)
      call coulomb_kernel(r1, alp, val, dr_a, drr_a)
      call add_radial_strain(vec, weight * (dr_g - dr_a), weight * (drr_g - drr_a), &
         & virial, quartic)
   end do

end subroutine add_strain_dir


end module multicharge_model_eeq
