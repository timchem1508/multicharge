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

!> @file multicharge/model/eeqbc.f90
!> Provides the bond capacitor electronegativity equilibration model (EEQ_BC)

!> Bond capacitor electronegativity equilibration charge model published in
!>
!> Thomas Froitzheim, Marcel Müller, Andreas Hansen, and Stefan Grimme,
!> *J. Chem. Phys.*, **2025**, 162, 214109.
!> DOI: [10.1063/5.0268978](https://dx.doi.org/10.1063/5.0268978)
!>
!> Updated parametrization and minor model changes published in
!>
!> Thomas Froitzheim, Marcel Müller, Andreas Hansen, and Stefan Grimme,
!> *ChemRxiv*, **2025**.
!> DOI: [10.26434/chemrxiv-2025-bjxvt](https://doi.org/10.26434/chemrxiv-2025-bjxvt)
module multicharge_model_eeqbc
   use mctc_csrlist, only : csr_list, find_lower_start, spsymv_csr
   use mctc_env, only : error_type, fatal_error, wp, i8
   use mctc_io, only : structure_type
   use mctc_io_constants, only : pi
   use mctc_io_math, only : outerprod
   use mctc_ncoord, only : new_ncoord, cn_count
   use multicharge_blas, only : gemm, gemv, symv
   use multicharge_hessian, only : mchrg_hessian
   use multicharge_linal, only : add_chain_products, get_transposed_positions, &
      & add_strain_block, add_strain_virial
   use multicharge_model_cache, only : mchrg_cache, clear_cache_derivs
   use multicharge_model_type, only : mchrg_model_type, check_list
   use multicharge_ncoord, only : update_ncoord_list, get_cn_entries_list
   implicit none
   private

   public :: eeqbc_model, new_eeqbc_model


   !> Bond capacitor electronegativity equilibration model
   type, extends(mchrg_model_type) :: eeqbc_model

      !> Bond capacitance
      real(wp), allocatable :: cap(:)

      !> Prefactor of the clipped local charge dependence of the chemical hardness
      real(wp) :: kqeta_pre

      !> Average coordination number
      real(wp), allocatable :: avg_cn(:)

      !> Exponent of error function in bond capacitance
      real(wp) :: kbc

      !> Van der Waals radii of the element pairs
      real(wp), allocatable :: rvdw(:, :)
   contains

      !> Update and allocate cache
      procedure :: update

      !> Calculate Coulomb matrix
      procedure :: get_coulomb_matrix

      !> Calculate derivatives of Coulomb matrix
      procedure :: get_coulomb_derivs

      !> Calculate right-hand side (electronegativity vector)
      procedure :: get_xvec

      !> Calculate derivatives of EN vector
      procedure :: get_xvec_derivs

      !> Contract the explicit derivatives with a charge-like vector
      procedure :: get_grad

      !> Neighbour list support of the model
      procedure :: supports_list

      !> Explicit Hessian at fixed adjoint and charges
      procedure :: get_explicit_hessian_dense

      !> Explicit Hessian on a neighbour list (molecular)
      procedure :: get_explicit_hessian_list

      !> Calculate capacitance matrix
      procedure :: get_cmat

   end type eeqbc_model


   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp / pi)

   !> Threshold for skipping the self-image in direct-space lattice sums
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))

   !> Origin, the displacement of an atom from its own periodic images
   real(wp), parameter :: zero(3) = 0.0_wp

   !> Sign of a mirrored CN derivative, dCN_i/dR_j = -dCN_j/dR_i for the
   !> symmetric erf count without CN cap. The EN-weighted count of the local
   !> charges is antisymmetric, its mirrored derivative keeps the sign.
   real(wp), parameter :: cn_mirror = -1.0_wp

   !> Default exponent of error function in bond capacitance
   real(wp), parameter :: default_kbc = 0.65_wp

   !> Default scaling factor for the external electric field
   real(wp), parameter :: default_efield_scale = 10.0_wp

   !> Range of the bond capacitance in units of kbc*(r - rvdw)/rvdw, images beyond
   !> it are skipped, 0.5*erfc(6) < 0.05*epsilon
   real(wp), parameter :: cap_cutoff = 6.0_wp

   !> Label of the bond capacitor electronegativity equilibration model
   character(len=*), parameter :: label_eeqbc = "EEQBC-2025"


contains


!> Create a new bond capacitor electronegativity equilibration model
subroutine new_eeqbc_model(self, mol, error, chi, rad, &
   & eta, kcnchi, kqchi, kqeta, kqeta_pre, kcnrad, cap, avg_cn, rvdw, &
   & kbc, cutoff, cn_exp, rcov, en, cn_max, efield_scale)

   !> Bond capacitor electronegativity equilibration model
   type(eeqbc_model), intent(out) :: self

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

   !> Local charge scaling factor for electronegativity
   real(wp), intent(in) :: kqchi(:)

   !> Local charge scaling factor with tanh-clipping for chemical hardness
   real(wp), intent(in) :: kqeta(:)

   !> Local charge scaling factor prefactor for chemical hardness
   real(wp), intent(in) :: kqeta_pre

   !> CN scaling factor for charge width
   real(wp), intent(in) :: kcnrad(:)

   !> Bond capacitance
   real(wp), intent(in) :: cap(:)

   !> Average coordination number
   real(wp), intent(in) :: avg_cn(:)

   !> Van-der-Waals radii
   real(wp), intent(in) :: rvdw(:, :)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in), optional :: kbc

   !> Cutoff radius for coordination number
   real(wp), intent(in), optional :: cutoff

   !> Steepness of the CN counting function
   real(wp), intent(in), optional :: cn_exp

   !> Covalent radii for CN
   real(wp), intent(in), optional :: rcov(:)

   !> Maximum CN cutoff for CN
   real(wp), intent(in), optional :: cn_max

   !> Pauling electronegativities normalized to fluorine
   real(wp), intent(in), optional :: en(:)

   !> Scaling factor for external electric field
   real(wp), intent(in), optional :: efield_scale

   self%label = label_eeqbc
   self%chi = chi
   self%rad = rad
   self%eta = eta
   self%kcnchi = kcnchi
   self%kqchi = kqchi
   self%kqeta = kqeta
   self%kqeta_pre = kqeta_pre
   self%kcnrad = kcnrad
   self%cap = cap
   self%avg_cn = avg_cn
   self%rvdw = rvdw

   if (present(kbc)) then
      self%kbc = kbc
   else
      self%kbc = default_kbc
   end if

   if (present(efield_scale)) then
      self%efield_scale = efield_scale
   else
      self%efield_scale = default_efield_scale
   end if

   ! Coordination number
   call new_ncoord(self%ncoord, mol, cn_count%erf, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, cut=cn_max)
   if (allocated(error)) return

   ! Electronegativity weighted coordination number for local charge
   call new_ncoord(self%ncoord_en, mol, cn_count%erf_en, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, en=en, cut=cn_max)

end subroutine new_eeqbc_model


!> Neighbour list support of the bond capacitor model
pure function supports_list(self) result(supported)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Neighbour list support
   logical :: supported

   supported = .true.

end function supports_list


!> Update the model cache
subroutine update(self, mol, error, cache, trans, qcp, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice translations of the coordination number and the bond capacitances
   real(wp), intent(in) :: trans(:, :)

   !> Prepare the charge response with the CN, local charge and capacitance
   !> matrix derivatives
   logical, intent(in), optional :: qcp

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), optional :: list

   logical :: deriv

   deriv = .false.
   if (present(qcp)) deriv = qcp

   ! A plain update starts over for a new structure
   if (.not. deriv) call clear_cache_derivs(cache)

   ! Allocate CN and local charge arrays in cache
   if (.not. allocated(cache%cn)) allocate(cache%cn(mol%nat))
   if (.not. allocated(cache%qloc)) allocate(cache%qloc(mol%nat))

   ! Allocate electronegativity vector
   if (.not. allocated(cache%xtmp)) then
      allocate(cache%xtmp(mol%nat))
   end if

   ! Keep the lattice translations for the derivatives
   cache%trans = trans

   if (present(list)) then
      call update_list(self, mol, error, cache, trans, deriv, list)
      return
   end if

   if (deriv) then
      if (.not. allocated(cache%dcndr)) allocate(cache%dcndr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dcndL)) allocate(cache%dcndL(3, 3, mol%nat))
      if (.not. allocated(cache%dqlocdr)) allocate(cache%dqlocdr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dqlocdL)) allocate(cache%dqlocdL(3, 3, mol%nat))
      call self%ncoord%get_coordination_number(mol, trans, cache%cn, &
         & cache%dcndr, cache%dcndL)
      call self%local_charge(mol, trans, cache%qloc, cache%dqlocdr, cache%dqlocdL)
   else
      call self%ncoord%get_coordination_number(mol, trans, cache%cn)
      call self%local_charge(mol, trans, cache%qloc)
   end if

   ! Allocate cmat (leave uninitialized for first-touch locality)
   if (.not. allocated(cache%cmat)) then
      allocate(cache%cmat(mol%nat, mol%nat))
   end if

   ! Get full cmat lattice sum (for get_xvec and xvec_derivs)
   call self%get_cmat(mol, cache%trans, cache%cmat)

end subroutine update


!> Update the model cache in the sparsity pattern of the CSR neighbour list
subroutine update_list(self, mol, error, cache, trans, qcp, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice translations of the coordination number and the bond capacitances
   real(wp), intent(in) :: trans(:, :)

   !> Prepare the charge response with the derivatives on the neighbour list
   logical, intent(in) :: qcp

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   call check_list(self, mol, list, error)
   if (allocated(error)) return

   ! The images of the pairs refer to the translations of the list
   if (allocated(list%trans)) cache%trans = list%trans

   if (qcp) then
      if (.not. allocated(cache%dcndL)) allocate(cache%dcndL(3, 3, mol%nat))
      if (.not. allocated(cache%dqlocdL)) allocate(cache%dqlocdL(3, 3, mol%nat))
   end if
   call update_ncoord_list(self%ncoord, self%ncoord_en, mol, cache, trans, qcp, list)

   ! The sparsity pattern can change between updates
   if (allocated(cache%clist)) deallocate(cache%clist)
   allocate(cache%clist(size(list%nlat)))

   call get_cmat_list(self, mol, list, cache%trans, cache%clist)

end subroutine update_list


!> Evaluate the electronegativity vector
subroutine get_xvec(self, mol, cache, xvec, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Electronegativity vector, total charge in the last entry
   real(wp), intent(out) :: xvec(:)

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), optional :: list

   integer :: iat, izp, itr, jtr, fintrl
   integer(i8) :: kself
   logical :: periodic
   real(wp) :: vec(3), r1, ctmp, cpair, rvdw, rmax, capi

   xvec(:) = 0.0_wp
   !$omp parallel do default(none) schedule(runtime) &
   !$omp& shared(mol, self, cache) private(iat, izp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      cache%xtmp(iat) = -self%chi(izp) + self%kcnchi(izp) * cache%cn(iat) &
         & + self%kqchi(izp) * cache%qloc(iat)
   end do
   !$omp end parallel do

   ! Add the external electric field to the electronegativity if present
   if (allocated(cache%efield)) then
      !$omp parallel do default(none) schedule(runtime) &
      !$omp shared(mol, self, cache) private(iat)
      do iat = 1, mol%nat
         cache%xtmp(iat) = cache%xtmp(iat) + self%efield_scale &
            & * dot_product(mol%xyz(:, iat), cache%efield)
      end do
      !$omp end parallel do
   end if

   xvec(mol%nat + 1) = mol%charge

   if (present(list)) then
      call spsymv_csr(mol%nat, cache%clist, list%inl, list%nlat, cache%xtmp, &
         & xvec(:mol%nat), uplo="u")
      periodic = allocated(list%inltr)
   else
      call gemv(cache%cmat, cache%xtmp, xvec(:mol%nat))
      periodic = any(mol%periodic)
   end if

   ! Eliminate the self-interaction with the periodic images, each atom only
   ! updates its own element
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, self, cache, xvec, list, periodic) &
   !$omp private(iat, izp, itr, jtr, fintrl, kself, vec, r1, ctmp, cpair) &
   !$omp private(rvdw, rmax, capi)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)

      kself = 0
      if (present(list)) kself = list%inl(iat)
      fintrl = 1
      if (periodic .and. present(list)) then
         fintrl = int(list%inltr(kself + 1) - list%inltr(kself))
      else if (periodic) then
         fintrl = size(cache%trans, 2)
      end if

      ctmp = 0.0_wp
      do itr = 1, fintrl
         jtr = itr
         if (periodic .and. present(list)) jtr = list%nltr(list%inltr(kself) + itr - 1)
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, jtr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         ctmp = ctmp + cpair
      end do
      xvec(iat) = xvec(iat) - ctmp * cache%xtmp(iat)
   end do
   !$omp end parallel do

end subroutine get_xvec


!> Add the electronegativity vector derivatives, beta * dX/dR
subroutine get_xvec_derivs(self, mol, cache, beta, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> dX/dR multiplier
   real(wp), intent(in) :: beta

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in), optional :: list

   if (present(list)) then
      call get_xvec_derivs_list(self, mol, list, cache, beta)
   else
      call get_xvec_derivs_dense(self, mol, cache, beta)
   end if

end subroutine get_xvec_derivs


!> Add beta * dX/dR summed over the images of each pair
subroutine get_xvec_derivs_dense(self, mol, cache, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> dX/dR multiplier
   real(wp), intent(in) :: beta

   integer :: iat, jat, izp, jzp, itr, fintrl
   logical :: periodic
   real(wp) :: vec(3), r1, rvdw, rmax, ctmp, cpair, dxtmp, capi, capj, dG(3), dS(3, 3)
   real(wp) :: dgtmp(3), dstmp(3, 3)
   real(wp), allocatable :: dtmpdr(:, :, :), dtmpdL(:, :, :)

   allocate(dtmpdr(3, mol%nat, mol%nat), dtmpdL(3, 3, mol%nat), source=0.0_wp)

   ! CN and effective charge derivative of the electronegativity
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(self, mol, cache, dtmpdr, dtmpdL) private(iat, izp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      dtmpdr(:, :, iat) = self%kcnchi(izp) * cache%dcndr(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdr(:, :, iat)
      dtmpdL(:, :, iat) = self%kcnchi(izp) * cache%dcndL(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdL(:, :, iat)
      if (allocated(cache%efield)) then
         dtmpdr(:, iat, iat) = dtmpdr(:, iat, iat) + self%efield_scale * cache%efield
         dtmpdL(:, :, iat) = dtmpdL(:, :, iat) + self%efield_scale &
            & * outerprod(cache%efield, mol%xyz(:, iat))
      end if
   end do
   !$omp end parallel do

   ! EN derivative through the capacitance matrix
   call gemm(dtmpdr, cache%cmat, cache%dabdr, alpha=beta, beta=1.0_wp)
   call gemm(dtmpdL, cache%cmat, cache%dabdL, alpha=beta, beta=1.0_wp)

   periodic = any(mol%periodic)
   fintrl = 1
   if (periodic) fintrl = size(cache%trans, 2)

   ! Each iteration only updates the derivatives of column iat (last index)
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(self, mol, cache, beta, dtmpdr, dtmpdL, periodic, fintrl) &
   !$omp private(iat, izp, jat, jzp, itr, vec, r1, rvdw, rmax, ctmp, cpair) &
   !$omp private(dxtmp, capi, capj, dG, dS, dgtmp, dstmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, mol%nat
         if (jat == iat) cycle
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         dxtmp = beta * (cache%xtmp(jat) - cache%xtmp(iat))

         dG(:) = 0.0_wp
         dS(:, :) = 0.0_wp
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec + cache%trans(:, itr)
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            call get_dcpair(self%kbc, vec, rvdw, capi, capj, dgtmp, dstmp)
            dG(:) = dG + dgtmp
            dS(:, :) = dS + dstmp
         end do

         ! EN derivative: capacitance matrix derivative, C(i, j) and C(i, i)
         cache%dabdr(:, iat, iat) = cache%dabdr(:, iat, iat) + dxtmp * dG
         cache%dabdr(:, jat, iat) = cache%dabdr(:, jat, iat) - dxtmp * dG
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) - dxtmp * dS
      end do

      ! EN derivative through the self-image capacitance, i = j and T != 0, its
      ! strain derivative cancels with C(i, i)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      ctmp = 0.0_wp
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         ctmp = ctmp + beta * cpair
      end do
      cache%dabdr(:, :, iat) = cache%dabdr(:, :, iat) - ctmp * dtmpdr(:, :, iat)
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) - ctmp * dtmpdL(:, :, iat)
   end do
   !$omp end parallel do

end subroutine get_xvec_derivs_dense


!> Add beta * dX/dR on a neighbour list
subroutine get_xvec_derivs_list(self, mol, list, cache, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> dX/dR multiplier
   real(wp), intent(in) :: beta

   integer :: iat, izp, jat, jzp, xat, nrow, xent, kmax, itr, fintrl
   integer(i8) :: ist, kat, cat, cent, hat
   logical :: periodic
   real(wp) :: vec(3), r1, rvdw, rmax, cij, cself, cpair, dxtmp, dGc(3), dSc(3, 3)
   real(wp) :: dcn(3), dgtmp(3), dstmp(3, 3)
   real(wp), allocatable :: dtmpdL(:, :, :), drow(:, :)
   integer, allocatable :: pos(:)

   if (.not. allocated(cache%tpos)) call get_transposed_positions(list, cache%tpos)
   if (.not. allocated(cache%cninl)) call get_cn_entries_list(mol, list, cache, &
      & cache%tpos, cache%cninl, cache%cnpos)
   allocate(dtmpdL(3, 3, mol%nat))
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(self, mol, cache, dtmpdL) private(iat, izp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      dtmpdL(:, :, iat) = self%kcnchi(izp) * cache%dcndL(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdL(:, :, iat)
      if (allocated(cache%efield)) then
         dtmpdL(:, :, iat) = dtmpdL(:, :, iat) + self%efield_scale &
            & * outerprod(cache%efield, mol%xyz(:, iat))
      end if
   end do
   !$omp end parallel do
   kmax = int(maxval(list%inl(2:mol%nat + 1) - list%inl(:mol%nat)))
   periodic = allocated(list%inltr)

   ! The pair arrays of the cache hold each pair at its upper entry in the rows
   ! cache%hinl of the list of the update, the half list or this list
   !$omp parallel default(none) &
   !$omp shared(cache, mol, list, self, beta, dtmpdL, kmax, periodic) &
   !$omp private(cent, hat, dcn, itr, fintrl, r1, rvdw, rmax, cself, cpair, dxtmp) &
   !$omp private(iat, izp, jat, jzp, xat, nrow, xent, ist, kat, cat, vec) &
   !$omp private(cij, dGc, dSc, dgtmp, dstmp, pos, drow)
   allocate(pos(mol%nat), source=0)
   allocate(drow(3, kmax))
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ist = list%inl(iat)
      nrow = int(list%inl(iat + 1) - ist)
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         pos(list%nlat(kat)) = int(kat - ist) + 1
      end do
      drow(:, :nrow) = 0.0_wp

      ! Capacitance to the own images, which cancels in the electronegativity
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      cself = 0.0_wp
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(ist + 1) - list%inltr(ist))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, list%nltr(list%inltr(ist) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, self%cap(izp), self%cap(izp))
         cself = cself + cpair
      end do

      ! EN derivative through the capacitance matrix
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         if (jat >= iat) then
            hat = kat - ist + cache%hinl(iat)
         else
            hat = cache%tpos(kat) - list%inl(jat) + cache%hinl(jat)
         end if
         cij = cache%clist(hat)
         if (jat == iat) cij = cij - cself
         do cent = cache%cninl(jat), cache%cninl(jat + 1) - 1
            cat = cache%cnpos(cent)
            xat = list%nlat(cat)
            xent = pos(xat)
            if (xent == 0) cycle
            ! dCN_j/dR_x in the row of x, or mirrored from the row of j
            if (jat >= xat) then
               hat = cache%tpos(cat) - list%inl(xat) + cache%hinl(xat)
               dcn = cache%dcndrlist(:, cache%cnmap(hat))
            else
               hat = cat - list%inl(jat) + cache%hinl(jat)
               dcn = cn_mirror * cache%dcndrlist(:, cache%cnmap(hat))
            end if
            drow(:, xent) = drow(:, xent) + beta * cij * (self%kcnchi(jzp) * dcn &
               & + self%kqchi(jzp) * cache%dqlocdrlist(:, cache%cnmap(hat)))
         end do
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
            & + beta * cij * dtmpdL(:, :, jat)
         if (allocated(cache%efield)) then
            drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
               & + beta * cij * self%efield_scale * cache%efield
         end if
      end do

      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         dxtmp = beta * (cache%xtmp(jat) - cache%xtmp(iat))

         fintrl = 1
         if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
         dGc(:) = 0.0_wp
         dSc(:, :) = 0.0_wp
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec &
               & + cache%trans(:, list%nltr(list%inltr(kat) + itr - 1))
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle

            ! Capacitance derivative, dC(i, j)/dR(i) = dGc = -dC(i, j)/dR(j)
            call get_dcpair(self%kbc, vec, rvdw, self%cap(izp), self%cap(jzp), &
               & dgtmp, dstmp)
            dGc(:) = dGc + dgtmp
            dSc(:, :) = dSc + dstmp
         end do

         ! EN derivative: capacitance matrix derivative, C(i, j) and C(i, i)
         drow(:, 1) = drow(:, 1) + dxtmp * dGc
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) - dxtmp * dGc
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) - dxtmp * dSc
      end do

      ! The derivatives w.r.t. each neighbor x are kept in the row of x
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         pos(list%nlat(kat)) = 0
         cache%dabdrlist(:, cache%tpos(kat)) = &
            & cache%dabdrlist(:, cache%tpos(kat)) + drow(:, kat - ist + 1)
      end do
   end do
   !$omp end do
   deallocate(pos, drow)
   !$omp end parallel

end subroutine get_xvec_derivs_list


!> Evaluate the Coulomb matrix
subroutine get_coulomb_matrix(self, mol, cache, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), optional :: list

   if (present(list)) then
      ! The sparsity pattern can change between updates
      if (allocated(cache%alist)) deallocate(cache%alist)
      allocate(cache%alist(size(list%nlat)))
      call get_amat_list(self, mol, list, cache%trans, cache%cn, cache%qloc, &
         & cache%clist, cache%alist)
      return
   end if

   ! Bordered by the total charge constraint
   if (.not. allocated(cache%amat)) then
      allocate(cache%amat(mol%nat + 1, mol%nat + 1))
   end if

   call get_amat(self, mol, cache%trans, cache%cn, cache%qloc, cache%cmat, &
      & cache%amat)

   ! Border the matrix with the total charge constraint
   cache%amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
   cache%amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
   cache%amat(mol%nat + 1, mol%nat + 1) = 0.0_wp

end subroutine get_coulomb_matrix


!> Coulomb matrix summed over the images of each pair, bordered by the constraint
subroutine get_amat(self, mol, dtrans, cn, qloc, cmat, amat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums, the origin for molecules
   real(wp), intent(in) :: dtrans(:, :)

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp, itr, fintrl
   logical :: periodic
   real(wp) :: vec(3), r1, gam, dtmp, tmp, cpair, capi, capj, radi, radj, norm_cn
   real(wp) :: rvdw, rmax

   periodic = any(mol%periodic)
   fintrl = 1
   if (periodic) fintrl = size(dtrans, 2)
   !$omp parallel do default(none) schedule(guided) &
   !$omp& shared(amat, cmat, mol, cn, qloc, self, dtrans, periodic, fintrl) &
   !$omp& private(iat, izp, jat, jzp, itr, gam, vec, r1, dtmp, tmp, cpair) &
   !$omp& private(norm_cn, radi, radj, capi, capj, rvdw, rmax)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cn(iat) * norm_cn)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         ! Van-der-Waals distance in Angstrom (approximate factor 2)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * norm_cn)
         capj = self%cap(jzp)
         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         tmp = 0.0_wp
         ! A single image keeps the element of the capacitance matrix
         cpair = -cmat(jat, iat)
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec + dtrans(:, itr)
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            tmp = tmp - cpair * erf(gam * r1) / r1
         end do
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do

      ! Coulomb interaction with the own images
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      tmp = 0.0_wp
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = dtrans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         tmp = tmp - cpair * erf(gam * r1) / r1
      end do

      ! Effective hardness
      dtmp = self%eta(izp) + self%kqeta_pre * tanh(self%kqeta(izp) * qloc(iat)) &
         & + sqrt2pi / radi
      amat(iat, iat) = tmp + cmat(iat, iat) * dtmp + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat


!> Coulomb matrix in the sparsity pattern of the CSR list
subroutine get_amat_list(self, mol, list, trans, cn, qloc, clist, alist)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Lattice translations of the images in the list
   real(wp), intent(in) :: trans(:, :)

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(in) :: clist(:)

   !> Coulomb matrix in the CSR list layout
   real(wp), intent(out) :: alist(:)

   integer :: iat, jat, izp, jzp, itr, fintrl
   integer(i8) :: kat, kself
   logical :: periodic
   real(wp) :: vec(3), r1, gam, dtmp, atmp, cpair, capi, capj, radi, radj, norm_cn
   real(wp) :: rvdw, rmax

   ! Every list entry belongs to exactly one row, no reduction is needed
   ! The lower triangle of a complete list is not used
   alist(:) = 0.0_wp
   periodic = allocated(list%inltr)
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(alist, clist, mol, cn, qloc, self, list, trans, periodic) &
   !$omp private(iat, izp, jat, jzp, itr, fintrl, kat, kself, gam, vec, r1) &
   !$omp private(dtmp, atmp, cpair, norm_cn, radi, radj, capi, capj, rvdw, rmax)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cn(iat) * norm_cn)
      capi = self%cap(izp)
      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         ! vdw distance in Angstrom (approximate factor 2)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cn(jat) * norm_cn)
         capj = self%cap(jzp)
         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         atmp = 0.0_wp
         ! A single image keeps the element of the capacitance matrix
         cpair = -clist(kat)
         fintrl = 1
         if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec &
               & + trans(:, list%nltr(list%inltr(kat) + itr - 1))
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            atmp = atmp - cpair * erf(gam * r1) / r1
         end do
         alist(kat) = atmp
      end do

      ! Coulomb interaction with the own images
      kself = list%inl(iat)
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      atmp = 0.0_wp
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(kself + 1) - list%inltr(kself))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = trans(:, list%nltr(list%inltr(kself) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         atmp = atmp - cpair * erf(gam * r1) / r1
      end do

      ! Effective hardness
      dtmp = self%eta(izp) + self%kqeta_pre * tanh(self%kqeta(izp) * qloc(iat)) &
         & + sqrt2pi / radi
      alist(kself) = atmp + clist(kself) * dtmp + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_list


!> Add the Coulomb matrix derivatives contracted with a vector
subroutine get_coulomb_derivs(self, mol, cache, alpha, p, list, dadr, &
   & dadrlist, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> dA/dR*p multiplier
   real(wp), intent(in) :: alpha

   !> Vector contracted with the Coulomb matrix derivatives
   real(wp), intent(in) :: p(:)

   !> Geometrical derivatives of the Coulomb matrix multiplied p
   real(wp), intent(inout), optional :: dadr(:, :, :)

   !> Compressed geometrical derivatives of the Coulomb matrix multiplied by p
   real(wp), intent(inout), optional :: dadrlist(:, :)

   !> Lattice derivatives of the Coulomb matrix multiplied p
   real(wp), intent(inout) :: dadL(:, :, :)

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in), optional :: list

   logical :: sparse

   sparse = present(dadrlist) .and. present(list)

   if (sparse) then
      if (.not. allocated(cache%tpos)) call get_transposed_positions(list, cache%tpos)
      if (.not. allocated(cache%cninl)) call get_cn_entries_list(mol, list, cache, &
         & cache%tpos, cache%cninl, cache%cnpos)
      call get_damat_list(self, mol, list, cache, alpha, p, dadrlist, dadL)
   else if (present(dadr)) then
      call get_damat(self, mol, cache, alpha, p, dadr, dadL)
   end if

end subroutine get_coulomb_derivs


!> Add alpha * dA/dR*p summed over the images of each pair
subroutine get_damat(self, mol, cache, alpha, p, dadr, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(in) :: cache

   !> dA/dR*p multiplier
   real(wp), intent(in) :: alpha

   !> Vector contracted with the Coulomb matrix derivatives
   real(wp), intent(in) :: p(:)

   !> Derivatives w.r.t. positions, dadr(:, x, b) of component b w.r.t. atom x
   real(wp), intent(inout) :: dadr(:, :, :)

   !> Derivatives w.r.t. strain
   real(wp), intent(inout) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp, itr, fintrl
   logical :: periodic
   real(wp) :: vec(3), r1, gam, dtmp, norm_cn, rvdw, rmax, cpair, dgam, wgam
   real(wp) :: radi, radj, dradi, dradj, capi, capj
   real(wp) :: dG(3), dS(3, 3), dGc(3), dSc(3, 3)
   real(wp), allocatable :: rad(:), drad(:), hard(:), wcn(:, :), wdiag(:)
   real(wp), allocatable :: diag(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: diag_local(:, :), dadL_local(:, :, :), wdiag_local(:)

   allocate(rad(mol%nat), drad(mol%nat), hard(mol%nat))
   allocate(wcn(mol%nat, mol%nat))
   allocate(diag(3, mol%nat), wdiag(mol%nat), source=0.0_wp)
   periodic = any(mol%periodic)
   fintrl = 1
   if (periodic) fintrl = size(cache%trans, 2)

   !$omp parallel default(none) &
   !$omp shared(self, mol, cache, alpha, p, dadr, dadL, rad, drad, hard, wcn) &
   !$omp shared(diag, wdiag, periodic, fintrl) &
   !$omp private(iat, izp, jat, jzp, itr, gam, vec, r1, dtmp, norm_cn, rvdw) &
   !$omp private(rmax, cpair, dgam, wgam) &
   !$omp private(radi, radj, dradi, dradj, capi, capj, dG, dS, dGc, dSc) &
   !$omp private(diag_local, dadL_local, wdiag_local)
   allocate(diag_local(3, mol%nat), wdiag_local(mol%nat), source=0.0_wp)
   allocate(dadL_local(3, 3, mol%nat), source=0.0_wp)

   ! Effective charge width with its CN derivative and effective hardness
   !$omp do schedule(static)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)
      rad(iat) = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      drad(iat) = -self%kcnrad(izp) * norm_cn * rad(iat)
      hard(iat) = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / rad(iat)
   end do
   !$omp end do

   ! The off-diagonal elements of a pair are only updated by this pair
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      radi = rad(iat)
      dradi = drad(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         radj = rad(jat)
         dradj = drad(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dG(:) = 0.0_wp
         dS(:, :) = 0.0_wp
         dgam = 0.0_wp
         dGc(:) = 0.0_wp
         dSc(:, :) = 0.0_wp
         ! A single image keeps the element of the capacitance matrix
         cpair = -cache%cmat(jat, iat)
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec + cache%trans(:, itr)
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            call get_damat_pair(vec, self%kbc, rvdw, capi, capj, gam, cpair, &
               & dG, dS, dgam, dGc, dSc)
         end do

         ! Off-diagonal element A(i, j) and diagonal capacitance C(i, i)
         diag_local(:, iat) = diag_local(:, iat) &
            & - alpha * (p(jat) * dG + hard(iat) * p(iat) * dGc)
         dadr(:, jat, iat) = dadr(:, jat, iat) &
            & + alpha * (p(jat) * dG + hard(iat) * p(iat) * dGc)
         dadL_local(:, :, iat) = dadL_local(:, :, iat) &
            & + alpha * (p(jat) * dS + hard(iat) * p(iat) * dSc)

         ! Off-diagonal element A(j, i) and diagonal capacitance C(j, j)
         diag_local(:, jat) = diag_local(:, jat) &
            & + alpha * (p(iat) * dG + hard(jat) * p(jat) * dGc)
         dadr(:, iat, jat) = dadr(:, iat, jat) &
            & - alpha * (p(iat) * dG + hard(jat) * p(jat) * dGc)
         dadL_local(:, :, jat) = dadL_local(:, :, jat) &
            & + alpha * (p(iat) * dS + hard(jat) * p(jat) * dSc)

         ! Weights of the CN derivatives from the effective charge widths
         wgam = -alpha * dgam * gam**3
         wcn(jat, iat) = wgam * p(jat) * radj * dradj
         wcn(iat, jat) = wgam * p(iat) * radi * dradi
         wdiag_local(iat) = wdiag_local(iat) + wgam * p(jat) * radi * dradi
         wdiag_local(jat) = wdiag_local(jat) + wgam * p(iat) * radj * dradj
      end do

      ! Self-images, i = j and T != 0
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      dG(:) = 0.0_wp
      dS(:, :) = 0.0_wp
      dgam = 0.0_wp
      dGc(:) = 0.0_wp
      dSc(:, :) = 0.0_wp
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         call get_damat_pair(vec, self%kbc, rvdw, capi, capi, gam, cpair, &
            & dG, dS, dgam, dGc, dSc)
      end do
      dadL_local(:, :, iat) = dadL_local(:, :, iat) &
         & + alpha * p(iat) * (dS + hard(iat) * dSc)

      ! Effective charge width derivative of the self-images and the hardness
      wdiag_local(iat) = wdiag_local(iat) &
         & - alpha * dgam * p(iat) * 2.0_wp * radi * dradi * gam**3 &
         & - alpha * sqrt2pi * dradi / radi**2 * p(iat) * cache%cmat(iat, iat)

      ! Hardness derivative
      dtmp = alpha * self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * p(iat) * cache%cmat(iat, iat)
      dadL_local(:, :, iat) = dadL_local(:, :, iat) + dtmp * cache%dqlocdL(:, :, iat)
      wcn(iat, iat) = dtmp
   end do
   !$omp end do
   !$omp critical (get_damat_)
   diag(:, :) = diag + diag_local
   wdiag(:) = wdiag + wdiag_local
   dadL(:, :, :mol%nat) = dadL(:, :, :mol%nat) + dadL_local
   !$omp end critical (get_damat_)
   !$omp barrier
   deallocate(diag_local, dadL_local, wdiag_local)

   ! Local charge derivatives, the diagonal of wcn holds their weight until here
   !$omp do schedule(static)
   do iat = 1, mol%nat
      dadr(:, :, iat) = dadr(:, :, iat) + wcn(iat, iat) * cache%dqlocdr(:, :, iat)
      dadr(:, iat, iat) = dadr(:, iat, iat) + diag(:, iat)
      wcn(iat, iat) = wdiag(iat)
   end do
   !$omp end do
   !$omp end parallel

   ! CN derivatives through the effective charge widths
   call gemm(cache%dcndr, wcn, dadr(:, :, :mol%nat), alpha=1.0_wp, beta=1.0_wp)
   call gemm(cache%dcndL, wcn, dadL(:, :, :mol%nat), alpha=1.0_wp, beta=1.0_wp)

end subroutine get_damat


!> Add alpha * dA/dR*p on a neighbour list
subroutine get_damat_list(self, mol, list, cache, alpha, p, dlist, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Cache for the charge model
   type(mchrg_cache), intent(in) :: cache

   !> dA/dR*p multiplier
   real(wp), intent(in) :: alpha

   !> Vector contracted with the Coulomb matrix derivatives
   real(wp), intent(in) :: p(:)

   !> Derivatives w.r.t. positions on the complete list
   real(wp), intent(inout) :: dlist(:, :)

   !> Derivatives w.r.t. strain
   real(wp), intent(inout) :: dadL(:, :, :)

   integer :: iat, izp, jat, jzp, xat, nrow, xent, kmax, itr, fintrl
   integer(i8) :: ist, kat, cat, cent, hat
   logical :: periodic
   real(wp) :: vec(3), r1, gam, dtmp, norm_cn, hardi, wgam, wcni, cpair, dgam
   real(wp) :: dcn(3), rvdw, rmax, capi, capj
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), dGc(3), dSc(3, 3)
   real(wp), allocatable :: rad(:), drad(:), drow(:, :)
   integer, allocatable :: pos(:)

   allocate(rad(mol%nat), drad(mol%nat))
   kmax = int(maxval(list%inl(2:mol%nat + 1) - list%inl(:mol%nat)))
   periodic = allocated(list%inltr)

   ! The pair arrays of the cache hold each pair at its upper entry in the rows
   ! cache%hinl of the list of the update, the half list or this list
   !$omp parallel default(none) &
   !$omp shared(cache, mol, list, self, alpha, p, dlist, dadL, rad, drad, kmax) &
   !$omp shared(periodic) private(cent, hat, dcn, itr, fintrl, r1, rmax) &
   !$omp private(iat, izp, jat, jzp, xat, nrow, xent, ist, kat, cat, gam) &
   !$omp private(vec, dtmp, norm_cn, hardi, wgam, wcni, cpair, dgam, radi, rvdw) &
   !$omp private(radj, dradi, dradj, capi, capj, dG, dS, dGc, dSc, pos, drow)
   !$omp do schedule(static)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)
      rad(iat) = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      drad(iat) = -self%kcnrad(izp) * norm_cn * rad(iat)
   end do
   !$omp end do

   allocate(pos(mol%nat), source=0)
   allocate(drow(3, kmax))
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ist = list%inl(iat)
      nrow = int(list%inl(iat + 1) - ist)
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         pos(list%nlat(kat)) = int(kat - ist) + 1
      end do
      drow(:, :nrow) = 0.0_wp

      ! Effective charge width of i
      radi = rad(iat)
      dradi = drad(iat)
      capi = self%cap(izp)
      ! Effective hardness of i
      hardi = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi
      wcni = 0.0_wp
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         if (jat >= iat) then
            hat = kat - ist + cache%hinl(iat)
         else
            hat = cache%tpos(kat) - list%inl(jat) + cache%hinl(jat)
         end if
         ! A single image keeps the element of the capacitance matrix
         cpair = -cache%clist(hat)
         ! Effective charge width of j
         radj = rad(jat)
         dradj = drad(jat)

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dG(:) = 0.0_wp
         dS(:, :) = 0.0_wp
         dgam = 0.0_wp
         dGc(:) = 0.0_wp
         dSc(:, :) = 0.0_wp
         fintrl = 1
         if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec &
               & + cache%trans(:, list%nltr(list%inltr(kat) + itr - 1))
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            call get_damat_pair(vec, self%kbc, rvdw, capi, capj, gam, cpair, &
               & dG, dS, dgam, dGc, dSc)
         end do

         ! Off-diagonal element A(i, j) and diagonal capacitance C(i, i)
         dG(:) = alpha * (p(jat) * dG + hardi * p(iat) * dGc)
         drow(:, 1) = drow(:, 1) - dG
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) + dG
         dadL(:, :, iat) = dadL(:, :, iat) &
            & + alpha * (p(jat) * dS + hardi * p(iat) * dSc)

         ! Effective charge width derivative, CN of i is collected in wcni
         wgam = -alpha * dgam * p(jat) * gam**3
         wcni = wcni + wgam * radi * dradi
         dtmp = wgam * radj * dradj
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & + dtmp * cache%dcndrlist(:, cache%cnmap(cache%hinl(jat)))
         do cent = cache%cninl(jat) + 1, cache%cninl(jat + 1) - 1
            cat = cache%cnpos(cent)
            xat = list%nlat(cat)
            xent = pos(xat)
            if (xent == 0) cycle
            ! dCN_j/dR_x in the row of x, or mirrored from the row of j
            if (jat >= xat) then
               hat = cache%tpos(cat) - list%inl(xat) + cache%hinl(xat)
               dcn = cache%dcndrlist(:, cache%cnmap(hat))
            else
               hat = cat - list%inl(jat) + cache%hinl(jat)
               dcn = cn_mirror * cache%dcndrlist(:, cache%cnmap(hat))
            end if
            drow(:, xent) = drow(:, xent) + dtmp * dcn
         end do
         dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dcndL(:, :, jat)
      end do

      ! Self-images, i = j and T != 0
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      dG(:) = 0.0_wp
      dS(:, :) = 0.0_wp
      dgam = 0.0_wp
      dGc(:) = 0.0_wp
      dSc(:, :) = 0.0_wp
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(ist + 1) - list%inltr(ist))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, list%nltr(list%inltr(ist) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         call get_damat_pair(vec, self%kbc, rvdw, capi, capi, gam, cpair, &
            & dG, dS, dgam, dGc, dSc)
      end do
      dadL(:, :, iat) = dadL(:, :, iat) + alpha * p(iat) * (dS + hardi * dSc)
      wcni = wcni - alpha * dgam * p(iat) * 2.0_wp * radi * dradi * gam**3

      ! Hardness derivative, dqloc_i/dR_j in the row of j or mirrored from the row of i
      dtmp = alpha * self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * p(iat) &
         & * cache%clist(cache%hinl(iat))
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         if (iat >= jat) then
            hat = cache%tpos(kat) - list%inl(jat) + cache%hinl(jat)
         else
            hat = kat - ist + cache%hinl(iat)
         end if
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & + dtmp * cache%dqlocdrlist(:, cache%cnmap(hat))
      end do
      dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dqlocdL(:, :, iat)

      ! Effective charge width derivative, dCN_i/dR_j in the row of j or mirrored
      dtmp = -alpha * sqrt2pi * dradi / (radi**2) * p(iat) &
         & * cache%clist(cache%hinl(iat)) + wcni
      drow(:, 1) = drow(:, 1) + dtmp * cache%dcndrlist(:, cache%cnmap(cache%hinl(iat)))
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         if (iat >= jat) then
            dcn = cache%dcndrlist(:, cache%cnmap(cache%tpos(kat) - list%inl(jat) &
               & + cache%hinl(jat)))
         else
            dcn = cn_mirror &
               & * cache%dcndrlist(:, cache%cnmap(kat - ist + cache%hinl(iat)))
         end if
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) + dtmp * dcn
      end do
      dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dcndL(:, :, iat)

      ! The derivatives w.r.t. each neighbor x are kept in the row of x
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         pos(list%nlat(kat)) = 0
         dlist(:, cache%tpos(kat)) = dlist(:, cache%tpos(kat)) + drow(:, kat - ist + 1)
      end do
   end do
   !$omp end do
   deallocate(pos, drow)
   !$omp end parallel

end subroutine get_damat_list


!> Derivatives of the capacitance-weighted Coulomb interaction and of the bond
!> capacitance of a pair of atoms
pure subroutine get_damat_pair(vec, kbc, rvdw, capi, capj, gam, cpair, dG, dS, &
   & dgam, dGc, dSc)

   !> Vector between the atoms, R_j - R_i
   real(wp), intent(in) :: vec(3)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Capacitance of the pair
   real(wp), intent(in) :: cpair

   !> Derivative of the Coulomb matrix element w.r.t. the vector, added to
   real(wp), intent(inout) :: dG(3)

   !> Derivative of the Coulomb matrix element w.r.t. strain, added to
   real(wp), intent(inout) :: dS(3, 3)

   !> Derivative of the Coulomb matrix element w.r.t. the charge width parameter, added to
   real(wp), intent(inout) :: dgam

   !> Derivative of the capacitance w.r.t. the vector, added to
   real(wp), intent(inout) :: dGc(3)

   !> Derivative of the capacitance w.r.t. strain, added to
   real(wp), intent(inout) :: dSc(3, 3)

   real(wp) :: vv(3, 3), r1, r2, coul, gexp, wa, wc

   r2 = dot_product(vec, vec)
   r1 = sqrt(r2)

   ! Coulomb interaction of Gaussian charges and its width derivative
   coul = erf(gam * r1) / r1
   gexp = 2.0_wp * exp(-gam * gam * r2) / sqrtpi

   ! Radial derivatives of the capacitance and the element over the distance
   wc = -sqrt(capi * capj) * kbc * exp(-(kbc * (r1 - rvdw) / rvdw)**2) &
      & / (sqrtpi * rvdw * r1)
   wa = -cpair * (gam * gexp - coul) / r2 - coul * wc

   vv(:, :) = outerprod(vec, vec)
   dG(:) = dG + wa * vec
   dS(:, :) = dS + wa * vv
   dgam = dgam - cpair * gexp
   dGc(:) = dGc + wc * vec
   dSc(:, :) = dSc + wc * vv

end subroutine get_damat_pair


!> Capacitance matrix summed over the images of each pair
subroutine get_cmat(self, mol, dtrans, cmat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums, the origin for molecules
   real(wp), intent(in) :: dtrans(:, :)

   !> Capacitance matrix
   real(wp), intent(out) :: cmat(:, :)

   integer :: iat, jat, izp, jzp, itr, fintrl
   logical :: periodic
   real(wp) :: vec(3), r1, rvdw, rmax, csum, cpair, capi, capj

   periodic = any(mol%periodic)
   fintrl = 1
   if (periodic) fintrl = size(dtrans, 2)

   !$omp parallel default(none) &
   !$omp& shared(cmat, mol, self, dtrans, periodic, fintrl) &
   !$omp& private(iat, izp, jat, jzp, itr, vec, r1, rvdw, rmax, csum, cpair, capi, capj)
   !$omp do schedule(guided)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         capj = self%cap(jzp)
         csum = 0.0_wp
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec + dtrans(:, itr)
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            csum = csum + cpair
         end do

         ! Off-diagonal elements
         cmat(jat, iat) = -csum
         cmat(iat, jat) = -csum
      end do

      ! Diagonal capacitance (interaction with images)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      csum = 0.0_wp
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = dtrans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         csum = csum + cpair
      end do
      cmat(iat, iat) = csum
   end do
   !$omp end do
   ! Add the negative sum over the contiguous off-diagonal column
   !$omp do schedule(static)
   do iat = 1, mol%nat
      cmat(iat, iat) = cmat(iat, iat) - sum(cmat(:iat - 1, iat)) &
         & - sum(cmat(iat + 1:, iat))
   end do
   !$omp end do
   !$omp end parallel

end subroutine get_cmat


!> Capacitance matrix in the sparsity pattern of the CSR list
subroutine get_cmat_list(self, mol, list, trans, clist)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Lattice translations of the images in the list
   real(wp), intent(in) :: trans(:, :)

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(out) :: clist(:)

   integer :: iat, jat, izp, jzp, itr, fintrl
   integer(i8) :: kat, kself
   logical :: periodic
   real(wp) :: vec(3), r1, rvdw, rmax, csum, cpair, capi, capj
   real(wp), allocatable :: diag(:)

   ! Thread-private array for reduction
   real(wp), allocatable :: diag_local(:)

   ! The lower triangle of a complete list is not used
   clist(:) = 0.0_wp
   allocate(diag(mol%nat), source=0.0_wp)
   periodic = allocated(list%inltr)

   !$omp parallel default(none) &
   !$omp shared(clist, mol, self, list, trans, periodic) &
   !$omp private(iat, izp, jat, jzp, kat, kself, itr, fintrl) &
   !$omp private(vec, r1, rvdw, rmax, csum, cpair, capi, capj) &
   !$omp shared(diag) &
   !$omp private(diag_local)
   allocate(diag_local(mol%nat), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         capj = self%cap(jzp)
         csum = 0.0_wp
         fintrl = 1
         if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec &
               & + trans(:, list%nltr(list%inltr(kat) + itr - 1))
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            csum = csum + cpair
         end do

         ! Off-diagonal elements
         clist(kat) = -csum
         ! Diagonal elements
         diag_local(iat) = diag_local(iat) + csum
         diag_local(jat) = diag_local(jat) + csum
      end do

      ! diagonal capacitance (interaction with images)
      kself = list%inl(iat)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(kself + 1) - list%inltr(kself))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = trans(:, list%nltr(list%inltr(kself) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         diag_local(iat) = diag_local(iat) + cpair
      end do
   end do
   !$omp end do
   !$omp critical (get_cmat_list_)
   diag(:) = diag(:) + diag_local(:)
   !$omp end critical (get_cmat_list_)
   deallocate(diag_local)
   !$omp end parallel

   do iat = 1, mol%nat
      clist(list%inl(iat)) = diag(iat)
   end do

end subroutine get_cmat_list


!> Bond capacitance of an atom pair at a given distance
pure subroutine get_cpair(kbc, cpair, r1, rvdw, capi, capj)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Bond capacitance of the pair
   real(wp), intent(out) :: cpair

   !> Interatomic distance
   real(wp), intent(in) :: r1

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   real(wp) :: arg

   ! Capacitance of bond between atom i and j
   arg = -kbc * (r1 - rvdw) / rvdw
   cpair = sqrt(capi * capj) * 0.5_wp * (1.0_wp + erf(arg))

end subroutine get_cpair


!> Derivatives of the bond capacitance of an atom pair
pure subroutine get_dcpair(kbc, vec, rvdw, capi, capj, dgpair, dspair)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Interatomic displacement vector
   real(wp), intent(in) :: vec(3)

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Position derivative of the bond capacitance
   real(wp), intent(out) :: dgpair(3)

   !> Strain derivative of the bond capacitance
   real(wp), intent(out) :: dspair(3, 3)

   real(wp) :: r1, arg, dtmp

   dgpair(:) = 0.0_wp
   dspair(:, :) = 0.0_wp

   r1 = norm2(vec)
   ! Capacitance of bond between atom i and j
   arg = -(kbc * (r1 - rvdw) / rvdw)**2
   dtmp = -sqrt(capi * capj) * kbc * exp(arg) / (sqrtpi * rvdw)
   dgpair = dtmp * vec / r1
   dspair = outerprod(vec, dgpair)

end subroutine get_dcpair


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR at the cached charges q
subroutine get_grad(self, mol, cache, pvec, gradient, sigma, error, alpha, beta, &
   & list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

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

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), optional :: list

   if (present(list)) then
      if (.not. allocated(cache%clist)) then
         call fatal_error(error, "Gradient requires a cache updated with the "//&
            & "neighbour list")
         return
      end if
      if (size(cache%clist) /= size(list%nlat)) then
         call fatal_error(error, "Capacitance matrix in the cache was built for "//&
            & "a different neighbour list")
         return
      end if
   end if

   ! The derivatives of the capacitance matrix are formed in the pair loops
   if (present(list)) then
      call get_grad_list(self, mol, list, cache, pvec, gradient, sigma, alpha, beta)
   else
      call get_grad_dense(self, mol, cache, pvec, gradient, sigma, alpha, beta)
   end if

end subroutine get_grad


!> Add the contraction summed over the images of each pair
subroutine get_grad_dense(self, mol, cache, p, gradient, sigma, alpha, beta)

   !> EEQBC model type
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian gradient
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout) :: sigma(:, :)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in) :: alpha

   !> Scaling factor of the electronegativity derivatives
   real(wp), intent(in) :: beta

   integer :: iat, jat, izp, jzp, itr, fintrl
   logical :: periodic
   real(wp) :: vec(3), r1, gam, capi, capj, dgam, rvdw, rmax, cpair, ctmp
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), norm_cn
   real(wp) :: dGc(3), dSc(3, 3)
   real(wp) :: W_ii, W_jj, aWij, hardi, hardj, wcap
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: qlocacc(:), cnacc(:), v(:)
   real(wp), allocatable :: qlocacc_local(:), cnacc_local(:)

   allocate(qlocacc(mol%nat), cnacc(mol%nat))
   qlocacc = 0.0_wp
   cnacc = 0.0_wp

   allocate(v(mol%nat))
   call symv(cache%cmat, p, v, alpha=1.0_wp, beta=0.0_wp, &
      & uplo="l")
   periodic = any(mol%periodic)
   fintrl = 1
   if (periodic) fintrl = size(cache%trans, 2)

   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, p, v, alpha, beta, periodic, fintrl) &
   !$omp private(iat, izp, jat, jzp, itr, gam, vec, r1, radi, radj, dradi, dradj, dG) &
   !$omp private(dS, dGc, dSc, norm_cn) &
   !$omp private(W_ii, W_jj, aWij, capi, capj, rvdw, rmax, cpair, dgam, ctmp) &
   !$omp private(hardi, hardj, wcap) &
   !$omp shared(gradient, sigma, cnacc, qlocacc) &
   !$omp private(gradient_local, sigma_local, cnacc_local, qlocacc_local)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)
   allocate(cnacc_local(mol%nat), qlocacc_local(mol%nat), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      dradi = -self%kcnrad(izp) * norm_cn * radi
      capi = self%cap(izp)
      W_ii = p(iat) * cache%vrhs(iat)

      ! Effective hardness of i
      hardi = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         W_jj = p(jat) * cache%vrhs(jat)
         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))

         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj
         gam = 1.0_wp / sqrt(radi**2 + radj**2)

         hardj = self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj
         wcap = alpha * (hardi * W_ii + hardj * W_jj) &
            & + beta * (p(iat) - p(jat)) * (cache%xtmp(iat) - cache%xtmp(jat))

         dG(:) = 0.0_wp
         dS(:, :) = 0.0_wp
         dgam = 0.0_wp
         dGc(:) = 0.0_wp
         dSc(:, :) = 0.0_wp
         ! A single image keeps the element of the capacitance matrix
         cpair = -cache%cmat(jat, iat)
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec + cache%trans(:, itr)
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)

            ! 1. Coulomb and capacitance matrix element derivatives
            call get_damat_pair(vec, self%kbc, rvdw, capi, capj, gam, cpair, &
               & dG, dS, dgam, dGc, dSc)
         end do

         ! 2. Diagonal capacitances C_ii and C_jj and the electronegativity
         dG(:) = aWij * dG + wcap * dGc
         gradient_local(:, iat) = gradient_local(:, iat) - dG
         gradient_local(:, jat) = gradient_local(:, jat) + dG
         sigma_local(:, :) = sigma_local + aWij * dS + wcap * dSc
         cnacc_local(iat) = cnacc_local(iat) - dgam * radi * dradi * gam**3 * aWij
         cnacc_local(jat) = cnacc_local(jat) - dgam * radj * dradj * gam**3 * aWij
      end do

      ! 3. Self-images, i = j and T != 0. They only enter C_ii and cancel in the
      ! electronegativity
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      dG(:) = 0.0_wp
      dS(:, :) = 0.0_wp
      dgam = 0.0_wp
      dGc(:) = 0.0_wp
      dSc(:, :) = 0.0_wp
      ctmp = 0.0_wp
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         call get_damat_pair(vec, self%kbc, rvdw, capi, capi, gam, cpair, &
            & dG, dS, dgam, dGc, dSc)
         ctmp = ctmp + cpair
      end do
      sigma_local(:, :) = sigma_local + alpha * W_ii * (dS + hardi * dSc)
      cnacc_local(iat) = cnacc_local(iat) &
         & - dgam * 2.0_wp * radi * dradi * gam**3 * W_ii * alpha

      ! Apply self-image correction to potential v(iat) before weight calculation
      v(iat) = v(iat) - ctmp * p(iat)

      ! Diagonal contributions to weights
      qlocacc_local(iat) = qlocacc_local(iat) + self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc_local(iat) = cnacc_local(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         dG = v(iat) * beta * self%efield_scale * cache%efield
         gradient_local(:, iat) = gradient_local(:, iat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, mol%xyz(:, iat))
      end if
   end do
   !$omp end do
   !$omp critical (get_grad_dense_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   cnacc(:) = cnacc + cnacc_local
   qlocacc(:) = qlocacc + qlocacc_local
   !$omp end critical (get_grad_dense_)
   deallocate(gradient_local, sigma_local, cnacc_local, qlocacc_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs(mol, cache%trans, cnacc, &
      & gradient, sigma)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs(mol, cache%trans, &
         & qlocacc, gradient, sigma)
   end if

   deallocate(qlocacc, cnacc, v)
end subroutine get_grad_dense


!> Accumulate gradient and stress contributions using the CSR neighbour list
subroutine get_grad_list(self, mol, list, cache, p, gradient, sigma, &
   & alpha, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian gradient
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout) :: sigma(:, :)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in) :: alpha

   !> Scaling factor of the electronegativity derivatives
   real(wp), intent(in) :: beta

   integer :: iat, jat, izp, jzp, itr, fintrl
   integer(i8) :: kat, kself
   logical :: periodic
   real(wp) :: vec(3), r1, gam, capi, capj, dgam, rvdw, rmax, cpair, ctmp
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), norm_cn
   real(wp) :: dGc(3), dSc(3, 3)
   real(wp) :: W_ii, W_jj, aWij, hardi, hardj, wcap
   real(wp), allocatable :: qlocacc(:), cnacc(:), v(:)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: cnacc_local(:), qlocacc_local(:)

   allocate(qlocacc(mol%nat), cnacc(mol%nat))
   qlocacc = 0.0_wp
   cnacc = 0.0_wp

   allocate(v(mol%nat))
   call spsymv_csr(mol%nat, cache%clist, list%inl, list%nlat, p, v, uplo="u")
   periodic = allocated(list%inltr)

   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, list, p, v, alpha, beta, periodic) &
   !$omp private(iat, izp, jat, jzp, kat, kself, itr, fintrl) &
   !$omp private(gam, vec, r1, radi, radj, dradi, dradj, dG) &
   !$omp private(dS, dGc, dSc, norm_cn) &
   !$omp private(W_ii, W_jj, aWij, hardi, hardj, wcap, capi, capj, rvdw) &
   !$omp private(rmax, cpair, dgam, ctmp) &
   !$omp shared(gradient, sigma, cnacc, qlocacc) &
   !$omp private(gradient_local, sigma_local, cnacc_local, qlocacc_local)
   allocate(gradient_local(3, mol%nat), sigma_local(3, 3), source=0.0_wp)
   allocate(cnacc_local(mol%nat), qlocacc_local(mol%nat), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      dradi = -self%kcnrad(izp) * norm_cn * radi
      capi = self%cap(izp)
      W_ii = p(iat) * cache%vrhs(iat)

      ! Effective hardness of i
      hardi = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi

      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
         W_jj = p(jat) * cache%vrhs(jat)
         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))

         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj
         gam = 1.0_wp / sqrt(radi**2 + radj**2)

         hardj = self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj
         wcap = alpha * (hardi * W_ii + hardj * W_jj) &
            & + beta * (p(iat) - p(jat)) * (cache%xtmp(iat) - cache%xtmp(jat))

         dG(:) = 0.0_wp
         dS(:, :) = 0.0_wp
         dgam = 0.0_wp
         dGc(:) = 0.0_wp
         dSc(:, :) = 0.0_wp
         ! A single image keeps the element of the capacitance matrix
         cpair = -cache%clist(kat)
         fintrl = 1
         if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
         do itr = 1, fintrl
            vec(:) = mol%xyz(:, jat) - mol%xyz(:, iat)
            if (periodic) vec(:) = vec &
               & + cache%trans(:, list%nltr(list%inltr(kat) + itr - 1))
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)

            ! 1. Coulomb and capacitance matrix element derivatives
            call get_damat_pair(vec, self%kbc, rvdw, capi, capj, gam, cpair, &
               & dG, dS, dgam, dGc, dSc)
         end do

         ! 2. Diagonal capacitances C_ii and C_jj and the electronegativity
         dG(:) = aWij * dG + wcap * dGc
         gradient_local(:, iat) = gradient_local(:, iat) - dG
         gradient_local(:, jat) = gradient_local(:, jat) + dG
         sigma_local(:, :) = sigma_local + aWij * dS + wcap * dSc
         cnacc_local(iat) = cnacc_local(iat) - dgam * radi * dradi * gam**3 * aWij
         cnacc_local(jat) = cnacc_local(jat) - dgam * radj * dradj * gam**3 * aWij
      end do

      ! 3. Self-images, i = j and T != 0. They only enter C_ii and cancel in the
      ! electronegativity
      kself = list%inl(iat)
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      dG(:) = 0.0_wp
      dS(:, :) = 0.0_wp
      dgam = 0.0_wp
      dGc(:) = 0.0_wp
      dSc(:, :) = 0.0_wp
      ctmp = 0.0_wp
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(kself + 1) - list%inltr(kself))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, list%nltr(list%inltr(kself) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         call get_damat_pair(vec, self%kbc, rvdw, capi, capi, gam, cpair, &
            & dG, dS, dgam, dGc, dSc)
         ctmp = ctmp + cpair
      end do
      sigma_local(:, :) = sigma_local + alpha * W_ii * (dS + hardi * dSc)
      cnacc_local(iat) = cnacc_local(iat) &
         & - dgam * 2.0_wp * radi * dradi * gam**3 * W_ii * alpha

      ! Apply self-image correction to potential v(iat) before weight calculation
      v(iat) = v(iat) - ctmp * p(iat)

      ! Diagonal contributions to weights
      qlocacc_local(iat) = qlocacc_local(iat) + self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc_local(iat) = cnacc_local(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         dG = v(iat) * beta * self%efield_scale * cache%efield
         gradient_local(:, iat) = gradient_local(:, iat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, mol%xyz(:, iat))
      end if
   end do
   !$omp end do
   !$omp critical (get_grad_list_)
   gradient(:, :) = gradient(:, :) + gradient_local(:, :)
   sigma(:, :) = sigma(:, :) + sigma_local(:, :)
   cnacc(:) = cnacc(:) + cnacc_local(:)
   qlocacc(:) = qlocacc(:) + qlocacc_local(:)
   !$omp end critical (get_grad_list_)
   deallocate(gradient_local, sigma_local, cnacc_local, qlocacc_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs_list(mol, cache%trans, cnacc, &
      & gradient, sigma, list)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs_list(mol, cache%trans, &
         & qlocacc, gradient, sigma, list)
   end if

end subroutine get_grad_list


!> Explicit part of the molecular nuclear Hessian
subroutine get_explicit_hessian_dense(self, mol, cache, p, hessian, &
   & dsigmadL, error, alpha, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Molecular nuclear Hessian
   real(wp), intent(inout) :: hessian(:, :)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional Coulomb matrix prefactor
   real(wp), intent(in), optional :: alpha

   !> Optional electronegativity prefactor
   real(wp), intent(in), optional :: beta

   if (.not. allocated(cache%vrhs) .or. .not. allocated(cache%dcndr)) then
      call fatal_error(error, "Charges and CN derivatives are not in the cache, "// &
         & "solve and update the cache with qcp first")
      return
   end if

   call add_explicit_hessian(self, mol, cache, p, hessian, dsigmadL, &
      & alphain=alpha, betain=beta)

end subroutine get_explicit_hessian_dense


!> Explicit part of the molecular nuclear Hessian on a neighborlist
subroutine get_explicit_hessian_list(self, mol, cache, p, hessian, &
   & dsigmadL, error, list, alpha, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Molecular nuclear Hessian in compressed storage with allocated blocks
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Optional Coulomb matrix prefactor
   real(wp), intent(in), optional :: alpha

   !> Optional electronegativity prefactor
   real(wp), intent(in), optional :: beta

   integer(i8), allocatable :: tpos(:)

   ! The list needs the images of its pairs for periodic systems
   call check_list(self, mol, list, error)
   if (allocated(error)) return

   if (.not. list%complete) then
      call fatal_error(error, "The Hessian on a neighborlist requires a sorted "// &
         & "complete list, see sort_neighborlist")
      return
   end if
   if (.not. allocated(hessian%hesslist) .or. .not. allocated(hessian%list)) then
      call fatal_error(error, "The blocks of the Hessian on the list are not "// &
         & "allocated")
      return
   end if
   if (size(hessian%hesslist, 3, kind=i8) /= size(hessian%list%nlat, kind=i8)) then
      call fatal_error(error, "The blocks of the Hessian are not on its list")
      return
   end if
   if (.not. allocated(cache%hinl)) then
      call fatal_error(error, "The cache was not updated on a neighborlist")
      return
   end if
   if (size(cache%hinl) /= size(hessian%list%inl)) then
      call fatal_error(error, "The blocks of the Hessian are not on the list "// &
         & "of the update")
      return
   end if
   if (any(cache%hinl /= hessian%list%inl)) then
      call fatal_error(error, "The blocks of the Hessian are not on the list "// &
         & "of the update")
      return
   end if
   ! The pair arrays hold each pair once, the mirrored CN derivative is exact
   ! only without CN cap
   if (self%ncoord%cut > 0.0_wp .or. self%ncoord_en%cut > 0.0_wp) then
      call fatal_error(error, "The Hessian on a neighborlist requires the "// &
         & "coordination numbers without cap")
      return
   end if
   if (.not. allocated(cache%cninl)) then
      if (allocated(cache%tpos)) then
         call get_cn_entries_list(mol, list, cache, cache%tpos, cache%cninl, &
            & cache%cnpos)
      else
         call get_transposed_positions(list, tpos)
         call get_cn_entries_list(mol, list, cache, tpos, cache%cninl, cache%cnpos)
      end if
   end if

   call add_explicit_hessian_list(self, mol, list, cache, p, hessian, &
      & dsigmadL, error, alphain=alpha, betain=beta)

end subroutine get_explicit_hessian_list


!> Explicit part of the nuclear Hessian summed over the images of each pair
subroutine add_explicit_hessian(self, mol, cache, p, hessian, &
   & dsigmadL, alphain, betain)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for intermediate quantities with the lattice translations
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Nuclear Hessian
   real(wp), intent(inout) :: hessian(:,:)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Alpha parameter
   real(wp), intent(in), optional :: alphain

   !> Beta parameter
   real(wp), intent(in), optional :: betain

   real(wp) :: alpha, beta
   real(wp) :: hess9(9, 9), dsigmadL_local(3, 3, 3, 3), sigma(3, 3), sigma_local(3, 3)
   real(wp), allocatable :: mlcn(:, :, :), mlq(:, :, :), mlcn_local(:, :, :)
   real(wp), allocatable :: mlq_local(:, :, :), wcapa(:), wcna(:), wqa(:)
   real(wp) :: dgc(3), dsc(3, 3), field(3)
   integer :: iat, jat, izp, jzp, ii, jj, itr, fintrl
   logical :: periodic
   real(wp) :: vec(3), rij(3), r1, norm_cn_i, radi, dradi, d2radi, capi, capj
   real(wp) :: rvdw, rmax, cpair
   real(wp) :: tqeta, hardi, dhdcni, d2hdcni2, detai, d2etai, ctmp
   real(wp) :: W_ii, aWij, wcap_sum, cij, wcni, wcnj, wqloci, wqlocj
   real(wp) :: cni, cnj, kii, kjj, kij
   real(wp) :: d2pair(3, 3), gk_ij(3), gk_ji(3), gq_ij(3), gq_ji(3)
   real(wp), allocatable :: v(:), qlocacc(:), cnacc(:)
   real(wp), allocatable :: dcnacc(:, :, :), dqlocacc(:, :, :)
   real(wp), allocatable :: d2cnacc(:, :), d2cndiag(:), d2qlocacc(:)
   real(wp), allocatable :: radius(:), rdrad(:), drdrad(:), wcap(:), wcn(:), wqloc(:)
   real(wp), allocatable :: diagonal(:, :, :), dcndiag(:, :), dqlocdiag(:, :)
   real(wp), allocatable :: diagonal_local(:, :, :), dcndiag_local(:, :)
   real(wp), allocatable :: dqlocdiag_local(:, :), cnacc_local(:)
   real(wp), allocatable :: d2cndiag_local(:)

   alpha = 1.0_wp
   if (present(alphain)) alpha = alphain
   beta = 1.0_wp
   if (present(betain)) beta = betain

   allocate(qlocacc(mol%nat), cnacc(mol%nat), source=0.0_wp)

   allocate(v(mol%nat))
   call symv(cache%cmat, p(:mol%nat), v, alpha=1.0_wp, beta=0.0_wp, uplo="l")

   allocate(dcnacc(3, mol%nat, mol%nat), dqlocacc(3, mol%nat, mol%nat), &
      & source=0.0_wp)
   allocate(mlcn(3, 3, mol%nat), mlq(3, 3, mol%nat), source=0.0_wp)
   sigma(:, :) = 0.0_wp
   allocate(diagonal(3, 3, mol%nat), dcndiag(3, mol%nat), &
      & dqlocdiag(3, mol%nat), source=0.0_wp)
   allocate(d2cnacc(mol%nat, mol%nat), d2cndiag(mol%nat), d2qlocacc(mol%nat), &
      & source=0.0_wp)
   allocate(radius(mol%nat), rdrad(mol%nat), drdrad(mol%nat), wcap(mol%nat), &
      & wcn(mol%nat), wqloc(mol%nat), source=0.0_wp)
   allocate(wcapa(mol%nat), wcna(mol%nat), wqa(mol%nat), source=0.0_wp)

   periodic = any(mol%periodic)
   fintrl = 1
   if (periodic) fintrl = size(cache%trans, 2)

   ! Precompute atomic radii, hardness derivatives, and diagonal weights
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(cache, mol, self, p, v, alpha, beta, cnacc, qlocacc, d2cndiag) &
   !$omp shared(d2qlocacc, radius, rdrad, drdrad, wcap, wcn, wqloc) &
   !$omp shared(wcapa, wcna, wqa, periodic, fintrl) &
   !$omp private(itr, vec, r1, rmax, cpair) &
   !$omp private(iat, izp, norm_cn_i, radi, dradi, d2radi, tqeta, hardi, dhdcni) &
   !$omp private(d2hdcni2, detai, d2etai, W_ii, cij, capi, rvdw, ctmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn_i = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn_i)
      dradi = -self%kcnrad(izp) * norm_cn_i * radi
      d2radi = -self%kcnrad(izp) * norm_cn_i * dradi

      ! Effective hardness of i and its derivatives w.r.t. CN and local charge
      tqeta = tanh(self%kqeta(izp) * cache%qloc(iat))
      hardi = self%eta(izp) + self%kqeta_pre * tqeta + sqrt2pi / radi
      dhdcni = -sqrt2pi * dradi / radi**2
      d2hdcni2 = sqrt2pi * (2.0_wp * dradi**2 / radi**3 - d2radi / radi**2)
      detai = self%kqeta_pre * self%kqeta(izp) * (1.0_wp - tqeta**2)
      d2etai = -2.0_wp * self%kqeta(izp) * tqeta * detai

      ! The capacitance to the own images cancels in the electronegativity term
      capi = self%cap(izp)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      ctmp = 0.0_wp
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         ctmp = ctmp + cpair
      end do
      v(iat) = v(iat) - ctmp * p(iat)

      W_ii = p(iat) * cache%vrhs(iat)
      wcapa(iat) = alpha * W_ii * hardi
      wcna(iat) = alpha * W_ii * dhdcni
      wqa(iat) = alpha * W_ii * detai

      radius(iat) = radi
      rdrad(iat) = radi * dradi
      drdrad(iat) = dradi**2 + radi * d2radi
      wcap(iat) = alpha * W_ii * hardi + beta * p(iat) * cache%xtmp(iat)
      wcn(iat) = alpha * W_ii * dhdcni + beta * p(iat) * self%kcnchi(izp)
      wqloc(iat) = alpha * W_ii * detai + beta * p(iat) * self%kqchi(izp)

      ! The diagonal capacitance includes the capacitance to the own images
      cij = cache%cmat(iat, iat)
      cnacc(iat) = alpha * W_ii * cij * dhdcni + beta * self%kcnchi(izp) * v(iat)
      qlocacc(iat) = alpha * W_ii * cij * detai + beta * self%kqchi(izp) * v(iat)
      d2cndiag(iat) = alpha * W_ii * cij * d2hdcni2
      d2qlocacc(iat) = alpha * W_ii * cij * d2etai
   end do
   !$omp end parallel do

   ! Pairwise contributions and their lattice sums
   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, p, alpha, beta, radius, rdrad, drdrad, wcap) &
   !$omp shared(wcn, wqloc, hessian, dcnacc, dqlocacc, d2cnacc) &
   !$omp private(iat, jat, izp, jzp, ii, jj, itr, vec, rij, r1, capi, capj) &
   !$omp private(rvdw, rmax, cpair, dgc, dsc, field) shared(v, periodic, fintrl) &
   !$omp private(W_ii, aWij, wcap_sum, wcni, wcnj, wqloci, wqlocj, cni, cnj) &
   !$omp private(gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, d2pair) &
   !$omp shared(diagonal, dcndiag, dqlocdiag, cnacc, d2cndiag) &
   !$omp private(diagonal_local, dcndiag_local, dqlocdiag_local) &
   !$omp private(cnacc_local, d2cndiag_local) &
   !$omp shared(dsigmadL, sigma, mlcn, mlq, wcapa, wcna, wqa) &
   !$omp private(dsigmadL_local, sigma_local, mlcn_local, mlq_local)
   allocate(diagonal_local(3, 3, mol%nat), dcndiag_local(3, mol%nat), &
      & dqlocdiag_local(3, mol%nat), source=0.0_wp)
   allocate(cnacc_local(mol%nat), d2cndiag_local(mol%nat), source=0.0_wp)
   allocate(mlcn_local(3, 3, mol%nat), mlq_local(3, 3, mol%nat), source=0.0_wp)
   dsigmadL_local(:, :, :, :) = 0.0_wp
   sigma_local(:, :) = 0.0_wp
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ii = 3 * (iat - 1)
      capi = self%cap(izp)

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         jj = 3 * (jat - 1)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)

         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))
         wcap_sum = wcap(iat) + wcap(jat) &
            & - beta * (p(iat) * cache%xtmp(jat) + p(jat) * cache%xtmp(iat))
         wcni = wcn(iat) - beta * self%kcnchi(izp) * p(jat)
         wcnj = wcn(jat) - beta * self%kcnchi(jzp) * p(iat)
         wqloci = wqloc(iat) - beta * self%kqchi(izp) * p(jat)
         wqlocj = wqloc(jat) - beta * self%kqchi(jzp) * p(iat)

         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         ! A single image keeps the element of the capacitance matrix
         cpair = -cache%cmat(jat, iat)
         if (allocated(cache%efield)) then
            field(:) = beta * self%efield_scale * (p(jat) - p(iat)) * cache%efield
         end if

         do itr = 1, fintrl
            vec(:) = rij
            if (periodic) vec(:) = vec + cache%trans(:, itr)
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            call get_hessian_pair(vec, self%kbc, rvdw, capi, capj, &
               & radius(iat), radius(jat), rdrad(iat), rdrad(jat), &
               & drdrad(iat), drdrad(jat), -cpair, aWij, wcap_sum, &
               & wcni, wcnj, wqloci, wqlocj, &
               & d2pair, cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
               & dsigmadL_local, sigma_local)

            ! Capacitance derivative with the potential of the external field, which
            ! depends on the pair vector in the reference cell
            if (allocated(cache%efield)) then
               call get_dcpair(self%kbc, vec, rvdw, capi, capj, dgc, dsc)
               d2pair(:, :) = d2pair + outerprod(dgc, field) + outerprod(field, dgc)
               call add_field_strain(dsc, outerprod(field, rij), dsigmadL_local)
            end if

            mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + outerprod(gk_ij, vec)
            mlcn_local(:, :, jat) = mlcn_local(:, :, jat) + outerprod(gk_ji, vec)
            mlq_local(:, :, iat) = mlq_local(:, :, iat) + outerprod(gq_ij, vec)
            mlq_local(:, :, jat) = mlq_local(:, :, jat) + outerprod(gq_ji, vec)

            hessian(ii+1:ii+3, jj+1:jj+3) = hessian(ii+1:ii+3, jj+1:jj+3) - d2pair
            hessian(jj+1:jj+3, ii+1:ii+3) = hessian(jj+1:jj+3, ii+1:ii+3) - d2pair
            diagonal_local(:, :, iat) = diagonal_local(:, :, iat) + d2pair
            diagonal_local(:, :, jat) = diagonal_local(:, :, jat) + d2pair

            cnacc_local(iat) = cnacc_local(iat) + cni
            cnacc_local(jat) = cnacc_local(jat) + cnj

            dcnacc(:, jat, iat) = dcnacc(:, jat, iat) + gk_ij
            dcndiag_local(:, iat) = dcndiag_local(:, iat) - gk_ij
            dcndiag_local(:, jat) = dcndiag_local(:, jat) + gk_ji
            dcnacc(:, iat, jat) = dcnacc(:, iat, jat) - gk_ji

            dqlocacc(:, jat, iat) = dqlocacc(:, jat, iat) + gq_ij
            dqlocdiag_local(:, iat) = dqlocdiag_local(:, iat) - gq_ij
            dqlocdiag_local(:, jat) = dqlocdiag_local(:, jat) + gq_ji
            dqlocacc(:, iat, jat) = dqlocacc(:, iat, jat) - gq_ji

            d2cndiag_local(iat) = d2cndiag_local(iat) + kii
            d2cndiag_local(jat) = d2cndiag_local(jat) + kjj
            d2cnacc(iat, jat) = d2cnacc(iat, jat) + kij
            d2cnacc(jat, iat) = d2cnacc(jat, iat) + kij
         end do
      end do

      ! Coulomb interaction with the own images and their capacitance in the diagonal
      ! of the Coulomb matrix, it does not depend on the positions but on the CN of
      ! i through both charge widths
      W_ii = p(iat) * cache%vrhs(iat)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, itr)
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         call get_hessian_pair(vec, self%kbc, rvdw, capi, capi, &
            & radius(iat), radius(iat), rdrad(iat), rdrad(iat), &
            & drdrad(iat), drdrad(iat), -cpair, alpha * W_ii, wcapa(iat), &
            & wcna(iat), 0.0_wp, wqa(iat), 0.0_wp, &
            & d2pair, cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
            & dsigmadL_local, sigma_local)

         ! The own images move with the strain only
         cnacc_local(iat) = cnacc_local(iat) + cni + cnj
         d2cndiag_local(iat) = d2cndiag_local(iat) + kii + kjj + 2.0_wp * kij
         mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + outerprod(gk_ij + gk_ji, vec)
         mlq_local(:, :, iat) = mlq_local(:, :, iat) + outerprod(gq_ij + gq_ji, vec)
      end do

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         sigma_local(:, :) = sigma_local + beta * self%efield_scale * v(iat) &
            & * outerprod(cache%efield, mol%xyz(:, iat))
      end if
   end do
   !$omp end do

   !$omp critical (add_explicit_hessian_)
   diagonal(:, :, :) = diagonal + diagonal_local
   dcndiag(:, :) = dcndiag + dcndiag_local
   dqlocdiag(:, :) = dqlocdiag + dqlocdiag_local
   cnacc(:) = cnacc + cnacc_local
   d2cndiag(:) = d2cndiag + d2cndiag_local
   dsigmadL(:, :, :, :) = dsigmadL + dsigmadL_local
   sigma(:, :) = sigma + sigma_local
   mlcn(:, :, :) = mlcn + mlcn_local
   mlq(:, :, :) = mlq + mlq_local
   !$omp end critical (add_explicit_hessian_)
   deallocate(diagonal_local, dcndiag_local, dqlocdiag_local, cnacc_local, &
      & d2cndiag_local, mlcn_local, mlq_local)
   !$omp end parallel
   deallocate(radius, rdrad, drdrad, wcap, wcn, wqloc)

   !$omp parallel do default(none) schedule(static) &
   !$omp shared(mol, cache, hessian, diagonal, dcnacc, dqlocacc, dcndiag) &
   !$omp shared(dqlocdiag, d2cnacc, d2cndiag, d2qlocacc, mlq) &
   !$omp private(iat, ii)
   do iat = 1, mol%nat
      ii = 3 * (iat - 1)
      hessian(ii+1:ii+3, ii+1:ii+3) = hessian(ii+1:ii+3, ii+1:ii+3) &
         & + diagonal(:, :, iat)
      dcnacc(:, iat, iat) = dcndiag(:, iat)
      dqlocacc(:, iat, iat) = dqlocdiag(:, iat)
      d2cnacc(iat, iat) = d2cndiag(iat)
      dqlocacc(:, :, iat) = dqlocacc(:, :, iat) &
         & + 0.5_wp * d2qlocacc(iat) * cache%dqlocdr(:, :, iat)
      mlq(:, :, iat) = mlq(:, :, iat) &
         & + 0.5_wp * d2qlocacc(iat) * cache%dqlocdL(:, :, iat)
   end do
   !$omp end parallel do

   ! Half of the symmetric product of the CN derivatives in their vector weights
   call gemm(cache%dcndr, d2cnacc, dcnacc, alpha=0.5_wp, beta=1.0_wp)
   call gemm(cache%dcndL, d2cnacc, mlcn, alpha=0.5_wp, beta=1.0_wp)

   ! Products of the CN and local charge derivatives with their vector weights
   call add_chain_products(cache%dcndr, dcnacc, hessian)
   call add_chain_products(cache%dqlocdr, dqlocacc, hessian)
   hess9(:, :) = 0.0_wp
   call add_chain_products(cache%dcndL, mlcn, hess9)
   call add_chain_products(cache%dqlocdL, mlq, hess9)
   dsigmadL(:, :, :, :) = dsigmadL + reshape(hess9, [3, 3, 3, 3])

   call self%ncoord%add_coordination_number_hessian(mol, cache%trans, cnacc, &
      & hessian, dsigmadL)
   call self%ncoord_en%add_coordination_number_hessian(mol, cache%trans, qlocacc, &
      & hessian, dsigmadL)
   ! Virial of the pairs, the one of the CN is part of the CN Hessian
   call add_strain_virial(sigma, dsigmadL)

   deallocate(qlocacc, cnacc, dcnacc, dqlocacc, d2cnacc, d2cndiag, d2qlocacc, &
      & diagonal, dcndiag, dqlocdiag, v)

end subroutine add_explicit_hessian


!> Strain counterpart of the field block for lattice sums of the capacitance
pure subroutine add_field_strain(dsc, sfield, dsigmadL)

   !> Strain derivative of the pair capacitance
   real(wp), intent(in) :: dsc(3, 3)

   !> Strain derivative of the weighted field potential of the pair
   real(wp), intent(in) :: sfield(3, 3)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(3, 3, 3, 3)

   integer :: ic, id

   do id = 1, 3
      do ic = 1, 3
         dsigmadL(:, :, ic, id) = dsigmadL(:, :, ic, id) + dsc * sfield(ic, id) &
            & + sfield * dsc(ic, id)
      end do
   end do

end subroutine add_field_strain


!> Second derivatives of the Coulomb and bond-capacitance terms of an atom pair
pure subroutine get_hessian_pair(vec, kbc, rvdw, capi, capj, radi, radj, &
   & rdradi, rdradj, drdradi, drdradj, cij, aWij, wcap_sum, wcni, wcnj, wqloci, &
   & wqlocj, d2pair, cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
   & dsigmadL, sigma)

   !> Distance vector R_j - R_i
   real(wp), intent(in) :: vec(3)

   !> Bond capacitance exponent
   real(wp), intent(in) :: kbc

   !> Van der Waals distance of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance parameters of atom i and j
   real(wp), intent(in) :: capi, capj

   !> Effective charge radii of atom i and j
   real(wp), intent(in) :: radi, radj

   !> Product R_a * dR_a/dCN_a for atom i and j
   real(wp), intent(in) :: rdradi, rdradj

   !> Second derivative (dR_a/dCN_a)^2 + R_a * d^2R_a/dCN_a^2 for atom i and j
   real(wp), intent(in) :: drdradi, drdradj

   !> Off-diagonal capacitance matrix element C_ij
   real(wp), intent(in) :: cij

   !> Scaled pair charge weight alpha * W_ij
   real(wp), intent(in) :: aWij

   !> Combined capacitance weight wcap(i) + wcap(j) - pchi
   real(wp), intent(in) :: wcap_sum

   !> Pairwise CN weights for i -> j and j -> i
   real(wp), intent(in) :: wcni, wcnj

   !> Pairwise local-charge weights for i -> j and j -> i
   real(wp), intent(in) :: wqloci, wqlocj

   !> Explicit 3x3 second-derivative block at fixed CN and local charge
   real(wp), intent(out) :: d2pair(3, 3)

   !> Pair contributions to the scalar CN weights of i and j
   real(wp), intent(out) :: cni, cnj

   !> Directed mixed position-CN vector weights
   real(wp), intent(out) :: gk_ij(3), gk_ji(3)

   !> Directed mixed position-qloc vector weights
   real(wp), intent(out) :: gq_ij(3), gq_ji(3)

   !> Second derivatives w.r.t. CN_i^2, CN_j^2, and CN_i * CN_j
   real(wp), intent(out) :: kii, kjj, kij

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(3, 3, 3, 3)

   !> Virial of the pair at fixed CN and local charge, added to
   real(wp), intent(inout) :: sigma(3, 3)

   integer :: ic
   real(wp) :: r2, r1, evec(3), gam, arg, gtmp, dgdgam, dgdr, d2gdr2
   real(wp) :: d2gdrdgam, d2gdgam2, dc_dr, dcdr, d2cdr2, wcap_ij, d2rad, d2iso
   real(wp) :: dgamdcni, dgamdcnj, dvdr

   r2 = dot_product(vec, vec)
   r1 = sqrt(r2)
   evec = vec / r1

   gam = 1.0_wp / sqrt(radi**2 + radj**2)
   arg = gam * gam * r2
   gtmp = erf(gam * r1) / r1
   dgdgam = 2.0_wp * exp(-arg) / sqrtpi
   dgdr = (gam * dgdgam - gtmp) / r1
   d2gdr2 = -2.0_wp * (dgdr / r1 + gam**3 * dgdgam)
   d2gdrdgam = -2.0_wp * gam**2 * r1 * dgdgam
   d2gdgam2 = -2.0_wp * gam * r2 * dgdgam

   ! Radial derivatives of the bond capacitance
   arg = -(kbc * (r1 - rvdw) / rvdw)**2
   dc_dr = -sqrt(capi * capj) * kbc * exp(arg) / (sqrtpi * rvdw)
   dcdr = dc_dr / r1
   d2cdr2 = -2.0_wp * kbc**2 * (r1 - rvdw) / rvdw**2 * dc_dr

   ! Explicit 3x3 block at fixed CN and local charge
   wcap_ij = wcap_sum - aWij * gtmp
   d2iso = wcap_ij * dcdr + aWij * cij * (dgdr / r1)
   d2rad = wcap_ij * (d2cdr2 - dcdr) &
      & + aWij * (cij * (d2gdr2 - dgdr / r1) - 2.0_wp * dgdr * dc_dr)
   do ic = 1, 3
      d2pair(:, ic) = d2rad * evec * evec(ic)
      d2pair(ic, ic) = d2pair(ic, ic) + d2iso
   end do
   call add_strain_block(d2pair, vec, dsigmadL)
   sigma(:, :) = sigma + d2iso * outerprod(vec, vec)

   ! Derivatives of gam w.r.t. the CNs of i and j
   dgamdcni = -rdradi * gam**3
   dgamdcnj = -rdradj * gam**3

   ! Scalar weights for the CN second derivatives
   cni = aWij * cij * dgdgam * dgamdcni
   cnj = aWij * cij * dgdgam * dgamdcnj

   ! Directed mixed position-CN and position-qloc weights along R_j - R_i
   dvdr = aWij * (cij * d2gdrdgam / r1 - dgdgam * dcdr)
   gk_ij(:) = (dgamdcni * dvdr + wcni * dcdr) * vec
   gk_ji(:) = (dgamdcnj * dvdr + wcnj * dcdr) * vec
   gq_ij(:) = wqloci * dcdr * vec
   gq_ji(:) = wqlocj * dcdr * vec

   ! Second derivatives w.r.t. CN_i and CN_j
   kii = aWij * cij * (d2gdgam2 * dgamdcni**2 &
      & + dgdgam * (3.0_wp * rdradi**2 * gam**5 - drdradi * gam**3))
   kjj = aWij * cij * (d2gdgam2 * dgamdcnj**2 &
      & + dgdgam * (3.0_wp * rdradj**2 * gam**5 - drdradj * gam**3))
   kij = aWij * cij * rdradi * rdradj * gam**5 &
      & * (gam * d2gdgam2 + 3.0_wp * dgdgam)

end subroutine get_hessian_pair


!> Explicit part of the molecular nuclear Hessian on a neighborlist
subroutine add_explicit_hessian_list(self, mol, list, cache, p, hessian, &
   & dsigmadL, error, alphain, betain)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Cache for intermediate quantities on the list
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Molecular nuclear Hessian with allocated blocks on its list, which holds
   !> the rows cache%hinl of the pair arrays
   type(mchrg_hessian), intent(inout) :: hessian

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Alpha parameter
   real(wp), intent(in), optional :: alphain

   !> Beta parameter
   real(wp), intent(in), optional :: betain

   real(wp) :: alpha, beta
   integer :: iat, jat, kkat, xat, izp, jzp, ic, it, itr, ntouch, fintrl
   integer(i8) :: kat, tat, hat, cat, cent, nfin, hoff, pat
   logical :: periodic
   real(wp) :: vec(3), rij(3), r1, norm_cn_i, radi, dradi, d2radi, capi, capj
   real(wp) :: rvdw, rmax, cpair
   real(wp) :: tqeta, hardi, dhdcni, d2hdcni2, detai, d2etai
   real(wp) :: W_ii, aWij, wcap_sum, cij, wcni, wcnj, wqloci, wqlocj
   real(wp) :: cni, cnj, kii, kjj, kij, ctmp
   real(wp) :: gk_ij(3), gk_ji(3), gq_ij(3), gq_ji(3)
   real(wp) :: d2pair(3, 3), dgc(3), dsc(3, 3), field(3)
   real(wp) :: dcn(3), dqloc(3)
   integer, allocatable :: touch(:)
   integer(i8), allocatable :: hmap(:), tpos(:)
   logical, allocatable :: mark(:)
   real(wp), allocatable :: v(:), qlocacc(:), cnacc(:), d2cndiag(:), d2qlocacc(:)
   real(wp), allocatable :: dcndiag(:, :), dqlocdiag(:, :), rdrad(:), wcn(:), wqloc(:)
   real(wp), allocatable :: radius(:), drdrad(:), wcap(:), diagonal(:, :, :)
   real(wp), allocatable :: wpair(:, :), gcn(:, :), gqloc(:, :)
   real(wp), allocatable :: diagonal_local(:, :, :), dcndiag_local(:, :)
   real(wp), allocatable :: dqlocdiag_local(:, :), cnacc_local(:)
   real(wp), allocatable :: d2cndiag_local(:)
   real(wp) :: hess9(9, 9), dsigmadL_local(3, 3, 3, 3), sigma(3, 3), sigma_local(3, 3)
   real(wp), allocatable :: mlcn(:, :, :), mlq(:, :, :), mlcn_local(:, :, :)
   real(wp), allocatable :: mlq_local(:, :, :), wcapa(:), wcna(:), wqa(:)

   alpha = 1.0_wp
   if (present(alphain)) alpha = alphain
   beta = 1.0_wp
   if (present(betain)) beta = betain

   allocate(v(mol%nat))
   call spsymv_csr(mol%nat, cache%clist, hessian%list%inl, hessian%list%nlat, p, v, &
      & uplo="u")

   allocate(cnacc(mol%nat), qlocacc(mol%nat), dcndiag(3, mol%nat), &
      & dqlocdiag(3, mol%nat), d2cndiag(mol%nat), d2qlocacc(mol%nat), &
      & rdrad(mol%nat), wcn(mol%nat), wqloc(mol%nat), source=0.0_wp)

   allocate(radius(mol%nat), drdrad(mol%nat), wcap(mol%nat), &
      & diagonal(3, 3, mol%nat), source=0.0_wp)

   allocate(wcapa(mol%nat), wcna(mol%nat), wqa(mol%nat), source=0.0_wp)
   allocate(wpair(7, size(list%nlat, kind=i8)), source=0.0_wp)
   allocate(mlcn(3, 3, mol%nat), mlq(3, 3, mol%nat), source=0.0_wp)
   sigma(:, :) = 0.0_wp
   call get_transposed_positions(list, tpos)
   periodic = allocated(list%inltr)

   ! Precompute atomic radii, hardness derivatives, and diagonal weights
   !$omp parallel do default(none) schedule(static) &
   !$omp shared(cache, mol, self, p, v, alpha, beta, cnacc, qlocacc, d2cndiag) &
   !$omp shared(d2qlocacc, rdrad, wcn, wqloc, radius, drdrad, wcap, list) &
   !$omp shared(wcapa, wcna, wqa, periodic) &
   !$omp private(iat, izp, norm_cn_i, radi, dradi, d2radi, tqeta, hardi, dhdcni) &
   !$omp private(d2hdcni2, detai, d2etai, W_ii, cij, capi, rvdw, ctmp) &
   !$omp private(kat, itr, fintrl, vec, r1, rmax, cpair)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn_i = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn_i)
      dradi = -self%kcnrad(izp) * norm_cn_i * radi
      d2radi = -self%kcnrad(izp) * norm_cn_i * dradi

      ! Effective hardness of i and its derivatives w.r.t. CN and local charge
      tqeta = tanh(self%kqeta(izp) * cache%qloc(iat))
      hardi = self%eta(izp) + self%kqeta_pre * tqeta + sqrt2pi / radi
      dhdcni = -sqrt2pi * dradi / radi**2
      d2hdcni2 = sqrt2pi * (2.0_wp * dradi**2 / radi**3 - d2radi / radi**2)
      detai = self%kqeta_pre * self%kqeta(izp) * (1.0_wp - tqeta**2)
      d2etai = -2.0_wp * self%kqeta(izp) * tqeta * detai

      ! The capacitance to the own images cancels in the electronegativity term
      capi = self%cap(izp)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      kat = list%inl(iat)
      ctmp = 0.0_wp
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, list%nltr(list%inltr(kat) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         ctmp = ctmp + cpair
      end do
      v(iat) = v(iat) - ctmp * p(iat)

      W_ii = p(iat) * cache%vrhs(iat)
      wcapa(iat) = alpha * W_ii * hardi
      wcna(iat) = alpha * W_ii * dhdcni
      wqa(iat) = alpha * W_ii * detai

      radius(iat) = radi
      rdrad(iat) = radi * dradi
      drdrad(iat) = dradi**2 + radi * d2radi
      wcap(iat) = alpha * W_ii * hardi + beta * p(iat) * cache%xtmp(iat)
      wcn(iat) = alpha * W_ii * dhdcni + beta * p(iat) * self%kcnchi(izp)
      wqloc(iat) = alpha * W_ii * detai + beta * p(iat) * self%kqchi(izp)

      cij = cache%clist(cache%hinl(iat))
      cnacc(iat) = alpha * W_ii * cij * dhdcni + beta * self%kcnchi(izp) * v(iat)
      qlocacc(iat) = alpha * W_ii * cij * detai + beta * self%kqchi(izp) * v(iat)
      d2cndiag(iat) = alpha * W_ii * cij * d2hdcni2
      d2qlocacc(iat) = alpha * W_ii * cij * d2etai
   end do
   !$omp end parallel do

   ! Pairwise contributions from the upper triangle of the neighborlist, the
   ! blocks and the pair arrays of the cache share the rows cache%hinl
   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, list, p, alpha, beta, hessian, rdrad, wcn) &
   !$omp shared(wqloc, radius, drdrad, wcap, wpair, tpos, wcapa, wcna, wqa) &
   !$omp shared(v, d2qlocacc, periodic) &
   !$omp private(iat, jat, izp, jzp, kat, tat, nfin, hoff, vec, rij, capi, capj) &
   !$omp private(rvdw, rmax, r1, aWij, wcap_sum, cpair, wcni, wcnj, wqloci) &
   !$omp private(wqlocj, cni, cnj) &
   !$omp private(gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, d2pair, dgc, dsc) &
   !$omp private(field, W_ii, itr, fintrl) &
   !$omp shared(diagonal, dcndiag, dqlocdiag, cnacc, d2cndiag) &
   !$omp private(diagonal_local, dcndiag_local, dqlocdiag_local) &
   !$omp private(cnacc_local, d2cndiag_local) &
   !$omp shared(dsigmadL, sigma, mlcn, mlq) &
   !$omp private(dsigmadL_local, sigma_local, mlcn_local, mlq_local)
   allocate(diagonal_local(3, 3, mol%nat), dcndiag_local(3, mol%nat), &
      & dqlocdiag_local(3, mol%nat), source=0.0_wp)
   allocate(cnacc_local(mol%nat), d2cndiag_local(mol%nat), source=0.0_wp)
   allocate(mlcn_local(3, 3, mol%nat), mlq_local(3, 3, mol%nat), source=0.0_wp)
   dsigmadL_local(:, :, :, :) = 0.0_wp
   sigma_local(:, :) = 0.0_wp
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)

      nfin = find_lower_start(list, iat) - 1
      hoff = list%inl(iat) - cache%hinl(iat)
      do kat = list%inl(iat) + 1, nfin
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)

         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))
         wcap_sum = wcap(iat) + wcap(jat) &
            & - beta * (p(iat) * cache%xtmp(jat) + p(jat) * cache%xtmp(iat))
         wcni = wcn(iat) - beta * self%kcnchi(izp) * p(jat)
         wcnj = wcn(jat) - beta * self%kcnchi(jzp) * p(iat)
         wqloci = wqloc(iat) - beta * self%kqchi(izp) * p(jat)
         wqlocj = wqloc(jat) - beta * self%kqchi(jzp) * p(iat)
         ! A single image keeps the element of the capacitance matrix
         cpair = -cache%clist(kat - hoff)
         tat = tpos(kat)
         if (allocated(cache%efield)) then
            field(:) = beta * self%efield_scale * (p(jat) - p(iat)) * cache%efield
         end if

         fintrl = 1
         if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
         do itr = 1, fintrl
            vec(:) = rij
            if (periodic) vec(:) = vec &
               & + cache%trans(:, list%nltr(list%inltr(kat) + itr - 1))
            r1 = sqrt(dot_product(vec, vec))
            if (r1 < eps .or. r1 > rmax) cycle
            if (fintrl > 1) call get_cpair(self%kbc, cpair, r1, rvdw, capi, capj)
            call get_hessian_pair(vec, self%kbc, rvdw, capi, capj, &
               & radius(iat), radius(jat), rdrad(iat), rdrad(jat), &
               & drdrad(iat), drdrad(jat), -cpair, aWij, wcap_sum, &
               & wcni, wcnj, wqloci, wqlocj, &
               & d2pair, cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
               & dsigmadL_local, sigma_local)

            ! Capacitance derivative with the potential of the external field, which
            ! depends on the pair vector in the reference cell
            if (allocated(cache%efield)) then
               call get_dcpair(self%kbc, vec, rvdw, capi, capj, dgc, dsc)
               d2pair(:, :) = d2pair + outerprod(dgc, field) + outerprod(field, dgc)
               call add_field_strain(dsc, outerprod(field, rij), dsigmadL_local)
            end if

            diagonal_local(:, :, iat) = diagonal_local(:, :, iat) + d2pair
            diagonal_local(:, :, jat) = diagonal_local(:, :, jat) + d2pair
            hessian%hesslist(:, :, kat - hoff) = hessian%hesslist(:, :, kat - hoff) &
               & - d2pair

            cnacc_local(iat) = cnacc_local(iat) + cni
            cnacc_local(jat) = cnacc_local(jat) + cnj

            dcndiag_local(:, iat) = dcndiag_local(:, iat) - gk_ij
            dcndiag_local(:, jat) = dcndiag_local(:, jat) + gk_ji
            dqlocdiag_local(:, iat) = dqlocdiag_local(:, iat) - gq_ij
            dqlocdiag_local(:, jat) = dqlocdiag_local(:, jat) + gq_ji

            d2cndiag_local(iat) = d2cndiag_local(iat) + kii
            d2cndiag_local(jat) = d2cndiag_local(jat) + kjj

            ! Directed pair weights on both triangles (kat: i -> j, tat: j -> i)
            wpair(1:3, kat) = wpair(1:3, kat) + gk_ij
            wpair(4:6, kat) = wpair(4:6, kat) + gq_ij
            wpair(7, kat) = wpair(7, kat) + kij
            wpair(1:3, tat) = wpair(1:3, tat) - gk_ji
            wpair(4:6, tat) = wpair(4:6, tat) - gq_ji
            wpair(7, tat) = wpair(7, tat) + kij

            ! Strain counterparts of the mixed CN weights and the CN-CN couplings
            mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + outerprod(gk_ij, vec) &
               & + 0.5_wp * (kii * cache%dcndL(:, :, iat) + kij * cache%dcndL(:, :, jat))
            mlcn_local(:, :, jat) = mlcn_local(:, :, jat) + outerprod(gk_ji, vec) &
               & + 0.5_wp * (kjj * cache%dcndL(:, :, jat) + kij * cache%dcndL(:, :, iat))
            mlq_local(:, :, iat) = mlq_local(:, :, iat) + outerprod(gq_ij, vec)
            mlq_local(:, :, jat) = mlq_local(:, :, jat) + outerprod(gq_ji, vec)
         end do
      end do

      ! Coulomb interaction with the own images and their capacitance in the diagonal
      ! of the Coulomb matrix, it does not depend on the positions but on the CN of
      ! i through both charge widths
      W_ii = p(iat) * cache%vrhs(iat)
      rvdw = self%rvdw(izp, izp)
      rmax = rvdw * (1.0_wp + cap_cutoff / self%kbc)
      kat = list%inl(iat)
      fintrl = 1
      if (periodic) fintrl = int(list%inltr(kat + 1) - list%inltr(kat))
      do itr = 1, fintrl
         vec(:) = zero
         if (periodic) vec(:) = cache%trans(:, list%nltr(list%inltr(kat) + itr - 1))
         r1 = sqrt(dot_product(vec, vec))
         if (r1 < eps .or. r1 > rmax) cycle
         call get_cpair(self%kbc, cpair, r1, rvdw, capi, capi)
         call get_hessian_pair(vec, self%kbc, rvdw, capi, capi, &
            & radius(iat), radius(iat), rdrad(iat), rdrad(iat), &
            & drdrad(iat), drdrad(iat), -cpair, alpha * W_ii, wcapa(iat), &
            & wcna(iat), 0.0_wp, wqa(iat), 0.0_wp, &
            & d2pair, cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
            & dsigmadL_local, sigma_local)

         ! The own images move with the strain only
         cnacc_local(iat) = cnacc_local(iat) + cni + cnj
         d2cndiag_local(iat) = d2cndiag_local(iat) + kii + kjj + 2.0_wp * kij
         mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + outerprod(gk_ij + gk_ji, vec) &
            & + 0.5_wp * (kii + kjj + 2.0_wp * kij) * cache%dcndL(:, :, iat)
         mlq_local(:, :, iat) = mlq_local(:, :, iat) + outerprod(gq_ij + gq_ji, vec)
      end do

      ! Strain counterparts of the second derivatives of the hardness
      mlcn_local(:, :, iat) = mlcn_local(:, :, iat) &
         & + 0.5_wp * d2cndiag(iat) * cache%dcndL(:, :, iat)
      mlq_local(:, :, iat) = mlq_local(:, :, iat) &
         & + 0.5_wp * d2qlocacc(iat) * cache%dqlocdL(:, :, iat)

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         sigma_local(:, :) = sigma_local + beta * self%efield_scale * v(iat) &
            & * outerprod(cache%efield, mol%xyz(:, iat))
      end if
   end do
   !$omp end do

   !$omp critical (add_explicit_hessian_list_)
   diagonal(:, :, :) = diagonal + diagonal_local
   dcndiag(:, :) = dcndiag + dcndiag_local
   dqlocdiag(:, :) = dqlocdiag + dqlocdiag_local
   cnacc(:) = cnacc + cnacc_local
   d2cndiag(:) = d2cndiag + d2cndiag_local
   dsigmadL(:, :, :, :) = dsigmadL + dsigmadL_local
   sigma(:, :) = sigma + sigma_local
   mlcn(:, :, :) = mlcn + mlcn_local
   mlq(:, :, :) = mlq + mlq_local
   !$omp end critical (add_explicit_hessian_list_)
   deallocate(diagonal_local, dcndiag_local, dqlocdiag_local, cnacc_local, &
      & d2cndiag_local, mlcn_local, mlq_local)
   !$omp end parallel

   ! Add accumulated diagonal pair blocks
   !$omp parallel do default(none) schedule(static) &
   !$omp shared(mol, hessian, diagonal) &
   !$omp private(iat, hat)
   do iat = 1, mol%nat
      hat = hessian%list%inl(iat)
      hessian%hesslist(:, :, hat) = hessian%hesslist(:, :, hat) + diagonal(:, :, iat)
   end do
   !$omp end parallel do
   deallocate(radius, rdrad, drdrad, wcap, wcn, wqloc, wcapa, wcna, wqa, diagonal)

   ! Assemble chain-rule products of CN and local-charge derivatives per column jat
   !$omp parallel default(none) &
   !$omp shared(mol, list, cache, hessian, dcndiag, dqlocdiag) &
   !$omp shared(d2cndiag, d2qlocacc, wpair, tpos) &
   !$omp private(iat, jat, kkat, xat, ic, it, ntouch, nfin, kat, tat, hat, cat, cent) &
   !$omp private(hoff, pat) &
   !$omp private(dcn, dqloc, gcn, gqloc, mark, touch, hmap)
   allocate(gcn(3, mol%nat), gqloc(3, mol%nat), source=0.0_wp)
   allocate(mark(mol%nat), source=.false.)
   allocate(touch(mol%nat), hmap(mol%nat))
   hmap(:) = 0_i8
   !$omp do schedule(runtime)
   do jat = 1, mol%nat
      ! Map upper-triangle neighbors xat >= jat of row jat to their block index hat
      nfin = find_lower_start(list, jat) - 1
      hoff = list%inl(jat) - cache%hinl(jat)
      do hat = list%inl(jat), nfin
         hmap(list%nlat(hat)) = hat - hoff
      end do

      ! 1. Accumulate CN-CN second-derivative couplings into gcn(:, kkat) and
      !    contract the transpose chain-rule terms (U * D^T) into hesslist
      ntouch = 0
      do cent = cache%cninl(jat), cache%cninl(jat + 1) - 1
         cat = cache%cnpos(cent)
         iat = list%nlat(cat)
         ! dCN_i/dR_j in the row of j, or mirrored from the row of i
         if (iat >= jat) then
            pat = cat - hoff
            dcn = cache%dcndrlist(:, cache%cnmap(pat))
         else
            pat = tpos(cat) - list%inl(iat) + cache%hinl(iat)
            dcn = cn_mirror * cache%dcndrlist(:, cache%cnmap(pat))
         end if
         dqloc = cache%dqlocdrlist(:, cache%cnmap(pat))
         if (.not. mark(iat)) then
            mark(iat) = .true.
            ntouch = ntouch + 1
            touch(ntouch) = iat
         end if
         gcn(:, iat) = gcn(:, iat) + d2cndiag(iat) * dcn

         hat = hmap(iat)
         if (hat > 0) then
            do ic = 1, 3
               hessian%hesslist(:, ic, hat) = hessian%hesslist(:, ic, hat) &
                  & + dcndiag(:, iat) * dcn(ic) + dqlocdiag(:, iat) * dqloc(ic)
            end do
         end if

         do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
            kkat = list%nlat(kat)
            if (.not. mark(kkat)) then
               mark(kkat) = .true.
               ntouch = ntouch + 1
               touch(ntouch) = kkat
            end if
            gcn(:, kkat) = gcn(:, kkat) + wpair(7, kat) * dcn

            hat = hmap(kkat)
            if (hat > 0) then
               do ic = 1, 3
                  hessian%hesslist(:, ic, hat) = hessian%hesslist(:, ic, hat) &
                     & + wpair(1:3, kat) * dcn(ic) + wpair(4:6, kat) * dqloc(ic)
               end do
            end if
         end do
      end do

      ! 2. Add mixed position-CN/qloc weights to gcn and gqloc for neighbors of jat
      gcn(:, jat) = gcn(:, jat) + dcndiag(:, jat)
      gqloc(:, jat) = dqlocdiag(:, jat) &
         & + d2qlocacc(jat) * cache%dqlocdrlist(:, cache%cnmap(cache%hinl(jat)))
      do kat = list%inl(jat) + 1, list%inl(jat + 1) - 1
         kkat = list%nlat(kat)
         tat = tpos(kat)
         gcn(:, kkat) = gcn(:, kkat) + wpair(1:3, tat)
         ! dqloc_k/dR_j in the row of j, or mirrored from the row of k
         if (kkat >= jat) then
            pat = kat - hoff
         else
            pat = tat - list%inl(kkat) + cache%hinl(kkat)
         end if
         gqloc(:, kkat) = wpair(4:6, tat) &
            & + d2qlocacc(kkat) * cache%dqlocdrlist(:, cache%cnmap(pat))
      end do

      ! 3. Contract D * G^T into hesslist and reset touched workspace entries
      do it = 1, ntouch
         kkat = touch(it)
         do cent = cache%cninl(kkat), cache%cninl(kkat + 1) - 1
            cat = cache%cnpos(cent)
            xat = list%nlat(cat)
            if (cent > cache%cninl(kkat) .and. xat < jat) exit
            hat = hmap(xat)
            if (hat == 0) cycle
            ! dCN_k/dR_x in the row of x, or mirrored from the row of k
            if (kkat >= xat) then
               pat = tpos(cat) - list%inl(xat) + cache%hinl(xat)
               dcn = cache%dcndrlist(:, cache%cnmap(pat))
            else
               pat = cat - list%inl(kkat) + cache%hinl(kkat)
               dcn = cn_mirror * cache%dcndrlist(:, cache%cnmap(pat))
            end if
            dqloc = cache%dqlocdrlist(:, cache%cnmap(pat))
            do ic = 1, 3
               hessian%hesslist(:, ic, hat) = hessian%hesslist(:, ic, hat) &
                  & + dcn * gcn(ic, kkat) + dqloc * gqloc(ic, kkat)
            end do
         end do
         gcn(:, kkat) = 0.0_wp
         gqloc(:, kkat) = 0.0_wp
         mark(kkat) = .false.
      end do

      do hat = list%inl(jat), nfin
         hmap(list%nlat(hat)) = 0
      end do
   end do
   !$omp end do
   deallocate(gcn, gqloc, mark, touch, hmap)
   !$omp end parallel

   ! Products of the CN and local charge strain derivatives with their weights
   hess9(:, :) = 0.0_wp
   call add_chain_products(cache%dcndL, mlcn, hess9)
   call add_chain_products(cache%dqlocdL, mlq, hess9)
   dsigmadL(:, :, :, :) = dsigmadL + reshape(hess9, [3, 3, 3, 3])

   deallocate(dcndiag, dqlocdiag, d2cndiag, d2qlocacc, wpair, tpos)

   call self%ncoord%add_coordination_number_hessian_list(mol, cache%trans, cnacc, &
      & hessian%list, hessian%list, hessian%hesslist, dsigmadL, error)
   if (allocated(error)) return

   call self%ncoord_en%add_coordination_number_hessian_list(mol, cache%trans, &
      & qlocacc, hessian%list, hessian%list, hessian%hesslist, dsigmadL, error)
   if (allocated(error)) return

   ! Virial of the pairs, the one of the CN is part of the CN Hessian
   call add_strain_virial(sigma, dsigmadL)

   deallocate(cnacc, qlocacc, v)

end subroutine add_explicit_hessian_list


end module multicharge_model_eeqbc
