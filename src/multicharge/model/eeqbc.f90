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
   use mctc_csrlist, only : csr_list, find_lower_start
   use mctc_env, only : error_type, fatal_error, wp, i8
   use mctc_io, only : structure_type
   use mctc_io_constants, only : pi
   use mctc_io_math, only : outerprod
   use mctc_ncoord, only : new_ncoord, cn_count
   use mctc_wignerseitz, only : wignerseitz_cell
   use multicharge_blas, only : gemm, gemv, symv
   use multicharge_hessian, only : mchrg_hessian
   use multicharge_lattice, only : get_cutoff_trans, get_pair_extent
   use multicharge_linal, only : add_chain_products, get_transposed_positions, &
      & add_strain_block, add_strain_virial
   use multicharge_model_cache, only : mchrg_cache, clear_cache_derivs
   use multicharge_model_type, only : mchrg_model_type, check_list, csr_matvec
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

      !> Calculate constraint matrix (molecular)
      procedure :: get_cmat_0d

      !> Calculate full constraint matrix (periodic)
      procedure :: get_cmat_3d

      !> Calculate constraint matrix derivatives (molecular)
      procedure :: get_dcmat_0d

      !> Calculate constraint matrix derivatives (periodic)
      procedure :: get_dcmat_3d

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

   !> Bond capacitance cutoff in units of kbc*(r - rvdw)/rvdw, 0.5*erfc(6) < 0.05*epsilon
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

   !> Lattice translations within the coordination number cutoff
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

   ! Keep the lattice points of the coordination number for the gradient
   cache%cntrans = trans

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

   if (any(mol%periodic)) then
      call get_capacitance_trans(self, mol, cache%dtrans, error)
      if (allocated(error)) return

      ! Get full cmat lattice sum (for get_xvec and xvec_derivs)
      call get_cmat_3d(self, mol, cache%dtrans, cache%cmat)
   else
      cache%dtrans = trans
      call get_cmat_0d(self, mol, cache%cmat)
   end if

   ! Capacitance matrix derivatives for the charge response
   if (deriv) call get_capacitance_derivs(self, mol, cache)

end subroutine update


!> Lattice translations covering the bond capacitances of all atom pairs
subroutine get_capacitance_trans(self, mol, dtrans, error)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations
   real(wp), allocatable, intent(out) :: dtrans(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp) :: rmax, rcut

   ! Bond capacitances decay as erfc beyond the largest vdW distance;
   ! translations cover every pair image within this cutoff
   call get_pair_extent(mol, rmax, error)
   if (allocated(error)) return

   rcut = maxval(self%rvdw) * (1.0_wp + cap_cutoff / self%kbc)
   call get_cutoff_trans(mol%periodic, mol%lattice, rcut + rmax, dtrans, error)

end subroutine get_capacitance_trans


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

   !> Lattice translations within the coordination number cutoff
   real(wp), intent(in) :: trans(:, :)

   !> Prepare the charge response with the derivatives on the neighbour list
   logical, intent(in) :: qcp

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   call check_list(self, mol, cache, list, error)
   if (allocated(error)) return

   if (qcp) then
      if (.not. allocated(cache%dcndL)) allocate(cache%dcndL(3, 3, mol%nat))
      if (.not. allocated(cache%dqlocdL)) allocate(cache%dqlocdL(3, 3, mol%nat))
   end if
   call update_ncoord_list(self%ncoord, self%ncoord_en, mol, cache, trans, qcp, list)

   ! The sparsity pattern can change between updates
   if (allocated(cache%clist)) deallocate(cache%clist)
   allocate(cache%clist(size(list%nlat)))

   if (any(mol%periodic)) then
      if (allocated(list%nltr)) then
         ! All images are stored in the list, no separate lattice sum is needed
         if (allocated(cache%dtrans)) deallocate(cache%dtrans)
         allocate(cache%dtrans(3, 0))
      else
         call get_capacitance_trans(self, mol, cache%dtrans, error)
         if (allocated(error)) return
      end if

      call get_cmat_3d_list(self, mol, list, cache%wsc, cache%dtrans, cache%clist)
   else
      call get_cmat_0d_list(self, mol, list, cache%clist)
   end if

   ! Capacitance matrix derivatives for the charge response
   if (qcp) call get_capacitance_derivs(self, mol, cache, list)

end subroutine update_list


!> Lattice translations of all images of a neighbour list entry
pure function get_list_trans(list, wsc, dtrans, iat, kat) result(trans)

   !> CSR neighbour list of a periodic system
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell, used if the list does not store the translations
   type(wignerseitz_cell), intent(in) :: wsc

   !> Lattice translations summed around the Wigner-Seitz image of the pair
   real(wp), intent(in) :: dtrans(:, :)

   !> Row of the neighbour list
   integer, intent(in) :: iat

   !> Position in the neighbour list
   integer(i8), intent(in) :: kat

   !> Translations of the neighbour
   real(wp), allocatable :: trans(:, :)

   integer :: itr
   real(wp) :: shift(3)

   if (allocated(list%nltr)) then
      trans = list%trans(:, list%nltr(list%inltr(kat):list%inltr(kat + 1) - 1))
      return
   end if

   ! The lattice sum is the same around each of the equally close Wigner-Seitz
   ! images, their average reduces to the sum around the first one. The images
   ! of the atom itself are summed around its own position.
   shift(:) = 0.0_wp
   if (list%nlat(kat) /= iat .and. wsc%itr_list(kat + 1) > wsc%itr_list(kat)) then
      shift(:) = wsc%trans(:, wsc%tridx_list(wsc%itr_list(kat)))
   end if
   allocate(trans(3, size(dtrans, 2)))
   do itr = 1, size(dtrans, 2)
      trans(:, itr) = dtrans(:, itr) + shift
   end do

end function get_list_trans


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

   integer :: iat, izp
   real(wp) :: ctmp, rvdw, capi
   real(wp), allocatable :: trans(:, :)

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
      call csr_matvec(mol%nat, cache%clist, list, cache%xtmp, xvec(:mol%nat))

      if (any(mol%periodic)) then
         ! Eliminate the self-interaction with the periodic images, each atom
         ! only updates its own element
         !$omp parallel do default(none) schedule(runtime) &
         !$omp shared(mol, self, cache, xvec, list) &
         !$omp private(iat, izp, capi, rvdw, ctmp, trans)
         do iat = 1, mol%nat
            izp = mol%id(iat)
            capi = self%cap(izp)
            rvdw = self%rvdw(izp, izp)
            trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, list%inl(iat))
            call get_cpair_dir(self%kbc, zero, trans, rvdw, capi, capi, ctmp)
            xvec(iat) = xvec(iat) - ctmp * cache%xtmp(iat)
         end do
         !$omp end parallel do
      end if
      return
   end if

   call gemv(cache%cmat, cache%xtmp, xvec(:mol%nat))

   if (any(mol%periodic)) then
      !$omp parallel do default(none) schedule(runtime) &
      !$omp& shared(mol, self, cache, xvec) &
      !$omp& private(iat, izp, capi, rvdw, ctmp)
      do iat = 1, mol%nat
         izp = mol%id(iat)
         capi = self%cap(izp)
         ! Eliminate self-interaction (quasi off-diagonal)
         rvdw = self%rvdw(izp, izp)
         call get_cpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, ctmp)
         xvec(iat) = xvec(iat) - ctmp * cache%xtmp(iat)
      end do
      !$omp end parallel do
   end if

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
      if (any(mol%periodic)) then
         call get_xvec_derivs_3d_list(self, mol, list, cache, beta)
      else
         call get_xvec_derivs_0d_list(self, mol, list, cache, beta)
      end if
   else
      if (any(mol%periodic)) then
         call get_xvec_derivs_3d(self, mol, cache, beta)
      else
         call get_xvec_derivs_0d(self, mol, cache, beta)
      end if
   end if

end subroutine get_xvec_derivs


!> Add beta * dX/dR for a non-periodic system
subroutine get_xvec_derivs_0d(self, mol, cache, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> dX/dR multiplier
   real(wp), intent(in) :: beta

   integer :: iat, izp, jat
   real(wp) :: vec(3)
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

   ! Each iteration only updates the derivatives of column iat (last index)
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(cache, mol, beta) private(iat, jat, vec)
   do iat = 1, mol%nat
      do jat = 1, mol%nat
         if (jat == iat) cycle
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         ! EN derivative: capacitance matrix derivative
         cache%dabdr(:, iat, iat) = +beta * cache%xtmp(jat) * cache%dcdr(:, iat, &
            & jat) + cache%dabdr(:, iat, iat)
         cache%dabdr(:, jat, iat) = +beta * (cache%xtmp(jat) - cache%xtmp(iat)) &
            & * cache%dcdr(:, jat, iat) + cache%dabdr(:, jat, iat)
         cache%dabdL(:, :, iat) = +beta * cache%xtmp(jat) &
            & * outerprod(-vec, cache%dcdr(:, iat, jat)) + cache%dabdL(:, :, iat)
      end do

      ! EN derivative: capacitance matrix derivative diagonal
      cache%dabdr(:, iat, iat) = +beta * cache%xtmp(iat) * cache%dcdr(:, iat, &
         & iat) + cache%dabdr(:, iat, iat)
      cache%dabdL(:, :, iat) = +beta * cache%xtmp(iat) * cache%dcdL(:, :, &
         & iat) + cache%dabdL(:, :, iat)
   end do
   !$omp end parallel do

end subroutine get_xvec_derivs_0d


!> Add beta * dX/dR for a periodic system
subroutine get_xvec_derivs_3d(self, mol, cache, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> dX/dR multiplier
   real(wp), intent(in) :: beta

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), rvdw, ctmp, capi, capj, dG(3), dS(3, 3)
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

   ! Each iteration only updates the derivatives of column iat (last index)
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(self, mol, cache, beta, dtmpdr, dtmpdL) &
   !$omp private(iat, izp, jat, jzp, vec, rvdw, ctmp, capi, capj, dG, dS)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, mol%nat
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)

         ! EN derivative: capacitance matrix derivative
         cache%dabdr(:, iat, iat) = cache%dabdr(:, iat, iat) &
            & + beta * cache%xtmp(jat) * cache%dcdr(:, iat, jat)
         cache%dabdr(:, jat, iat) = cache%dabdr(:, jat, iat) &
            & + beta * (cache%xtmp(jat) - cache%xtmp(iat)) * cache%dcdr(:, jat, iat)

         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_dcpair_dir(self%kbc, vec, cache%dtrans, rvdw, capi, capj, dG, dS)
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
            & - beta * dS * cache%xtmp(jat)
      end do

      ! EN derivative: capacitance matrix derivative diagonal
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
         & + beta * cache%xtmp(iat) * cache%dcdL(:, :, iat)

      ! EN derivative through the self-image capacitance, i = j and T != 0
      rvdw = self%rvdw(izp, izp)
      vec = zero
      call get_cpair_dir(self%kbc, vec, cache%dtrans, rvdw, capi, capi, ctmp)
      ctmp = beta * ctmp
      cache%dabdr(:, :, iat) = cache%dabdr(:, :, iat) - ctmp * dtmpdr(:, :, iat)
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) - ctmp * dtmpdL(:, :, iat)
   end do
   !$omp end parallel do

end subroutine get_xvec_derivs_3d


!> Add beta * dX/dR for a non-periodic system on a neighborlist
subroutine get_xvec_derivs_0d_list(self, mol, list, cache, beta)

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

   integer :: iat, izp, jat, jzp, xat, nrow, xent, kmax
   integer(i8) :: ist, kat, cat, cent, hat
   real(wp) :: vec(3), cij, dGc(3), dSc(3, 3), dcn(3)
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

   ! The pair arrays of the cache hold each pair at its upper entry in the rows
   ! cache%hinl of the list of the update, the half list or this list
   !$omp parallel default(none) &
   !$omp shared(cache, mol, list, self, beta, dtmpdL, kmax) &
   !$omp private(cent, hat, dcn) &
   !$omp private(iat, izp, jat, jzp, xat, nrow, xent, ist, kat, cat, vec) &
   !$omp private(cij, dGc, dSc, pos, drow)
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
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         ! Capacitance derivative, dC(i, j)/dR(i) = dGc = -dC(i, j)/dR(j)
         call get_dcpair(self%kbc, vec, self%rvdw(izp, jzp), self%cap(izp), &
            & self%cap(jzp), dGc, dSc)

         ! EN derivative: capacitance matrix derivative
         drow(:, 1) = drow(:, 1) + beta * cache%xtmp(jat) * dGc
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & - beta * (cache%xtmp(jat) - cache%xtmp(iat)) * dGc
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) - beta * cache%xtmp(jat) * dSc
      end do

      ! EN derivative: capacitance matrix derivative diagonal
      drow(:, 1) = drow(:, 1) + beta * cache%xtmp(iat) * cache%dcdrdiag(:, iat)
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
         & + beta * cache%xtmp(iat) * cache%dcdL(:, :, iat)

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

end subroutine get_xvec_derivs_0d_list


!> Add beta * dX/dR for a periodic system on a neighborlist
subroutine get_xvec_derivs_3d_list(self, mol, list, cache, beta)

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

   integer :: iat, izp, jat, jzp, xat, nrow, xent, kmax
   integer(i8) :: ist, kat, cat, cent
   real(wp) :: vec(3), rvdw, ctmp, cself, capi, capj, cij
   real(wp) :: dGc(3), dSc(3, 3)
   real(wp), allocatable :: dtmpdL(:, :, :), drow(:, :)
   real(wp), allocatable :: trans(:, :)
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

   !$omp parallel default(none) &
   !$omp shared(cache, mol, list, self, beta, dtmpdL, kmax) &
   !$omp private(cent) &
   !$omp private(iat, izp, jat, jzp, xat, nrow, xent, ist, kat, cat) &
   !$omp private(vec, rvdw, ctmp, cself, capi, capj, cij, dGc, dSc) &
   !$omp private(pos, drow, trans)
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

      ! EN derivative through the capacitance matrix
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         cij = cache%clist(min(kat, cache%tpos(kat)))
         do cent = cache%cninl(jat), cache%cninl(jat + 1) - 1
            cat = cache%cnpos(cent)
            xat = list%nlat(cat)
            xent = pos(xat)
            if (xent == 0) cycle
            drow(:, xent) = drow(:, xent) + beta * cij &
               & * (self%kcnchi(jzp) * cache%dcndrlist(:, cache%cnmap(cache%tpos(cat))) &
               & + self%kqchi(jzp) * cache%dqlocdrlist(:, cache%cnmap(cache%tpos(cat))))
         end do
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
            & + beta * cij * dtmpdL(:, :, jat)
         if (allocated(cache%efield)) then
            drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
               & + beta * cij * self%efield_scale * cache%efield
         end if
      end do

      capi = self%cap(izp)
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, kat)

         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         ! Capacitance derivative, dC(i, j)/dR(i) = dGc = -dC(i, j)/dR(j)
         call get_dcpair_dir(self%kbc, vec, trans, rvdw, capi, capj, dGc, dSc)

         ! EN derivative: capacitance matrix derivative
         drow(:, 1) = drow(:, 1) + beta * cache%xtmp(jat) * dGc
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & - beta * (cache%xtmp(jat) - cache%xtmp(iat)) * dGc
         cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
            & - beta * cache%xtmp(jat) * dSc
      end do

      ! Self-images, i = j and T != 0
      rvdw = self%rvdw(izp, izp)
      trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, ist)
      cself = 0.0_wp
      vec = zero

      ! Self-image capacitance in the EN
      call get_cpair_dir(self%kbc, vec, trans, rvdw, capi, capi, ctmp)
      cself = cself + ctmp

      ! EN derivative: self-image capacitance derivative
      call get_dcpair_dir(self%kbc, vec, trans, rvdw, capi, capi, dGc, dSc)
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
         & - beta * cache%xtmp(iat) * dSc

      ! EN derivative through the self-image capacitance
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) - beta * cself &
            & * (self%kcnchi(izp) * cache%dcndrlist(:, cache%cnmap(cache%tpos(kat))) &
            & + self%kqchi(izp) * cache%dqlocdrlist(:, cache%cnmap(cache%tpos(kat))))
      end do
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
         & - beta * cself * dtmpdL(:, :, iat)
      if (allocated(cache%efield)) then
         drow(:, 1) = drow(:, 1) - beta * cself * self%efield_scale * cache%efield
      end if

      ! EN derivative: capacitance matrix derivative diagonal
      drow(:, 1) = drow(:, 1) + beta * cache%xtmp(iat) * cache%dcdrdiag(:, iat)
      cache%dabdL(:, :, iat) = cache%dabdL(:, :, iat) &
         & + beta * cache%xtmp(iat) * cache%dcdL(:, :, iat)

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

end subroutine get_xvec_derivs_3d_list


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
      if (any(mol%periodic)) then
         call get_amat_3d_list(self, mol, list, cache%wsc, cache%dtrans, &
            & cache%cn, cache%qloc, cache%clist, cache%alist)
      else
         call get_amat_0d_list(self, mol, list, cache%cn, cache%qloc, cache%clist, &
            & cache%alist)
      end if
      return
   end if

   ! Bordered by the total charge constraint
   if (.not. allocated(cache%amat)) then
      allocate(cache%amat(mol%nat + 1, mol%nat + 1))
   end if

   if (any(mol%periodic)) then
      call get_amat_3d(self, mol, cache%dtrans, cache%cn, cache%qloc, &
         & cache%cmat, cache%amat)
   else
      call get_amat_0d(self, mol, cache%cn, cache%qloc, cache%cmat, cache%amat)
   end if

   ! Border the matrix with the total charge constraint
   cache%amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
   cache%amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
   cache%amat(mol%nat + 1, mol%nat + 1) = 0.0_wp

end subroutine get_coulomb_matrix


!> Coulomb matrix of Gaussian charges for a molecular structure
subroutine get_amat_0d(self, mol, cn, qloc, cmat, amat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam2, tmp, norm_cn, radi, radj

   !$omp parallel do default(none) schedule(guided) &
   !$omp& shared(amat, mol, self, cn, qloc, cmat) &
   !$omp& private(iat, izp, jat, jzp, gam2, vec, r2, tmp, norm_cn, radi, radj)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cn(iat) * norm_cn)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * norm_cn)
         ! Coulomb interaction of Gaussian charges
         gam2 = 1.0_wp / (radi**2 + radj**2)
         tmp = erf(sqrt(r2 * gam2)) / sqrt(r2) * cmat(jat, iat)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
      ! Effective hardness
      tmp = self%eta(izp) + self%kqeta_pre * tanh(self%kqeta(izp) * qloc(iat)) &
         & + sqrt2pi / radi
      amat(iat, iat) = tmp * cmat(iat, iat) + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_0d


!> Coulomb matrix of Gaussian charges for a periodic structure
subroutine get_amat_3d(self, mol, dtrans, cn, qloc, cmat, amat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), gam, dtmp, tmp, capi, capj, radi, radj, norm_cn
   real(wp) :: rvdw

   !$omp parallel do default(none) schedule(guided) &
   !$omp& shared(amat, cmat, mol, cn, qloc, self, dtrans) &
   !$omp& private(iat, izp, jat, jzp, gam, rij, dtmp, tmp, norm_cn) &
   !$omp& private(radi, radj, capi, capj, rvdw)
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
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * norm_cn)
         capj = self%cap(jzp)
         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_amat_dir_3d(rij, gam, dtrans, self%kbc, rvdw, capi, capj, tmp)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do

      ! Diagonal Coulomb interaction terms
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      call get_amat_dir_3d(zero, gam, dtrans, self%kbc, rvdw, capi, capi, tmp)

      ! Effective hardness
      dtmp = self%eta(izp) + self%kqeta_pre * tanh(self%kqeta(izp) * qloc(iat)) &
         & + sqrt2pi / radi
      amat(iat, iat) = tmp + cmat(iat, iat) * dtmp + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_3d


!> Coulomb matrix of a molecular system in the sparsity pattern of the CSR list
subroutine get_amat_0d_list(self, mol, list, cn, qloc, clist, alist)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(in) :: clist(:)

   !> Coulomb matrix in the CSR list layout
   real(wp), intent(out) :: alist(:)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat
   real(wp) :: vec(3), r2, gam2, tmp, norm_cn, radi, radj

   ! Every list entry belongs to exactly one row, no reduction is needed
   ! The lower triangle of a complete list is not used
   alist(:) = 0.0_wp
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(alist, mol, self, cn, qloc, clist, list) &
   !$omp private(iat, izp, jat, jzp, kat, gam2, vec, r2, tmp) &
   !$omp private(norm_cn, radi, radj)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cn(iat) * norm_cn)
      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cn(jat) * norm_cn)
         ! Coulomb interaction of Gaussian charges
         gam2 = 1.0_wp / (radi**2 + radj**2)
         alist(kat) = erf(sqrt(r2 * gam2)) / sqrt(r2) * clist(kat)
      end do
      ! Effective hardness
      tmp = self%eta(izp) + self%kqeta_pre * tanh(self%kqeta(izp) * qloc(iat)) &
         & + sqrt2pi / radi
      alist(list%inl(iat)) = tmp * clist(list%inl(iat)) + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_0d_list


!> Coulomb matrix of a periodic system in the sparsity pattern of the CSR list
subroutine get_amat_3d_list(self, mol, list, wsc, dtrans, cn, qloc, clist, alist)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell generated together with the neighbour list
   type(wignerseitz_cell), intent(in) :: wsc

   !> Lattice translations for a list without its own images
   real(wp), intent(in) :: dtrans(:, :)

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(in) :: clist(:)

   !> Coulomb matrix in the CSR list layout
   real(wp), intent(out) :: alist(:)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat, kself
   real(wp) :: rij(3), gam, dtmp, atmp, capi, capj, radi, radj, norm_cn, rvdw
   real(wp), allocatable :: trans(:, :)

   ! Every list entry belongs to exactly one row, no reduction is needed
   ! The lower triangle of a complete list is not used
   alist(:) = 0.0_wp
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(alist, clist, mol, cn, qloc, self, list, wsc, dtrans) &
   !$omp private(iat, izp, jat, jzp, kat, kself, gam, rij, dtmp, atmp) &
   !$omp private(norm_cn, radi, radj, capi, capj, rvdw, trans)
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
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cn(jat) * norm_cn)
         capj = self%cap(jzp)
         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         trans = get_list_trans(list, wsc, dtrans, iat, kat)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_amat_dir_3d(rij, gam, trans, self%kbc, rvdw, capi, capj, alist(kat))
      end do

      ! Diagonal Coulomb interaction terms
      kself = list%inl(iat)
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      trans = get_list_trans(list, wsc, dtrans, iat, kself)
      call get_amat_dir_3d(zero, gam, trans, self%kbc, rvdw, capi, capi, atmp)

      ! Effective hardness
      dtmp = self%eta(izp) + self%kqeta_pre * tanh(self%kqeta(izp) * qloc(iat)) &
         & + sqrt2pi / radi
      alist(kself) = atmp + clist(kself) * dtmp + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_3d_list


!> Lattice-summed Coulomb matrix element of a capacitance-weighted pair
subroutine get_amat_dir_3d(rij, gam, trans, kbc, rvdw, capi, capj, amat)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Coulomb matrix element
   real(wp), intent(out) :: amat

   integer :: itr
   real(wp) :: vec(3), r1, tmp, ctmp

   amat = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_cpair(kbc, ctmp, r1, rvdw, capi, capj)
      tmp = -ctmp * erf(gam * r1) / r1
      amat = amat + tmp
   end do

end subroutine get_amat_dir_3d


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
      if (any(mol%periodic)) then
         call get_damat_3d_list(self, mol, list, cache, alpha, p, dadrlist, dadL)
      else
         call get_damat_0d_list(self, mol, list, cache, alpha, p, dadrlist, dadL)
      end if
   else if (present(dadr)) then
      if (any(mol%periodic)) then
         call get_damat_3d(self, mol, cache, alpha, p, dadr, dadL)
      else
         call get_damat_0d(self, mol, cache, alpha, p, dadr, dadL)
      end if
   end if

end subroutine get_coulomb_derivs


!> Add alpha * dA/dR*p for a non-periodic system
subroutine get_damat_0d(self, mol, cache, alpha, p, dadr, dadL)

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

   integer :: iat, izp, jat, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, norm_cn, hardi, wtmp, wcni
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3)

   ! Each iteration only updates the derivatives of column iat (last index)
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(cache, mol, self, alpha, p, dadr, dadL) &
   !$omp private(iat, izp, jat, jzp, gam, vec, r2, dtmp, norm_cn, arg, hardi) &
   !$omp private(wtmp, wcni, radi, radj, dradi, dradj, dG, dS)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      dradi = -self%kcnrad(izp) * norm_cn * radi
      ! Effective hardness of i
      hardi = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi
      wcni = 0.0_wp
      do jat = 1, mol%nat
         if (jat == iat) cycle
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         arg = gam * gam * r2

         ! Explicit derivative
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         dG(:) = alpha * dtmp * vec * p(jat) * cache%cmat(jat, iat)
         dS(:, :) = outerprod(vec, dG)
         dadr(:, iat, iat) = dadr(:, iat, iat) - dG
         dadr(:, jat, iat) = dadr(:, jat, iat) + dG
         dadL(:, :, iat) = dadL(:, :, iat) + dS

         ! Effective charge width derivative, CN of i is collected in wcni
         wtmp = alpha * 2.0_wp * exp(-arg) / sqrtpi * p(jat) * cache%cmat(jat, iat)
         wcni = wcni - wtmp * radi * dradi * gam**3
         dtmp = -wtmp * radj * dradj * gam**3
         dadr(:, :, iat) = +dtmp * cache%dcndr(:, :, jat) + dadr(:, :, iat)
         dadL(:, :, iat) = +dtmp * cache%dcndL(:, :, jat) + dadL(:, :, iat)

         ! Capacitance derivative off-diagonal
         dtmp = alpha * erf(sqrt(r2) * gam) / (sqrt(r2)) * p(jat)
         dadr(:, iat, iat) = -dtmp * cache%dcdr(:, jat, iat) + dadr(:, iat, iat)
         dadr(:, jat, iat) = +dtmp * cache%dcdr(:, jat, iat) + dadr(:, jat, iat)
         dadL(:, :, iat) = -dtmp * outerprod(cache%dcdr(:, iat, jat), vec) &
            & + dadL(:, :, iat)

         ! Capacitance derivative diagonal
         dtmp = alpha * hardi * p(iat)
         dadr(:, jat, iat) = -dtmp * cache%dcdr(:, jat, iat) + dadr(:, jat, iat)
      end do

      ! Hardness derivative
      dtmp = alpha * self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * p(iat) * cache%cmat(iat, iat)
      dadr(:, :, iat) = +dtmp * cache%dqlocdr(:, :, iat) + dadr(:, :, iat)
      dadL(:, :, iat) = +dtmp * cache%dqlocdL(:, :, iat) + dadL(:, :, iat)

      ! Effective charge width derivative
      dtmp = -alpha * sqrt2pi * dradi / (radi**2) * p(iat) * cache%cmat(iat, iat)
      dadr(:, :, iat) = +(dtmp + wcni) * cache%dcndr(:, :, iat) + dadr(:, :, iat)
      dadL(:, :, iat) = +(dtmp + wcni) * cache%dcndL(:, :, iat) + dadL(:, :, iat)

      ! Capacitance derivative
      dtmp = alpha * hardi * p(iat)
      dadr(:, iat, iat) = +dtmp * cache%dcdr(:, iat, iat) + dadr(:, iat, iat)
      dadL(:, :, iat) = +dtmp * cache%dcdL(:, :, iat) + dadL(:, :, iat)
   end do
   !$omp end parallel do

end subroutine get_damat_0d


!> Add alpha * dA/dR*p for a periodic system
subroutine get_damat_3d(self, mol, cache, alpha, p, dadr, dadL)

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

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), gam, dtmp, norm_cn, rvdw, dgam, wgam, hardi, hardj
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), dgamdL(3, 3)
   real(wp) :: capi, capj
   real(wp), allocatable :: dgamdr(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dadr_local(:, :, :), dadL_local(:, :, :)

   !$omp parallel default(none) &
   !$omp shared(self, mol, cache, alpha, p, dadr, dadL) &
   !$omp private(iat, izp, jat, jzp, gam, vec, dtmp, norm_cn, rvdw) &
   !$omp private(radi, radj, dradi, dradj, capi, capj, dgam, wgam, dgamdr, dgamdL) &
   !$omp private(hardi, hardj, dG, dS) &
   !$omp private(dadr_local, dadL_local)
   allocate(dgamdr(3, mol%nat))
   allocate(dadr_local(3, mol%nat, size(dadr, 3)), source=0.0_wp)
   allocate(dadL_local(3, 3, size(dadL, 3)), source=0.0_wp)
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      dradi = -self%kcnrad(izp) * norm_cn * radi
      capi = self%cap(izp)
      ! Effective hardness of i
      hardi = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi

      ! Coulomb matrix derivatives for each unordered pair
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)

         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj
         ! Effective hardness of j
         hardj = self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dgamdr(:, :) = -(radi * dradi * cache%dcndr(:, :, iat) &
            & + radj * dradj * cache%dcndr(:, :, jat)) * gam**3
         dgamdL(:, :) = -(radi * dradi * cache%dcndL(:, :, iat) &
            & + radj * dradj * cache%dcndL(:, :, jat)) * gam**3

         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         call get_damat_dir(vec, cache%dtrans, capi, capj, rvdw, self%kbc, gam, &
            & dG, dS, dgam)
         dG = alpha * dG
         dS = alpha * dS
         wgam = alpha * dgam

         ! Explicit derivative
         dadr_local(:, iat, iat) = dadr_local(:, iat, iat) - dG * p(jat)
         dadr_local(:, jat, jat) = dadr_local(:, jat, jat) + dG * p(iat)
         dadr_local(:, iat, jat) = dadr_local(:, iat, jat) - dG * p(iat)
         dadr_local(:, jat, iat) = dadr_local(:, jat, iat) + dG * p(jat)
         dadL_local(:, :, jat) = dadL_local(:, :, jat) + dS * p(iat)
         dadL_local(:, :, iat) = dadL_local(:, :, iat) + dS * p(jat)

         call get_damat_dc_dir(vec, cache%dtrans, capi, capj, rvdw, self%kbc, gam, dG, dS)
         dG = alpha * dG
         dS = alpha * dS

         ! Capacitance derivative off-diagonal
         dadr_local(:, iat, iat) = dadr_local(:, iat, iat) + p(jat) * dG
         dadr_local(:, jat, jat) = dadr_local(:, jat, jat) - p(iat) * dG
         dadr_local(:, jat, iat) = dadr_local(:, jat, iat) - p(jat) * dG
         dadr_local(:, iat, jat) = dadr_local(:, iat, jat) + p(iat) * dG
         dadL_local(:, :, jat) = dadL_local(:, :, jat) - p(iat) * dS
         dadL_local(:, :, iat) = dadL_local(:, :, iat) - p(jat) * dS

         call get_dcpair_dir(self%kbc, vec, cache%dtrans, rvdw, capi, capj, dG, dS)
         dG = alpha * dG

         ! Capacitance derivative diagonal
         dadr_local(:, jat, iat) = dadr_local(:, jat, iat) + hardi * p(iat) * dG
         dadr_local(:, iat, jat) = dadr_local(:, iat, jat) - hardj * p(jat) * dG

         ! Effective charge width derivative
         dadr_local(:, :, iat) = dadr_local(:, :, iat) - wgam * p(jat) * dgamdr
         dadr_local(:, :, jat) = dadr_local(:, :, jat) - wgam * p(iat) * dgamdr
         dadL_local(:, :, iat) = dadL_local(:, :, iat) - wgam * p(jat) * dgamdL
         dadL_local(:, :, jat) = dadL_local(:, :, jat) - wgam * p(iat) * dgamdL
      end do

      ! Self-images, i = j and T != 0
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      dgamdr(:, :) = -2.0_wp * radi * dradi * cache%dcndr(:, :, iat) * gam**3
      dgamdL(:, :) = -2.0_wp * radi * dradi * cache%dcndL(:, :, iat) * gam**3
      rvdw = self%rvdw(izp, izp)
      vec = zero

      call get_damat_dir(vec, cache%dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS, dgam)
      dS = alpha * dS
      dgam = alpha * dgam

      ! Explicit derivative
      dadL_local(:, :, iat) = dadL_local(:, :, iat) + dS * p(iat)

      ! Effective charge width derivative
      dadr_local(:, :, iat) = dadr_local(:, :, iat) - p(iat) * dgam * dgamdr
      dadL_local(:, :, iat) = dadL_local(:, :, iat) - p(iat) * dgam * dgamdL

      ! Capacitance derivative
      call get_damat_dc_dir(vec, cache%dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS)
      dadL_local(:, :, iat) = dadL_local(:, :, iat) - alpha * p(iat) * dS

      ! Hardness derivative
      dtmp = alpha * self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * p(iat) * cache%cmat(iat, iat)
      dadr_local(:, :, iat) = dadr_local(:, :, iat) + dtmp * cache%dqlocdr(:, :, iat)
      dadL_local(:, :, iat) = dadL_local(:, :, iat) + dtmp * cache%dqlocdL(:, :, iat)

      ! Effective charge width derivative
      dtmp = -alpha * sqrt2pi * dradi / (radi**2) * p(iat) * cache%cmat(iat, iat)
      dadr_local(:, :, iat) = dadr_local(:, :, iat) + dtmp * cache%dcndr(:, :, iat)
      dadL_local(:, :, iat) = dadL_local(:, :, iat) + dtmp * cache%dcndL(:, :, iat)

      ! Capacitance derivative
      dtmp = alpha * hardi * p(iat)
      dadr_local(:, iat, iat) = dadr_local(:, iat, iat) + dtmp * cache%dcdr(:, iat, iat)
      dadL_local(:, :, iat) = dadL_local(:, :, iat) + dtmp * cache%dcdL(:, :, iat)
   end do
   !$omp end do
   !$omp critical (get_damat_3d_)
   dadr(:, :, :) = dadr + dadr_local
   dadL(:, :, :) = dadL + dadL_local
   !$omp end critical (get_damat_3d_)
   deallocate(dgamdr, dadr_local, dadL_local)
   !$omp end parallel

end subroutine get_damat_3d


!> Add alpha * dA/dR*p for a non-periodic system on a neighborlist
subroutine get_damat_0d_list(self, mol, list, cache, alpha, p, dlist, dadL)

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

   integer :: iat, izp, jat, jzp, xat, nrow, xent, kmax
   integer(i8) :: ist, kat, cat, cent, hat
   real(wp) :: vec(3), r1, r2, gam, arg, dtmp, norm_cn, hardi, wtmp, wcni, cij
   real(wp) :: dcn(3)
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), dGc(3), dSc(3, 3)
   real(wp), allocatable :: rad(:), drad(:), drow(:, :)
   integer, allocatable :: pos(:)

   allocate(rad(mol%nat), drad(mol%nat))
   kmax = int(maxval(list%inl(2:mol%nat + 1) - list%inl(:mol%nat)))

   ! The pair arrays of the cache hold each pair at its upper entry in the rows
   ! cache%hinl of the list of the update, the half list or this list
   !$omp parallel default(none) &
   !$omp shared(cache, mol, list, self, alpha, p, dlist, dadL, rad, drad, kmax) &
   !$omp private(cent, hat, dcn) &
   !$omp private(iat, izp, jat, jzp, xat, nrow, xent, ist, kat, cat, gam) &
   !$omp private(vec, r1, r2, dtmp, norm_cn, arg, hardi, wtmp, wcni, cij, radi) &
   !$omp private(radj, dradi, dradj, dG, dS, dGc, dSc, pos, drow)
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
      ! Effective hardness of i
      hardi = self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi
      wcni = 0.0_wp
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         r1 = sqrt(r2)
         if (jat >= iat) then
            hat = kat - ist + cache%hinl(iat)
         else
            hat = cache%tpos(kat) - list%inl(jat) + cache%hinl(jat)
         end if
         cij = cache%clist(hat)
         ! Effective charge width of j
         radj = rad(jat)
         dradj = drad(jat)

         ! Capacitance derivative, dC(i, j)/dR(i) = dGc = -dC(i, j)/dR(j)
         call get_dcpair(self%kbc, vec, self%rvdw(izp, jzp), self%cap(izp), &
            & self%cap(jzp), dGc, dSc)

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         arg = gam * gam * r2

         ! Explicit derivative
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) - erf(sqrt(arg)) / (r2 * r1)
         dG(:) = alpha * dtmp * vec * p(jat) * cij
         dS(:, :) = outerprod(vec, dG)
         drow(:, 1) = drow(:, 1) - dG
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) + dG
         dadL(:, :, iat) = dadL(:, :, iat) + dS

         ! Effective charge width derivative, CN of i is collected in wcni
         wtmp = alpha * 2.0_wp * exp(-arg) / sqrtpi * p(jat) * cij
         wcni = wcni - wtmp * radi * dradi * gam**3
         dtmp = -wtmp * radj * dradj * gam**3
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

         ! Capacitance derivative off-diagonal
         dtmp = alpha * erf(r1 * gam) / r1 * p(jat)
         drow(:, 1) = drow(:, 1) + dtmp * dGc
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) - dtmp * dGc
         dadL(:, :, iat) = dadL(:, :, iat) - dtmp * dSc

         ! Capacitance derivative diagonal
         dtmp = alpha * hardi * p(iat)
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) + dtmp * dGc
      end do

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

      ! Capacitance derivative
      dtmp = alpha * hardi * p(iat)
      drow(:, 1) = drow(:, 1) + dtmp * cache%dcdrdiag(:, iat)
      dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dcdL(:, :, iat)

      ! The derivatives w.r.t. each neighbor x are kept in the row of x
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         pos(list%nlat(kat)) = 0
         dlist(:, cache%tpos(kat)) = dlist(:, cache%tpos(kat)) + drow(:, kat - ist + 1)
      end do
   end do
   !$omp end do
   deallocate(pos, drow)
   !$omp end parallel

end subroutine get_damat_0d_list


!> Add alpha * dA/dR*p for a periodic system on a neighborlist
subroutine get_damat_3d_list(self, mol, list, cache, alpha, p, dlist, dadL)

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

   integer :: iat, izp, jat, jzp, xat, nrow, xent, kmax
   integer(i8) :: ist, kat, cat, cent
   real(wp) :: vec(3), gam, dtmp, norm_cn, rvdw, dgam, wgam, hardi, wcni
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), dGc(3), dSc(3, 3)
   real(wp) :: capi, capj
   real(wp), allocatable :: rad(:), drad(:), drow(:, :)
   real(wp), allocatable :: trans(:, :)
   integer, allocatable :: pos(:)

   allocate(rad(mol%nat), drad(mol%nat))
   kmax = int(maxval(list%inl(2:mol%nat + 1) - list%inl(:mol%nat)))

   !$omp parallel default(none) &
   !$omp shared(cache, mol, list, self, alpha, p, dlist, dadL, rad, drad, kmax) &
   !$omp private(cent) &
   !$omp private(iat, izp, jat, jzp, xat, nrow, xent, ist, kat, cat) &
   !$omp private(vec, gam, dtmp, norm_cn, rvdw, dgam, wgam, hardi, wcni) &
   !$omp private(radi, radj, dradi, dradj, dG, dS, dGc, dSc, capi, capj) &
   !$omp private(pos, drow, trans)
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
         trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, kat)
         ! Effective charge width of j
         radj = rad(jat)
         dradj = drad(jat)

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)

         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         ! Capacitance derivative, dC(i, j)/dR(i) = dGc = -dC(i, j)/dR(j)
         call get_dcpair_dir(self%kbc, vec, trans, rvdw, capi, capj, dGc, dSc)

         ! Explicit derivative
         call get_damat_dir(vec, trans, capi, capj, rvdw, self%kbc, gam, dG, dS, dgam)
         dG = alpha * dG
         dS = alpha * dS
         wgam = alpha * dgam
         drow(:, 1) = drow(:, 1) - dG * p(jat)
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) + dG * p(jat)
         dadL(:, :, iat) = dadL(:, :, iat) + dS * p(jat)

         ! Capacitance derivative off-diagonal
         call get_damat_dc_dir(vec, trans, capi, capj, rvdw, self%kbc, gam, dG, dS)
         dG = alpha * dG
         dS = alpha * dS
         drow(:, 1) = drow(:, 1) + dG * p(jat)
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) - dG * p(jat)
         dadL(:, :, iat) = dadL(:, :, iat) - dS * p(jat)

         ! Capacitance derivative diagonal
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & + alpha * hardi * p(iat) * dGc

         ! Effective charge width derivative, CN of i is collected in wcni
         wcni = wcni + wgam * p(jat) * radi * dradi * gam**3
         dtmp = wgam * p(jat) * radj * dradj * gam**3
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & + dtmp * cache%dcndrlist(:, cache%cnmap(list%inl(jat)))
         do cent = cache%cninl(jat) + 1, cache%cninl(jat + 1) - 1
            cat = cache%cnpos(cent)
            xat = list%nlat(cat)
            xent = pos(xat)
            if (xent == 0) cycle
            drow(:, xent) = drow(:, xent) &
               & + dtmp * cache%dcndrlist(:, cache%cnmap(cache%tpos(cat)))
         end do
         dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dcndL(:, :, jat)
      end do

      ! Self-images, i = j and T != 0
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, ist)
      vec = zero

      ! Explicit derivative
      call get_damat_dir(vec, trans, capi, capi, rvdw, self%kbc, gam, dG, dS, dgam)
      dadL(:, :, iat) = dadL(:, :, iat) + alpha * p(iat) * dS
      wgam = alpha * dgam

      ! Capacitance derivative
      call get_damat_dc_dir(vec, trans, capi, capi, rvdw, self%kbc, gam, dG, dS)
      dadL(:, :, iat) = dadL(:, :, iat) - alpha * p(iat) * dS

      ! Effective charge width derivative
      wcni = wcni + wgam * p(iat) * 2.0_wp * radi * dradi * gam**3

      ! Hardness derivative
      dtmp = alpha * self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * p(iat) &
         & * cache%clist(ist)
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & + dtmp * cache%dqlocdrlist(:, cache%cnmap(cache%tpos(kat)))
      end do
      dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dqlocdL(:, :, iat)

      ! Effective charge width derivative
      dtmp = -alpha * sqrt2pi * dradi / (radi**2) * p(iat) &
         & * cache%clist(ist) + wcni
      drow(:, 1) = drow(:, 1) + dtmp * cache%dcndrlist(:, cache%cnmap(ist))
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         drow(:, kat - ist + 1) = drow(:, kat - ist + 1) &
            & + dtmp * cache%dcndrlist(:, cache%cnmap(cache%tpos(kat)))
      end do
      dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dcndL(:, :, iat)

      ! Capacitance derivative
      dtmp = alpha * hardi * p(iat)
      drow(:, 1) = drow(:, 1) + dtmp * cache%dcdrdiag(:, iat)
      dadL(:, :, iat) = dadL(:, :, iat) + dtmp * cache%dcdL(:, :, iat)

      ! The derivatives w.r.t. each neighbor x are kept in the row of x
      do kat = list%inl(iat), list%inl(iat + 1) - 1
         pos(list%nlat(kat)) = 0
         dlist(:, cache%tpos(kat)) = dlist(:, cache%tpos(kat)) + drow(:, kat - ist + 1)
      end do
   end do
   !$omp end do
   deallocate(pos, drow)
   !$omp end parallel

end subroutine get_damat_3d_list


!> Lattice-summed explicit and width derivatives of a Coulomb matrix element
subroutine get_damat_dir(rij, trans, capi, capj, rvdw, kbc, gam, dG, dS, dgam)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Position derivative contribution
   real(wp), intent(out) :: dG(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: dS(3, 3)

   !> Derivative w.r.t. the Gaussian charge width parameter
   real(wp), intent(out) :: dgam

   integer :: itr
   real(wp) :: vec(3), r1, r2, gtmp, gam2, cmat

   dG(:) = 0.0_wp
   dS(:, :) = 0.0_wp
   dgam = 0.0_wp

   gam2 = gam * gam

   do itr = 1, size(trans, 2)
      vec(:) = rij(:) + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      r2 = r1 * r1
      call get_cpair(kbc, cmat, r1, rvdw, capi, capj)
      gtmp = 2.0_wp * gam * exp(-r2 * gam2) / (sqrtpi * r2) - erf(r1 * gam) / (r2 * r1)
      dG(:) = dG - cmat * gtmp * vec
      dS(:, :) = dS - cmat * gtmp * outerprod(vec, vec)
      dgam = dgam + cmat * 2.0_wp * exp(-gam2 * r2) / sqrtpi
   end do

end subroutine get_damat_dir


!> Lattice-summed capacitance derivatives of a Coulomb matrix element
subroutine get_damat_dc_dir(rij, trans, capi, capj, rvdw, kbc, gam, dG, dS)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Position derivative contribution
   real(wp), intent(out) :: dG(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: dS(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, gtmp(3), stmp(3, 3), tmp

   dG(:) = 0.0_wp
   dS(:, :) = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij(:) + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_dcpair(kbc, vec, rvdw, capi, capj, gtmp, stmp)
      tmp = erf(gam * r1) / r1
      dG(:) = dG(:) + tmp * gtmp
      dS(:, :) = dS(:, :) + tmp * stmp
   end do

end subroutine get_damat_dc_dir


!> Capacitance matrix for a molecular structure
subroutine get_cmat_0d(self, mol, cmat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Capacitance matrix
   real(wp), intent(out) :: cmat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), rvdw, tmp, capi, capj, r1

   !$omp parallel default(none) &
   !$omp& shared(cmat, mol, self) &
   !$omp& private(iat, izp, jat, jzp, vec, r1, rvdw, tmp, capi, capj)
   !$omp do schedule(guided)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r1 = norm2(vec)
         rvdw = self%rvdw(izp, jzp)
         capj = self%cap(jzp)

         call get_cpair(self%kbc, tmp, r1, rvdw, capi, capj)

         ! Off-diagonal elements
         cmat(jat, iat) = -tmp
         cmat(iat, jat) = -tmp
      end do
   end do
   !$omp end do
   ! Diagonal elements as negative sum over the contiguous off-diagonal column
   !$omp do schedule(static)
   do iat = 1, mol%nat
      cmat(iat, iat) = -sum(cmat(:iat - 1, iat)) - sum(cmat(iat + 1:, iat))
   end do
   !$omp end do
   !$omp end parallel

end subroutine get_cmat_0d


!> Capacitance matrix summed over all images for a periodic structure
subroutine get_cmat_3d(self, mol, dtrans, cmat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Capacitance matrix
   real(wp), intent(out) :: cmat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), rvdw, csum, capi, capj

   !$omp parallel default(none) &
   !$omp& shared(cmat, mol, self, dtrans) &
   !$omp& private(iat, izp, jat, jzp, rij, rvdw, csum, capi, capj)
   !$omp do schedule(guided)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         rvdw = self%rvdw(izp, jzp)
         capj = self%cap(jzp)
         rij = mol%xyz(:, iat) - mol%xyz(:, jat)
         call get_cpair_dir(self%kbc, rij, dtrans, rvdw, capi, capj, csum)

         ! Off-diagonal elements
         cmat(jat, iat) = -csum
         cmat(iat, jat) = -csum
      end do

      ! Diagonal capacitance (interaction with images)
      rvdw = self%rvdw(izp, izp)
      call get_cpair_dir(self%kbc, zero, dtrans, rvdw, capi, capi, csum)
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

end subroutine get_cmat_3d


!> Capacitance matrix of a molecular system in the sparsity pattern of the CSR list
subroutine get_cmat_0d_list(self, mol, list, clist)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(out) :: clist(:)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat
   real(wp) :: vec(3), rvdw, tmp, capi, capj, r1
   real(wp), allocatable :: diag(:)

   ! Thread-private array for reduction
   real(wp), allocatable :: diag_local(:)

   ! The lower triangle of a complete list is not used
   clist(:) = 0.0_wp
   allocate(diag(mol%nat), source=0.0_wp)

   !$omp parallel default(none) &
   !$omp shared(clist, mol, self, list) &
   !$omp private(iat, izp, jat, jzp, kat) &
   !$omp private(vec, r1, rvdw, tmp, capi, capj) &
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
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r1 = norm2(vec)
         rvdw = self%rvdw(izp, jzp)
         capj = self%cap(jzp)

         call get_cpair(self%kbc, tmp, r1, rvdw, capi, capj)

         ! Off-diagonal elements
         clist(kat) = -tmp
         ! Diagonal elements
         diag_local(iat) = diag_local(iat) + tmp
         diag_local(jat) = diag_local(jat) + tmp
      end do
   end do
   !$omp end do
   !$omp critical (get_cmat_0d_list_)
   diag(:) = diag(:) + diag_local(:)
   !$omp end critical (get_cmat_0d_list_)
   deallocate(diag_local)
   !$omp end parallel

   do iat = 1, mol%nat
      clist(list%inl(iat)) = diag(iat)
   end do

end subroutine get_cmat_0d_list


!> Capacitance matrix of a periodic system in the sparsity pattern of the CSR list
subroutine get_cmat_3d_list(self, mol, list, wsc, dtrans, clist)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell generated together with the neighbour list
   type(wignerseitz_cell), intent(in) :: wsc

   !> Lattice translations for a list without its own images
   real(wp), intent(in) :: dtrans(:, :)

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(out) :: clist(:)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat, kself
   real(wp) :: rij(3), rvdw, tmp, capi, capj
   real(wp), allocatable :: trans(:, :), diag(:)

   ! Thread-private array for reduction
   real(wp), allocatable :: diag_local(:)

   ! The lower triangle of a complete list is not used
   clist(:) = 0.0_wp
   allocate(diag(mol%nat), source=0.0_wp)

   !$omp parallel default(none) &
   !$omp shared(clist, mol, self, list, wsc, dtrans) &
   !$omp private(iat, izp, jat, jzp, kat, kself) &
   !$omp private(rij, rvdw, tmp, capi, capj, trans) &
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
         capj = self%cap(jzp)
         trans = get_list_trans(list, wsc, dtrans, iat, kat)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_cpair_dir(self%kbc, rij, trans, rvdw, capi, capj, tmp)

         ! Off-diagonal elements
         clist(kat) = -tmp
         ! Diagonal elements
         diag_local(iat) = diag_local(iat) + tmp
         diag_local(jat) = diag_local(jat) + tmp
      end do

      ! diagonal capacitance (interaction with images)
      kself = list%inl(iat)
      rvdw = self%rvdw(izp, izp)
      trans = get_list_trans(list, wsc, dtrans, iat, kself)
      call get_cpair_dir(self%kbc, zero, trans, rvdw, capi, capi, tmp)
      diag_local(iat) = diag_local(iat) + tmp
   end do
   !$omp end do
   !$omp critical (get_cmat_3d_list_)
   diag(:) = diag(:) + diag_local(:)
   !$omp end critical (get_cmat_3d_list_)
   deallocate(diag_local)
   !$omp end parallel

   do iat = 1, mol%nat
      clist(list%inl(iat)) = diag(iat)
   end do

end subroutine get_cmat_3d_list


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


!> Bond capacitance of an atom pair summed over lattice translations
subroutine get_cpair_dir(kbc, rij, trans, rvdw, capi, capj, cpair)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Lattice-summed bond capacitance of the pair
   real(wp), intent(out) :: cpair

   integer :: itr
   real(wp) :: vec(3), r1, tmp

   cpair = 0.0_wp
   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_cpair(kbc, tmp, r1, rvdw, capi, capj)
      cpair = cpair + tmp
   end do

end subroutine get_cpair_dir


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


!> Derivatives of the capacitance matrix w.r.t. positions and lattice vectors, only
!> their diagonal is kept with a neighbour list
subroutine get_capacitance_derivs(self, mol, cache, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Optional CSR neighbour list, selects the sparse matrix representation
   type(csr_list), intent(in), optional :: list

   real(wp), allocatable :: dcdiag(:, :)

   if (.not. allocated(cache%dcdL)) allocate(cache%dcdL(3, 3, mol%nat))

   if (present(list)) then
      if (.not. allocated(cache%dcdrdiag)) allocate(cache%dcdrdiag(3, mol%nat))
      if (any(mol%periodic)) then
         call get_dcmat_3d_list(self, mol, list, cache%wsc, cache%dtrans, &
            & cache%dcdrdiag, cache%dcdL)
      else
         call get_dcmat_0d_list(self, mol, list, cache%dcdrdiag, cache%dcdL)
      end if
      return
   end if

   ! Leave dcdr uninitialized for first-touch locality
   if (.not. allocated(cache%dcdr)) allocate(cache%dcdr(3, mol%nat, mol%nat))
   allocate(dcdiag(3, mol%nat))
   if (any(mol%periodic)) then
      call get_dcmat_3d(self, mol, cache%dtrans, dcdiag, cache%dcdL, &
         & cache%dcdr)
   else
      call get_dcmat_0d(self, mol, dcdiag, cache%dcdL, cache%dcdr)
   end if

end subroutine get_capacitance_derivs


!> Capacitance matrix derivatives for a molecular structure
subroutine get_dcmat_0d(self, mol, dcdiag, dcdL, dcdr)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Diagonal of the capacitance matrix derivative w.r.t. positions
   real(wp), intent(out) :: dcdiag(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(out) :: dcdL(:, :, :)

   !> Optional full derivative of the capacitance matrix w.r.t. positions
   real(wp), intent(out), optional :: dcdr(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), rvdw, dG(3), dS(3, 3), capi, capj

   dcdiag(:, :) = 0.0_wp
   dcdL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(dcdr, dcdiag, dcdL, mol, self) &
   !$omp& private(iat, izp, jat, jzp, vec, rvdw, dG, dS, capi, capj)
   !$omp do schedule(guided) reduction(+:dcdiag, dcdL)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         call get_dcpair(self%kbc, vec, rvdw, capi, capj, dG, dS)

         ! Diagonal elements as sum over the antisymmetric columns
         dcdiag(:, iat) = dcdiag(:, iat) - dG
         dcdiag(:, jat) = dcdiag(:, jat) + dG

         ! Off-diagonal elements
         if (present(dcdr)) then
            dcdr(:, iat, jat) = +dG
            dcdr(:, jat, iat) = -dG
         end if
         dcdL(:, :, iat) = dcdL(:, :, iat) + dS
         dcdL(:, :, jat) = dcdL(:, :, jat) + dS
      end do
   end do
   !$omp end do

   ! Reduced diagonal is complete after the barrier of the loop above
   if (present(dcdr)) then
      !$omp do schedule(static)
      do iat = 1, mol%nat
         dcdr(:, iat, iat) = dcdiag(:, iat)
      end do
      !$omp end do
   end if
   !$omp end parallel

end subroutine get_dcmat_0d


!> Capacitance matrix derivatives for a periodic structure
subroutine get_dcmat_3d(self, mol, dtrans, dcdiag, dcdL, dcdr)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Diagonal of the capacitance matrix derivative w.r.t. positions
   real(wp), intent(out) :: dcdiag(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(out) :: dcdL(:, :, :)

   !> Optional full derivative of the capacitance matrix w.r.t. positions
   real(wp), intent(out), optional :: dcdr(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), rvdw, dG(3), dS(3, 3)
   real(wp) :: capi, capj

   dcdiag(:, :) = 0.0_wp
   dcdL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(dcdr, dcdiag, dcdL, mol, self, dtrans) &
   !$omp& private(iat, izp, jat, jzp, rij, rvdw, dG, dS, capi, capj)
   !$omp do schedule(guided) reduction(+:dcdiag, dcdL)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_dcpair_dir(self%kbc, rij, dtrans, rvdw, capi, capj, dG, dS)

         ! Diagonal elements as sum over the antisymmetric columns
         dcdiag(:, iat) = dcdiag(:, iat) - dG
         dcdiag(:, jat) = dcdiag(:, jat) + dG

         ! Off-diagonal elements
         if (present(dcdr)) then
            dcdr(:, iat, jat) = +dG
            dcdr(:, jat, iat) = -dG
         end if
         dcdL(:, :, jat) = dcdL(:, :, jat) + dS
         dcdL(:, :, iat) = dcdL(:, :, iat) + dS
      end do

      ! Positive diagonal elements from the self images
      rvdw = self%rvdw(izp, izp)
      call get_dcpair_dir(self%kbc, zero, dtrans, rvdw, capi, capi, dG, dS)
      dcdL(:, :, iat) = dcdL(:, :, iat) + dS
   end do
   !$omp end do

   ! Reduced diagonal is complete after the barrier of the loop above
   if (present(dcdr)) then
      !$omp do schedule(static)
      do iat = 1, mol%nat
         dcdr(:, iat, iat) = dcdiag(:, iat)
      end do
      !$omp end do
   end if
   !$omp end parallel

end subroutine get_dcmat_3d


!> Capacitance matrix derivatives of a molecular system using the CSR list.
!> Only the diagonal d(C_ii)/d(r_i) and the strain derivatives are stored, the
!> off-diagonal elements are recomputed pairwise in the gradient contraction.
subroutine get_dcmat_0d_list(self, mol, list, dcdiag, dcdL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Diagonal of the capacitance derivative w.r.t. positions
   real(wp), intent(out) :: dcdiag(:, :)

   !> Capacitance derivative w.r.t. strain deformations
   real(wp), intent(out) :: dcdL(:, :, :)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat
   real(wp) :: vec(3), rvdw, dG(3), dS(3, 3), capi, capj

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dcdiag_local(:, :), dcdL_local(:, :, :)

   dcdiag(:, :) = 0.0_wp
   dcdL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp shared(mol, self, list) &
   !$omp private(iat, izp, jat, jzp, kat, vec, rvdw) &
   !$omp private(dG, dS, capi, capj) &
   !$omp shared(dcdiag, dcdL) &
   !$omp private(dcdiag_local, dcdL_local)
   allocate(dcdiag_local, mold=dcdiag)
   allocate(dcdL_local, mold=dcdL)
   dcdiag_local(:, :) = 0.0_wp
   dcdL_local(:, :, :) = 0.0_wp
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         call get_dcpair(self%kbc, vec, rvdw, capi, capj, dG, dS)

         ! Diagonal elements
         dcdiag_local(:, iat) = -dG + dcdiag_local(:, iat)
         dcdiag_local(:, jat) = +dG + dcdiag_local(:, jat)
         dcdL_local(:, :, iat) = +dS + dcdL_local(:, :, iat)
         dcdL_local(:, :, jat) = +dS + dcdL_local(:, :, jat)
      end do
   end do
   !$omp end do
   !$omp critical (get_dcmat_0d_list_)
   dcdiag(:, :) = dcdiag(:, :) + dcdiag_local(:, :)
   dcdL(:, :, :) = dcdL(:, :, :) + dcdL_local(:, :, :)
   !$omp end critical (get_dcmat_0d_list_)
   deallocate(dcdiag_local, dcdL_local)
   !$omp end parallel

end subroutine get_dcmat_0d_list


!> Capacitance matrix derivatives of a periodic system using the CSR list.
!> Only the diagonal d(C_ii)/d(r_i) and the strain derivatives are stored.
subroutine get_dcmat_3d_list(self, mol, list, wsc, dtrans, dcdiag, dcdL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell generated together with the neighbour list
   type(wignerseitz_cell), intent(in) :: wsc

   !> Lattice translations for a list without its own images
   real(wp), intent(in) :: dtrans(:, :)

   !> Diagonal of the capacitance derivative w.r.t. positions
   real(wp), intent(out) :: dcdiag(:, :)

   !> Capacitance derivative w.r.t. strain deformations
   real(wp), intent(out) :: dcdL(:, :, :)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat, kself
   real(wp) :: rij(3), rvdw, dG(3), dS(3, 3), capi, capj
   real(wp), allocatable :: trans(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dcdiag_local(:, :), dcdL_local(:, :, :)

   dcdiag(:, :) = 0.0_wp
   dcdL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp shared(mol, self, list, wsc, dtrans) &
   !$omp private(iat, izp, jat, jzp, kat, kself, rij, rvdw) &
   !$omp private(dG, dS, capi, capj, trans) &
   !$omp shared(dcdiag, dcdL) &
   !$omp private(dcdiag_local, dcdL_local)
   allocate(dcdiag_local, mold=dcdiag)
   allocate(dcdL_local, mold=dcdL)
   dcdiag_local(:, :) = 0.0_wp
   dcdL_local(:, :, :) = 0.0_wp
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         trans = get_list_trans(list, wsc, dtrans, iat, kat)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_dcpair_dir(self%kbc, rij, trans, rvdw, capi, capj, dG, dS)

         ! Diagonal elements
         dcdiag_local(:, iat) = -dG + dcdiag_local(:, iat)
         dcdiag_local(:, jat) = +dG + dcdiag_local(:, jat)
         dcdL_local(:, :, jat) = +dS + dcdL_local(:, :, jat)
         dcdL_local(:, :, iat) = +dS + dcdL_local(:, :, iat)
      end do

      kself = list%inl(iat)
      rvdw = self%rvdw(izp, izp)
      trans = get_list_trans(list, wsc, dtrans, iat, kself)
      call get_dcpair_dir(self%kbc, zero, trans, rvdw, capi, capi, dG, dS)

      ! Positive diagonal elements
      dcdL_local(:, :, iat) = +dS + dcdL_local(:, :, iat)
   end do
   !$omp end do
   !$omp critical (get_dcmat_3d_list_)
   dcdiag(:, :) = dcdiag(:, :) + dcdiag_local(:, :)
   dcdL(:, :, :) = dcdL(:, :, :) + dcdL_local(:, :, :)
   !$omp end critical (get_dcmat_3d_list_)
   deallocate(dcdiag_local, dcdL_local)
   !$omp end parallel

end subroutine get_dcmat_3d_list


!> Bond capacitance derivatives of an atom pair summed over lattice translations
subroutine get_dcpair_dir(kbc, rij, trans, rvdw, capi, capj, dgpair, dspair)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Lattice-summed position derivative of the bond capacitance
   real(wp), intent(out) :: dgpair(3)

   !> Lattice-summed strain derivative of the bond capacitance
   real(wp), intent(out) :: dspair(3, 3)

   integer :: itr
   real(wp) :: r1, dgtmp(3), dstmp(3, 3), vec(3)

   dgpair(:) = 0.0_wp
   dspair(:, :) = 0.0_wp
   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_dcpair(kbc, vec, rvdw, capi, capj, dgtmp, dstmp)
      dgpair(:) = dgpair + dgtmp
      dspair(:, :) = dspair + dstmp
   end do

end subroutine get_dcpair_dir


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

   real(wp), allocatable :: dcdiag(:, :), dcdL(:, :, :)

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

   ! Diagonal and strain derivatives of the capacitance matrix, the off-diagonal
   ! derivatives are formed in the pair loops of the contraction
   allocate(dcdiag(3, mol%nat), dcdL(3, 3, mol%nat))
   if (present(list)) then
      if (any(mol%periodic)) then
         call get_dcmat_3d_list(self, mol, list, cache%wsc, cache%dtrans, dcdiag, dcdL)
         call get_grad_3d_list(self, mol, list, cache, dcdiag, dcdL, pvec, gradient, &
            & sigma, alpha, beta)
      else
         call get_dcmat_0d_list(self, mol, list, dcdiag, dcdL)
         call get_grad_0d_list(self, mol, list, cache, dcdiag, dcdL, pvec, gradient, &
            & sigma, alpha, beta)
      end if
   else if (any(mol%periodic)) then
      call get_dcmat_3d(self, mol, cache%dtrans, dcdiag, dcdL)
      call get_grad_3d(self, mol, cache, dcdiag, dcdL, pvec, gradient, sigma, &
         & alpha, beta)
   else
      call get_dcmat_0d(self, mol, dcdiag, dcdL)
      call get_grad_0d(self, mol, cache, dcdiag, dcdL, pvec, gradient, sigma, &
         & alpha, beta)
   end if

end subroutine get_grad


!> Add the contraction for a molecular structure
subroutine get_grad_0d(self, mol, cache, dcdiag, dcdL, p, gradient, sigma, &
   & alpha, beta)

   !> EEQBC model type
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Diagonal of the capacitance matrix derivative w.r.t. positions
   real(wp), intent(in) :: dcdiag(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice vectors
   real(wp), intent(in) :: dcdL(:, :, :)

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

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, norm_cn
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3)
   real(wp) :: W_ii, W_jj, W_ij
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: v(:), qlocacc(:), cnacc(:)

   allocate(qlocacc(mol%nat), cnacc(mol%nat))
   qlocacc = 0.0_wp
   cnacc = 0.0_wp

   allocate(v(mol%nat))
   call symv(cache%cmat, p, v, alpha=1.0_wp, beta=0.0_wp, &
      & uplo="l")

   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(cache, dcdiag, dcdL, mol, self, p, v, alpha, beta) &
   !$omp private(iat, jat, izp, jzp, gam, vec, r2, dtmp, norm_cn, arg) &
   !$omp private(radi, radj, dradi, dradj, dG, dS, W_ii, W_jj, W_ij) &
   !$omp reduction(+:cnacc, qlocacc, gradient_local, sigma_local)

   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      dradi = -self%kcnrad(izp) * norm_cn * radi

      W_ii = p(iat) * cache%vrhs(iat)

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = dot_product(vec, vec)

         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj

         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * exp(-arg) / (sqrtpi)

         ! Accumulate scalar weights for CN derivatives
         cnacc(iat) = cnacc(iat) - (dtmp * radi * dradi * gam**3.0_wp) &
            & * cache%cmat(iat, jat) * W_ij * alpha
         cnacc(jat) = cnacc(jat) - (dtmp * radj * dradj * gam**3.0_wp) &
            & * cache%cmat(iat, jat) * W_ij * alpha

         ! 1. Explicit geometry derivative
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) - erf(sqrt(arg)) &
            & / (r2 * sqrt(r2))
         dG = dtmp * vec
         dS = outerprod(vec, dG)

         gradient_local(:, iat) = gradient_local(:, iat) - dG &
            & * cache%cmat(iat, jat) * W_ij * alpha
         gradient_local(:, jat) = gradient_local(:, jat) + dG &
            & * cache%cmat(iat, jat) * W_ij * alpha
         sigma_local(:, :)   = sigma_local(:, :)   + dS * cache%cmat(iat, jat) &
            & * W_ij * alpha

         ! 2. Capacitance derivatives
         call get_dcpair(self%kbc, vec, self%rvdw(izp, jzp), self%cap(izp), &
            & self%cap(jzp), dG, dS)
         dtmp = erf(sqrt(r2) * gam) / sqrt(r2)
         gradient_local(:, iat) = gradient_local(:, iat) + dtmp * dG * W_ij &
            & * alpha &
            & + p(iat) * cache%xtmp(jat) * dG * beta &
            & - p(jat) * (cache%xtmp(jat) - cache%xtmp(iat)) * dG * beta

         gradient_local(:, jat) = gradient_local(:, jat) - dtmp * dG * W_ij &
            & * alpha &
            & - p(jat) * cache%xtmp(iat) * dG * beta &
            & + p(iat) * (cache%xtmp(iat) - cache%xtmp(jat)) * dG * beta

         sigma_local(:, :)   = sigma_local(:, :)   - dtmp * W_ij * dS * alpha &
            & - p(iat) * cache%xtmp(jat) * dS * beta &
            & - p(jat) * cache%xtmp(iat) * dS * beta

         dtmp = (self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG * W_jj * alpha
         dtmp = (self%eta(izp) + self%kqeta_pre &
            & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi)
         gradient_local(:, jat) = gradient_local(:, jat) + dtmp * dG * W_ii * alpha
      end do

      ! 3. Diagonal weight accumulation
      qlocacc(iat) = qlocacc(iat) + self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 &
         & * W_ii * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kqchi(mol%id(iat)) * beta
      cnacc(iat) = cnacc(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kcnchi(mol%id(iat)) * beta

      ! 4. Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :)   = sigma_local(:, :)   + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         dG = v(iat) * beta * self%efield_scale * cache%efield
         gradient_local(:, iat) = gradient_local(:, iat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, mol%xyz(:, iat))
      end if
   end do
   !$omp end parallel do

   gradient = gradient + gradient_local
   sigma = sigma + sigma_local

   gradient_local = 0.0_wp
   sigma_local = 0.0_wp

   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, cnacc, &
      & gradient_local, sigma_local)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs(mol, cache%cntrans, &
         & qlocacc, gradient_local, sigma_local)
   end if

   gradient = gradient + gradient_local
   sigma = sigma + sigma_local

   deallocate(gradient_local, sigma_local, qlocacc, cnacc, v)
end subroutine get_grad_0d


!> Add the contraction for a periodic structure
subroutine get_grad_3d(self, mol, cache, dcdiag, dcdL, p, gradient, sigma, &
   & alpha, beta)

   !> EEQBC model type
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Diagonal of the capacitance matrix derivative w.r.t. positions
   real(wp), intent(in) :: dcdiag(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice vectors
   real(wp), intent(in) :: dcdL(:, :, :)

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

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), gam, dtmp, capi, capj, dgam, rvdw, ctmp
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), norm_cn
   real(wp) :: W_ii, W_jj, W_ij
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: qlocacc(:), cnacc(:), dtrans(:, :), v(:)


   allocate(dtrans, source=cache%dtrans)

   allocate(qlocacc(mol%nat), cnacc(mol%nat))
   qlocacc = 0.0_wp
   cnacc = 0.0_wp

   allocate(v(mol%nat))
   call symv(cache%cmat, p, v, alpha=1.0_wp, beta=0.0_wp, &
      & uplo="l")

   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(cache, dcdiag, dcdL, mol, self, p, dtrans, v, alpha, beta) &
   !$omp private(iat, izp, jat, jzp, gam, vec, dtmp, radi, radj, dradi, dradj, dG) &
   !$omp private(dS, norm_cn) &
   !$omp private(W_ii, W_jj, W_ij, capi, capj, rvdw, dgam, ctmp) &
   !$omp reduction(+:cnacc, qlocacc, gradient_local, sigma_local)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)
      radi = self%rad(izp) * exp(-self%kcnrad(izp) * cache%cn(iat) * norm_cn)
      dradi = -self%kcnrad(izp) * norm_cn * radi
      capi = self%cap(izp)
      W_ii = p(iat) * cache%vrhs(iat)

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj
         gam = 1.0_wp / sqrt(radi**2 + radj**2)

         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         ! 1. A-matrix explicit kernel derivative
         call get_damat_dir(vec, dtrans, capi, capj, rvdw, self%kbc, gam, &
            & dG, dS, dgam)

         cnacc(iat) = cnacc(iat) + (dgam * radi * dradi * gam**3.0_wp) &
            & * W_ij * alpha
         cnacc(jat) = cnacc(jat) + (dgam * radj * dradj * gam**3.0_wp) &
            & * W_ij * alpha

         gradient_local(:, iat) = gradient_local(:, iat) - dG * W_ij * alpha
         gradient_local(:, jat) = gradient_local(:, jat) + dG * W_ij * alpha
         sigma_local(:, :)   = sigma_local(:, :)   + dS * W_ij * alpha

         ! 2. A-matrix capacitance terms
         call get_damat_dc_dir(vec, dtrans, capi, capj, rvdw, self%kbc, &
            & gam, dG, dS)
         gradient_local(:, iat) = gradient_local(:, iat) + dG * W_ij * alpha
         gradient_local(:, jat) = gradient_local(:, jat) - dG * W_ij * alpha
         sigma_local(:, :)   = sigma_local(:, :)   - W_ij * dS * alpha

         ! 3. Pair capacitance (b-vector) and hardness terms
         call get_dcpair_dir(self%kbc, vec, dtrans, rvdw, capi, capj, dG, dS)

         dtmp = (self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG &
            & * W_jj * alpha &
            & + p(iat) * cache%xtmp(jat) * dG * beta &
            & - p(jat) * (cache%xtmp(jat) - cache%xtmp(iat)) * dG * beta

         dtmp = (self%eta(izp) + self%kqeta_pre &
            & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi)
         gradient_local(:, jat) = gradient_local(:, jat) + dtmp * dG &
            & * W_ii * alpha &
            & - p(jat) * cache%xtmp(iat) * dG * beta &
            & + p(iat) * (cache%xtmp(iat) - cache%xtmp(jat)) * dG * beta

         sigma_local(:, :)   = sigma_local(:, :)   - p(iat) * cache%xtmp(jat) &
            & * dS * beta &
            & - p(jat) * cache%xtmp(iat) * dS * beta
      end do

      ! Diagonal corrections & Self-images
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)

      call get_damat_dir(zero, dtrans, capi, capi, rvdw, self%kbc, gam, dG, &
         & dS, dgam)
      sigma_local(:, :) = sigma_local(:, :) + dS * W_ii * alpha
      cnacc(iat) = cnacc(iat) + (dgam * 2.0_wp * radi * dradi * gam**3.0_wp) &
         & * W_ii * alpha

      call get_damat_dc_dir(zero, dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS)
      sigma_local(:, :) = sigma_local(:, :) - W_ii * dS * alpha

      call get_dcpair_dir(self%kbc, zero, dtrans, rvdw, capi, capi, dG, dS)
      sigma_local(:, :) = sigma_local(:, :) - p(iat) * cache%xtmp(iat) * dS &
         & * beta

      ! Apply self-image correction to potential v(iat) before weight calculation
      call get_cpair_dir(self%kbc, zero, dtrans, rvdw, capi, capi, ctmp)
      v(iat) = v(iat) - ctmp * p(iat)

      ! Diagonal contributions to weights
      qlocacc(iat) = qlocacc(iat) + self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc(iat) = cnacc(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :)   = sigma_local(:, :)   + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         dG = v(iat) * beta * self%efield_scale * cache%efield
         gradient_local(:, iat) = gradient_local(:, iat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, mol%xyz(:, iat))
      end if
   end do
   !$omp end parallel do

   gradient = gradient + gradient_local
   sigma = sigma + sigma_local

   gradient_local = 0.0_wp
   sigma_local = 0.0_wp

   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, cnacc, &
      & gradient_local, sigma_local)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs(mol, cache%cntrans, &
         & qlocacc, gradient_local, sigma_local)
   end if

   gradient = gradient + gradient_local
   sigma = sigma + sigma_local

   deallocate(gradient_local, sigma_local, qlocacc, cnacc, dtrans, v)
end subroutine get_grad_3d


!> Accumulate gradient and stress contributions for a non-periodic system
!> using the CSR neighbour list
subroutine get_grad_0d_list(self, mol, list, cache, dcdiag, dcdL, p, gradient, &
   & sigma, alpha, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Diagonal of the capacitance matrix derivative w.r.t. positions
   real(wp), intent(in) :: dcdiag(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice vectors
   real(wp), intent(in) :: dcdL(:, :, :)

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

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat, kself
   real(wp) :: vec(3), r2, gam, arg, dtmp, norm_cn
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3)
   real(wp) :: W_ii, W_jj, W_ij
   real(wp), allocatable :: v(:), qlocacc(:), cnacc(:)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: cnacc_local(:), qlocacc_local(:)

   allocate(qlocacc(mol%nat), cnacc(mol%nat))
   qlocacc = 0.0_wp
   cnacc = 0.0_wp

   allocate(v(mol%nat))
   call csr_matvec(mol%nat, cache%clist, list, p, v)

   !$omp parallel default(none) &
   !$omp shared(cache, dcdiag, dcdL, mol, self, list, p, v, alpha, beta) &
   !$omp private(iat, jat, izp, jzp, kat, kself, gam, vec, r2, dtmp, norm_cn, arg) &
   !$omp private(radi, radj, dradi, dradj, dG, dS, W_ii, W_jj, W_ij) &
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

      W_ii = p(iat) * cache%vrhs(iat)

      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = dot_product(vec, vec)

         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj

         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * exp(-arg) / (sqrtpi)

         ! Accumulate scalar weights for CN derivatives
         cnacc_local(iat) = cnacc_local(iat) - (dtmp * radi * dradi * gam**3.0_wp) &
            & * cache%clist(kat) * W_ij * alpha
         cnacc_local(jat) = cnacc_local(jat) - (dtmp * radj * dradj * gam**3.0_wp) &
            & * cache%clist(kat) * W_ij * alpha

         ! 1. Explicit geometry derivative
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) - erf(sqrt(arg)) &
            & / (r2 * sqrt(r2))
         dG = dtmp * vec
         dS = outerprod(vec, dG)

         gradient_local(:, iat) = gradient_local(:, iat) - dG &
            & * cache%clist(kat) * W_ij * alpha
         gradient_local(:, jat) = gradient_local(:, jat) + dG &
            & * cache%clist(kat) * W_ij * alpha
         sigma_local(:, :) = sigma_local(:, :) + dS * cache%clist(kat) &
            & * W_ij * alpha

         ! 2. Capacitance derivatives
         call get_dcpair(self%kbc, vec, self%rvdw(izp, jzp), self%cap(izp), &
            & self%cap(jzp), dG, dS)
         dtmp = erf(sqrt(r2) * gam) / sqrt(r2)
         gradient_local(:, iat) = gradient_local(:, iat) + dtmp * dG * W_ij &
            & * alpha &
            & + p(iat) * cache%xtmp(jat) * dG * beta &
            & - p(jat) * (cache%xtmp(jat) - cache%xtmp(iat)) * dG * beta

         gradient_local(:, jat) = gradient_local(:, jat) - dtmp * dG * W_ij &
            & * alpha &
            & - p(jat) * cache%xtmp(iat) * dG * beta &
            & + p(iat) * (cache%xtmp(iat) - cache%xtmp(jat)) * dG * beta

         sigma_local(:, :) = sigma_local(:, :) - dtmp * W_ij * dS * alpha &
            & - p(iat) * cache%xtmp(jat) * dS * beta &
            & - p(jat) * cache%xtmp(iat) * dS * beta

         dtmp = (self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG * W_jj * alpha
         dtmp = (self%eta(izp) + self%kqeta_pre &
            & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi)
         gradient_local(:, jat) = gradient_local(:, jat) + dtmp * dG * W_ii * alpha
      end do

      ! 3. Diagonal weight accumulation
      kself = list%inl(iat)
      qlocacc_local(iat) = qlocacc_local(iat) + self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 &
         & * W_ii * cache%clist(kself) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc_local(iat) = cnacc_local(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! 4. Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :) = sigma_local(:, :) + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         dG = v(iat) * beta * self%efield_scale * cache%efield
         gradient_local(:, iat) = gradient_local(:, iat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, mol%xyz(:, iat))
      end if
   end do
   !$omp end do
   !$omp critical (get_grad_0d_list_)
   gradient(:, :) = gradient(:, :) + gradient_local(:, :)
   sigma(:, :) = sigma(:, :) + sigma_local(:, :)
   cnacc(:) = cnacc(:) + cnacc_local(:)
   qlocacc(:) = qlocacc(:) + qlocacc_local(:)
   !$omp end critical (get_grad_0d_list_)
   deallocate(gradient_local, sigma_local, cnacc_local, qlocacc_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs_list(mol, cache%cntrans, cnacc, &
      & gradient, sigma, list)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs_list(mol, cache%cntrans, &
         & qlocacc, gradient, sigma, list)
   end if

end subroutine get_grad_0d_list


!> Accumulate gradient and stress contributions for a periodic system using
!> the CSR neighbour list and its images
subroutine get_grad_3d_list(self, mol, list, cache, dcdiag, dcdL, p, gradient, &
   & sigma, alpha, beta)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> CSR neighbour list, half or sorted complete, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Diagonal of the capacitance matrix derivative w.r.t. positions
   real(wp), intent(in) :: dcdiag(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice vectors
   real(wp), intent(in) :: dcdL(:, :, :)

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

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat, kself
   real(wp) :: rij(3), gam, dtmp, capi, capj, dgam, rvdw, ctmp
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), norm_cn
   real(wp) :: W_ii, W_jj, W_ij
   real(wp), allocatable :: qlocacc(:), cnacc(:), v(:), trans(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: cnacc_local(:), qlocacc_local(:)

   allocate(qlocacc(mol%nat), cnacc(mol%nat))
   qlocacc = 0.0_wp
   cnacc = 0.0_wp

   allocate(v(mol%nat))
   call csr_matvec(mol%nat, cache%clist, list, p, v)

   !$omp parallel default(none) &
   !$omp shared(cache, dcdiag, dcdL, mol, self, list, p, v, alpha, beta) &
   !$omp private(iat, izp, jat, jzp, kat, kself, trans) &
   !$omp private(gam, rij, dtmp, radi, radj, dradi, dradj, dG) &
   !$omp private(dS, norm_cn) &
   !$omp private(W_ii, W_jj, W_ij, capi, capj, rvdw, dgam, ctmp) &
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

      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)
         radj = self%rad(jzp) * exp(-self%kcnrad(jzp) * cache%cn(jat) * norm_cn)
         dradj = -self%kcnrad(jzp) * norm_cn * radj
         gam = 1.0_wp / sqrt(radi**2 + radj**2)

         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, kat)

         ! 1. A-matrix explicit kernel derivative
         call get_damat_dir(rij, trans, capi, capj, rvdw, self%kbc, gam, &
            & dG, dS, dgam)

         cnacc_local(iat) = cnacc_local(iat) &
            & + (dgam * radi * dradi * gam**3.0_wp) &
            & * W_ij * alpha
         cnacc_local(jat) = cnacc_local(jat) &
            & + (dgam * radj * dradj * gam**3.0_wp) &
            & * W_ij * alpha

         gradient_local(:, iat) = gradient_local(:, iat) - dG * W_ij &
            & * alpha
         gradient_local(:, jat) = gradient_local(:, jat) + dG * W_ij &
            & * alpha
         sigma_local(:, :) = sigma_local(:, :) + dS * W_ij * alpha

         ! 2. A-matrix capacitance terms
         call get_damat_dc_dir(rij, trans, capi, capj, rvdw, self%kbc, &
            & gam, dG, dS)
         gradient_local(:, iat) = gradient_local(:, iat) + dG * W_ij &
            & * alpha
         gradient_local(:, jat) = gradient_local(:, jat) - dG * W_ij &
            & * alpha
         sigma_local(:, :) = sigma_local(:, :) - W_ij * dS * alpha

         ! 3. Pair capacitance (b-vector) and hardness terms
         call get_dcpair_dir(self%kbc, rij, trans, rvdw, capi, capj, dG, dS)

         dtmp = (self%eta(jzp) + self%kqeta_pre &
            & * tanh(self%kqeta(jzp) * cache%qloc(jat)) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG &
            & * W_jj * alpha &
            & + p(iat) * cache%xtmp(jat) * dG * beta &
            & - p(jat) * (cache%xtmp(jat) - cache%xtmp(iat)) * dG * beta

         dtmp = (self%eta(izp) + self%kqeta_pre &
            & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi)
         gradient_local(:, jat) = gradient_local(:, jat) + dtmp * dG &
            & * W_ii * alpha &
            & - p(jat) * cache%xtmp(iat) * dG * beta &
            & + p(iat) * (cache%xtmp(iat) - cache%xtmp(jat)) * dG * beta

         sigma_local(:, :) = sigma_local(:, :) - p(iat) * cache%xtmp(jat) &
            & * dS * beta &
            & - p(jat) * cache%xtmp(iat) * dS * beta
      end do

      ! Diagonal corrections & Self-images
      kself = list%inl(iat)
      trans = get_list_trans(list, cache%wsc, cache%dtrans, iat, kself)
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)

      call get_damat_dir(zero, trans, capi, capi, rvdw, self%kbc, gam, dG, &
         & dS, dgam)
      sigma_local(:, :) = sigma_local(:, :) + dS * W_ii * alpha
      cnacc_local(iat) = cnacc_local(iat) + (dgam * 2.0_wp * radi * dradi &
         & * gam**3.0_wp) * W_ii * alpha

      call get_damat_dc_dir(zero, trans, capi, capi, rvdw, self%kbc, gam, dG, dS)
      sigma_local(:, :) = sigma_local(:, :) - W_ii * dS * alpha

      call get_dcpair_dir(self%kbc, zero, trans, rvdw, capi, capi, dG, dS)
      sigma_local(:, :) = sigma_local(:, :) - p(iat) * cache%xtmp(iat) * dS &
         & * beta

      ! Apply self-image correction to potential v(iat) before weight calculation
      call get_cpair_dir(self%kbc, zero, trans, rvdw, capi, capi, ctmp)
      v(iat) = v(iat) - ctmp * p(iat)

      ! Diagonal contributions to weights
      qlocacc_local(iat) = qlocacc_local(iat) + self%kqeta_pre * self%kqeta(izp) &
         & / cosh(self%kqeta(izp) * cache%qloc(iat))**2 * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc_local(iat) = cnacc_local(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta_pre &
         & * tanh(self%kqeta(izp) * cache%qloc(iat)) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :) = sigma_local(:, :) + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta

      ! External electric field acting on the position of the atom
      if (allocated(cache%efield)) then
         dG = v(iat) * beta * self%efield_scale * cache%efield
         gradient_local(:, iat) = gradient_local(:, iat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, mol%xyz(:, iat))
      end if
   end do
   !$omp end do
   !$omp critical (get_grad_3d_list_)
   gradient(:, :) = gradient(:, :) + gradient_local(:, :)
   sigma(:, :) = sigma(:, :) + sigma_local(:, :)
   cnacc(:) = cnacc(:) + cnacc_local(:)
   qlocacc(:) = qlocacc(:) + qlocacc_local(:)
   !$omp end critical (get_grad_3d_list_)
   deallocate(gradient_local, sigma_local, cnacc_local, qlocacc_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs_list(mol, cache%cntrans, cnacc, &
      & gradient, sigma, list)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs_list(mol, cache%cntrans, &
         & qlocacc, gradient, sigma, list)
   end if

end subroutine get_grad_3d_list


!> Second derivative of the bond capacitance w.r.t. the distance vector
subroutine get_d2cpair(kbc, vec, rvdw, capi, capj, d2cpair)

   !> Bond capacitance exponent
   real(wp), intent(in) :: kbc

   !> Vector between atoms
   real(wp), intent(in) :: vec(3)

   !> Van der Waals distance
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Second derivative w.r.t. the distance vector (3 × 3)
   real(wp), intent(out) :: d2cpair(3, 3)

   real(wp) :: r1, arg, dtmp, dtmp1, r2
   integer :: ic, jc

   d2cpair(:, :) = 0.0_wp

   r1 = norm2(vec)
   r2 = r1 * r1
   ! Capacitance of bond between atom i and j
   arg = -(kbc * (r1 - rvdw) / rvdw)**2
   dtmp = -sqrt(capi * capj) * kbc * exp(arg) / (sqrtpi * rvdw)
   dtmp1 = - 2.0_wp * kbc * kbc * (r1 - rvdw) / (rvdw * rvdw)

   do ic = 1, 3
      do jc = 1, 3
         d2cpair(jc, ic) = dtmp * (dtmp1 - 1.0_wp / r1) * vec(ic) * vec(jc) / r2
      end do
      d2cpair(ic, ic) = d2cpair(ic, ic) + dtmp / r1
   end do

end subroutine get_d2cpair


!> Explicit part of the molecular nuclear Hessian
subroutine get_explicit_hessian_dense(self, mol, cache, p, hessian, error, &
   & elst, alpha, beta)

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

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Optional Coulomb matrix prefactor
   real(wp), intent(in), optional :: alpha

   !> Optional electronegativity prefactor
   real(wp), intent(in), optional :: beta

   if (.not. allocated(cache%vrhs) .or. .not. allocated(cache%dcndr)) then
      call fatal_error(error, "Charges and CN derivatives are not in the cache, "// &
         & "solve and update the cache with qcp first")
      return
   end if

   if (any(mol%periodic)) then
      call get_explicit_hessian_3d(self, mol, cache, p, hessian, error, elst=elst, &
         & alphain=alpha, betain=beta)
   else
      call get_explicit_hessian_0d(self, mol, cache, p, hessian, error, elst=elst, &
         & alphain=alpha, betain=beta)
   end if

end subroutine get_explicit_hessian_dense


!> Explicit part of the molecular nuclear Hessian on a neighborlist
subroutine get_explicit_hessian_list(self, mol, cache, p, hessian, error, &
   & list, elst, alpha, beta)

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

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Sorted complete CSR neighbour list
   type(csr_list), intent(in) :: list

   !> Optional strain Hessian x -> (1 + eps) x, element (a, b, c, d) is eps_ab, eps_cd
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Optional Coulomb matrix prefactor
   real(wp), intent(in), optional :: alpha

   !> Optional electronegativity prefactor
   real(wp), intent(in), optional :: beta

   integer(i8), allocatable :: tpos(:)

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

   call get_explicit_hessian_0d_list(self, mol, list, cache, p, hessian, &
      & error, elst=elst, alphain=alpha, betain=beta)

end subroutine get_explicit_hessian_list


!> Explicit part of the molecular nuclear Hessian (dense kernel)
subroutine get_explicit_hessian_0d(self, mol, cache, p, hessian, error, &
   & elst, alphain, betain)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for intermediate quantities
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Molecular nuclear Hessian
   real(wp), intent(inout) :: hessian(:,:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Strain Hessian
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Alpha parameter
   real(wp), intent(in), optional :: alphain

   !> Beta parameter
   real(wp), intent(in), optional :: betain

   real(wp) :: alpha, beta
   real(wp) :: el4(3, 3, 3, 3), el9(9, 9), elst_local(3, 3, 3, 3)
   real(wp), allocatable :: mlcn(:, :, :), mlq(:, :, :), mlcn_local(:, :, :)
   real(wp), allocatable :: mlq_local(:, :, :)
   integer :: iat, jat, izp, jzp, ii, jj
   real(wp) :: vec(3), norm_cn_i, radi, dradi, d2radi, capi, capj, rvdw
   real(wp) :: tqeta, hardi, dhdcni, d2hdcni2, detai, d2etai
   real(wp) :: W_ii, aWij, wcap_sum, cij, wcni, wcnj, wqloci, wqlocj
   real(wp) :: cni, cnj, wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij
   real(wp) :: d2pair(3, 3), dgc(3), dsc(3, 3)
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
   el4(:, :, :, :) = 0.0_wp
   allocate(diagonal(3, 3, mol%nat), dcndiag(3, mol%nat), &
      & dqlocdiag(3, mol%nat), source=0.0_wp)
   allocate(d2cnacc(mol%nat, mol%nat), d2cndiag(mol%nat), d2qlocacc(mol%nat), &
      & source=0.0_wp)
   allocate(radius(mol%nat), rdrad(mol%nat), drdrad(mol%nat), wcap(mol%nat), &
      & wcn(mol%nat), wqloc(mol%nat), source=0.0_wp)

   ! Precompute atomic radii, hardness derivatives, and diagonal weights
   !$omp parallel do default(none) schedule(static) &
   !$omp shared(cache, mol, self, p, v, alpha, beta, cnacc, qlocacc, d2cndiag) &
   !$omp shared(d2qlocacc, radius, rdrad, drdrad, wcap, wcn, wqloc) &
   !$omp private(iat, izp, norm_cn_i, radi, dradi, d2radi, tqeta, hardi, dhdcni) &
   !$omp private(d2hdcni2, detai, d2etai, W_ii, cij)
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

      W_ii = p(iat) * cache%vrhs(iat)

      radius(iat) = radi
      rdrad(iat) = radi * dradi
      drdrad(iat) = dradi**2 + radi * d2radi
      wcap(iat) = alpha * W_ii * hardi + beta * p(iat) * cache%xtmp(iat)
      wcn(iat) = alpha * W_ii * dhdcni + beta * p(iat) * self%kcnchi(izp)
      wqloc(iat) = alpha * W_ii * detai + beta * p(iat) * self%kqchi(izp)

      cij = cache%cmat(iat, iat)
      cnacc(iat) = alpha * W_ii * cij * dhdcni + beta * self%kcnchi(izp) * v(iat)
      qlocacc(iat) = alpha * W_ii * cij * detai + beta * self%kqchi(izp) * v(iat)
      d2cndiag(iat) = alpha * W_ii * cij * d2hdcni2
      d2qlocacc(iat) = alpha * W_ii * cij * d2etai
   end do
   !$omp end parallel do

   ! Pairwise contributions
   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, p, alpha, beta, radius, rdrad, drdrad, wcap) &
   !$omp shared(wcn, wqloc, hessian, dcnacc, dqlocacc, d2cnacc) &
   !$omp private(iat, jat, izp, jzp, ii, jj, vec, capi, capj, rvdw, aWij, wcap_sum) &
   !$omp private(cij, wcni, wcnj, wqloci, wqlocj, cni, cnj, wk_ij, wk_ji) &
   !$omp private(wq_ij, wq_ji, kii, kjj, kij, d2pair, dgc, dsc) &
   !$omp shared(diagonal, dcndiag, dqlocdiag, cnacc, d2cndiag) &
   !$omp private(diagonal_local, dcndiag_local, dqlocdiag_local) &
   !$omp private(cnacc_local, d2cndiag_local) &
   !$omp shared(el4, mlcn, mlq) private(elst_local, mlcn_local, mlq_local)
   allocate(diagonal_local(3, 3, mol%nat), dcndiag_local(3, mol%nat), &
      & dqlocdiag_local(3, mol%nat), source=0.0_wp)
   allocate(cnacc_local(mol%nat), d2cndiag_local(mol%nat), source=0.0_wp)
   allocate(mlcn_local(3, 3, mol%nat), mlq_local(3, 3, mol%nat), source=0.0_wp)
   elst_local(:, :, :, :) = 0.0_wp
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ii = 3 * (iat - 1)
      capi = self%cap(izp)

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         jj = 3 * (jat - 1)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)

         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))
         wcap_sum = wcap(iat) + wcap(jat) &
            & - beta * (p(iat) * cache%xtmp(jat) + p(jat) * cache%xtmp(iat))
         cij = cache%cmat(iat, jat)
         wcni = wcn(iat) - beta * self%kcnchi(izp) * p(jat)
         wcnj = wcn(jat) - beta * self%kcnchi(jzp) * p(iat)
         wqloci = wqloc(iat) - beta * self%kqchi(izp) * p(jat)
         wqlocj = wqloc(jat) - beta * self%kqchi(jzp) * p(iat)

         call get_hessian_pair_0d(vec, self%kbc, rvdw, capi, capj, &
            & radius(iat), radius(jat), rdrad(iat), rdrad(jat), &
            & drdrad(iat), drdrad(jat), cij, aWij, wcap_sum, &
            & wcni, wcnj, wqloci, wqlocj, d2pair, cni, cnj, &
            & wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij)

         ! Capacitance derivative with the potential of the external field
         if (allocated(cache%efield)) then
            call get_dcpair(self%kbc, vec, rvdw, capi, capj, dgc, dsc)
            d2pair(:, :) = d2pair + get_field_block(dgc, &
               & beta * self%efield_scale * (p(jat) - p(iat)) * cache%efield)
         end if

         hessian(ii+1:ii+3, jj+1:jj+3) = hessian(ii+1:ii+3, jj+1:jj+3) - d2pair
         hessian(jj+1:jj+3, ii+1:ii+3) = hessian(jj+1:jj+3, ii+1:ii+3) - d2pair
         diagonal_local(:, :, iat) = diagonal_local(:, :, iat) + d2pair
         diagonal_local(:, :, jat) = diagonal_local(:, :, jat) + d2pair

         cnacc_local(iat) = cnacc_local(iat) + cni
         cnacc_local(jat) = cnacc_local(jat) + cnj

         dcnacc(:, jat, iat) = dcnacc(:, jat, iat) + wk_ij * vec
         dcndiag_local(:, iat) = dcndiag_local(:, iat) - wk_ij * vec
         dcndiag_local(:, jat) = dcndiag_local(:, jat) + wk_ji * vec
         dcnacc(:, iat, jat) = dcnacc(:, iat, jat) - wk_ji * vec

         dqlocacc(:, jat, iat) = dqlocacc(:, jat, iat) + wq_ij * vec
         dqlocdiag_local(:, iat) = dqlocdiag_local(:, iat) - wq_ij * vec
         dqlocdiag_local(:, jat) = dqlocdiag_local(:, jat) + wq_ji * vec
         dqlocacc(:, iat, jat) = dqlocacc(:, iat, jat) - wq_ji * vec

         d2cndiag_local(iat) = d2cndiag_local(iat) + kii
         d2cndiag_local(jat) = d2cndiag_local(jat) + kjj
         d2cnacc(iat, jat) = kij
         d2cnacc(jat, iat) = kij

         ! Strain counterparts of the pair block and the mixed CN weights
         call add_strain_block(d2pair, vec, elst_local)
         mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + wk_ij * outerprod(vec, vec)
         mlcn_local(:, :, jat) = mlcn_local(:, :, jat) + wk_ji * outerprod(vec, vec)
         mlq_local(:, :, iat) = mlq_local(:, :, iat) + wq_ij * outerprod(vec, vec)
         mlq_local(:, :, jat) = mlq_local(:, :, jat) + wq_ji * outerprod(vec, vec)
      end do
   end do
   !$omp end do

   !$omp critical (get_explicit_hessian_0d_)
   diagonal(:, :, :) = diagonal + diagonal_local
   dcndiag(:, :) = dcndiag + dcndiag_local
   dqlocdiag(:, :) = dqlocdiag + dqlocdiag_local
   cnacc(:) = cnacc + cnacc_local
   d2cndiag(:) = d2cndiag + d2cndiag_local
   el4(:, :, :, :) = el4 + elst_local
   mlcn(:, :, :) = mlcn + mlcn_local
   mlq(:, :, :) = mlq + mlq_local
   !$omp end critical (get_explicit_hessian_0d_)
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
   el9(:, :) = 0.0_wp
   call add_chain_products(cache%dcndL, mlcn, el9)
   call add_chain_products(cache%dqlocdL, mlq, el9)
   el4(:, :, :, :) = el4 + reshape(el9, [3, 3, 3, 3])

   call self%ncoord%add_coordination_number_hessian(mol, cache%cntrans, cnacc, &
      & hessian, el4)
   call self%ncoord_en%add_coordination_number_hessian(mol, cache%cntrans, qlocacc, &
      & hessian, el4)
   if (present(elst)) then
      call add_explicit_virial(self, mol, cache, p, alpha, beta, el4, error, &
         & cnacc, qlocacc)
      if (allocated(error)) return

      elst(:, :, :, :) = elst + el4
   end if

   deallocate(qlocacc, cnacc, dcnacc, dqlocacc, d2cnacc, d2cndiag, d2qlocacc, &
      & diagonal, dcndiag, dqlocdiag, v)

end subroutine get_explicit_hessian_0d


!> Explicit part of the nuclear Hessian of a periodic system (dense kernel)
subroutine get_explicit_hessian_3d(self, mol, cache, p, hessian, error, &
   & elst, alphain, betain)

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

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Strain Hessian
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Alpha parameter
   real(wp), intent(in), optional :: alphain

   !> Beta parameter
   real(wp), intent(in), optional :: betain

   real(wp) :: alpha, beta
   real(wp) :: el4(3, 3, 3, 3), el9(9, 9), elst_local(3, 3, 3, 3)
   real(wp), allocatable :: mlcn(:, :, :), mlq(:, :, :), mlcn_local(:, :, :)
   real(wp), allocatable :: mlq_local(:, :, :), wcapa(:), wcna(:), wqa(:)
   real(wp) :: elp(3, 3, 3, 3), sk_ij(3, 3), sk_ji(3, 3), sq_ij(3, 3), sq_ji(3, 3)
   real(wp) :: tvec(3), d2c(3, 3), dgc(3), dsc(3, 3), field(3)
   integer :: itr
   integer :: iat, jat, izp, jzp, ii, jj
   real(wp) :: rij(3), norm_cn_i, radi, dradi, d2radi, capi, capj, rvdw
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
   el4(:, :, :, :) = 0.0_wp
   allocate(diagonal(3, 3, mol%nat), dcndiag(3, mol%nat), &
      & dqlocdiag(3, mol%nat), source=0.0_wp)
   allocate(d2cnacc(mol%nat, mol%nat), d2cndiag(mol%nat), d2qlocacc(mol%nat), &
      & source=0.0_wp)
   allocate(radius(mol%nat), rdrad(mol%nat), drdrad(mol%nat), wcap(mol%nat), &
      & wcn(mol%nat), wqloc(mol%nat), source=0.0_wp)
   allocate(wcapa(mol%nat), wcna(mol%nat), wqa(mol%nat), source=0.0_wp)

   ! Precompute atomic radii, hardness derivatives, and diagonal weights
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(cache, mol, self, p, v, alpha, beta, cnacc, qlocacc, d2cndiag) &
   !$omp shared(d2qlocacc, radius, rdrad, drdrad, wcap, wcn, wqloc) &
   !$omp shared(wcapa, wcna, wqa) &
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
      call get_cpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, ctmp)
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
   !$omp private(iat, jat, izp, jzp, ii, jj, rij, capi, capj, rvdw) &
   !$omp private(W_ii, aWij, wcap_sum, wcni, wcnj, wqloci, wqlocj, cni, cnj) &
   !$omp private(gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, d2pair) &
   !$omp shared(diagonal, dcndiag, dqlocdiag, cnacc, d2cndiag) &
   !$omp private(diagonal_local, dcndiag_local, dqlocdiag_local) &
   !$omp private(cnacc_local, d2cndiag_local) &
   !$omp shared(el4, mlcn, mlq, wcapa, wcna, wqa) &
   !$omp private(elst_local, mlcn_local, mlq_local, elp, sk_ij, sk_ji, sq_ij, sq_ji) &
   !$omp private(itr, tvec, d2c, dgc, dsc, field)
   allocate(diagonal_local(3, 3, mol%nat), dcndiag_local(3, mol%nat), &
      & dqlocdiag_local(3, mol%nat), source=0.0_wp)
   allocate(cnacc_local(mol%nat), d2cndiag_local(mol%nat), source=0.0_wp)
   allocate(mlcn_local(3, 3, mol%nat), mlq_local(3, 3, mol%nat), source=0.0_wp)
   elst_local(:, :, :, :) = 0.0_wp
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

         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))
         wcap_sum = wcap(iat) + wcap(jat) &
            & - beta * (p(iat) * cache%xtmp(jat) + p(jat) * cache%xtmp(iat))
         wcni = wcn(iat) - beta * self%kcnchi(izp) * p(jat)
         wcnj = wcn(jat) - beta * self%kcnchi(jzp) * p(iat)
         wqloci = wqloc(iat) - beta * self%kqchi(izp) * p(jat)
         wqlocj = wqloc(jat) - beta * self%kqchi(jzp) * p(iat)

         rij = mol%xyz(:, jat) - mol%xyz(:, iat)

         call get_hessian_pair_3d(rij, cache%dtrans, self%kbc, rvdw, capi, capj, &
            & radius(iat), radius(jat), rdrad(iat), rdrad(jat), &
            & drdrad(iat), drdrad(jat), aWij, wcap_sum, &
            & wcni, wcnj, wqloci, wqlocj, d2pair, &
            & cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
            & elp, sk_ij, sk_ji, sq_ij, sq_ji)

         ! Capacitance derivative with the potential of the external field, which
         ! depends on the pair vector in the reference cell
         if (allocated(cache%efield)) then
            call get_dcpair_dir(self%kbc, rij, cache%dtrans, rvdw, capi, capj, &
               & dgc, dsc)
            field(:) = beta * self%efield_scale * (p(jat) - p(iat)) * cache%efield
            d2pair(:, :) = d2pair + get_field_block(dgc, field)
            call add_field_strain(dsc, outerprod(field, rij), elp)
         end if

         elst_local(:, :, :, :) = elst_local + elp
         mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + sk_ij
         mlcn_local(:, :, jat) = mlcn_local(:, :, jat) + sk_ji
         mlq_local(:, :, iat) = mlq_local(:, :, iat) + sq_ij
         mlq_local(:, :, jat) = mlq_local(:, :, jat) + sq_ji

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

      ! Coulomb interaction with the own images, it does not depend on the
      ! positions but on the CN of i through both charge widths
      W_ii = p(iat) * cache%vrhs(iat)
      rvdw = self%rvdw(izp, izp)
      rij = zero

      call get_hessian_pair_3d(rij, cache%dtrans, self%kbc, rvdw, capi, capi, &
         & radius(iat), radius(iat), rdrad(iat), rdrad(iat), &
         & drdrad(iat), drdrad(iat), alpha * W_ii, 0.0_wp, &
         & 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, d2pair, &
         & cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
         & elp, sk_ij, sk_ji, sq_ij, sq_ji)

      cnacc_local(iat) = cnacc_local(iat) + cni + cnj
      d2cndiag_local(iat) = d2cndiag_local(iat) + kii + kjj + 2.0_wp * kij

      ! The own images move with the strain only
      elst_local(:, :, :, :) = elst_local + elp
      mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + sk_ij + sk_ji
      mlq_local(:, :, iat) = mlq_local(:, :, iat) + sq_ij + sq_ji

      ! Capacitance to the own images in the diagonal of the Coulomb matrix
      do itr = 1, size(cache%dtrans, 2)
         tvec = rij + cache%dtrans(:, itr)
         if (norm2(tvec) < eps) cycle
         call get_d2cpair(self%kbc, tvec, rvdw, capi, capi, d2c)
         call get_dcpair(self%kbc, tvec, rvdw, capi, capi, dgc, dsc)
         call add_strain_block(wcapa(iat) * d2c, tvec, elst_local)
         mlcn_local(:, :, iat) = mlcn_local(:, :, iat) &
            & + wcna(iat) * outerprod(dgc, tvec)
         mlq_local(:, :, iat) = mlq_local(:, :, iat) &
            & + wqa(iat) * outerprod(dgc, tvec)
      end do
   end do
   !$omp end do

   !$omp critical (get_explicit_hessian_3d_)
   diagonal(:, :, :) = diagonal + diagonal_local
   dcndiag(:, :) = dcndiag + dcndiag_local
   dqlocdiag(:, :) = dqlocdiag + dqlocdiag_local
   cnacc(:) = cnacc + cnacc_local
   d2cndiag(:) = d2cndiag + d2cndiag_local
   el4(:, :, :, :) = el4 + elst_local
   mlcn(:, :, :) = mlcn + mlcn_local
   mlq(:, :, :) = mlq + mlq_local
   !$omp end critical (get_explicit_hessian_3d_)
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
   el9(:, :) = 0.0_wp
   call add_chain_products(cache%dcndL, mlcn, el9)
   call add_chain_products(cache%dqlocdL, mlq, el9)
   el4(:, :, :, :) = el4 + reshape(el9, [3, 3, 3, 3])

   call self%ncoord%add_coordination_number_hessian(mol, cache%cntrans, cnacc, &
      & hessian, el4)
   call self%ncoord_en%add_coordination_number_hessian(mol, cache%cntrans, qlocacc, &
      & hessian, el4)
   if (present(elst)) then
      call add_explicit_virial(self, mol, cache, p, alpha, beta, el4, error, &
         & cnacc, qlocacc)
      if (allocated(error)) return

      elst(:, :, :, :) = elst + el4
   end if

   deallocate(qlocacc, cnacc, dcnacc, dqlocacc, d2cnacc, d2cndiag, d2qlocacc, &
      & diagonal, dcndiag, dqlocdiag, v)

end subroutine get_explicit_hessian_3d


!> Pair block of a capacitance derivative and the external field, dC v + v dC
pure function get_field_block(dgc, field) result(box)

   !> Derivative of the pair capacitance w.r.t. the position of the first atom
   real(wp), intent(in) :: dgc(3)

   !> External electric field with the weight of the pair
   real(wp), intent(in) :: field(3)

   !> Second derivative block w.r.t. the pair vector
   real(wp) :: box(3, 3)

   box(:, :) = outerprod(dgc, field) + outerprod(field, dgc)

end function get_field_block


!> Strain counterpart of the field block for lattice sums of the capacitance
pure subroutine add_field_strain(dsc, sfield, elst)

   !> Strain derivative of the pair capacitance
   real(wp), intent(in) :: dsc(3, 3)

   !> Strain derivative of the weighted field potential of the pair
   real(wp), intent(in) :: sfield(3, 3)

   !> Strain Hessian
   real(wp), intent(inout) :: elst(3, 3, 3, 3)

   integer :: ic, id

   do id = 1, 3
      do ic = 1, 3
         elst(:, :, ic, id) = elst(:, :, ic, id) + dsc * sfield(ic, id) &
            & + sfield * dsc(ic, id)
      end do
   end do

end subroutine add_field_strain


!> Virial term of the explicit strain Hessian, the CN part is set by the CN Hessian
subroutine add_explicit_virial(self, mol, cache, p, alpha, beta, elst, error, &
   & cnacc, qlocacc, list)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache with the capacitance derivatives
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Coulomb matrix prefactor
   real(wp), intent(in) :: alpha

   !> Electronegativity prefactor
   real(wp), intent(in) :: beta

   !> Strain Hessian
   real(wp), intent(inout) :: elst(3, 3, 3, 3)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional weights of the CN, their virial is set by the CN Hessian
   real(wp), intent(in), optional :: cnacc(:)

   !> Optional weights of the local charges, their virial is set by the CN Hessian
   real(wp), intent(in), optional :: qlocacc(:)

   !> Optional sorted neighborlist of the update
   type(csr_list), intent(in), optional :: list

   integer :: iat
   real(wp) :: sigma(3, 3)
   real(wp), allocatable :: gtmp(:, :)

   allocate(gtmp(3, mol%nat), source=0.0_wp)
   sigma(:, :) = 0.0_wp
   call self%get_grad(mol, cache, p, gtmp, sigma, error, alpha=alpha, &
      & beta=beta, list=list)
   if (allocated(error)) return

   if (present(cnacc) .and. present(qlocacc)) then
      do iat = 1, mol%nat
         sigma(:, :) = sigma - cnacc(iat) * cache%dcndL(:, :, iat) &
            & - qlocacc(iat) * cache%dqlocdL(:, :, iat)
      end do
   end if
   call add_strain_virial(sigma, elst)

end subroutine add_explicit_virial


!> Pairwise radial Coulomb and bond-capacitance second-derivative quantities
pure subroutine get_hessian_pair_0d(vec, kbc, rvdw, capi, capj, radi, radj, &
   & rdradi, rdradj, drdradi, drdradj, cij, aWij, wcap_sum, wcni, wcnj, &
   & wqloci, wqlocj, d2pair, cni, cnj, wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij)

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

   !> Directed mixed position-CN weights along R_j - R_i
   real(wp), intent(out) :: wk_ij, wk_ji

   !> Directed mixed position-qloc weights along R_j - R_i
   real(wp), intent(out) :: wq_ij, wq_ji

   !> Second derivatives w.r.t. CN_i^2, CN_j^2, and CN_i * CN_j
   real(wp), intent(out) :: kii, kjj, kij

   integer :: ic
   real(wp) :: r2, r1, evec(3), gam, arg, gtmp, dgdgam, dgdr, d2gdr2
   real(wp) :: d2gdrdgam, d2gdgam2, dc_dr, dcdr, d2cdr2, wcap_ij, d2iso, d2rad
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

   ! Derivatives of gam w.r.t. the CNs of i and j
   dgamdcni = -rdradi * gam**3
   dgamdcnj = -rdradj * gam**3

   ! Scalar weights for the CN second derivatives
   cni = aWij * cij * dgdgam * dgamdcni
   cnj = aWij * cij * dgdgam * dgamdcnj

   ! Directed mixed position-CN and position-qloc weights along R_j - R_i
   dvdr = aWij * (cij * d2gdrdgam / r1 - dgdgam * dcdr)
   wk_ij = dgamdcni * dvdr + wcni * dcdr
   wk_ji = dgamdcnj * dvdr + wcnj * dcdr
   wq_ij = wqloci * dcdr
   wq_ji = wqlocj * dcdr

   ! Second derivatives w.r.t. CN_i and CN_j
   kii = aWij * cij * (d2gdgam2 * dgamdcni**2 &
      & + dgdgam * (3.0_wp * rdradi**2 * gam**5 - drdradi * gam**3))
   kjj = aWij * cij * (d2gdgam2 * dgamdcnj**2 &
      & + dgdgam * (3.0_wp * rdradj**2 * gam**5 - drdradj * gam**3))
   kij = aWij * cij * rdradi * rdradj * gam**5 &
      & * (gam * d2gdgam2 + 3.0_wp * dgdgam)

end subroutine get_hessian_pair_0d


!> Lattice sum of the pairwise second-derivative quantities, the mixed
!> position-CN and position-qloc weights are returned as vectors
subroutine get_hessian_pair_3d(rij, trans, kbc, rvdw, capi, capj, radi, radj, &
   & rdradi, rdradj, drdradi, drdradj, aWij, wcap_sum, wcni, wcnj, wqloci, &
   & wqlocj, d2pair, cni, cnj, gk_ij, gk_ji, gq_ij, gq_ji, kii, kjj, kij, &
   & elp, sk_ij, sk_ji, sq_ij, sq_ji)

   !> Distance vector R_j - R_i of the Wigner-Seitz image
   real(wp), intent(in) :: rij(3)

   !> Direct lattice translation vectors (3 × N)
   real(wp), intent(in) :: trans(:, :)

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

   !> Strain Hessian of the pair blocks
   real(wp), intent(out) :: elp(3, 3, 3, 3)

   !> Mixed strain-CN weights of i and j
   real(wp), intent(out) :: sk_ij(3, 3), sk_ji(3, 3)

   !> Mixed strain-qloc weights of i and j
   real(wp), intent(out) :: sq_ij(3, 3), sq_ji(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, cpair, d2tmp(3, 3), cnitmp, cnjtmp
   real(wp) :: wk_ij, wk_ji, wq_ij, wq_ji, kiitmp, kjjtmp, kijtmp

   d2pair(:, :) = 0.0_wp
   cni = 0.0_wp
   cnj = 0.0_wp
   gk_ij(:) = 0.0_wp
   gk_ji(:) = 0.0_wp
   gq_ij(:) = 0.0_wp
   gq_ji(:) = 0.0_wp
   kii = 0.0_wp
   kjj = 0.0_wp
   kij = 0.0_wp
   elp(:, :, :, :) = 0.0_wp
   sk_ij(:, :) = 0.0_wp
   sk_ji(:, :) = 0.0_wp
   sq_ij(:, :) = 0.0_wp
   sq_ji(:, :) = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      ! Off-diagonal capacitance matrix element of this lattice image
      call get_cpair(kbc, cpair, r1, rvdw, capi, capj)
      call get_hessian_pair_0d(vec, kbc, rvdw, capi, capj, radi, radj, &
         & rdradi, rdradj, drdradi, drdradj, -cpair, aWij, wcap_sum, &
         & wcni, wcnj, wqloci, wqlocj, d2tmp, cnitmp, cnjtmp, &
         & wk_ij, wk_ji, wq_ij, wq_ji, kiitmp, kjjtmp, kijtmp)

      d2pair(:, :) = d2pair + d2tmp
      cni = cni + cnitmp
      cnj = cnj + cnjtmp
      gk_ij(:) = gk_ij + wk_ij * vec
      gk_ji(:) = gk_ji + wk_ji * vec
      gq_ij(:) = gq_ij + wq_ij * vec
      gq_ji(:) = gq_ji + wq_ji * vec
      kii = kii + kiitmp
      kjj = kjj + kjjtmp
      kij = kij + kijtmp
      call add_strain_block(d2tmp, vec, elp)
      sk_ij(:, :) = sk_ij + wk_ij * outerprod(vec, vec)
      sk_ji(:, :) = sk_ji + wk_ji * outerprod(vec, vec)
      sq_ij(:, :) = sq_ij + wq_ij * outerprod(vec, vec)
      sq_ji(:, :) = sq_ji + wq_ji * outerprod(vec, vec)
   end do

end subroutine get_hessian_pair_3d


!> Explicit part of the molecular nuclear Hessian on a neighborlist
subroutine get_explicit_hessian_0d_list(self, mol, list, cache, p, hessian, error, &
   & elst, alphain, betain)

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

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Strain Hessian
   real(wp), intent(inout), optional :: elst(:, :, :, :)

   !> Alpha parameter
   real(wp), intent(in), optional :: alphain

   !> Beta parameter
   real(wp), intent(in), optional :: betain

   real(wp) :: alpha, beta
   integer :: iat, jat, kkat, xat, izp, jzp, ic, it, ntouch
   integer(i8) :: kat, tat, hat, cat, cent, nfin, hoff, pat
   real(wp) :: vec(3), norm_cn_i, radi, dradi, d2radi, capi, capj, rvdw
   real(wp) :: tqeta, hardi, dhdcni, d2hdcni2, detai, d2etai
   real(wp) :: W_ii, aWij, wcap_sum, cij, wcni, wcnj, wqloci, wqlocj
   real(wp) :: cni, cnj, wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij
   real(wp) :: d2pair(3, 3), dgc(3), dsc(3, 3)
   real(wp) :: dcn(3), dqloc(3), dx(3)
   real(wp), parameter :: dtrans(3, 1) = 0.0_wp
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
   real(wp) :: el4(3, 3, 3, 3), el9(9, 9), elst_local(3, 3, 3, 3)
   real(wp), allocatable :: mlcn(:, :, :), mlq(:, :, :), mlcn_local(:, :, :)
   real(wp), allocatable :: mlq_local(:, :, :)

   alpha = 1.0_wp
   if (present(alphain)) alpha = alphain
   beta = 1.0_wp
   if (present(betain)) beta = betain

   allocate(v(mol%nat))
   call csr_matvec(mol%nat, cache%clist, hessian%list, p, v)

   allocate(cnacc(mol%nat), qlocacc(mol%nat), dcndiag(3, mol%nat), &
      & dqlocdiag(3, mol%nat), d2cndiag(mol%nat), d2qlocacc(mol%nat), &
      & rdrad(mol%nat), wcn(mol%nat), wqloc(mol%nat), source=0.0_wp)

   allocate(radius(mol%nat), drdrad(mol%nat), wcap(mol%nat), &
      & diagonal(3, 3, mol%nat), source=0.0_wp)

   allocate(wpair(3, size(list%nlat, kind=i8)), source=0.0_wp)
   allocate(mlcn(3, 3, mol%nat), mlq(3, 3, mol%nat), source=0.0_wp)
   el4(:, :, :, :) = 0.0_wp
   call get_transposed_positions(list, tpos)

   ! Precompute atomic radii, hardness derivatives, and diagonal weights
   !$omp parallel do default(none) schedule(static) &
   !$omp shared(cache, mol, self, p, v, alpha, beta, cnacc, qlocacc, d2cndiag) &
   !$omp shared(d2qlocacc, rdrad, wcn, wqloc, radius, drdrad, wcap, list) &
   !$omp private(iat, izp, norm_cn_i, radi, dradi, d2radi, tqeta, hardi, dhdcni) &
   !$omp private(d2hdcni2, detai, d2etai, W_ii, cij)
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

      W_ii = p(iat) * cache%vrhs(iat)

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
   !$omp shared(wqloc, radius, drdrad, wcap, wpair, tpos) &
   !$omp private(iat, jat, izp, jzp, kat, tat, nfin, hoff, vec, capi, capj, rvdw) &
   !$omp private(aWij, wcap_sum, cij, wcni, wcnj, wqloci, wqlocj, cni, cnj) &
   !$omp private(wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij, d2pair, dgc, dsc) &
   !$omp shared(diagonal, dcndiag, dqlocdiag, cnacc, d2cndiag) &
   !$omp private(diagonal_local, dcndiag_local, dqlocdiag_local) &
   !$omp private(cnacc_local, d2cndiag_local) &
   !$omp shared(el4, mlcn, mlq) private(elst_local, mlcn_local, mlq_local)
   allocate(diagonal_local(3, 3, mol%nat), dcndiag_local(3, mol%nat), &
      & dqlocdiag_local(3, mol%nat), source=0.0_wp)
   allocate(cnacc_local(mol%nat), d2cndiag_local(mol%nat), source=0.0_wp)
   allocate(mlcn_local(3, 3, mol%nat), mlq_local(3, 3, mol%nat), source=0.0_wp)
   elst_local(:, :, :, :) = 0.0_wp
   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)

      nfin = find_lower_start(list, iat) - 1
      hoff = list%inl(iat) - cache%hinl(iat)
      do kat = list%inl(iat) + 1, nfin
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)

         aWij = alpha * (p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat))
         wcap_sum = wcap(iat) + wcap(jat) &
            & - beta * (p(iat) * cache%xtmp(jat) + p(jat) * cache%xtmp(iat))
         cij = cache%clist(kat - hoff)
         wcni = wcn(iat) - beta * self%kcnchi(izp) * p(jat)
         wcnj = wcn(jat) - beta * self%kcnchi(jzp) * p(iat)
         wqloci = wqloc(iat) - beta * self%kqchi(izp) * p(jat)
         wqlocj = wqloc(jat) - beta * self%kqchi(jzp) * p(iat)

         call get_hessian_pair_0d(vec, self%kbc, rvdw, capi, capj, &
            & radius(iat), radius(jat), rdrad(iat), rdrad(jat), &
            & drdrad(iat), drdrad(jat), cij, aWij, wcap_sum, &
            & wcni, wcnj, wqloci, wqlocj, d2pair, cni, cnj, &
            & wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij)

         ! Capacitance derivative with the potential of the external field
         if (allocated(cache%efield)) then
            call get_dcpair(self%kbc, vec, rvdw, capi, capj, dgc, dsc)
            d2pair(:, :) = d2pair + get_field_block(dgc, &
               & beta * self%efield_scale * (p(jat) - p(iat)) * cache%efield)
         end if

         diagonal_local(:, :, iat) = diagonal_local(:, :, iat) + d2pair
         diagonal_local(:, :, jat) = diagonal_local(:, :, jat) + d2pair
         hessian%hesslist(:, :, kat - hoff) = hessian%hesslist(:, :, kat - hoff) &
            & - d2pair

         cnacc_local(iat) = cnacc_local(iat) + cni
         cnacc_local(jat) = cnacc_local(jat) + cnj

         dcndiag_local(:, iat) = dcndiag_local(:, iat) - wk_ij * vec
         dcndiag_local(:, jat) = dcndiag_local(:, jat) + wk_ji * vec
         dqlocdiag_local(:, iat) = dqlocdiag_local(:, iat) - wq_ij * vec
         dqlocdiag_local(:, jat) = dqlocdiag_local(:, jat) + wq_ji * vec

         d2cndiag_local(iat) = d2cndiag_local(iat) + kii
         d2cndiag_local(jat) = d2cndiag_local(jat) + kjj

         ! Store directed pair weights on both triangles (kat: i -> j, tat: j -> i)
         tat = tpos(kat)
         wpair(1, kat) = wk_ij
         wpair(2, kat) = wq_ij
         wpair(3, kat) = kij
         wpair(1, tat) = wk_ji
         wpair(2, tat) = wq_ji
         wpair(3, tat) = kij

         ! Strain counterparts of the pair block and the mixed CN weights
         call add_strain_block(d2pair, vec, elst_local)
         mlcn_local(:, :, iat) = mlcn_local(:, :, iat) + wk_ij * outerprod(vec, vec)
         mlcn_local(:, :, jat) = mlcn_local(:, :, jat) + wk_ji * outerprod(vec, vec)
         mlq_local(:, :, iat) = mlq_local(:, :, iat) + wq_ij * outerprod(vec, vec)
         mlq_local(:, :, jat) = mlq_local(:, :, jat) + wq_ji * outerprod(vec, vec)
      end do
   end do
   !$omp end do

   !$omp critical (get_explicit_hessian_0d_list_)
   diagonal(:, :, :) = diagonal + diagonal_local
   dcndiag(:, :) = dcndiag + dcndiag_local
   dqlocdiag(:, :) = dqlocdiag + dqlocdiag_local
   cnacc(:) = cnacc + cnacc_local
   d2cndiag(:) = d2cndiag + d2cndiag_local
   el4(:, :, :, :) = el4 + elst_local
   mlcn(:, :, :) = mlcn + mlcn_local
   mlq(:, :, :) = mlq + mlq_local
   !$omp end critical (get_explicit_hessian_0d_list_)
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
   deallocate(radius, rdrad, drdrad, wcap, wcn, wqloc, diagonal)

   ! Assemble chain-rule products of CN and local-charge derivatives per column jat
   !$omp parallel default(none) &
   !$omp shared(mol, list, cache, hessian, dcndiag, dqlocdiag) &
   !$omp shared(d2cndiag, d2qlocacc, wpair, tpos) &
   !$omp private(iat, jat, kkat, xat, ic, it, ntouch, nfin, kat, tat, hat, cat, cent) &
   !$omp private(hoff, pat) &
   !$omp private(dcn, dqloc, dx, gcn, gqloc, mark, touch, hmap)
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
            gcn(:, kkat) = gcn(:, kkat) + wpair(3, kat) * dcn

            hat = hmap(kkat)
            if (hat > 0) then
               dx = mol%xyz(:, kkat) - mol%xyz(:, iat)
               do ic = 1, 3
                  hessian%hesslist(:, ic, hat) = hessian%hesslist(:, ic, hat) &
                     & + (wpair(1, kat) * dcn(ic) + wpair(2, kat) * dqloc(ic)) * dx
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
         dx = mol%xyz(:, jat) - mol%xyz(:, kkat)
         gcn(:, kkat) = gcn(:, kkat) + wpair(1, tat) * dx
         ! dqloc_k/dR_j in the row of j, or mirrored from the row of k
         if (kkat >= jat) then
            pat = kat - hoff
         else
            pat = tat - list%inl(kkat) + cache%hinl(kkat)
         end if
         gqloc(:, kkat) = wpair(2, tat) * dx &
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

   ! Strain counterparts of the CN-CN and qloc-qloc couplings
   do iat = 1, mol%nat
      mlcn(:, :, iat) = mlcn(:, :, iat) + 0.5_wp * d2cndiag(iat) * cache%dcndL(:, :, iat)
      mlq(:, :, iat) = mlq(:, :, iat) + 0.5_wp * d2qlocacc(iat) * cache%dqlocdL(:, :, iat)
      do kat = list%inl(iat) + 1, find_lower_start(list, iat) - 1
         jat = list%nlat(kat)
         mlcn(:, :, iat) = mlcn(:, :, iat) &
            & + 0.5_wp * wpair(3, kat) * cache%dcndL(:, :, jat)
         mlcn(:, :, jat) = mlcn(:, :, jat) &
            & + 0.5_wp * wpair(3, kat) * cache%dcndL(:, :, iat)
      end do
   end do
   el9(:, :) = 0.0_wp
   call add_chain_products(cache%dcndL, mlcn, el9)
   call add_chain_products(cache%dqlocdL, mlq, el9)
   el4(:, :, :, :) = el4 + reshape(el9, [3, 3, 3, 3])

   deallocate(v, dcndiag, dqlocdiag, d2cndiag, d2qlocacc, wpair, tpos)

   call self%ncoord%add_coordination_number_hessian_list(mol, dtrans, cnacc, &
      & hessian%list, hessian%list, hessian%hesslist, el4, error)
   if (allocated(error)) return

   call self%ncoord_en%add_coordination_number_hessian_list(mol, dtrans, &
      & qlocacc, hessian%list, hessian%list, hessian%hesslist, el4, error)
   if (allocated(error)) return

   if (present(elst)) then
      call add_explicit_virial(self, mol, cache, p, alpha, beta, el4, error, &
         & cnacc, qlocacc, hessian%list)
      if (allocated(error)) return

      elst(:, :, :, :) = elst + el4
   end if

   deallocate(cnacc, qlocacc)

end subroutine get_explicit_hessian_0d_list


end module multicharge_model_eeqbc
