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
module multicharge_model_eeqbc
   use mctc_csrlist, only: csr_list
   use mctc_cutoff, only: get_lattice_points
   use mctc_env, only: error_type, fatal_error, i8, wp
   use mctc_io, only: structure_type
   use mctc_io_constants, only: pi
   use mctc_io_math, only: outerprod
   use mctc_ncoord, only: new_ncoord, cn_count
   use mctc_wignerseitz, only: wignerseitz_cell
   use multicharge_blas, only: gemv, gemm, symv
   use multicharge_lattice, only: get_cutoff_trans, get_pair_extent
   use multicharge_model_cache, only: mchrg_cache
   use multicharge_model_hessian, only: coulomb_kernel, add_pair_hessian, &
      & add_chain_hessian
   use multicharge_model_type, only: mchrg_model_type, check_list, csr_matvec
   implicit none
   private

   public :: eeqbc_model, new_eeqbc_model


   !> Bond capacitor electronegativity equilibration model
   type, extends(mchrg_model_type) :: eeqbc_model

      !> Bond capacitance
      real(wp), allocatable :: cap(:)

      !> Average coordination number
      real(wp), allocatable :: avg_cn(:)

      !> Exponent of error function in bond capacitance
      real(wp) :: kbc

      !> Exponent of the distance/CN normalization
      real(wp) :: norm_exp

      !> vdW radii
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

      !> Add the explicit Hessian at fixed lattice
      procedure :: add_model_hessian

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

   !> Default exponent of distance/CN normalization
   real(wp), parameter :: default_norm_exp = 1.0_wp

   !> Default exponent of error function in bond capacitance
   real(wp), parameter :: default_kbc = 0.65_wp

   !> Bond capacitance cutoff in units of kbc*(r - rvdw)/rvdw, 0.5*erfc(6) < 0.05*epsilon
   real(wp), parameter :: cap_cutoff = 6.0_wp

   !> Label of the bond capacitor electronegativity equilibration model
   character(len=*), parameter :: label_eeqbc = "EEQBC-2025"


contains


!> Create a new bond capacitor electronegativity equilibration model
subroutine new_eeqbc_model(self, mol, error, chi, rad, &
   & eta, kcnchi, kqchi, kqeta, kcnrad, cap, avg_cn, rvdw, &
   & kbc, cutoff, cn_exp, rcov, en, cn_max, norm_exp)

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

   !> Local charge scaling factor for chemical hardness
   real(wp), intent(in) :: kqeta(:)

   !> CN scaling factor for charge width
   real(wp), intent(in) :: kcnrad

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

   !> Pauling electronegativities normalized to fluorine
   real(wp), intent(in), optional :: en(:)

   !> Maximum CN cutoff for CN
   real(wp), intent(in), optional :: cn_max

   !> Exponent of the distance normalization
   real(wp), intent(in), optional :: norm_exp

   self%label = label_eeqbc
   self%chi = chi
   self%rad = rad
   self%eta = eta
   self%kcnchi = kcnchi
   self%kqchi = kqchi
   self%kqeta = kqeta
   self%kcnrad = kcnrad
   self%cap = cap
   self%avg_cn = avg_cn
   self%rvdw = rvdw

   if (present(kbc)) then
      self%kbc = kbc
   else
      self%kbc = default_kbc
   end if

   if (present(norm_exp)) then
      self%norm_exp = norm_exp
   else
      self%norm_exp = default_norm_exp
   end if

   ! Coordination number
   call new_ncoord(self%ncoord, mol, cn_count%erf, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, cut=cn_max, &
      & norm_exp=self%norm_exp)
   if (allocated(error)) return

   ! Electronegativity weighted coordination number for local charge
   call new_ncoord(self%ncoord_en, mol, cn_count%erf_en, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, en=en, cut=cn_max, &
      & norm_exp=self%norm_exp)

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

   ! Allocate CN and local charge arrays in cache
   if (.not. allocated(cache%cn)) allocate(cache%cn(mol%nat))
   if (.not. allocated(cache%qloc)) allocate(cache%qloc(mol%nat))
   if (.not. allocated(cache%vrhs)) allocate(cache%vrhs(mol%nat + 1))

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

   !> Prepare the charge response, not available in the sparse representation
   logical, intent(in) :: qcp

   !> Upper triangular CSR neighbour list, diagonal first in each row
   type(csr_list), intent(in) :: list

   call check_list(self, mol, cache, list, error)
   if (allocated(error)) return

   if (qcp) then
      call fatal_error(error, "The charge response is not available with the "//&
         & "neighbour list representation")
      return
   end if

   ! Derivatives of an earlier dense update do not belong to the sparse matrices
   if (allocated(cache%dcndr)) deallocate(cache%dcndr)

   call self%ncoord%get_coordination_number(mol, trans, cache%cn, list=list)
   call self%local_charge(mol, trans, cache%qloc, list=list)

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


!> Evaluate the derivatives of the electronegativity vector
subroutine get_xvec_derivs(self, mol, cache, dxdr, dxdL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Derivative of the EN vector w.r.t. atomic positions
   real(wp), intent(out), contiguous :: dxdr(:, :, :)

   !> Derivative of the EN vector w.r.t. lattice strain
   real(wp), intent(out), contiguous :: dxdL(:, :, :)

   integer :: iat, izp, jat, jzp
   real(wp) :: capi, capj, rij(3), vec(3), csum, rvdw, xij
   real(wp) :: dG(3), dS(3, 3)
   real(wp), allocatable :: dtmpdr(:, :, :), dtmpdL(:, :, :)
   real(wp), allocatable :: dxdiag(:, :), dxdL_red(:, :, :)

   ! Leave uninitialized for first-touch locality; the parallel loop sets all slices
   allocate(dtmpdr(3, mol%nat, mol%nat), dtmpdL(3, 3, mol%nat))
   dtmpdr = 0.0_wp
   dtmpdL = 0.0_wp
   dxdL = 0.0_wp
   dxdr = 0.0_wp

   !$omp parallel do default(none) schedule(runtime) &
   !$omp& shared(mol, self, cache, dxdr, dxdL, dtmpdr, dtmpdL) &
   !$omp& private(iat, izp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! CN and effective charge derivative
      dtmpdr(:, :, iat) = self%kcnchi(izp) * cache%dcndr(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdr(:, :, iat)
      dtmpdL(:, :, iat) = self%kcnchi(izp) * cache%dcndL(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdL(:, :, iat)
   end do
   !$omp end parallel do

   call gemm(dtmpdr, cache%cmat, dxdr(:, :, :mol%nat))
   call gemm(dtmpdL, cache%cmat, dxdL(:, :, :mol%nat))

   allocate(dxdiag(3, mol%nat), dxdL_red(3, 3, mol%nat), source=0.0_wp)

   if (any(mol%periodic)) then
      ! Capacitance terms for i = j, T != 0
      !$omp parallel do default(none) schedule(runtime) &
      !$omp& shared(mol, self, cache, dtmpdr, dtmpdL, dxdr, dxdL) &
      !$omp& private(iat, izp, capi, rvdw, csum)
      do iat = 1, mol%nat
         izp = mol%id(iat)
         capi = self%cap(izp)
         rvdw = self%rvdw(izp, izp)
         call get_cpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, csum)
         ! EN derivative
         dxdr(:, :, iat) = dxdr(:, :, iat) - csum * dtmpdr(:, :, iat)
         dxdL(:, :, iat) = dxdL(:, :, iat) - csum * dtmpdL(:, :, iat)
      end do
      !$omp end parallel do

      ! Off-diagonal pairs (jat < iat) have unique owners; reduce only O(N) terms
      !$omp parallel do default(none) schedule(guided) &
      !$omp& shared(mol, self, cache, dxdr) &
      !$omp& private(iat, izp, jat, jzp, capi, capj, rvdw, rij, dG, dS, xij) &
      !$omp& reduction(+:dxdiag, dxdL_red)
      do iat = 1, mol%nat
         izp = mol%id(iat)
         capi = self%cap(izp)
         do jat = 1, iat - 1
            jzp = mol%id(jat)
            capj = self%cap(jzp)
            rvdw = self%rvdw(izp, jzp)
            xij = cache%xtmp(iat) - cache%xtmp(jat)

            ! Diagonal elements
            dxdiag(:, iat) = dxdiag(:, iat) + cache%xtmp(jat) * cache%dcdr(:, iat, jat)
            dxdiag(:, jat) = dxdiag(:, jat) + cache%xtmp(iat) * cache%dcdr(:, jat, iat)

            ! Derivative of capacitance matrix
            dxdr(:, iat, jat) = dxdr(:, iat, jat) + xij * cache%dcdr(:, iat, jat)
            dxdr(:, jat, iat) = dxdr(:, jat, iat) - xij * cache%dcdr(:, jat, iat)

            rij = mol%xyz(:, jat) - mol%xyz(:, iat)
            call get_dcpair_dir(self%kbc, rij, cache%dtrans, rvdw, capi, capj, dG, dS)
            dxdL_red(:, :, iat) = dxdL_red(:, :, iat) + xij * dS
            dxdL_red(:, :, jat) = dxdL_red(:, :, jat) - xij * dS
         end do
         dxdiag(:, iat) = dxdiag(:, iat) + cache%xtmp(iat) * cache%dcdr(:, iat, iat)
      end do
      !$omp end parallel do
   else
      ! Off-diagonal pairs (jat < iat) have unique owners; reduce only O(N) terms
      !$omp parallel do default(none) schedule(guided) &
      !$omp& shared(mol, cache, dxdr) &
      !$omp& private(iat, jat, vec, xij) &
      !$omp& reduction(+:dxdiag, dxdL_red)
      do iat = 1, mol%nat
         do jat = 1, iat - 1
            xij = cache%xtmp(iat) - cache%xtmp(jat)

            ! Diagonal elements
            dxdiag(:, iat) = dxdiag(:, iat) + cache%xtmp(jat) * cache%dcdr(:, iat, jat)
            dxdiag(:, jat) = dxdiag(:, jat) + cache%xtmp(iat) * cache%dcdr(:, jat, iat)

            ! Derivative of capacitance matrix
            dxdr(:, iat, jat) = dxdr(:, iat, jat) + xij * cache%dcdr(:, iat, jat)
            dxdr(:, jat, iat) = dxdr(:, jat, iat) - xij * cache%dcdr(:, jat, iat)

            vec = mol%xyz(:, iat) - mol%xyz(:, jat)
            dxdL_red(:, :, iat) = dxdL_red(:, :, iat) &
               & + cache%xtmp(jat) * outerprod(vec, cache%dcdr(:, iat, jat))
            dxdL_red(:, :, jat) = dxdL_red(:, :, jat) &
               & + cache%xtmp(iat) * outerprod(-vec, cache%dcdr(:, jat, iat))
         end do
         dxdiag(:, iat) = dxdiag(:, iat) + cache%xtmp(iat) * cache%dcdr(:, iat, iat)
         dxdL_red(:, :, iat) = dxdL_red(:, :, iat) &
            & + cache%xtmp(iat) * cache%dcdL(:, :, iat)
      end do
      !$omp end parallel do
   end if

   !$omp parallel do default(none) schedule(static) &
   !$omp& shared(mol, dxdr, dxdL, dxdiag, dxdL_red) private(iat)
   do iat = 1, mol%nat
      dxdr(:, iat, iat) = dxdr(:, iat, iat) + dxdiag(:, iat)
      dxdL(:, :, iat) = dxdL(:, :, iat) + dxdL_red(:, :, iat)
   end do
   !$omp end parallel do

end subroutine get_xvec_derivs


!> Add the explicit Hessian at fixed adjoint, charges and lattice
subroutine add_model_hessian(self, mol, error, cache, adj, hessian)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   integer :: nat, iat, jat, izp, jzp, itr, ii
   logical :: periodic
   real(wp) :: rij(3), vec(3), uvec(3), r, gam, gi, gj, gii, gjj, gij, wpair
   real(wp) :: val, dr, drr, dg, drg, dgg, cap, dcap, ddcap, k, t
   real(wp) :: udiff, piq, pjq, cross, term, ti, tj, li, lj, ri, rj, cij
   real(wp), allocatable :: width(:), dw(:), v(:), hard(:), dh(:), ddh(:)
   real(wp), allocatable :: dEdcn(:), dEdqloc(:), second(:, :), second_diag(:)
   real(wp), allocatable :: mixed(:, :, :), mixed_loc(:, :, :), trans(:, :)
   real(wp), allocatable :: mixed_diag(:, :), mixed_loc_diag(:, :)
   real(wp), allocatable :: diagonal(:, :, :)

   nat = mol%nat
   periodic = any(mol%periodic)
   allocate(width(nat), dw(nat), v(nat), hard(nat), dh(nat), ddh(nat))
   allocate(dEdcn(nat), dEdqloc(nat), second(nat, nat), second_diag(nat))
   allocate(mixed(3, nat, nat), mixed_loc(3, nat, nat))
   allocate(mixed_diag(3, nat), mixed_loc_diag(3, nat), diagonal(3, 3, nat))
   dEdcn = 0.0_wp
   dEdqloc = 0.0_wp
   second = 0.0_wp
   second_diag = 0.0_wp
   mixed = 0.0_wp
   mixed_loc = 0.0_wp
   mixed_diag = 0.0_wp
   mixed_loc_diag = 0.0_wp
   diagonal = 0.0_wp

   do iat = 1, nat
      izp = mol%id(iat)
      dw(iat) = -self%rad(izp) * self%kcnrad / self%avg_cn(izp)**self%norm_exp
      width(iat) = self%rad(izp) + dw(iat) * cache%cn(iat)
      v(iat) = -self%chi(izp) + self%kcnchi(izp) * cache%cn(iat) &
         & + self%kqchi(izp) * cache%qloc(iat)
      hard(iat) = self%eta(izp) + self%kqeta(izp) * cache%qloc(iat) &
         & + sqrt2pi / width(iat)
      dh(iat) = -sqrt2pi * dw(iat) / width(iat)**2
      ddh(iat) = 2.0_wp * sqrt2pi * dw(iat)**2 / width(iat)**3
   end do

   ! Pairs own their off-diagonal entries, so only the O(N) diagonals are reduced
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(self, mol, cache, adj, hessian, periodic, width, dw, v, &
   !$omp& hard, dh, ddh, second, mixed, mixed_loc) &
   !$omp private(iat, jat, izp, jzp, itr, rij, vec, uvec, r, gam, &
   !$omp& gi, gj, gii, gjj, gij, wpair, val, dr, drr, dg, drg, dgg, cap, dcap, &
   !$omp& ddcap, k, t, udiff, piq, pjq, cross, term, ti, tj, li, lj, ri, rj, cij) &
   !$omp reduction(+:dEdcn, dEdqloc, second_diag, mixed_diag, mixed_loc_diag, &
   !$omp& diagonal)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat
         if (iat == jat .and. .not. periodic) cycle
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(width(iat)**2 + width(jat)**2)
         gi = -width(iat) * dw(iat) * gam**3
         gj = -width(jat) * dw(jat) * gam**3
         gii = -dw(iat)**2 * gam**3 + 3.0_wp * (width(iat) * dw(iat))**2 * gam**5
         gjj = -dw(jat)**2 * gam**3 + 3.0_wp * (width(jat) * dw(jat))**2 * gam**5
         gij = 3.0_wp * width(iat) * width(jat) * dw(iat) * dw(jat) * gam**5
         udiff = adj(iat) - adj(jat)
         piq = adj(iat) * cache%vrhs(iat)
         pjq = adj(jat) * cache%vrhs(jat)
         cross = adj(iat) * cache%vrhs(jat) + adj(jat) * cache%vrhs(iat)
         li = udiff * self%kqchi(izp) - piq * self%kqeta(izp)
         lj = -udiff * self%kqchi(jzp) - pjq * self%kqeta(jzp)
         k = self%kbc / self%rvdw(izp, jzp)
         wpair = 1.0_wp
         if (iat == jat) wpair = 0.5_wp
         rij = mol%xyz(:, iat) - mol%xyz(:, jat)
         do itr = 1, size(cache%dtrans, 2)
            vec = rij + cache%dtrans(:, itr)
            r = norm2(vec)
            if (r < eps) cycle
            call coulomb_kernel(r, gam, val, dr, drr, dg, drg, dgg)
            t = -k * (r - self%rvdw(izp, jzp))
            cap = wpair * sqrt(self%cap(izp) * self%cap(jzp))
            dcap = -cap * k / sqrtpi * exp(-t * t)
            ddcap = 2.0_wp * k * t * dcap
            cap = 0.5_wp * cap * (1.0_wp + erf(t))

            ti = udiff * self%kcnchi(izp) - piq * dh(iat) + cross * dg * gi
            tj = -udiff * self%kcnchi(jzp) - pjq * dh(jat) + cross * dg * gj
            dEdcn(iat) = dEdcn(iat) + cap * ti
            dEdcn(jat) = dEdcn(jat) + cap * tj
            dEdqloc(iat) = dEdqloc(iat) + cap * li
            dEdqloc(jat) = dEdqloc(jat) + cap * lj
            second_diag(iat) = second_diag(iat) &
               & + cap * (-piq * ddh(iat) + cross * (dgg * gi * gi + dg * gii))
            second_diag(jat) = second_diag(jat) &
               & + cap * (-pjq * ddh(jat) + cross * (dgg * gj * gj + dg * gjj))
            cij = cap * cross * (dgg * gi * gj + dg * gij)

            ! Self images contribute through CN and local charge only
            if (iat == jat) then
               second_diag(iat) = second_diag(iat) + 2.0_wp * cij
               cycle
            end if
            second(iat, jat) = second(iat, jat) + cij
            second(jat, iat) = second(jat, iat) + cij

            term = udiff * (v(iat) - v(jat)) - piq * hard(iat) - pjq * hard(jat) &
               & + cross * val
            call add_pair_hessian(iat, jat, vec, dcap * term + cap * cross * dr, &
               & ddcap * term + 2.0_wp * dcap * cross * dr + cap * cross * drr, &
               & hessian, diagonal)
            uvec = vec / r
            ri = dcap * ti + cap * cross * drg * gi
            rj = dcap * tj + cap * cross * drg * gj
            mixed_diag(:, iat) = mixed_diag(:, iat) + uvec * ri
            mixed(:, jat, iat) = mixed(:, jat, iat) - uvec * ri
            mixed(:, iat, jat) = mixed(:, iat, jat) + uvec * rj
            mixed_diag(:, jat) = mixed_diag(:, jat) - uvec * rj
            mixed_loc_diag(:, iat) = mixed_loc_diag(:, iat) + uvec * dcap * li
            mixed_loc(:, jat, iat) = mixed_loc(:, jat, iat) - uvec * dcap * li
            mixed_loc(:, iat, jat) = mixed_loc(:, iat, jat) + uvec * dcap * lj
            mixed_loc_diag(:, jat) = mixed_loc_diag(:, jat) - uvec * dcap * lj
         end do
      end do
   end do
   !$omp end parallel do

   !$omp parallel do default(none) schedule(static) &
   !$omp shared(nat, hessian, diagonal, second, second_diag, mixed, mixed_diag, &
   !$omp& mixed_loc, mixed_loc_diag) private(ii)
   do iat = 1, nat
      ii = 3 * (iat - 1)
      hessian(ii + 1:ii + 3, ii + 1:ii + 3) = &
         & hessian(ii + 1:ii + 3, ii + 1:ii + 3) + diagonal(:, :, iat)
      second(iat, iat) = second(iat, iat) + second_diag(iat)
      mixed(:, iat, iat) = mixed(:, iat, iat) + mixed_diag(:, iat)
      mixed_loc(:, iat, iat) = mixed_loc(:, iat, iat) + mixed_loc_diag(:, iat)
   end do
   !$omp end parallel do

   ! The coordination numbers use their own cutoff, not the capacitance cutoff
   call get_lattice_points(mol%periodic, mol%lattice, self%ncoord%cutoff, trans, &
      & error)
   if (allocated(error)) return

   call self%ncoord%add_coordination_number_hessian(mol, trans, dEdcn, hessian)
   call self%ncoord_en%add_coordination_number_hessian(mol, trans, dEdqloc, &
      & hessian)
   call add_chain_hessian(cache%dcndr, mixed, hessian, second)
   call add_chain_hessian(cache%dqlocdr, mixed_loc, hessian)

end subroutine add_model_hessian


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
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * norm_cn)
         ! Coulomb interaction of Gaussian charges
         gam2 = 1.0_wp / (radi**2 + radj**2)
         tmp = erf(sqrt(r2 * gam2)) / sqrt(r2) * cmat(jat, iat)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
      ! Effective hardness
      tmp = self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi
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
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         ! Van-der-Waals distance in Angstrom (approximate factor 2)
         rvdw = self%rvdw(izp, jzp)
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * norm_cn)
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
      dtmp = self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(alist, mol, self, cn, qloc, clist, list) &
   !$omp private(iat, izp, jat, jzp, kat, gam2, vec, r2, tmp) &
   !$omp private(norm_cn, radi, radj)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cn(jat) * norm_cn)
         ! Coulomb interaction of Gaussian charges
         gam2 = 1.0_wp / (radi**2 + radj**2)
         alist(kat) = erf(sqrt(r2 * gam2)) / sqrt(r2) * clist(kat)
      end do
      ! Effective hardness
      tmp = self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(alist, clist, mol, cn, qloc, self, list, wsc, dtrans) &
   !$omp private(iat, izp, jat, jzp, kat, kself, gam, rij, dtmp, atmp) &
   !$omp private(norm_cn, radi, radj, capi, capj, rvdw, trans)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      capi = self%cap(izp)
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         ! vdw distance in Angstrom (approximate factor 2)
         rvdw = self%rvdw(izp, jzp)
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cn(jat) * norm_cn)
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
      dtmp = self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi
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


!> Evaluate the derivatives of the Coulomb matrix contracted with a charge vector
subroutine get_coulomb_derivs(self, mol, cache, qvec, dadr, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out), contiguous :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out), contiguous :: dadL(:, :, :)

   if (any(mol%periodic)) then
      call get_damat_3d(self, mol, cache%dtrans, cache%cn, &
         & cache%qloc, qvec, cache%dcndr, cache%dcndL, cache%dqlocdr, &
         & cache%dqlocdL, cache%cmat, cache%dcdr, cache%dcdL, dadr, dadL)
   else
      call get_damat_0d(self, mol, cache%cn, &
         & cache%qloc, qvec, cache%dcndr, cache%dcndL, cache%dqlocdr, &
         & cache%dqlocdL, cache%cmat, cache%dcdr, cache%dcdL, dadr, dadL)
   end if

end subroutine get_coulomb_derivs


!> Coulomb matrix derivatives for a molecular structure
subroutine get_damat_0d(self, mol, cn, qloc, qvec, dcndr, dcndL, &
   & dqlocdr, dqlocdL, cmat, dcdr, dcdL, dadr, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the coordination numbers w.r.t. atomic positions
   real(wp), intent(in) :: dcndr(:, :, :)

   !> Derivative of the coordination numbers w.r.t. lattice strain
   real(wp), intent(in) :: dcndL(:, :, :)

   !> Derivative of the local charges w.r.t. atomic positions
   real(wp), intent(in) :: dqlocdr(:, :, :)

   !> Derivative of the local charges w.r.t. lattice strain
   real(wp), intent(in) :: dqlocdL(:, :, :)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Derivative of the capacitance matrix w.r.t. atomic positions
   real(wp), intent(in) :: dcdr(:, :, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(in) :: dcdL(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, norm_cn
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), dgamdL(3, 3)
   real(wp), allocatable :: dgamdr(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dadr_local(:, :, :), dadL_local(:, :, :)

   allocate(dgamdr(3, mol%nat))

   dadr(:, :, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(dadr, dadL, mol, self, cn, qloc, qvec) &
   !$omp& shared(cmat, dcdr, dcdL, dcndr, dcndL, dqlocdr, dqlocdL) &
   !$omp& private(iat, izp, jat, jzp, gam, vec, r2, dtmp, norm_cn, arg) &
   !$omp& private(radi, radj, dradi, dradj, dgamdr, dgamdL, dG, dS) &
   !$omp& private(dadr_local, dadL_local)
   allocate(dadr_local, source=dadr)
   allocate(dadL_local, source=dadL)
   !$omp do schedule(guided)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dgamdr(:, :) = -(radi * dradi * dcndr(:, :, iat) &
            & + radj * dradj * dcndr(:, :, jat)) * gam**3.0_wp
         dgamdL(:, :) = -(radi * dradi * dcndL(:, :, iat) &
            & + radj * dradj * dcndL(:, :, jat)) * gam**3.0_wp

         ! Explicit derivative
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         dG(:) = dtmp * vec
         dS(:, :) = outerprod(vec, dG)
         dadr_local(:, iat, iat) = -dG * qvec(jat) * cmat(jat, iat) &
            & + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = +dG * qvec(iat) * cmat(iat, jat) &
            & + dadr_local(:, jat, jat)
         dadr_local(:, iat, jat) = -dG * qvec(iat) * cmat(iat, jat) &
            & + dadr_local(:, iat, jat)
         dadr_local(:, jat, iat) = +dG * qvec(jat) * cmat(jat, iat) &
            & + dadr_local(:, jat, iat)
         dadL_local(:, :, iat) = +dS * qvec(jat) * cmat(jat, iat) + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = +dS * qvec(iat) * cmat(iat, jat) + dadL_local(:, :, jat)

         ! Effective charge width derivative
         dtmp = 2.0_wp * exp(-arg) / (sqrtpi)
         ! The widths depend on CN, so every atom can contribute to this pair
         dadr_local(:, :, iat) = dadr_local(:, :, iat) &
            & + dtmp * qvec(jat) * cmat(jat, iat) * dgamdr
         dadr_local(:, :, jat) = dadr_local(:, :, jat) &
            & + dtmp * qvec(iat) * cmat(iat, jat) * dgamdr
         dadL_local(:, :, iat) = +dtmp * qvec(jat) * dgamdL(:, :) * cmat(jat, iat) &
            & + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = +dtmp * qvec(iat) * dgamdL(:, :) * cmat(iat, jat) &
            & + dadL_local(:, :, jat)

         ! Capacitance derivative off-diagonal
         dtmp = erf(sqrt(r2) * gam) / (sqrt(r2))
         dadr_local(:, iat, iat) = -dtmp * qvec(jat) * dcdr(:, jat, iat) &
            & + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = -dtmp * qvec(iat) * dcdr(:, iat, jat) &
            & + dadr_local(:, jat, jat)
         dadr_local(:, iat, jat) = +dtmp * qvec(iat) * dcdr(:, iat, jat) &
            & + dadr_local(:, iat, jat)
         dadr_local(:, jat, iat) = +dtmp * qvec(jat) * dcdr(:, jat, iat) &
            & + dadr_local(:, jat, iat)
         dadL_local(:, :, iat) = -dtmp * qvec(jat) * outerprod(dcdr(:, iat, jat), vec) &
            & + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = -dtmp * qvec(iat) * outerprod(dcdr(:, iat, jat), vec) &
            & + dadL_local(:, :, jat)

         ! Capacitance derivative diagonal
         dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
            & * qvec(iat)
         dadr_local(:, jat, iat) = -dtmp * dcdr(:, jat, iat) + dadr_local(:, jat, iat)

         dtmp = (self%eta(jzp) + self%kqeta(jzp) * qloc(jat) + sqrt2pi / radj) &
            & * qvec(jat)
         dadr_local(:, iat, jat) = -dtmp * dcdr(:, iat, jat) + dadr_local(:, iat, jat)
      end do

      ! Hardness derivative
      dtmp = self%kqeta(izp) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dqlocdr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dqlocdL(:, :, iat) + dadL_local(:, :, iat)

      ! Effective charge width derivative
      dtmp = -sqrt2pi * dradi / (radi**2) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dcndr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dcndL(:, :, iat) + dadL_local(:, :, iat)

      ! Capacitance derivative
      dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
         & * qvec(iat)
      dadr_local(:, iat, iat) = +dtmp * dcdr(:, iat, iat) + dadr_local(:, iat, iat)
      dadL_local(:, :, iat) = +dtmp * dcdL(:, :, iat) + dadL_local(:, :, iat)

   end do
   !$omp end do
   !$omp critical (get_damat_0d_)
   dadr(:, :, :) = dadr + dadr_local
   dadL(:, :, :) = dadL + dadL_local
   !$omp end critical (get_damat_0d_)
   deallocate(dadL_local, dadr_local)
   !$omp end parallel

end subroutine get_damat_0d


!> Coulomb matrix derivatives for a periodic structure
subroutine get_damat_3d(self, mol, dtrans, cn, qloc, qvec, dcndr, dcndL, &
   & dqlocdr, dqlocdL, cmat, dcdr, dcdL, dadr, dadL)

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

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the coordination numbers w.r.t. atomic positions
   real(wp), intent(in) :: dcndr(:, :, :)

   !> Derivative of the coordination numbers w.r.t. lattice strain
   real(wp), intent(in) :: dcndL(:, :, :)

   !> Derivative of the local charges w.r.t. atomic positions
   real(wp), intent(in) :: dqlocdr(:, :, :)

   !> Derivative of the local charges w.r.t. lattice strain
   real(wp), intent(in) :: dqlocdL(:, :, :)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Derivative of the capacitance matrix w.r.t. atomic positions
   real(wp), intent(in) :: dcdr(:, :, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(in) :: dcdL(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), gam, dtmp, norm_cn, rvdw, dgam
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3)
   real(wp) :: dgamdL(3, 3), capi, capj
   real(wp), allocatable :: dgamdr(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dadr_local(:, :, :), dadL_local(:, :, :)

   allocate(dgamdr(3, mol%nat))

   dadr(:, :, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(self, mol, cn, qloc, qvec, dadr, dadL) &
   !$omp& shared(cmat, dcdr, dcdL, dcndr, dcndL, dqlocdr, dqlocdL, dtrans) &
   !$omp& private(iat, izp, jat, jzp, gam, rij, dtmp, norm_cn) &
   !$omp& private(rvdw, radi, radj, dradi, dradj, capi, capj, dgamdr, dgamdL) &
   !$omp& private(dG, dS, dgam, dadr_local, dadL_local)
   allocate(dadr_local, source=dadr)
   allocate(dadL_local, source=dadL)
   !$omp do schedule(guided)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)

         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dgamdr(:, :) = -(radi * dradi * dcndr(:, :, iat) &
            & + radj * dradj * dcndr(:, :, jat)) * gam**3.0_wp
         dgamdL(:, :) = -(radi * dradi * dcndL(:, :, iat) &
            & + radj * dradj * dcndL(:, :, jat)) * gam**3.0_wp

         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_damat_dir(rij, dtrans, capi, capj, rvdw, self%kbc, gam, dG, dS, &
            & dgam)

         ! Explicit derivative
         dadr_local(:, iat, iat) = -dG * qvec(jat) + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = +dG * qvec(iat) + dadr_local(:, jat, jat)
         dadr_local(:, iat, jat) = -dG * qvec(iat) + dadr_local(:, iat, jat)
         dadr_local(:, jat, iat) = +dG * qvec(jat) + dadr_local(:, jat, iat)
         dadL_local(:, :, jat) = +dS * qvec(iat) + dadL_local(:, :, jat)
         dadL_local(:, :, iat) = +dS * qvec(jat) + dadL_local(:, :, iat)

         ! CN-dependent widths respond to every atom, including third atoms
         dadr_local(:, :, iat) = dadr_local(:, :, iat) - dgam * qvec(jat) * dgamdr
         dadr_local(:, :, jat) = dadr_local(:, :, jat) - dgam * qvec(iat) * dgamdr
         dadL_local(:, :, iat) = -dgam * qvec(jat) * dgamdL(:, :) &
            & + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = -dgam * qvec(iat) * dgamdL(:, :) &
            & + dadL_local(:, :, jat)

         call get_damat_dc_dir(rij, dtrans, capi, capj, rvdw, self%kbc, gam, dG, dS)

         ! Capacitance derivative off-diagonal
         dadr_local(:, iat, iat) = +qvec(jat) * dG(:) + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = -qvec(iat) * dG(:) + dadr_local(:, jat, jat)
         dadr_local(:, jat, iat) = -qvec(jat) * dG(:) + dadr_local(:, jat, iat)
         dadr_local(:, iat, jat) = +qvec(iat) * dG(:) + dadr_local(:, iat, jat)
         dadL_local(:, :, jat) = -qvec(iat) * dS(:, :) + dadL_local(:, :, jat)
         dadL_local(:, :, iat) = -qvec(jat) * dS(:, :) + dadL_local(:, :, iat)

         call get_dcpair_dir(self%kbc, rij, dtrans, rvdw, capi, capj, dG, dS)

         ! Capacitance derivative diagonal
         dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
            & * qvec(iat)
         dadr_local(:, jat, iat) = +dtmp * dG(:) + dadr_local(:, jat, iat)
         dtmp = (self%eta(jzp) + self%kqeta(jzp) * qloc(jat) + sqrt2pi / radj) &
            & * qvec(jat)
         dadr_local(:, iat, jat) = -dtmp * dG(:) + dadr_local(:, iat, jat)
      end do

      ! Diagonal explicit, charge width, and capacitance derivative terms
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      dgamdr = -2.0_wp * radi * dradi * gam**3 * dcndr(:, :, iat)
      dgamdL = -2.0_wp * radi * dradi * gam**3 * dcndL(:, :, iat)
      rvdw = self%rvdw(izp, izp)
      call get_damat_dir(zero, dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS, dgam)

      ! Explicit derivative
      dadL_local(:, :, iat) = +dS * qvec(iat) + dadL_local(:, :, iat)

      ! Self-image distances are fixed, but their width changes with the CN
      dadr_local(:, :, iat) = dadr_local(:, :, iat) - dgam * qvec(iat) * dgamdr
      dadL_local(:, :, iat) = dadL_local(:, :, iat) - dgam * qvec(iat) * dgamdL

      ! Capacitance derivative
      call get_damat_dc_dir(zero, dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS)
      dadL_local(:, :, iat) = -qvec(iat) * dS + dadL_local(:, :, iat)

      ! Hardness derivative
      dtmp = self%kqeta(izp) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dqlocdr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dqlocdL(:, :, iat) + dadL_local(:, :, iat)

      ! Effective charge width derivative
      dtmp = -sqrt2pi * dradi / (radi**2) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dcndr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dcndL(:, :, iat) + dadL_local(:, :, iat)

      ! Capacitance derivative
      dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
         & * qvec(iat)
      dadr_local(:, iat, iat) = +dtmp * dcdr(:, iat, iat) + dadr_local(:, iat, iat)
      dadL_local(:, :, iat) = +dtmp * dcdL(:, :, iat) + dadL_local(:, :, iat)

   end do
   !$omp end do
   !$omp critical (get_damat_3d_)
   dadr(:, :, :) = dadr + dadr_local
   dadL(:, :, :) = dadL + dadL_local
   !$omp end critical (get_damat_3d_)
   deallocate(dadL_local, dadr_local)
   !$omp end parallel

end subroutine get_damat_3d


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

   !> Upper triangular CSR neighbour list, diagonal first in each row
   type(csr_list), intent(in) :: list

   !> Capacitance matrix in the CSR list layout
   real(wp), intent(out) :: clist(:)

   integer :: iat, jat, izp, jzp
   integer(i8) :: kat
   real(wp) :: vec(3), rvdw, tmp, capi, capj, r1
   real(wp), allocatable :: diag(:)

   ! Thread-private array for reduction
   real(wp), allocatable :: diag_local(:)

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
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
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


!> Full derivatives of the capacitance matrix w.r.t. positions and lattice vectors
subroutine get_capacitance_derivs(self, mol, cache)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   real(wp), allocatable :: dcdiag(:, :)

   ! Leave dcdr uninitialized for first-touch locality
   if (.not. allocated(cache%dcdr)) allocate(cache%dcdr(3, mol%nat, mol%nat))
   if (.not. allocated(cache%dcdL)) allocate(cache%dcdL(3, 3, mol%nat))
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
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
   call symv(cache%cmat(:mol%nat, :mol%nat), p, v, alpha=1.0_wp, beta=0.0_wp, &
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
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cache%cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn

      W_ii = p(iat) * cache%vrhs(iat)

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = dot_product(vec, vec)

         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cache%cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn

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

         dtmp = (self%eta(jzp) + self%kqeta(jzp) &
            & * cache%qloc(jat) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG * W_jj * alpha
         dtmp = (self%eta(izp) + self%kqeta(izp) &
            & * cache%qloc(iat) + sqrt2pi / radi)
         gradient_local(:, jat) = gradient_local(:, jat) + dtmp * dG * W_ii * alpha
      end do

      ! 3. Diagonal weight accumulation
      qlocacc(iat) = qlocacc(iat) + self%kqeta(izp) &
         & * W_ii * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kqchi(mol%id(iat)) * beta
      cnacc(iat) = cnacc(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kcnchi(mol%id(iat)) * beta

      ! 4. Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta(izp) &
         & * cache%qloc(iat) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :)   = sigma_local(:, :)   + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta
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
   call symv(cache%cmat(:mol%nat, :mol%nat), p, v, alpha=1.0_wp, beta=0.0_wp, &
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
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cache%cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn
      capi = self%cap(izp)
      W_ii = p(iat) * cache%vrhs(iat)

      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cache%cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn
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

         dtmp = (self%eta(jzp) + self%kqeta(jzp) &
            & * cache%qloc(jat) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG &
            & * W_jj * alpha &
            & + p(iat) * cache%xtmp(jat) * dG * beta &
            & - p(jat) * (cache%xtmp(jat) - cache%xtmp(iat)) * dG * beta

         dtmp = (self%eta(izp) + self%kqeta(izp) &
            & * cache%qloc(iat) + sqrt2pi / radi)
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
      qlocacc(iat) = qlocacc(iat) + self%kqeta(izp) * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc(iat) = cnacc(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%cmat(iat, iat) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta(izp) &
         & * cache%qloc(iat) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :)   = sigma_local(:, :)   + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cache%cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn

      W_ii = p(iat) * cache%vrhs(iat)

      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = dot_product(vec, vec)

         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cache%cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn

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

         dtmp = (self%eta(jzp) + self%kqeta(jzp) &
            & * cache%qloc(jat) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG * W_jj * alpha
         dtmp = (self%eta(izp) + self%kqeta(izp) &
            & * cache%qloc(iat) + sqrt2pi / radi)
         gradient_local(:, jat) = gradient_local(:, jat) + dtmp * dG * W_ii * alpha
      end do

      ! 3. Diagonal weight accumulation
      kself = list%inl(iat)
      qlocacc_local(iat) = qlocacc_local(iat) + self%kqeta(izp) &
         & * W_ii * cache%clist(kself) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc_local(iat) = cnacc_local(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! 4. Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta(izp) &
         & * cache%qloc(iat) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :) = sigma_local(:, :) + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta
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

   !> Upper triangular CSR neighbour list, diagonal first in each row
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
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cache%cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn
      capi = self%cap(izp)
      W_ii = p(iat) * cache%vrhs(iat)

      do kat = list%inl(iat) + 1, list%inl(iat + 1) - 1
         jat = list%nlat(kat)
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         W_jj = p(jat) * cache%vrhs(jat)
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cache%cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn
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

         dtmp = (self%eta(jzp) + self%kqeta(jzp) &
            & * cache%qloc(jat) + sqrt2pi / radj)
         gradient_local(:, iat) = gradient_local(:, iat) - dtmp * dG &
            & * W_jj * alpha &
            & + p(iat) * cache%xtmp(jat) * dG * beta &
            & - p(jat) * (cache%xtmp(jat) - cache%xtmp(iat)) * dG * beta

         dtmp = (self%eta(izp) + self%kqeta(izp) &
            & * cache%qloc(iat) + sqrt2pi / radi)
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
      qlocacc_local(iat) = qlocacc_local(iat) + self%kqeta(izp) * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kqchi(izp) * beta
      cnacc_local(iat) = cnacc_local(iat) - sqrt2pi * dradi / (radi**2) * W_ii &
         & * cache%clist(kself) * alpha &
         & + v(iat) * self%kcnchi(izp) * beta

      ! Intrinsic capacitance
      dtmp = (self%eta(izp) + self%kqeta(izp) &
         & * cache%qloc(iat) + sqrt2pi / radi) * W_ii
      gradient_local(:, iat) = gradient_local(:, iat) + dtmp &
         & * dcdiag(:, iat) * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdiag(:, iat) * beta

      sigma_local(:, :) = sigma_local(:, :) + dtmp * dcdL(:, :, iat) &
         & * alpha &
         & + p(iat) * cache%xtmp(iat) * dcdL(:, :, iat) * beta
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

end module multicharge_model_eeqbc
