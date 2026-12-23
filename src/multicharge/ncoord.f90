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

!> @file multicharge/ncoord.f90
!> Provides the coordination numbers and local charges of the charge models

!> Coordination numbers, local charges and their derivatives on neighborlists
module multicharge_ncoord
   use mctc_env, only : wp, i8
   use mctc_io, only : structure_type
   use mctc_ncoord, only : ncoord_type
   use mctc_csrlist, only : csr_list, find_lower_start, reduce_list, &
      & screening_type, sort_neighborlist
   use multicharge_linal, only : get_transposed_positions
   use multicharge_model_cache, only : mchrg_cache
   implicit none
   private

   public :: cn_screening, cn_mirror, get_local_charge, update_ncoord_list


   !> Screening by the counting functions of the CN and the local charges. A pair
   !> is kept if the derivative of one of them w.r.t. the distance exceeds the
   !> threshold within the cutoff of its coordination number.
   type, extends(screening_type) :: cn_screening

      !> Coordination number
      class(ncoord_type), allocatable :: ncoord

      !> Electronegativity weighted CN for local charge, only screened if allocated
      class(ncoord_type), allocatable :: ncoord_en
   contains

      !> Check if a pair of atoms has CN or local charge derivatives
      procedure :: check_pair => check_pair_cn

   end type cn_screening


   !> Threshold of the CN and local charge derivatives on the neighborlist below
   !> which their products in the partial derivatives and the Hessian are skipped
   real(wp), parameter :: cnthr = epsilon(1.0_wp)**2

   !> Sign of a mirrored CN derivative, dCN_i/dR_j = -dCN_j/dR_i for the
   !> symmetric erf count without CN cap. The EN-weighted count of the local
   !> charges is antisymmetric, its mirrored derivative keeps the sign.
   real(wp), parameter :: cn_mirror = -1.0_wp


contains


!> Include a pair of atoms if the derivative of its contribution to the CN or to
!> the local charge exceeds the screening threshold
subroutine check_pair_cn(self, mol, iatom, jatom, r2, include)

   !> Counting function screening instance
   class(cn_screening), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Index of the first atom
   integer, intent(in) :: iatom

   !> Index of the second atom
   integer, intent(in) :: jatom

   !> Squared distance between the two atoms
   real(wp), intent(in) :: r2

   !> Return true if the pair should be included
   logical, intent(out) :: include

   integer :: izp, jzp
   real(wp) :: r1

   izp = mol%id(iatom)
   jzp = mol%id(jatom)
   r1 = sqrt(r2)

   include = .false.
   if (r2 <= self%ncoord%cutoff**2) then
      include = abs(self%ncoord%get_en_factor(izp, jzp) &
         & * self%ncoord%ncoord_dcount(izp, jzp, r1)) > self%thresh
   end if
   if (include .or. .not. allocated(self%ncoord_en)) return

   if (r2 <= self%ncoord_en%cutoff**2) then
      include = abs(self%ncoord_en%get_en_factor(izp, jzp) &
         & * self%ncoord_en%ncoord_dcount(izp, jzp, r1)) > self%thresh
   end if

end subroutine check_pair_cn


!> Local charges from the electronegativity weighted CN
subroutine get_local_charge(ncoord_en, mol, trans, qloc, dqlocdr, dqlocdL, &
   & list, dqlocdrlist)

   !> Electronegativity weighted CN, the total charge is distributed equally
   !> if not allocated
   class(ncoord_type), allocatable, intent(in) :: ncoord_en

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Local atomic partial charges
   real(wp), intent(out) :: qloc(:)

   !> Optional derivative of local atomic partial charges w.r.t. atomic positions
   real(wp), intent(out), optional :: dqlocdr(:, :, :)

   !> Optional derivative of local atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out), optional :: dqlocdL(:, :, :)

   !> Multicharge neighborlist type
   type(csr_list), intent(in), optional :: list

   !> Optional derivative of local charges w.r.t. positions on the list
   real(wp), intent(out), optional :: dqlocdrlist(:, :)

   qloc = 0.0_wp
   if (present(dqlocdr) .and. present(dqlocdL)) then
      dqlocdr = 0.0_wp
      dqlocdL = 0.0_wp
   end if
   if (present(list) .and. present(dqlocdrlist) .and. present(dqlocdL)) then
      dqlocdrlist = 0.0_wp
      dqlocdL = 0.0_wp
   end if
   ! Get the electronegativity weighted CN for local charge
   if (allocated(ncoord_en)) then
      call ncoord_en%get_coordination_number(mol, trans, qloc, &
         & dcndr=dqlocdr, dcndrlist=dqlocdrlist, dcndL=dqlocdL, list=list)
   end if

   ! Distribute the total charge equally
   qloc = qloc + mol%charge / real(mol%nat, wp)

end subroutine get_local_charge


!> Coordination numbers and local charges on a sorted neighborlist
subroutine update_ncoord_list(ncoord, ncoord_en, mol, cache, trans, deriv, list)

   !> Coordination number
   class(ncoord_type), intent(in) :: ncoord

   !> Electronegativity weighted CN for local charge
   class(ncoord_type), allocatable, intent(in) :: ncoord_en

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Flag for the position and strain derivatives
   logical, intent(in) :: deriv

   !> Sorted neighborlist, half or complete, holds the pair arrays of the cache
   type(csr_list), intent(in) :: list

   type(cn_screening) :: screen
   integer(i8) :: nnz

   ! Derivatives of a previous update may belong to another list, the transposed
   ! positions on the complete list are formed on first use
   if (allocated(cache%dcndrlist)) deallocate(cache%dcndrlist)
   if (allocated(cache%dqlocdrlist)) deallocate(cache%dqlocdrlist)
   if (allocated(cache%cnlist)) deallocate(cache%cnlist)
   if (allocated(cache%tpos)) deallocate(cache%tpos)
   cache%hinl = list%inl

   if (deriv) then
      ! The derivatives decay much faster than the pair distances of the list
      screen%thresh = cnthr
      allocate(screen%ncoord, source=ncoord)
      if (allocated(ncoord_en)) allocate(screen%ncoord_en, source=ncoord_en)
      allocate(cache%cnlist)
      call reduce_list(list, screen, mol, cache%cnlist)
      call sort_neighborlist(cache%cnlist)

      nnz = size(cache%cnlist%nlat, kind=i8)
      allocate(cache%dcndrlist(3, nnz), cache%dqlocdrlist(3, nnz))
      call ncoord%get_coordination_number(mol, trans, cache%cn, &
         & dcndL=cache%dcndL, list=cache%cnlist, dcndrlist=cache%dcndrlist)
      call get_local_charge(ncoord_en, mol, trans, cache%qloc, dqlocdL=cache%dqlocdL, &
         & list=cache%cnlist, dqlocdrlist=cache%dqlocdrlist)
      if (.not. list%complete) call mirror_cn_derivs(cache%cnlist, &
         & cache%dcndrlist, cache%dqlocdrlist)
   else
      call ncoord%get_coordination_number(mol, trans, cache%cn, list=list)
      call get_local_charge(ncoord_en, mol, trans, cache%qloc, list=list)
   end if

end subroutine update_ncoord_list


!> Complete the rows of the CN and local charge derivatives on a half list
subroutine mirror_cn_derivs(list, dcndrlist, dqlocdrlist)

   !> Sorted half neighborlist, replaced by its complete pattern without images
   type(csr_list), intent(inout) :: list

   !> CN derivatives on the list
   real(wp), allocatable, intent(inout) :: dcndrlist(:, :)

   !> Local charge derivatives on the list
   real(wp), allocatable, intent(inout) :: dqlocdrlist(:, :)

   type(csr_list) :: full
   integer :: iat
   integer(i8) :: kat, hat, tat
   integer(i8), allocatable :: tpos(:)
   real(wp), allocatable :: dcn(:, :), dqloc(:, :)

   call list%get_complete_pattern(full)
   call get_transposed_positions(full, tpos)
   allocate(dcn(3, size(full%nlat, kind=i8)), dqloc(3, size(full%nlat, kind=i8)))

   ! The upper triangle of each row holds the entries of the half list
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(list, full, tpos, dcndrlist, dqlocdrlist, dcn, dqloc) &
   !$omp private(iat, kat, hat, tat)
   do iat = 1, size(full%inl) - 1
      kat = full%inl(iat)
      hat = list%inl(iat)
      dcn(:, kat) = dcndrlist(:, hat)
      dqloc(:, kat) = dqlocdrlist(:, hat)
      do kat = full%inl(iat) + 1, find_lower_start(full, iat) - 1
         hat = kat - full%inl(iat) + list%inl(iat)
         tat = tpos(kat)
         dcn(:, kat) = dcndrlist(:, hat)
         dcn(:, tat) = cn_mirror * dcndrlist(:, hat)
         dqloc(:, kat) = dqlocdrlist(:, hat)
         dqloc(:, tat) = dqlocdrlist(:, hat)
      end do
   end do
   !$omp end parallel do

   call move_alloc(dcn, dcndrlist)
   call move_alloc(dqloc, dqlocdrlist)
   list = full

end subroutine mirror_cn_derivs


end module multicharge_ncoord
