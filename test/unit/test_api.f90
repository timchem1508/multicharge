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

!> Unit tests for mchrg_hessian methods, per-quantity API routines, and legacy API
module test_api
   use mctc_env, only : wp, i8
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, &
      & test_failed, check
   use mctc_io_structure, only : structure_type
   use mctc_csrlist, only : csr_list, new_csr_list, distance_screening, &
      & sort_neighborlist, find_lower_start
   use mstore, only : get_structure
   use multicharge, only : mchrg_model_type, mchrg_cache, cache_container, &
      & mchrg_hessian, new_eeq2019_model, new_eeqbc2025_model, get_charges, &
      & get_charges_legacy, get_electrostatic_gradient, &
      & get_charge_derivatives, add_charge_gradient, add_charge_hessian, &
      & add_charge_hessian_legacy, get_electrostatic_hessian
   use multicharge_blas, only : gemv
   implicit none
   private

   public :: collect_api


   !> Tight tolerance for direct numerical comparisons
   real(wp), parameter :: thr = 1.0e3_wp * epsilon(1.0_wp)

   !> Tolerance for dense vs neighborlist comparisons
   real(wp), parameter :: thr1 = 1.0e5_wp * epsilon(1.0_wp)

   !> Neighborlist cutoff covering all pairs of small test molecules
   real(wp), parameter :: cutoff = 35.0_wp


contains


!> Collect all exported unit tests
subroutine collect_api(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("hessian-methods-electrostatic", test_hessian_methods_el), &
      & new_unittest("hessian-methods-external", test_hessian_methods_ext), &
      & new_unittest("api-cache-reuse", test_api_cache_reuse), &
      & new_unittest("api-charge-derivatives", test_api_charge_derivatives), &
      & new_unittest("api-electrostatic-hessian", test_api_el_hessian), &
      & new_unittest("api-charge-hessian", test_api_charge_hessian), &
      & new_unittest("api-legacy-eeq", test_api_legacy_eeq), &
      & new_unittest("api-legacy-eeqbc", test_api_legacy_eeqbc), &
      & new_unittest("api-legacy-pbc", test_api_legacy_pbc) &
      & ]

end subroutine collect_api


!> Build a sorted neighborlist (complete by default)
subroutine make_sorted_list(list, mol, error, lcutoff, complete)

   !> Sorted neighborlist
   type(csr_list), intent(out) :: list

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Neighborlist cutoff
   real(wp), intent(in) :: lcutoff

   !> Complete list flag (default .true.)
   logical, intent(in), optional :: complete

   type(distance_screening) :: screen
   logical :: lcomplete

   lcomplete = .true.
   if (present(complete)) lcomplete = complete
   call new_csr_list(list, screen, mol, error, cutoff=lcutoff, complete=lcomplete)
   if (allocated(error)) return

   call sort_neighborlist(list)

end subroutine make_sorted_list


!> Test mchrg_hessian expand, matvec, norm, and clear on electrostatic Hessian
subroutine test_hessian_methods_el(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(csr_list) :: list, half
   type(mchrg_hessian) :: sphess, hlhess
   real(wp) :: dsigmadL1(3, 3, 3, 3), dsigmadL2(3, 3, 3, 3), dsigmadL3(3, 3, 3, 3)
   integer :: ndim, iat, ic
   real(wp), allocatable :: refhess(:, :), dense(:, :), hdense(:, :)
   real(wp), allocatable :: xxyz(:, :), yxyz(:, :), xvec(:), yvec(:), yref(:)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call make_sorted_list(list, mol, error, cutoff, complete=.true.)
   if (allocated(error)) return

   call make_sorted_list(half, mol, error, cutoff, complete=.false.)
   if (allocated(error)) return

   ndim = 3 * mol%nat
   allocate(refhess(ndim, ndim), dense(ndim, ndim), hdense(ndim, ndim))
   allocate(xxyz(3, mol%nat), yxyz(3, mol%nat), xvec(ndim), yvec(ndim), &
      & yref(ndim))

   dsigmadL1 = 0.0_wp
   dsigmadL2 = 0.0_wp
   dsigmadL3 = 0.0_wp
   call get_electrostatic_hessian(model, mol, error, refhess, dsigmadL1)
   if (allocated(error)) return

   call get_electrostatic_hessian(model, mol, error, sphess, dsigmadL2, list)
   if (allocated(error)) return

   call get_electrostatic_hessian(model, mol, error, hlhess, dsigmadL3, list, half=half)
   if (allocated(error)) return

   if (any(abs(dsigmadL2 - dsigmadL1) > thr1) &
      & .or. any(abs(dsigmadL3 - dsigmadL1) > thr1)) then
      call test_failed(error, &
         & "Strain derivative of the virial on the list does not match")
      return
   end if

   call sphess%to_dense(dense)
   call hlhess%expand(hdense)
   if (any(abs(dense - refhess) > thr1) .or. any(abs(hdense - refhess) > thr1)) then
      call test_failed(error, "mchrg_hessian expand does not match dense Hessian")
      return
   end if

   ! Norm matches Frobenius norm of dense Hessian for both complete and half storage
   call check(error, sphess%norm(), norm2(dense), thr=thr)
   if (allocated(error)) return

   call check(error, hlhess%norm(), norm2(hdense), thr=thr)
   if (allocated(error)) return

   ! Matrix-vector product for both (3, nat) and (3*nat) with alpha and beta
   do iat = 1, mol%nat
      do ic = 1, 3
         xxyz(ic, iat) = sin(real(3 * iat + ic, wp))
      end do
   end do
   xvec = reshape(xxyz, [ndim])
   yref = 2.0_wp * matmul(dense, xvec) + 0.5_wp * xvec

   yxyz = xxyz
   call sphess%matvec(xxyz, yxyz, alpha=2.0_wp, beta=0.5_wp)
   if (any(abs(reshape(yxyz, [ndim]) - yref) > thr)) then
      call test_failed(error, "mchrg_hessian matvec (3, nat) does not match dense")
      return
   end if

   yvec = xvec
   call hlhess%matvec(xvec, yvec, alpha=2.0_wp, beta=0.5_wp)
   if (any(abs(yvec - yref) > thr)) then
      call test_failed(error, "mchrg_hessian matvec (3*nat) does not match dense")
      return
   end if

   call sphess%clear()
   if (allocated(sphess%list) .or. allocated(sphess%hesslist) &
      & .or. allocated(sphess%dlambda) .or. allocated(sphess%wvec)) then
      call test_failed(error, "mchrg_hessian clear did not release storage")
      return
   end if

end subroutine test_hessian_methods_el


!> Test mchrg_hessian expand, matvec, and norm on external Hessian with wvec
subroutine test_hessian_methods_ext(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(csr_list) :: list, half
   type(mchrg_hessian) :: sphess
   real(wp) :: dsigmadL1(3, 3, 3, 3), dsigmadL2(3, 3, 3, 3)
   integer :: ndim, iat, jat, ic
   integer(i8) :: hat, nfin
   real(wp), allocatable :: dfdq(:), d2fdq2(:, :), dfdrdq(:, :, :)
   real(wp), allocatable :: qval(:), rval(:, :), dense(:, :), refhess(:, :)
   real(wp), allocatable :: xvec(:), yvec(:), yref(:)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call make_sorted_list(list, mol, error, cutoff, complete=.true.)
   if (allocated(error)) return

   call make_sorted_list(half, mol, error, cutoff, complete=.false.)
   if (allocated(error)) return

   ndim = 3 * mol%nat
   allocate(dfdq(mol%nat), d2fdq2(mol%nat, mol%nat), dfdrdq(3, mol%nat, mol%nat))
   allocate(qval(size(list%nlat)), rval(3, size(list%nlat)), source=0.0_wp)
   allocate(dense(ndim, ndim), refhess(ndim, ndim), source=0.0_wp)
   allocate(xvec(ndim), yvec(ndim), yref(ndim))

   d2fdq2(:, :) = 0.0_wp
   dfdrdq(:, :, :) = 0.0_wp
   do iat = 1, mol%nat
      dfdq(iat) = 0.4_wp * cos(real(iat, wp))
      nfin = find_lower_start(list, iat) - 1_i8
      do hat = list%inl(iat), nfin
         jat = list%nlat(hat)
         qval(hat) = 0.1_wp / (1.0_wp + real(abs(iat - jat), wp))
         d2fdq2(jat, iat) = qval(hat)
         d2fdq2(iat, jat) = qval(hat)
      end do
      do hat = list%inl(iat), list%inl(iat + 1) - 1_i8
         jat = list%nlat(hat)
         rval(:, hat) = 0.05_wp * (mol%xyz(:, iat) - mol%xyz(:, jat))
         dfdrdq(:, iat, jat) = rval(:, hat)
      end do
   end do

   dsigmadL1 = 0.0_wp
   dsigmadL2 = 0.0_wp
   call add_charge_hessian(model, mol, error, dfdq, refhess, dsigmadL1, d2fdq2=d2fdq2, &
      & dfdrdq=dfdrdq)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, error, dfdq, sphess, dsigmadL2, list, &
      & d2fdq2=qval, d2fdq2_list=list, dfdrdq=rval, dfdrdq_list=list, half=half)
   if (allocated(error)) return

   if (any(abs(dsigmadL2 - dsigmadL1) > thr1)) then
      call test_failed(error, &
         & "Strain derivative of the virial on the list does not match")
      return
   end if

   call sphess%expand(dense)
   if (any(abs(dense - refhess) > thr1)) then
      call test_failed(error, "External half-list Hessian does not match dense")
      return
   end if

   ! Norm must include both weight*dlambda*dlambda^T and wvec terms
   call check(error, sphess%norm(), norm2(dense), thr=thr)
   if (allocated(error)) return

   do ic = 1, ndim
      xvec(ic) = cos(real(ic, wp))
   end do
   yref = matmul(dense, xvec)
   call sphess%matvec(xvec, yvec)
   if (any(abs(yvec - yref) > thr)) then
      call test_failed(error, "External Hessian matvec does not match dense")
      return
   end if

end subroutine test_hessian_methods_ext


!> Verify single cache reused across all 6 API routines without silent re-solves
subroutine test_api_cache_reuse(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   real(wp) :: dsigmadL1(3, 3, 3, 3), dsigmadL2(3, 3, 3, 3)
   real(wp) :: dsigmadL_ext1(3, 3, 3, 3), dsigmadL_ext2(3, 3, 3, 3)
   integer :: ndim, iat
   real(wp), allocatable :: q1(:), q2(:), e1(:), e2(:), dfdq(:)
   real(wp), allocatable :: g1(:, :), g2(:, :), gext1(:, :), gext2(:, :)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: h_el1(:, :), h_el2(:, :), h_ext1(:, :), h_ext2(:, :)
   real(wp) :: s1(3, 3), s2(3, 3), sext1(3, 3), sext2(3, 3)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   ndim = 3 * mol%nat
   allocate(q1(mol%nat), q2(mol%nat), e1(mol%nat), e2(mol%nat), dfdq(mol%nat))
   allocate(g1(3, mol%nat), g2(3, mol%nat), gext1(3, mol%nat), &
      & gext2(3, mol%nat))
   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat))
   allocate(h_el1(ndim, ndim), h_el2(ndim, ndim), h_ext1(ndim, ndim), &
      & h_ext2(ndim, ndim))

   do iat = 1, mol%nat
      dfdq(iat) = 0.3_wp * sin(real(iat, wp))
   end do

   ! Shared cache pipeline across all 6 API routines
   e1 = 0.0_wp
   g1 = 0.0_wp
   s1 = 0.0_wp
   gext1 = 0.0_wp
   sext1 = 0.0_wp
   h_ext1 = 0.0_wp
   dsigmadL_ext1 = 0.0_wp
   dsigmadL1 = 0.0_wp

   call get_charges(model, mol, error, q1, energy=e1, cache=cache)
   if (allocated(error)) return

   ! Second get_charges reuses cache without re-solving
   call get_charges(model, mol, error, q2, cache=cache)
   if (allocated(error)) return

   call get_electrostatic_gradient(model, mol, error, g1, s1, cache=cache)
   if (allocated(error)) return

   call get_charge_derivatives(model, mol, error, dqdr=dqdr, dqdL=dqdL, &
      & cache=cache)
   if (allocated(error)) return

   call add_charge_gradient(model, mol, error, dfdq, gext1, sext1, cache=cache)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, error, dfdq, h_ext1, dsigmadL_ext1, cache=cache)
   if (allocated(error)) return

   call get_electrostatic_hessian(model, mol, error, h_el1, dsigmadL1, cache=cache)
   if (allocated(error)) return

   ! Independent standalone calls as reference
   e2 = 0.0_wp
   g2 = 0.0_wp
   s2 = 0.0_wp
   gext2 = 0.0_wp
   sext2 = 0.0_wp
   h_ext2 = 0.0_wp
   dsigmadL_ext2 = 0.0_wp
   dsigmadL2 = 0.0_wp

   call get_electrostatic_gradient(model, mol, error, g2, s2, energy=e2)
   if (allocated(error)) return

   call gemv(dqdr, dfdq, gext2)
   call gemv(dqdL, dfdq, sext2)

   call add_charge_hessian(model, mol, error, dfdq, h_ext2, dsigmadL_ext2)
   if (allocated(error)) return

   call get_electrostatic_hessian(model, mol, error, h_el2, dsigmadL2)
   if (allocated(error)) return

   if (any(abs(dsigmadL1 - dsigmadL2) > thr1) &
      & .or. any(abs(dsigmadL_ext1 - dsigmadL_ext2) > thr1)) then
      call test_failed(error, "Cached strain derivatives disagree with standalone")
      return
   end if
   if (any(abs(q1 - q2) > thr) .or. any(abs(e1 - e2) > thr)) then
      call test_failed(error, "Cached charges or energy disagree with standalone")
      return
   end if
   if (any(abs(g1 - g2) > thr) .or. any(abs(s1 - s2) > thr)) then
      call test_failed(error, "Cached electrostatic gradient disagrees")
      return
   end if
   if (any(abs(gext1 - gext2) > thr) .or. any(abs(sext1 - sext2) > thr)) then
      call test_failed(error, "Cached add_charge_gradient disagrees with dqdr")
      return
   end if
   if (any(abs(h_ext1 - h_ext2) > thr) .or. any(abs(h_el1 - h_el2) > thr)) then
      call test_failed(error, "Cached Hessians disagree with standalone")
      return
   end if

end subroutine test_api_cache_reuse


!> Test get_charge_derivatives API routine (dense and neighborlist)
subroutine test_api_charge_derivatives(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(csr_list) :: list
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :), dqdL_list(:, :, :)
   real(wp), allocatable :: dqdrlist(:, :), dlambdadr(:, :)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call make_sorted_list(list, mol, error, cutoff)
   if (allocated(error)) return

   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & dqdL_list(3, 3, mol%nat))

   call get_charge_derivatives(model, mol, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return

   call get_charge_derivatives(model, mol, error, dqdL=dqdL_list, &
      & dqdrlist=dqdrlist, dlambdadr=dlambdadr, list=list)
   if (allocated(error)) return

   if (.not. allocated(dqdrlist) .or. .not. allocated(dlambdadr)) then
      call test_failed(error, "List get_charge_derivatives did not allocate outputs")
      return
   end if
   if (any(abs(dqdL_list - dqdL) > thr1)) then
      call test_failed(error, "List get_charge_derivatives dqdL disagrees with dense")
      return
   end if

end subroutine test_api_charge_derivatives


!> Test get_electrostatic_hessian API routine (dense, complete list, half list)
subroutine test_api_el_hessian(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(csr_list) :: list, half
   type(mchrg_hessian) :: sphess, hlhess
   integer :: ndim
   real(wp), allocatable :: h1(:, :), h2(:, :), h3(:, :), h4(:, :)
   real(wp), allocatable :: g1(:, :), g2(:, :)
   real(wp) :: dsigmadL1(3, 3, 3, 3), dsigmadL2(3, 3, 3, 3), dsigmadL3(3, 3, 3, 3)
   real(wp) :: dsigmadL4(3, 3, 3, 3)
   real(wp) :: s1(3, 3), s2(3, 3)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call make_sorted_list(list, mol, error, cutoff, complete=.true.)
   if (allocated(error)) return

   call make_sorted_list(half, mol, error, cutoff, complete=.false.)
   if (allocated(error)) return

   ndim = 3 * mol%nat
   allocate(h1(ndim, ndim), h2(ndim, ndim), h3(ndim, ndim), h4(ndim, ndim))
   allocate(g1(3, mol%nat), g2(3, mol%nat), source=0.0_wp)
   s1 = 0.0_wp
   s2 = 0.0_wp

   ! Dense with gradient
   call get_electrostatic_hessian(model, mol, error, h1, dsigmadL1, &
      & gradient=g1, sigma=s1)
   if (allocated(error)) return

   ! Dense without gradient, Hessian and strain derivative are overwritten
   h2 = 2.0_wp
   dsigmadL4 = 2.0_wp
   call get_electrostatic_hessian(model, mol, error, h2, dsigmadL4)
   if (allocated(error)) return

   ! Complete list
   dsigmadL2 = 2.0_wp
   call get_electrostatic_hessian(model, mol, error, sphess, dsigmadL2, list)
   if (allocated(error)) return

   ! Half list with gradient
   dsigmadL3 = 2.0_wp
   call get_electrostatic_hessian(model, mol, error, hlhess, dsigmadL3, list, &
      & half=half, gradient=g2, sigma=s2)
   if (allocated(error)) return

   call sphess%expand(h3)
   call hlhess%expand(h4)

   if (any(abs(h1 - h2) > thr) .or. any(abs(dsigmadL1 - dsigmadL4) > thr)) then
      call test_failed(error, "Dense Hessian with and without gradient disagree")
      return
   end if
   if (any(abs(h3 - h1) > thr1) .or. any(abs(h4 - h1) > thr1)) then
      call test_failed(error, "List API electrostatic Hessian disagrees with dense")
      return
   end if
   if (any(abs(dsigmadL2 - dsigmadL1) > thr1) &
      & .or. any(abs(dsigmadL3 - dsigmadL1) > thr1)) then
      call test_failed(error, "List API strain derivative disagrees with dense")
      return
   end if
   if (any(abs(g2 - g1) > thr1) .or. any(abs(s2 - s1) > thr1)) then
      call test_failed(error, "Half-list API gradient disagrees with dense")
      return
   end if

end subroutine test_api_el_hessian


!> Test add_charge_hessian API routine (dense, complete list, half list, cached & standalone)
subroutine test_api_charge_hessian(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache, hcache
   type(csr_list) :: list, half
   type(mchrg_hessian) :: sphess, hlhess
   integer :: ndim, iat
   real(wp) :: dsigmadL1(3, 3, 3, 3), dsigmadL2(3, 3, 3, 3), dsigmadL3(3, 3, 3, 3)
   real(wp) :: dsigmadL4(3, 3, 3, 3)
   real(wp), allocatable :: qvec(:), weights(:)
   real(wp), allocatable :: h1(:, :), h2(:, :), h3(:, :), h4(:, :)

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call make_sorted_list(list, mol, error, cutoff, complete=.true.)
   if (allocated(error)) return

   call make_sorted_list(half, mol, error, cutoff, complete=.false.)
   if (allocated(error)) return

   ndim = 3 * mol%nat
   allocate(qvec(mol%nat), weights(mol%nat))
   allocate(h1(ndim, ndim), h2(ndim, ndim), h3(ndim, ndim), h4(ndim, ndim))
   do iat = 1, mol%nat
      weights(iat) = 0.5_wp - 0.2_wp * sin(real(iat, wp))
   end do

   ! Standalone dense linear f(q) = w^T q (no cache, no d2fdq2/dfdrdq)
   h1(:, :) = 0.0_wp
   dsigmadL1 = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, h1, dsigmadL1)
   if (allocated(error)) return

   ! Cached dense add_charge_hessian (accumulates into non-zero arrays)
   h2(:, :) = 2.0_wp
   dsigmadL2 = 2.0_wp
   call get_charges(model, mol, error, qvec, cache=cache)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, error, weights, h2, dsigmadL2, cache)
   if (allocated(error)) return

   h2(:, :) = h2 - 2.0_wp
   dsigmadL2 = dsigmadL2 - 2.0_wp

   ! Standalone complete-list add_charge_hessian (replaces the strain derivative)
   dsigmadL3 = 2.0_wp
   call add_charge_hessian(model, mol, error, weights, sphess, dsigmadL3, list)
   if (allocated(error)) return

   call sphess%expand(h3)

   ! Cached half-list get_charges(list=half, cache=hcache) -> add_charge_hessian
   call get_charges(model, mol, error, qvec, list=half, cache=hcache)
   if (allocated(error)) return

   dsigmadL4 = 2.0_wp
   call add_charge_hessian(model, mol, error, weights, hlhess, dsigmadL4, list, &
      & cache=hcache, half=half)
   if (allocated(error)) return

   call hlhess%expand(h4)

   if (any(abs(dsigmadL2 - dsigmadL1) > thr1) &
      & .or. any(abs(dsigmadL3 - dsigmadL1) > thr1) &
      & .or. any(abs(dsigmadL4 - dsigmadL1) > thr1)) then
      call test_failed(error, "Strain derivatives of add_charge_hessian disagree")
      return
   end if
   if (any(abs(h1 - h2) > thr)) then
      call test_failed(error, "Standalone and cached add_charge_hessian disagree")
      return
   end if
   if (any(abs(h3 - h1) > thr1) .or. any(abs(h4 - h1) > thr1)) then
      call test_failed(error, "List add_charge_hessian disagrees with dense")
      return
   end if

end subroutine test_api_charge_hessian


!> Verify legacy grimme-lab HEAD API for EEQ model
subroutine test_api_legacy_eeq(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call check_legacy_api(error, mol, model)

end subroutine test_api_legacy_eeq


!> Verify legacy grimme-lab HEAD API for EEQBC model
subroutine test_api_legacy_eeqbc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "MB16-43", "05")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call check_legacy_api(error, mol, model)

end subroutine test_api_legacy_eeqbc


!> Verify legacy grimme-lab HEAD API for a 3D periodic system
subroutine test_api_legacy_pbc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call check_legacy_api(error, mol, model)

end subroutine test_api_legacy_pbc


!> Shared checker comparing legacy HEAD API against the new API
subroutine check_legacy_api(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(cache_container) :: lcache, lcache2
   type(mchrg_cache) :: ncache
   integer :: ndim, iat
   real(wp) :: dsigmadL(3, 3, 3, 3)
   real(wp), allocatable :: q_new(:), q_leg(:), q_leg2(:)
   real(wp), allocatable :: dqdr_new(:, :, :), dqdr_leg(:, :, :)
   real(wp), allocatable :: dqdL_new(:, :, :), dqdL_leg(:, :, :)
   real(wp), allocatable :: w1(:), w2(:)
   real(wp), allocatable :: h_new(:, :), h_leg(:, :), h_leg2(:, :)

   ndim = 3 * mol%nat
   allocate(q_new(mol%nat), q_leg(mol%nat), q_leg2(mol%nat))
   allocate(dqdr_new(3, mol%nat, mol%nat), dqdr_leg(3, mol%nat, mol%nat))
   allocate(dqdL_new(3, 3, mol%nat), dqdL_leg(3, 3, mol%nat))
   allocate(w1(mol%nat), w2(mol%nat))
   allocate(h_new(ndim, ndim), h_leg(ndim, ndim), h_leg2(ndim, ndim))

   do iat = 1, mol%nat
      w1(iat) = 0.7_wp - 0.3_wp * real(mod(3 * iat, 5), wp) / 4.0_wp
      w2(iat) = -0.2_wp + 0.4_wp * cos(real(iat, wp))
   end do

   ! New API reference
   call get_charges(model, mol, error, q_new, dqdr_new, dqdL_new, cache=ncache)
   if (allocated(error)) return

   h_new(:, :) = 0.0_wp
   dsigmadL(:, :, :, :) = 0.0_wp
   call add_charge_hessian(model, mol, error, w1, h_new, dsigmadL, ncache)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, error, w2, h_new, dsigmadL, ncache)
   if (allocated(error)) return

   ! Legacy generic dispatch (exact grimme-lab HEAD call pattern)
   call get_charges(model, mol, error, q_leg, dqdr_leg, dqdL_leg, lcache)
   if (allocated(error)) return

   h_leg(:, :) = 0.0_wp
   call add_charge_hessian(model, mol, error, w1, h_leg, lcache)
   if (allocated(error)) return

   ! Reuse the same cache_container with a second weight vector
   call add_charge_hessian(model, mol, error, w2, h_leg, lcache)
   if (allocated(error)) return

   ! Explicit *_legacy procedure names
   call get_charges_legacy(model, mol, error, q_leg2, cache=lcache2)
   if (allocated(error)) return

   h_leg2(:, :) = 0.0_wp
   call add_charge_hessian_legacy(model, mol, error, w1, h_leg2, lcache2)
   if (allocated(error)) return

   call add_charge_hessian_legacy(model, mol, error, w2, h_leg2, lcache2)
   if (allocated(error)) return

   if (any(abs(q_leg - q_new) > thr) .or. any(abs(q_leg2 - q_new) > thr)) then
      call test_failed(error, "Legacy get_charges charges disagree with new API")
      return
   end if
   if (any(abs(dqdr_leg - dqdr_new) > thr) .or. any(abs(dqdL_leg - dqdL_new) > thr)) then
      call test_failed(error, "Legacy get_charges derivatives disagree with new API")
      return
   end if
   if (any(abs(lcache%qvec(:mol%nat) - q_new) > thr) &
      & .or. any(abs(lcache%dqdr - dqdr_new) > thr)) then
      call test_failed(error, "Legacy cache_container fields disagree with new API")
      return
   end if
   if (any(abs(h_leg - h_new) > thr) .or. any(abs(h_leg2 - h_new) > thr)) then
      call test_failed(error, "Legacy add_charge_hessian disagrees with new API")
      return
   end if

end subroutine check_legacy_api


end module test_api
