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

!> @file multicharge/hessian.f90
!> Provides the compressed nuclear Hessian type and shared Hessian kernels

!> Compressed nuclear Hessian container, operations, and shared pair kernels
module multicharge_hessian
   use mctc_env, only : wp, i8
   use mctc_io_constants, only : pi
   use mctc_io_math, only : outerprod
   use mctc_csrlist, only : csr_list, find_lower_start
   implicit none
   private

   public :: mchrg_hessian, new_hessian_blocks, hess_index
   public :: coulomb_kernel, radial_hessian, add_pair_hessian, add_pair_block, &
      & add_radial_strain, expand_strain


   !> Molecular nuclear Hessian in compressed storage on a sorted list
   type :: mchrg_hessian

      !> Sorted list of the blocks, the half list of the update or the complete list
      type(csr_list), allocatable :: list

      !> Hessian blocks on the upper triangle of the list, the entry of atom j >= i
      !> in the row of atom i holds the block (j, i)
      real(wp), allocatable :: hesslist(:, :, :)

      !> Position derivatives of the Lagrange multiplier
      real(wp), allocatable :: dlambda(:, :)

      !> Second factor of the charge constraint term of an external function
      real(wp), allocatable :: wvec(:, :)

      !> Weight of the charge constraint term
      real(wp) :: weight = 0.0_wp
   contains

      !> Allocate zero blocks on the upper triangle of a sorted list
      procedure :: init => init_hessian_blocks

      !> Expand the compressed Hessian into dense (3*nat, 3*nat) storage
      procedure :: expand => expand_hessian

      !> Alias for expanding into dense storage
      procedure :: to_dense => expand_hessian

      !> Matrix-vector product for (3, nat) arrays
      procedure, private :: matvec_xyz

      !> Matrix-vector product for flattened (3*nat) vectors
      procedure, private :: matvec_vec

      !> Matrix-vector product y = alpha * H * x + beta * y in O(nnz)
      generic :: matvec => matvec_xyz, matvec_vec

      !> Frobenius norm of the full Hessian including rank-1/rank-2 constraint terms
      procedure :: norm => norm_hessian

      !> Release all allocated storage and reset metadata
      procedure :: clear => clear_hessian

   end type mchrg_hessian


   !> Square root of pi
   real(wp), parameter :: sqrtpi = sqrt(pi)


contains


!> Allocate the zero blocks of a compressed Hessian on the upper triangle of its list
subroutine init_hessian_blocks(self, list)

   !> Molecular nuclear Hessian in compressed storage
   class(mchrg_hessian), intent(inout) :: self

   !> Sorted list of the blocks, absent to keep the list of the Hessian
   type(csr_list), intent(in), optional :: list

   if (present(list)) self%list = list
   if (allocated(self%hesslist)) deallocate(self%hesslist)
   allocate(self%hesslist(3, 3, size(self%list%nlat, kind=i8)), source=0.0_wp)

end subroutine init_hessian_blocks


!> Free constructor wrapper matching the previous new_hessian_blocks interface
subroutine new_hessian_blocks(hessian, list)

   !> Molecular nuclear Hessian in compressed storage
   type(mchrg_hessian), intent(inout) :: hessian

   !> Sorted list of the blocks, absent to keep the list of the Hessian
   type(csr_list), intent(in), optional :: list

   call hessian%init(list)

end subroutine new_hessian_blocks


!> Release all allocated storage of a compressed Hessian
subroutine clear_hessian(self)

   !> Molecular nuclear Hessian in compressed storage
   class(mchrg_hessian), intent(inout) :: self

   if (allocated(self%list)) deallocate(self%list)
   if (allocated(self%hesslist)) deallocate(self%hesslist)
   if (allocated(self%dlambda)) deallocate(self%dlambda)
   if (allocated(self%wvec)) deallocate(self%wvec)
   self%weight = 0.0_wp

end subroutine clear_hessian


!> Expand the compressed Hessian into dense (3*nat, 3*nat) storage
subroutine expand_hessian(self, dense)

   !> Molecular nuclear Hessian in compressed storage
   class(mchrg_hessian), intent(in) :: self

   !> Dense Hessian matrix of shape (3*nat, 3*nat)
   real(wp), intent(out) :: dense(:, :)

   integer :: nat, xat, yat, ic, ii, jj
   integer(i8) :: hat, nfin
   logical :: has_w

   dense(:, :) = 0.0_wp
   if (.not. allocated(self%list)) return
   nat = size(self%list%inl) - 1

   if (allocated(self%dlambda)) then
      has_w = allocated(self%wvec)
      !$omp parallel do default(none) schedule(runtime) &
      !$omp shared(nat, self, dense, has_w) private(xat, yat, ic, ii, jj)
      do xat = 1, nat
         ii = 3 * (xat - 1)
         do yat = 1, nat
            jj = 3 * (yat - 1)
            do ic = 1, 3
               dense(jj + 1:jj + 3, ii + ic) = self%weight &
                  & * self%dlambda(ic, xat) * self%dlambda(:, yat)
               if (has_w) then
                  dense(jj + 1:jj + 3, ii + ic) = dense(jj + 1:jj + 3, ii + ic) &
                     & - self%wvec(ic, xat) * self%dlambda(:, yat) &
                     & - self%dlambda(ic, xat) * self%wvec(:, yat)
               end if
            end do
         end do
      end do
      !$omp end parallel do
   end if

   if (.not. allocated(self%hesslist)) return

   do xat = 1, nat
      ii = 3 * (xat - 1)
      nfin = find_lower_start(self%list, xat) - 1_i8
      do hat = self%list%inl(xat), nfin
         jj = 3 * (self%list%nlat(hat) - 1)
         dense(jj + 1:jj + 3, ii + 1:ii + 3) = &
            & dense(jj + 1:jj + 3, ii + 1:ii + 3) + self%hesslist(:, :, hat)
         if (jj == ii) cycle
         dense(ii + 1:ii + 3, jj + 1:jj + 3) = &
            & dense(ii + 1:ii + 3, jj + 1:jj + 3) &
            & + transpose(self%hesslist(:, :, hat))
      end do
   end do

end subroutine expand_hessian


!> Matrix-vector product y = alpha * H * x + beta * y for (3, nat) arrays
subroutine matvec_xyz(self, x, y, alpha, beta)

   !> Molecular nuclear Hessian in compressed storage
   class(mchrg_hessian), intent(in) :: self

   !> Input displacement array of shape (3, nat)
   real(wp), intent(in) :: x(:, :)

   !> Output array of shape (3, nat)
   real(wp), intent(inout) :: y(:, :)

   !> Optional scaling factor for H * x, defaults to 1.0
   real(wp), intent(in), optional :: alpha

   !> Optional scaling factor for existing y, defaults to 0.0
   real(wp), intent(in), optional :: beta

   integer :: nat, iat, jat
   integer(i8) :: hat, nfin
   real(wp) :: alp, bet, slam, sw, hx(3), blk(3, 3)
   real(wp), allocatable :: y_local(:, :)

   alp = 1.0_wp
   if (present(alpha)) alp = alpha
   bet = 0.0_wp
   if (present(beta)) bet = beta

   if (bet == 0.0_wp) then
      y(:, :) = 0.0_wp
   else if (bet /= 1.0_wp) then
      y(:, :) = bet * y
   end if

   if (.not. allocated(self%list)) return
   nat = size(self%list%inl) - 1

   if (allocated(self%hesslist)) then
      !$omp parallel default(none) &
      !$omp shared(nat, self, x, alp, y) &
      !$omp private(iat, jat, hat, nfin, hx, blk, y_local)
      allocate(y_local(3, nat), source=0.0_wp)
      !$omp do schedule(runtime)
      do iat = 1, nat
         nfin = find_lower_start(self%list, iat) - 1_i8
         do hat = self%list%inl(iat), nfin
            jat = self%list%nlat(hat)
            blk(:, :) = self%hesslist(:, :, hat)
            hx(:) = matmul(blk, x(:, iat))
            y_local(:, jat) = y_local(:, jat) + alp * hx
            if (jat /= iat) then
               hx(:) = matmul(transpose(blk), x(:, jat))
               y_local(:, iat) = y_local(:, iat) + alp * hx
            end if
         end do
      end do
      !$omp end do
      !$omp critical (matvec_xyz_)
      y(:, :) = y + y_local
      !$omp end critical (matvec_xyz_)
      deallocate(y_local)
      !$omp end parallel
   end if

   if (allocated(self%dlambda)) then
      slam = sum(self%dlambda * x)
      y(:, :) = y + (alp * self%weight * slam) * self%dlambda
      if (allocated(self%wvec)) then
         sw = sum(self%wvec * x)
         y(:, :) = y - (alp * slam) * self%wvec - (alp * sw) * self%dlambda
      end if
   end if

end subroutine matvec_xyz


!> Matrix-vector product y = alpha * H * x + beta * y for flattened (3*nat) vectors
subroutine matvec_vec(self, x, y, alpha, beta)

   !> Molecular nuclear Hessian in compressed storage
   class(mchrg_hessian), intent(in) :: self

   !> Input displacement vector of length 3*nat
   real(wp), intent(in), contiguous, target :: x(:)

   !> Output vector of length 3*nat
   real(wp), intent(inout), contiguous, target :: y(:)

   !> Optional scaling factor for H * x, defaults to 1.0
   real(wp), intent(in), optional :: alpha

   !> Optional scaling factor for existing y, defaults to 0.0
   real(wp), intent(in), optional :: beta

   integer :: nat
   real(wp), pointer :: x_xyz(:, :), y_xyz(:, :)

   nat = size(x) / 3
   x_xyz(1:3, 1:nat) => x
   y_xyz(1:3, 1:nat) => y
   call self%matvec_xyz(x_xyz, y_xyz, alpha=alpha, beta=beta)

end subroutine matvec_vec


!> Frobenius norm of the full Hessian including rank-1 and rank-2 constraint terms
function norm_hessian(self) result(hnorm)

   !> Molecular nuclear Hessian in compressed storage
   class(mchrg_hessian), intent(in) :: self

   !> Frobenius norm
   real(wp) :: hnorm

   integer :: nat, iat, jat, ic
   integer(i8) :: hat, nfin
   real(wp) :: hnorm2, dnorm2, wnorm2, dwdot, fac
   real(wp) :: cblk(3, 3), hblk(3, 3)
   logical :: has_lam, has_w

   hnorm = 0.0_wp
   if (.not. allocated(self%list)) return
   nat = size(self%list%inl) - 1

   has_lam = allocated(self%dlambda)
   has_w = has_lam .and. allocated(self%wvec)

   hnorm2 = 0.0_wp
   if (has_lam) then
      dnorm2 = sum(self%dlambda**2)
      if (has_w) then
         wnorm2 = sum(self%wvec**2)
         dwdot = sum(self%dlambda * self%wvec)
         hnorm2 = self%weight**2 * dnorm2**2 + 2.0_wp * dnorm2 * wnorm2 &
            & + 2.0_wp * dwdot**2 - 4.0_wp * self%weight * dnorm2 * dwdot
      else
         hnorm2 = self%weight**2 * dnorm2**2
      end if
   end if

   if (allocated(self%hesslist)) then
      !$omp parallel do default(none) schedule(runtime) reduction(+:hnorm2) &
      !$omp shared(nat, self, has_lam, has_w) &
      !$omp private(iat, jat, ic, hat, nfin, fac, cblk, hblk)
      do iat = 1, nat
         nfin = find_lower_start(self%list, iat) - 1_i8
         do hat = self%list%inl(iat), nfin
            jat = self%list%nlat(hat)
            fac = merge(1.0_wp, 2.0_wp, jat == iat)
            if (has_lam) then
               do ic = 1, 3
                  cblk(:, ic) = self%weight * self%dlambda(ic, iat) &
                     & * self%dlambda(:, jat)
                  if (has_w) then
                     cblk(:, ic) = cblk(:, ic) &
                        & - self%wvec(ic, iat) * self%dlambda(:, jat) &
                        & - self%dlambda(ic, iat) * self%wvec(:, jat)
                  end if
               end do
               hblk(:, :) = self%hesslist(:, :, hat) + cblk
               hnorm2 = hnorm2 + fac * (sum(hblk**2) - sum(cblk**2))
            else
               hnorm2 = hnorm2 + fac * sum(self%hesslist(:, :, hat)**2)
            end if
         end do
      end do
      !$omp end parallel do
   end if

   hnorm = sqrt(max(hnorm2, 0.0_wp))

end function norm_hessian


!> Position of a symmetric-matrix element in packed lower-triangle storage
elemental function hess_index(idx, jdx) result(ij)

   !> Row index
   integer, intent(in) :: idx

   !> Column index
   integer, intent(in) :: jdx

   !> Position in the packed lower triangle
   integer :: ij

   ij = max(idx, jdx) * (max(idx, jdx) - 1) / 2 + min(idx, jdx)

end function hess_index


!> Gaussian Coulomb kernel and its first and second radial derivatives
pure subroutine coulomb_kernel(r, gam, val, dr, drr)

   !> Interatomic distance
   real(wp), intent(in) :: r

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Kernel value
   real(wp), intent(out) :: val

   !> First derivative w.r.t. distance
   real(wp), intent(out) :: dr

   !> Second derivative w.r.t. distance
   real(wp), intent(out) :: drr

   real(wp) :: inv_r, erfval, ex

   inv_r = 1.0_wp / r
   erfval = erf(gam * r)
   ex = (2.0_wp / sqrt(pi)) * exp(-(gam * r)**2)
   val = erfval * inv_r
   dr = (gam * ex - val) * inv_r
   drr = -2.0_wp * (gam**3 * ex + dr * inv_r)

end subroutine coulomb_kernel


!> Cartesian curvature of a radial kernel
pure function radial_hessian(vec, dr, drr) result(box)

   !> Interatomic displacement vector
   real(wp), intent(in) :: vec(3)

   !> First radial derivative
   real(wp), intent(in) :: dr

   !> Second radial derivative
   real(wp), intent(in) :: drr

   !> Cartesian curvature block
   real(wp) :: box(3, 3)

   real(wp) :: inv_r, d1, u(3)
   integer :: ic

   inv_r = 1.0_wp / norm2(vec)
   d1 = dr * inv_r
   u = vec * inv_r
   box = (drr - d1) * outerprod(u, u)
   do ic = 1, 3
      box(ic, ic) = box(ic, ic) + d1
   end do

end function radial_hessian


!> Add the Cartesian blocks of a radial pair term (vec = R_i - R_j - T)
subroutine add_pair_hessian(iat, jat, vec, dr, drr, hessian, diagonal)

   !> First atom index
   integer, intent(in) :: iat

   !> Second atom index
   integer, intent(in) :: jat

   !> Interatomic displacement vector
   real(wp), intent(in) :: vec(3)

   !> First radial derivative
   real(wp), intent(in) :: dr

   !> Second radial derivative
   real(wp), intent(in) :: drr

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   !> Optional diagonal block accumulator
   real(wp), intent(inout), optional :: diagonal(:, :, :)

   call add_pair_block(iat, jat, radial_hessian(vec, dr, drr), hessian, diagonal)

end subroutine add_pair_hessian


!> Scatter a pair curvature after summing its periodic images
subroutine add_pair_block(iat, jat, box, hessian, diagonal)

   !> First atom index
   integer, intent(in) :: iat

   !> Second atom index
   integer, intent(in) :: jat

   !> Pair curvature block
   real(wp), intent(in) :: box(3, 3)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   !> Separate diagonal accumulator for pair-parallel callers. Each off-diagonal
   !> block must have a unique owner; only this O(N) array then needs reduction.
   real(wp), intent(inout), optional :: diagonal(:, :, :)

   integer :: ii, jj

   ii = 3 * (iat - 1) + 1
   jj = 3 * (jat - 1) + 1
   if (present(diagonal)) then
      diagonal(:, :, iat) = diagonal(:, :, iat) + box
      diagonal(:, :, jat) = diagonal(:, :, jat) + box
   else
      hessian(ii:ii + 2, ii:ii + 2) = hessian(ii:ii + 2, ii:ii + 2) + box
      hessian(jj:jj + 2, jj:jj + 2) = hessian(jj:jj + 2, jj:jj + 2) + box
   end if
   hessian(ii:ii + 2, jj:jj + 2) = hessian(ii:ii + 2, jj:jj + 2) - box
   hessian(jj:jj + 2, ii:ii + 2) = hessian(jj:jj + 2, ii:ii + 2) - box

end subroutine add_pair_block


!> Accumulate the strain curvature of a radial kernel. With x -> (1 + eps) x every
!> pair contributes h v_a v_b v_c v_d + g (delta_ac v_b v_d + delta_bc v_a v_d), where
!> g = dr/r and h = (drr - g)/r^2. Sum the symmetric parts over all pairs first.
pure subroutine add_radial_strain(vec, dr, drr, virial, quartic)

   !> Interatomic displacement vector
   real(wp), intent(in) :: vec(3)

   !> First radial derivative
   real(wp), intent(in) :: dr

   !> Second radial derivative
   real(wp), intent(in) :: drr

   !> Sum of g v_a v_b, compressed to the pairs 11, 22, 33, 12, 13, 23
   real(wp), intent(inout) :: virial(6)

   !> Sum of h v_a v_b v_c v_d, compressed to the same pairs
   real(wp), intent(inout) :: quartic(6, 6)

   integer :: ij
   real(wp) :: r2, g, h, vv(6)

   r2 = dot_product(vec, vec)
   g = dr / sqrt(r2)
   h = (drr - g) / r2
   vv(:) = [vec(1)**2, vec(2)**2, vec(3)**2, vec(1)*vec(2), vec(1)*vec(3), vec(2)*vec(3)]
   virial(:) = virial + g * vv
   do ij = 1, 6
      quartic(:, ij) = quartic(:, ij) + (h * vv(ij)) * vv
   end do

end subroutine add_radial_strain


!> Expand the accumulated radial terms to the full second strain derivative
pure subroutine expand_strain(virial, quartic, elst)

   !> Sum of g v_a v_b from add_radial_strain
   real(wp), intent(in) :: virial(6)

   !> Sum of h v_a v_b v_c v_d from add_radial_strain
   real(wp), intent(in) :: quartic(6, 6)

   !> Second strain derivative, element (a, b, c, d) belongs to eps_ab and eps_cd
   real(wp), intent(inout) :: elst(:, :, :, :)

   integer, parameter :: map(3, 3) = reshape([1, 4, 5, 4, 2, 6, 5, 6, 3], [3, 3])
   integer :: ia, ib, ic, id

   do id = 1, 3
      do ic = 1, 3
         do ib = 1, 3
            do ia = 1, 3
               elst(ia, ib, ic, id) = elst(ia, ib, ic, id) &
                  & + quartic(map(ia, ib), map(ic, id))
            end do
         end do
         elst(ic, :, ic, id) = elst(ic, :, ic, id) + virial(map(:, id))
         elst(:, ic, ic, id) = elst(:, ic, ic, id) + virial(map(:, id))
      end do
   end do

end subroutine expand_strain


end module multicharge_hessian
