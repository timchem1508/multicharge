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

!> @file multicharge/ewald/pbc3d.f90
!> Reciprocal-space kernels for 3D periodic Ewald summation

!> Reciprocal-space weights, potentials, derivatives, and Hessians for 3D Ewald
module multicharge_ewald_pbc3d
   use mctc_env, only : wp
   use mctc_io_constants, only : pi
   use mctc_io_math, only : outerprod
   implicit none
   private

   public :: get_rec_weights, get_amat_rec_3d, get_damat_rec_3d, get_hess_rec_3d
   public :: add_strain_hess_rec_3d, get_rec_term_3d

   real(wp), parameter :: unity(3, 3) = reshape([ &
      & 1.0_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 1.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 1.0_wp], [3, 3])


contains


!> Reciprocal-space factors independent of the atom pair for half-space vectors.
!> In full G /= 0 space each vector has weight (4*pi / vol) * exp(-G^2/(4*alpha^2)) / G^2;
!> here fac = 8*pi / vol doubles each entry for its +G/-G antipodal pair.
!> Prepare once per evaluation, requesting only the tensors needed by the caller.
pure subroutine get_rec_weights(vol, alpha, trans, weight, strain, hess)

   !> Unit cell volume
   real(wp), intent(in) :: vol

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Optional reciprocal-space scalar weights
   real(wp), allocatable, intent(out), optional :: weight(:)

   !> Optional reciprocal-space strain tensors
   real(wp), allocatable, intent(out), optional :: strain(:, :, :)

   !> Optional reciprocal-space Hessian tensors
   real(wp), allocatable, intent(out), optional :: hess(:, :, :)

   integer :: itr, nrec
   real(wp) :: g2, inv_g2, inv_alp2, fac, w, vec(3), gg(3, 3)

   nrec = size(trans, 2)
   ! Factor for the halved reciprocal-space term
   fac = 8.0_wp * pi / vol
   inv_alp2 = 1.0_wp / alpha**2
   if (present(weight)) allocate(weight(nrec), source=0.0_wp)
   if (present(strain)) allocate(strain(3, 3, nrec), source=0.0_wp)
   if (present(hess)) allocate(hess(3, 3, nrec), source=0.0_wp)

   do itr = 1, nrec
      vec = trans(:, itr)
      g2 = dot_product(vec, vec)
      inv_g2 = 1.0_wp / g2
      w = fac * exp(-0.25_wp * g2 * inv_alp2) * inv_g2
      if (present(weight)) weight(itr) = w
      if (present(strain) .or. present(hess)) then
         gg = outerprod(vec, vec)
         if (present(strain)) then
            strain(:, :, itr) = w * ((2.0_wp * inv_g2 + 0.5_wp * inv_alp2) &
               & * gg - unity)
         end if
         if (present(hess)) then
            hess(:, :, itr) = -w * gg
         end if
      end if
   end do

end subroutine get_rec_weights


!> Reciprocal-space contribution to the Coulomb matrix for 3D Ewald
pure subroutine get_amat_rec_3d(rij, trans, weight, amat)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Reciprocal-space weights
   real(wp), intent(in) :: weight(:)

   !> Reciprocal-space Coulomb matrix element contribution
   real(wp), intent(out) :: amat

   integer :: itr

   amat = 0.0_wp
   do itr = 1, size(trans, 2)
      amat = amat + weight(itr) * cos(dot_product(rij, trans(:, itr)))
   end do

end subroutine get_amat_rec_3d


!> Reciprocal-space Ewald derivatives of the Coulomb matrix for 3D periodicity
pure subroutine get_damat_rec_3d(rij, trans, weight, strain, dg, ds)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Reciprocal-space weights
   real(wp), intent(in) :: weight(:)

   !> Reciprocal-space strain tensors
   real(wp), intent(in) :: strain(:, :, :)

   !> Position derivative contribution
   real(wp), intent(out) :: dg(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: ds(3, 3)

   integer :: itr
   real(wp) :: gv

   dg(:) = 0.0_wp
   ds(:, :) = 0.0_wp
   do itr = 1, size(trans, 2)
      gv = dot_product(rij, trans(:, itr))
      dg(:) = dg - weight(itr) * sin(gv) * trans(:, itr)
      ds(:, :) = ds + cos(gv) * strain(:, :, itr)
   end do

end subroutine get_damat_rec_3d


!> Reciprocal-space pair Hessian block for 3D Ewald
pure subroutine get_hess_rec_3d(rij, trans, hess, rbox)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Precomputed reciprocal-space Hessian tensors (-weight * G (x) G)
   real(wp), intent(in) :: hess(:, :, :)

   !> Reciprocal-space Hessian block
   real(wp), intent(out) :: rbox(3, 3)

   integer :: itr

   rbox = 0.0_wp
   do itr = 1, size(trans, 2)
      rbox = rbox + cos(dot_product(rij, trans(:, itr))) * hess(:, :, itr)
   end do

end subroutine get_hess_rec_3d


!> Second strain derivative of the reciprocal energy sum_ij left_i A_ij right_j.
!> Only cos(G.r_ij) depends on the pair, hence the pair sum factorizes into
!> structure factors and the strain tensors are evaluated once for each vector.
subroutine add_strain_hess_rec_3d(xyz, vol, alpha, trans, left, right, dsigmadL)

   !> Cartesian coordinates of all atoms
   real(wp), intent(in) :: xyz(:, :)

   !> Unit cell volume
   real(wp), intent(in) :: vol

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Left atomic weights
   real(wp), intent(in) :: left(:)

   !> Right atomic weights
   real(wp), intent(in) :: right(:)

   !> Strain derivative dsigma_ab/deps_cd of the virial as element (a, b, c, d)
   real(wp), intent(inout) :: dsigmadL(:, :, :, :)

   integer :: iat, itr, ia, ib, ic, id
   real(wp) :: vec(3), g2, inv_g2, inv_alp2, afac, fac, weight, gv, cgv, sgv
   real(wp) :: lcos, lsin, rcos, rsin, gg(3, 3), strain(3, 3), tmp
   real(wp) :: dsigmadL_local(3, 3, 3, 3)

   fac = 8.0_wp * pi / vol
   inv_alp2 = 1.0_wp / alpha**2
   dsigmadL_local(:, :, :, :) = 0.0_wp

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(xyz, trans, left, right, fac, inv_alp2) &
   !$omp private(iat, itr, ia, ib, ic, id, vec, g2, inv_g2, afac, weight, gv, cgv, &
   !$omp& sgv, lcos, lsin, rcos, rsin, gg, strain, tmp) &
   !$omp reduction(+:dsigmadL_local)
   do itr = 1, size(trans, 2)
      vec = trans(:, itr)
      lcos = 0.0_wp
      lsin = 0.0_wp
      rcos = 0.0_wp
      rsin = 0.0_wp
      do iat = 1, size(xyz, 2)
         gv = dot_product(vec, xyz(:, iat))
         cgv = cos(gv)
         sgv = sin(gv)
         lcos = lcos + left(iat) * cgv
         lsin = lsin + left(iat) * sgv
         rcos = rcos + right(iat) * cgv
         rsin = rsin + right(iat) * sgv
      end do

      g2 = dot_product(vec, vec)
      inv_g2 = 1.0_wp / g2
      afac = 2.0_wp * inv_g2 + 0.5_wp * inv_alp2
      weight = fac * exp(-0.25_wp * g2 * inv_alp2) * inv_g2 &
         & * (lcos * rcos + lsin * rsin)
      gg = outerprod(vec, vec)
      strain = afac * gg - unity
      do id = 1, 3
         do ic = 1, 3
            do ib = 1, 3
               do ia = 1, 3
                  tmp = strain(ia, ib) * strain(ic, id) &
                     & + 4.0_wp * inv_g2**2 * gg(ia, ib) * gg(ic, id) &
                     & - afac * (unity(ia, id) * gg(ib, ic) + unity(ib, id) * gg(ia, ic))
                  dsigmadL_local(ia, ib, ic, id) = dsigmadL_local(ia, ib, ic, id) &
                     & + weight * tmp
               end do
            end do
         end do
      end do
   end do
   !$omp end parallel do

   dsigmadL(:, :, :, :) = dsigmadL + dsigmadL_local

end subroutine add_strain_hess_rec_3d


!> Covolume-scaled maximum full-space 3D reciprocal Ewald term at norm gg.
!> The caller multiplies the target tolerance by the lattice covolume (and by 0.5
!> for half-space sums).
pure function get_rec_term_3d(gg, alpha) result(rval)

   !> Reciprocal-space vector norm
   real(wp), intent(in) :: gg

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Covolume-scaled full-space single-vector reciprocal potential bound
   real(wp) :: rval

   rval = 4.0_wp * pi * exp(-0.25_wp * gg * gg / (alpha * alpha)) / (gg * gg)

end function get_rec_term_3d


end module multicharge_ewald_pbc3d
