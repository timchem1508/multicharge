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

!> @file multicharge/gpu/eeqbc.F90
!> CUDA Fortran kernels for EEQ-BC CSR matrix assembly, derivatives, and gradients

!> GPU-accelerated EEQ-BC CSR setup and gradient routines (0D and 3D periodic)
module multicharge_gpu_eeqbc
   use mctc_env, only : wp, i8
   use mctc_io, only : structure_type
   use mctc_io_constants, only : pi
   use mctc_csrlist, only : csr_list
   use mctc_wignerseitz, only : wignerseitz_cell
   use multicharge_gpu_state, only : mchrg_gpu_cache
#ifdef WITH_CUDA
   use cudafor
   use multicharge_gpu_state, only : gpu_sync_csr_list, gpu_sync_atoms
   use multicharge_gpu_solver, only : k_spsymv_upper_local => k_spsymv_upper
#endif
   implicit none
   private

   public :: gpu_cmat_0d_list, gpu_amat_0d_list
   public :: gpu_dcmat_0d_list, gpu_grad_0d_list
   public :: gpu_cmat_3d_list, gpu_amat_3d_list
   public :: gpu_dcmat_3d_list, gpu_grad_3d_list

   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp / pi)
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))


contains


#ifdef WITH_CUDA

!> Device helper: bond capacitance for distance r1
attributes(device) real(wp) function dev_cpair(kbc, r1, rvdw, capi, capj)

   real(wp), value :: kbc, r1, rvdw, capi, capj
   real(wp) :: arg

   arg = -kbc * (r1 - rvdw) / rvdw
   dev_cpair = sqrt(capi * capj) * 0.5_wp * (1.0_wp + erf(arg))

end function dev_cpair


!> Device helper: bond capacitance derivative w.r.t. displacement vector vec
attributes(device) subroutine dev_dcpair(kbc, vec, rvdw, capi, capj, dg, ds)

   real(wp), value :: kbc, rvdw, capi, capj
   real(wp), intent(in) :: vec(3)
   real(wp), intent(out) :: dg(3), ds(3, 3)
   real(wp) :: r1, arg, dtmp
   integer :: a, b

   r1 = sqrt(vec(1)**2 + vec(2)**2 + vec(3)**2)
   arg = -(kbc * (r1 - rvdw) / rvdw)**2
   dtmp = -sqrt(capi * capj) * kbc * exp(arg) / (sqrtpi * rvdw)
   dg(1) = dtmp * vec(1) / r1
   dg(2) = dtmp * vec(2) / r1
   dg(3) = dtmp * vec(3) / r1
   do b = 1, 3
      do a = 1, 3
         ds(a, b) = vec(a) * dg(b)
      end do
   end do

end subroutine dev_dcpair


!> Device kernel: 0D bond capacitance off-diagonals and diagonal sums
attributes(global) subroutine k_cmat_0d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, cap, rvdw, nsp, kbc, clist, diag)

   integer(i8), value :: n_upper
   integer, value :: nsp
   real(wp), value :: kbc
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*)
   real(wp), intent(in) :: xyz(3, *), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(inout) :: clist(*), diag(*)

   integer(i8) :: idx, kat
   integer :: iat, jat, izp, jzp
   real(wp) :: vx, vy, vz, r1, tmp, old

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)

   vx = xyz(1, jat) - xyz(1, iat)
   vy = xyz(2, jat) - xyz(2, iat)
   vz = xyz(3, jat) - xyz(3, iat)
   r1 = sqrt(vx * vx + vy * vy + vz * vz)

   tmp = dev_cpair(kbc, r1, rvdw(izp, jzp), cap(izp), cap(jzp))
   clist(kat) = -tmp
   old = atomicAdd(diag(iat), tmp)
   old = atomicAdd(diag(jat), tmp)

end subroutine k_cmat_0d_edges


!> Device kernel: write diagonal capacitance values into clist(inl(iat))
attributes(global) subroutine k_set_csr_diag(nat, inl, diag, vals)

   integer, value :: nat
   integer(i8), intent(in) :: inl(nat + 1)
   real(wp), intent(in) :: diag(nat)
   real(wp), intent(inout) :: vals(*)
   integer :: iat

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat <= nat) vals(inl(iat)) = diag(iat)

end subroutine k_set_csr_diag


!> Device kernel: precompute effective atomic radii and their CN derivatives
attributes(global) subroutine k_compute_rad(nat, id, cn, rad_sp, avg_cn, &
   & kcnrad, rad, drad)

   integer, value :: nat
   integer, intent(in) :: id(nat)
   real(wp), intent(in) :: cn(nat), rad_sp(*), avg_cn(*), kcnrad(*)
   real(wp), intent(out) :: rad(nat), drad(nat)
   integer :: iat, izp
   real(wp) :: inv_avg, r

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return
   izp = id(iat)
   inv_avg = 1.0_wp / avg_cn(izp)
   r = rad_sp(izp) * exp(-kcnrad(izp) * cn(iat) * inv_avg)
   rad(iat) = r
   drad(iat) = -kcnrad(izp) * inv_avg * r

end subroutine k_compute_rad


!> Device kernel: 0D Coulomb matrix off-diagonals on CSR upper edges
attributes(global) subroutine k_amat_0d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, rad, clist, alist)

   integer(i8), value :: n_upper
   integer, intent(in) :: edge_i(*), nlat(*)
   integer(i8), intent(in) :: edge_k(*)
   real(wp), intent(in) :: xyz(3, *), rad(*), clist(*)
   real(wp), intent(inout) :: alist(*)

   integer(i8) :: idx, kat
   integer :: iat, jat
   real(wp) :: vx, vy, vz, r2, r1, radi, radj, gam2

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   jat = nlat(kat)

   vx = xyz(1, jat) - xyz(1, iat)
   vy = xyz(2, jat) - xyz(2, iat)
   vz = xyz(3, jat) - xyz(3, iat)
   r2 = vx * vx + vy * vy + vz * vz
   r1 = sqrt(r2)
   radi = rad(iat)
   radj = rad(jat)
   gam2 = 1.0_wp / (radi * radi + radj * radj)
   alist(kat) = erf(sqrt(r2 * gam2)) / r1 * clist(kat)

end subroutine k_amat_0d_edges


!> Device kernel: 0D Coulomb matrix diagonals
attributes(global) subroutine k_amat_0d_diag(nat, inl, id, rad, qloc, eta, &
   & kqeta, kqeta_pre, clist, alist)

   integer, value :: nat
   real(wp), value :: kqeta_pre
   integer(i8), intent(in) :: inl(nat + 1)
   integer, intent(in) :: id(nat)
   real(wp), intent(in) :: rad(nat), qloc(nat), eta(*), kqeta(*), clist(*)
   real(wp), intent(inout) :: alist(*)

   integer :: iat, izp
   real(wp) :: tmp

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return
   izp = id(iat)
   tmp = eta(izp) + kqeta_pre * tanh(kqeta(izp) * qloc(iat)) + sqrt2pi / rad(iat)
   alist(inl(iat)) = tmp * clist(inl(iat)) + 1.0_wp

end subroutine k_amat_0d_diag


!> Device kernel: 0D diagonal capacitance derivatives on CSR upper edges
attributes(global) subroutine k_dcmat_0d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, cap, rvdw, nsp, kbc, dcdrdiag, dcdL)

   integer(i8), value :: n_upper
   integer, value :: nsp
   real(wp), value :: kbc
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*)
   real(wp), intent(in) :: xyz(3, *), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(inout) :: dcdrdiag(3, *), dcdL(3, 3, *)

   integer(i8) :: idx, kat
   integer :: iat, jat, izp, jzp, a, b
   real(wp) :: vec(3), dg(3), ds(3, 3), old

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)

   vec(1) = xyz(1, jat) - xyz(1, iat)
   vec(2) = xyz(2, jat) - xyz(2, iat)
   vec(3) = xyz(3, jat) - xyz(3, iat)

   call dev_dcpair(kbc, vec, rvdw(izp, jzp), cap(izp), cap(jzp), dg, ds)

   do a = 1, 3
      old = atomicAdd(dcdrdiag(a, iat), -dg(a))
      old = atomicAdd(dcdrdiag(a, jat), +dg(a))
      do b = 1, 3
         old = atomicAdd(dcdL(a, b, iat), ds(a, b))
         old = atomicAdd(dcdL(a, b, jat), ds(a, b))
      end do
   end do

end subroutine k_dcmat_0d_edges


!> Device kernel: 0D EEQ-BC gradient pairwise contributions on CSR upper edges
attributes(global) subroutine k_grad_0d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, rad, drad, qloc, clist, p, vrhs, xtmp, eta, kqeta, cap, rvdw, &
   & nsp, kbc, kqeta_pre, alpha, beta, grad, sigma, cnacc)

   integer(i8), value :: n_upper
   integer, value :: nsp
   real(wp), value :: kbc, kqeta_pre, alpha, beta
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*)
   real(wp), intent(in) :: xyz(3, *), rad(*), drad(*), qloc(*), clist(*)
   real(wp), intent(in) :: p(*), vrhs(*), xtmp(*)
   real(wp), intent(in) :: eta(nsp), kqeta(nsp), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(inout) :: grad(3, *), sigma(3, 3), cnacc(*)

   integer(i8) :: idx, kat
   integer :: iat, jat, izp, jzp, a, b
   real(wp) :: vec(3), r2, r1, radi, radj, dradi, dradj, gam, gam3, arg
   real(wp) :: cij, wii, wjj, wij, dtmp, gtmp, hi, hj, old
   real(wp) :: dg(3), ds(3, 3), gi(3), gj(3), sloc(3, 3)
   real(wp) :: pi_v, pj_v, xi_v, xj_v

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)

   vec(1) = xyz(1, jat) - xyz(1, iat)
   vec(2) = xyz(2, jat) - xyz(2, iat)
   vec(3) = xyz(3, jat) - xyz(3, iat)
   r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
   r1 = sqrt(r2)

   pi_v = p(iat)
   pj_v = p(jat)
   wii = pi_v * vrhs(iat)
   wjj = pj_v * vrhs(jat)
   wij = pi_v * vrhs(jat) + pj_v * vrhs(iat)
   cij = clist(kat)

   radi = rad(iat)
   radj = rad(jat)
   dradi = drad(iat)
   dradj = drad(jat)
   gam = 1.0_wp / sqrt(radi * radi + radj * radj)
   gam3 = gam * gam * gam
   arg = gam * gam * r2

   dtmp = 2.0_wp * exp(-arg) / sqrtpi
   old = atomicAdd(cnacc(iat), -(dtmp * radi * dradi * gam3) * cij * wij * alpha)
   old = atomicAdd(cnacc(jat), -(dtmp * radj * dradj * gam3) * cij * wij * alpha)

   ! Explicit geometry derivative
   dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) - erf(sqrt(arg)) / (r2 * r1)
   do a = 1, 3
      gi(a) = -dtmp * vec(a) * cij * wij * alpha
      gj(a) = +dtmp * vec(a) * cij * wij * alpha
      do b = 1, 3
         sloc(a, b) = vec(a) * (dtmp * vec(b)) * cij * wij * alpha
      end do
   end do

   ! Capacitance derivatives
   call dev_dcpair(kbc, vec, rvdw(izp, jzp), cap(izp), cap(jzp), dg, ds)
   gtmp = erf(r1 * gam) / r1
   xi_v = xtmp(iat)
   xj_v = xtmp(jat)
   hi = eta(izp) + kqeta_pre * tanh(kqeta(izp) * qloc(iat)) + sqrt2pi / radi
   hj = eta(jzp) + kqeta_pre * tanh(kqeta(jzp) * qloc(jat)) + sqrt2pi / radj

   do a = 1, 3
      gi(a) = gi(a) + (gtmp * wij * alpha + pi_v * xj_v * beta &
         & - pj_v * (xj_v - xi_v) * beta - hj * wjj * alpha) * dg(a)
      gj(a) = gj(a) + (-gtmp * wij * alpha - pj_v * xi_v * beta &
         & + pi_v * (xi_v - xj_v) * beta + hi * wii * alpha) * dg(a)
      old = atomicAdd(grad(a, iat), gi(a))
      old = atomicAdd(grad(a, jat), gj(a))
      do b = 1, 3
         sloc(a, b) = sloc(a, b) - (gtmp * wij * alpha &
            & + (pi_v * xj_v + pj_v * xi_v) * beta) * ds(a, b)
         old = atomicAdd(sigma(a, b), sloc(a, b))
      end do
   end do

end subroutine k_grad_0d_edges


!> Device kernel: 0D EEQ-BC gradient diagonal terms
attributes(global) subroutine k_grad_0d_diag(nat, inl, id, rad, drad, qloc, &
   & clist, p, vrhs, v, xtmp, dcdrdiag, dcdL, eta, kqeta, kcnchi, kqchi, nsp, &
   & kqeta_pre, alpha, beta, grad, sigma, cnacc, qlocacc)

   integer, value :: nat, nsp
   real(wp), value :: kqeta_pre, alpha, beta
   integer(i8), intent(in) :: inl(nat + 1)
   integer, intent(in) :: id(nat)
   real(wp), intent(in) :: rad(nat), drad(nat), qloc(nat), clist(*)
   real(wp), intent(in) :: p(nat), vrhs(nat), v(nat), xtmp(nat)
   real(wp), intent(in) :: dcdrdiag(3, nat), dcdL(3, 3, nat)
   real(wp), intent(in) :: eta(nsp), kqeta(nsp), kcnchi(nsp), kqchi(nsp)
   real(wp), intent(inout) :: grad(3, nat), sigma(3, 3), cnacc(nat), qlocacc(nat)

   integer :: iat, izp, a, b
   real(wp) :: radi, dradi, wii, cii, tq, ch, dtmp, old

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   izp = id(iat)
   radi = rad(iat)
   dradi = drad(iat)
   wii = p(iat) * vrhs(iat)
   cii = clist(inl(iat))
   ch = cosh(kqeta(izp) * qloc(iat))
   tq = tanh(kqeta(izp) * qloc(iat))

   qlocacc(iat) = qlocacc(iat) + kqeta_pre * kqeta(izp) / (ch * ch) * wii &
      & * cii * alpha + v(iat) * kqchi(izp) * beta
   old = atomicAdd(cnacc(iat), -sqrt2pi * dradi / (radi * radi) * wii * cii &
      & * alpha + v(iat) * kcnchi(izp) * beta)

   dtmp = (eta(izp) + kqeta_pre * tq + sqrt2pi / radi) * wii
   do a = 1, 3
      old = atomicAdd(grad(a, iat), (dtmp * alpha + p(iat) * xtmp(iat) * beta) &
         & * dcdrdiag(a, iat))
      do b = 1, 3
         old = atomicAdd(sigma(a, b), (dtmp * alpha + p(iat) * xtmp(iat) * beta) &
            & * dcdL(a, b, iat))
      end do
   end do

end subroutine k_grad_0d_diag


!> Device kernel: 3D periodic bond capacitance off-diagonals on CSR upper edges
attributes(global) subroutine k_cmat_3d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, cap, rvdw, nsp, kbc, nimg_list, itr_list, tridx_list, wsc_trans, &
   & dtrans, ntrans, clist, diag)

   integer(i8), value :: n_upper
   integer, value :: nsp, ntrans
   real(wp), value :: kbc
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*), itr_list(*)
   integer, intent(in) :: nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: xyz(3, *), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: clist(*), diag(*)

   integer(i8) :: idx, kat, img
   integer :: iat, jat, izp, jzp, itr, tidx
   real(wp) :: capi, capj, rv, wsw, ctmp, dsum, rx, ry, rz, vx, vy, vz, r1, tmp, old

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   if (nimg_list(kat) == 0) return

   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   capi = cap(izp)
   capj = cap(jzp)
   rv = rvdw(izp, jzp)
   wsw = 1.0_wp / real(nimg_list(kat), wp)

   ctmp = 0.0_wp
   dsum = 0.0_wp
   do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
      tidx = tridx_list(img)
      rx = xyz(1, iat) - xyz(1, jat) - wsc_trans(1, tidx)
      ry = xyz(2, iat) - xyz(2, jat) - wsc_trans(2, tidx)
      rz = xyz(3, iat) - xyz(3, jat) - wsc_trans(3, tidx)
      tmp = 0.0_wp
      do itr = 1, ntrans
         vx = rx + dtrans(1, itr)
         vy = ry + dtrans(2, itr)
         vz = rz + dtrans(3, itr)
         r1 = sqrt(vx * vx + vy * vy + vz * vz)
         if (r1 < eps) cycle
         tmp = tmp + dev_cpair(kbc, r1, rv, capi, capj)
      end do
      ctmp = ctmp - tmp * wsw
      dsum = dsum + tmp * wsw
   end do
   clist(kat) = ctmp
   old = atomicAdd(diag(iat), dsum)
   old = atomicAdd(diag(jat), dsum)

end subroutine k_cmat_3d_edges


!> Device kernel: 3D periodic bond capacitance self-image diagonal contributions
attributes(global) subroutine k_cmat_3d_self(nat, inl, id, cap, rvdw, nsp, &
   & kbc, nimg_list, itr_list, tridx_list, wsc_trans, dtrans, ntrans, clist, diag)

   integer, value :: nat, nsp, ntrans
   real(wp), value :: kbc
   integer(i8), intent(in) :: inl(nat + 1), itr_list(*)
   integer, intent(in) :: id(nat), nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: clist(*), diag(nat)

   integer :: iat, izp, itr, tidx
   integer(i8) :: kat, img
   real(wp) :: capi, rv, wsw, dsum, rx, ry, rz, vx, vy, vz, r1, tmp

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   kat = inl(iat)
   izp = id(iat)
   capi = cap(izp)
   rv = rvdw(izp, izp)
   dsum = diag(iat)

   if (nimg_list(kat) > 0) then
      wsw = 1.0_wp / real(nimg_list(kat), wp)
      do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
         tidx = tridx_list(img)
         rx = wsc_trans(1, tidx)
         ry = wsc_trans(2, tidx)
         rz = wsc_trans(3, tidx)
         tmp = 0.0_wp
         do itr = 1, ntrans
            vx = rx + dtrans(1, itr)
            vy = ry + dtrans(2, itr)
            vz = rz + dtrans(3, itr)
            r1 = sqrt(vx * vx + vy * vy + vz * vz)
            if (r1 < eps) cycle
            tmp = tmp + dev_cpair(kbc, r1, rv, capi, capi)
         end do
         dsum = dsum + tmp * wsw
      end do
   end if
   clist(kat) = dsum

end subroutine k_cmat_3d_self


!> Device kernel: 3D periodic Coulomb matrix off-diagonals on CSR upper edges
attributes(global) subroutine k_amat_3d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, rad, cap, rvdw, nsp, kbc, nimg_list, itr_list, tridx_list, &
   & wsc_trans, dtrans, ntrans, alist)

   integer(i8), value :: n_upper
   integer, value :: nsp, ntrans
   real(wp), value :: kbc
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*), itr_list(*)
   integer, intent(in) :: nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: xyz(3, *), rad(*), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: alist(*)

   integer(i8) :: idx, kat, img
   integer :: iat, jat, izp, jzp, itr, tidx
   real(wp) :: capi, capj, rv, wsw, gam, atmp, dtmp, rx, ry, rz, vx, vy, vz, r1, ct

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   if (nimg_list(kat) == 0) return

   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   capi = cap(izp)
   capj = cap(jzp)
   rv = rvdw(izp, jzp)
   wsw = 1.0_wp / real(nimg_list(kat), wp)
   gam = 1.0_wp / sqrt(rad(iat)**2 + rad(jat)**2)

   atmp = 0.0_wp
   do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
      tidx = tridx_list(img)
      rx = xyz(1, jat) - xyz(1, iat) + wsc_trans(1, tidx)
      ry = xyz(2, jat) - xyz(2, iat) + wsc_trans(2, tidx)
      rz = xyz(3, jat) - xyz(3, iat) + wsc_trans(3, tidx)
      dtmp = 0.0_wp
      do itr = 1, ntrans
         vx = rx + dtrans(1, itr)
         vy = ry + dtrans(2, itr)
         vz = rz + dtrans(3, itr)
         r1 = sqrt(vx * vx + vy * vy + vz * vz)
         if (r1 < eps) cycle
         ct = dev_cpair(kbc, r1, rv, capi, capj)
         dtmp = dtmp - ct * erf(gam * r1) / r1
      end do
      atmp = atmp + dtmp * wsw
   end do
   alist(kat) = atmp

end subroutine k_amat_3d_edges


!> Device kernel: 3D periodic Coulomb matrix diagonals (self-images + hardness)
attributes(global) subroutine k_amat_3d_diag(nat, inl, id, rad, qloc, eta, &
   & kqeta, cap, rvdw, nsp, kbc, kqeta_pre, nimg_list, itr_list, tridx_list, &
   & wsc_trans, dtrans, ntrans, clist, alist)

   integer, value :: nat, nsp, ntrans
   real(wp), value :: kbc, kqeta_pre
   integer(i8), intent(in) :: inl(nat + 1), itr_list(*)
   integer, intent(in) :: id(nat), nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: rad(nat), qloc(nat), eta(nsp), kqeta(nsp)
   real(wp), intent(in) :: cap(nsp), rvdw(nsp, nsp), clist(*)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: alist(*)

   integer :: iat, izp, itr, tidx
   integer(i8) :: kat, img
   real(wp) :: radi, capi, rv, wsw, gam, adiag, dtmp, rx, ry, rz, vx, vy, vz, r1, ct

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   kat = inl(iat)
   izp = id(iat)
   radi = rad(iat)
   capi = cap(izp)
   rv = rvdw(izp, izp)
   gam = 1.0_wp / sqrt(2.0_wp * radi * radi)
   adiag = 0.0_wp

   if (nimg_list(kat) > 0) then
      wsw = 1.0_wp / real(nimg_list(kat), wp)
      do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
         tidx = tridx_list(img)
         rx = wsc_trans(1, tidx)
         ry = wsc_trans(2, tidx)
         rz = wsc_trans(3, tidx)
         dtmp = 0.0_wp
         do itr = 1, ntrans
            vx = rx + dtrans(1, itr)
            vy = ry + dtrans(2, itr)
            vz = rz + dtrans(3, itr)
            r1 = sqrt(vx * vx + vy * vy + vz * vz)
            if (r1 < eps) cycle
            ct = dev_cpair(kbc, r1, rv, capi, capi)
            dtmp = dtmp - ct * erf(gam * r1) / r1
         end do
         adiag = adiag + dtmp * wsw
      end do
   end if

   dtmp = eta(izp) + kqeta_pre * tanh(kqeta(izp) * qloc(iat)) + sqrt2pi / radi
   alist(kat) = adiag + clist(kat) * dtmp + 1.0_wp

end subroutine k_amat_3d_diag


!> Device kernel: 3D periodic diagonal capacitance derivatives on CSR upper edges
attributes(global) subroutine k_dcmat_3d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, cap, rvdw, nsp, kbc, nimg_list, itr_list, tridx_list, wsc_trans, &
   & dtrans, ntrans, dcdrdiag, dcdL)

   integer(i8), value :: n_upper
   integer, value :: nsp, ntrans
   real(wp), value :: kbc
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*), itr_list(*)
   integer, intent(in) :: nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: xyz(3, *), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: dcdrdiag(3, *), dcdL(3, 3, *)

   integer(i8) :: idx, kat, img
   integer :: iat, jat, izp, jzp, itr, tidx, a, b
   real(wp) :: capi, capj, rv, wsw, r1, old
   real(wp) :: rij(3), vec(3), dg(3), ds(3, 3), gsum(3), ssum(3, 3)

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   if (nimg_list(kat) == 0) return

   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   capi = cap(izp)
   capj = cap(jzp)
   rv = rvdw(izp, jzp)
   wsw = 1.0_wp / real(nimg_list(kat), wp)

   gsum = 0.0_wp
   ssum = 0.0_wp
   do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
      tidx = tridx_list(img)
      rij(1) = xyz(1, jat) - xyz(1, iat) + wsc_trans(1, tidx)
      rij(2) = xyz(2, jat) - xyz(2, iat) + wsc_trans(2, tidx)
      rij(3) = xyz(3, jat) - xyz(3, iat) + wsc_trans(3, tidx)
      do itr = 1, ntrans
         vec(1) = rij(1) + dtrans(1, itr)
         vec(2) = rij(2) + dtrans(2, itr)
         vec(3) = rij(3) + dtrans(3, itr)
         r1 = sqrt(vec(1)**2 + vec(2)**2 + vec(3)**2)
         if (r1 < eps) cycle
         call dev_dcpair(kbc, vec, rv, capi, capj, dg, ds)
         do a = 1, 3
            gsum(a) = gsum(a) + dg(a) * wsw
            do b = 1, 3
               ssum(a, b) = ssum(a, b) + ds(a, b) * wsw
            end do
         end do
      end do
   end do

   do a = 1, 3
      old = atomicAdd(dcdrdiag(a, iat), -gsum(a))
      old = atomicAdd(dcdrdiag(a, jat), +gsum(a))
      do b = 1, 3
         old = atomicAdd(dcdL(a, b, iat), ssum(a, b))
         old = atomicAdd(dcdL(a, b, jat), ssum(a, b))
      end do
   end do

end subroutine k_dcmat_3d_edges


!> Device kernel: 3D periodic diagonal capacitance self-image strain terms
attributes(global) subroutine k_dcmat_3d_self(nat, inl, id, cap, rvdw, nsp, &
   & kbc, nimg_list, itr_list, tridx_list, wsc_trans, dtrans, ntrans, dcdL)

   integer, value :: nat, nsp, ntrans
   real(wp), value :: kbc
   integer(i8), intent(in) :: inl(nat + 1), itr_list(*)
   integer, intent(in) :: id(nat), nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: dcdL(3, 3, nat)

   integer :: iat, izp, itr, tidx, a, b
   integer(i8) :: kat, img
   real(wp) :: capi, rv, wsw, r1, old
   real(wp) :: rij(3), vec(3), dg(3), ds(3, 3), ssum(3, 3)

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   kat = inl(iat)
   if (nimg_list(kat) <= 0) return

   izp = id(iat)
   capi = cap(izp)
   rv = rvdw(izp, izp)
   wsw = 1.0_wp / real(nimg_list(kat), wp)
   ssum = 0.0_wp

   do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
      tidx = tridx_list(img)
      rij(1) = wsc_trans(1, tidx)
      rij(2) = wsc_trans(2, tidx)
      rij(3) = wsc_trans(3, tidx)
      do itr = 1, ntrans
         vec(1) = rij(1) + dtrans(1, itr)
         vec(2) = rij(2) + dtrans(2, itr)
         vec(3) = rij(3) + dtrans(3, itr)
         r1 = sqrt(vec(1)**2 + vec(2)**2 + vec(3)**2)
         if (r1 < eps) cycle
         call dev_dcpair(kbc, vec, rv, capi, capi, dg, ds)
         do a = 1, 3
            do b = 1, 3
               ssum(a, b) = ssum(a, b) + ds(a, b) * wsw
            end do
         end do
      end do
   end do

   do a = 1, 3
      do b = 1, 3
         old = atomicAdd(dcdL(a, b, iat), ssum(a, b))
      end do
   end do

end subroutine k_dcmat_3d_self


!> Device kernel: fused 3D periodic EEQ-BC gradient pairwise contributions
attributes(global) subroutine k_grad_3d_edges(n_upper, edge_i, edge_k, nlat, &
   & xyz, id, rad, drad, qloc, p, vrhs, xtmp, eta, kqeta, cap, rvdw, nsp, kbc, &
   & kqeta_pre, alpha, beta, nimg_list, itr_list, tridx_list, wsc_trans, &
   & dtrans, ntrans, grad, sigma, cnacc)

   integer(i8), value :: n_upper
   integer, value :: nsp, ntrans
   real(wp), value :: kbc, kqeta_pre, alpha, beta
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*), itr_list(*)
   integer, intent(in) :: nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: xyz(3, *), rad(*), drad(*), qloc(*)
   real(wp), intent(in) :: p(*), vrhs(*), xtmp(*)
   real(wp), intent(in) :: eta(nsp), kqeta(nsp), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: grad(3, *), sigma(3, 3), cnacc(*)

   integer(i8) :: idx, kat, img
   integer :: iat, jat, izp, jzp, itr, tidx, a, b
   real(wp) :: capi, capj, rv, wsw, radi, radj, dradi, dradj, gam, gam2, gam3
   real(wp) :: wii, wjj, wij, pi_v, pj_v, xi_v, xj_v, hi, hj
   real(wp) :: rij(3), vec(3), r1, r2, ct, eg, erfg, gtmp, dgam_sum, old
   real(wp) :: dg_c(3), ds_c(3, 3)
   real(wp) :: dg_a(3), ds_a(3, 3), dg_dc(3), ds_dc(3, 3), dg_p(3), ds_p(3, 3)
   real(wp) :: gi(3), gj(3), sloc(3, 3)

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   if (nimg_list(kat) == 0) return

   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   capi = cap(izp)
   capj = cap(jzp)
   rv = rvdw(izp, jzp)
   wsw = 1.0_wp / real(nimg_list(kat), wp)

   pi_v = p(iat)
   pj_v = p(jat)
   wii = pi_v * vrhs(iat)
   wjj = pj_v * vrhs(jat)
   wij = pi_v * vrhs(jat) + pj_v * vrhs(iat)
   xi_v = xtmp(iat)
   xj_v = xtmp(jat)

   radi = rad(iat)
   radj = rad(jat)
   dradi = drad(iat)
   dradj = drad(jat)
   gam = 1.0_wp / sqrt(radi * radi + radj * radj)
   gam2 = gam * gam
   gam3 = gam2 * gam
   hi = eta(izp) + kqeta_pre * tanh(kqeta(izp) * qloc(iat)) + sqrt2pi / radi
   hj = eta(jzp) + kqeta_pre * tanh(kqeta(jzp) * qloc(jat)) + sqrt2pi / radj

   dg_a = 0.0_wp
   ds_a = 0.0_wp
   dg_dc = 0.0_wp
   ds_dc = 0.0_wp
   dg_p = 0.0_wp
   ds_p = 0.0_wp
   dgam_sum = 0.0_wp

   ! Single fused loop over WSC images and lattice translations
   do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
      tidx = tridx_list(img)
      rij(1) = xyz(1, jat) - xyz(1, iat) + wsc_trans(1, tidx)
      rij(2) = xyz(2, jat) - xyz(2, iat) + wsc_trans(2, tidx)
      rij(3) = xyz(3, jat) - xyz(3, iat) + wsc_trans(3, tidx)
      do itr = 1, ntrans
         vec(1) = rij(1) + dtrans(1, itr)
         vec(2) = rij(2) + dtrans(2, itr)
         vec(3) = rij(3) + dtrans(3, itr)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         r1 = sqrt(r2)
         if (r1 < eps) cycle

         ct = dev_cpair(kbc, r1, rv, capi, capj)
         eg = 2.0_wp * exp(-gam2 * r2) / sqrtpi
         erfg = erf(gam * r1) / r1
         gtmp = (gam * eg - erfg) / r2
         dgam_sum = dgam_sum + ct * eg * wsw

         call dev_dcpair(kbc, vec, rv, capi, capj, dg_c, ds_c)

         do a = 1, 3
            dg_a(a) = dg_a(a) - ct * gtmp * vec(a) * wsw
            dg_dc(a) = dg_dc(a) + erfg * dg_c(a) * wsw
            dg_p(a) = dg_p(a) + dg_c(a) * wsw
            do b = 1, 3
               ds_a(a, b) = ds_a(a, b) - ct * gtmp * vec(a) * vec(b) * wsw
               ds_dc(a, b) = ds_dc(a, b) + erfg * ds_c(a, b) * wsw
               ds_p(a, b) = ds_p(a, b) + ds_c(a, b) * wsw
            end do
         end do
      end do
   end do

   old = atomicAdd(cnacc(iat), (dgam_sum * radi * dradi * gam3) * wij * alpha)
   old = atomicAdd(cnacc(jat), (dgam_sum * radj * dradj * gam3) * wij * alpha)

   do a = 1, 3
      gi(a) = (-dg_a(a) + dg_dc(a)) * wij * alpha &
         & + (-hj * wjj * alpha + pi_v * xj_v * beta &
         & - pj_v * (xj_v - xi_v) * beta) * dg_p(a)
      gj(a) = (+dg_a(a) - dg_dc(a)) * wij * alpha &
         & + (+hi * wii * alpha - pj_v * xi_v * beta &
         & + pi_v * (xi_v - xj_v) * beta) * dg_p(a)
      old = atomicAdd(grad(a, iat), gi(a))
      old = atomicAdd(grad(a, jat), gj(a))
      do b = 1, 3
         sloc(a, b) = (ds_a(a, b) - ds_dc(a, b)) * wij * alpha &
            & - (pi_v * xj_v + pj_v * xi_v) * beta * ds_p(a, b)
         old = atomicAdd(sigma(a, b), sloc(a, b))
      end do
   end do

end subroutine k_grad_3d_edges


!> Device kernel: 3D periodic EEQ-BC gradient diagonal & self-image terms
attributes(global) subroutine k_grad_3d_diag(nat, inl, id, rad, drad, qloc, &
   & clist, p, vrhs, v, xtmp, dcdrdiag, dcdL, eta, kqeta, kcnchi, kqchi, cap, &
   & rvdw, nsp, kbc, kqeta_pre, alpha, beta, nimg_list, itr_list, tridx_list, &
   & wsc_trans, dtrans, ntrans, grad, sigma, cnacc, qlocacc)

   integer, value :: nat, nsp, ntrans
   real(wp), value :: kbc, kqeta_pre, alpha, beta
   integer(i8), intent(in) :: inl(nat + 1), itr_list(*)
   integer, intent(in) :: id(nat), nimg_list(*), tridx_list(*)
   real(wp), intent(in) :: rad(nat), drad(nat), qloc(nat), clist(*)
   real(wp), intent(in) :: p(nat), vrhs(nat), xtmp(nat)
   real(wp), intent(in) :: dcdrdiag(3, nat), dcdL(3, 3, nat)
   real(wp), intent(in) :: eta(nsp), kqeta(nsp), kcnchi(nsp), kqchi(nsp)
   real(wp), intent(in) :: cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(in) :: wsc_trans(3, *), dtrans(3, ntrans)
   real(wp), intent(inout) :: v(nat), grad(3, nat), sigma(3, 3)
   real(wp), intent(inout) :: cnacc(nat), qlocacc(nat)

   integer :: iat, izp, itr, tidx, a, b
   integer(i8) :: kat, img
   real(wp) :: radi, dradi, capi, rv, wsw, gam, gam2, gam3
   real(wp) :: wii, cii, tq, ch, vi, dtmp, old
   real(wp) :: rij(3), vec(3), r1, r2, ct, eg, erfg, gtmp
   real(wp) :: dg_c(3), ds_c(3, 3), dgam_sum, cself_sum, sloc(3, 3)

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   kat = inl(iat)
   izp = id(iat)
   radi = rad(iat)
   dradi = drad(iat)
   capi = cap(izp)
   rv = rvdw(izp, izp)
   wii = p(iat) * vrhs(iat)
   vi = v(iat)
   sloc = 0.0_wp
   dgam_sum = 0.0_wp
   cself_sum = 0.0_wp

   if (nimg_list(kat) > 0) then
      gam = 1.0_wp / sqrt(2.0_wp * radi * radi)
      gam2 = gam * gam
      gam3 = gam2 * gam
      wsw = 1.0_wp / real(nimg_list(kat), wp)
      do img = itr_list(kat), itr_list(kat + 1_i8) - 1_i8
         tidx = tridx_list(img)
         rij(1) = wsc_trans(1, tidx)
         rij(2) = wsc_trans(2, tidx)
         rij(3) = wsc_trans(3, tidx)
         do itr = 1, ntrans
            vec(1) = rij(1) + dtrans(1, itr)
            vec(2) = rij(2) + dtrans(2, itr)
            vec(3) = rij(3) + dtrans(3, itr)
            r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
            r1 = sqrt(r2)
            if (r1 < eps) cycle

            ct = dev_cpair(kbc, r1, rv, capi, capi)
            eg = 2.0_wp * exp(-gam2 * r2) / sqrtpi
            erfg = erf(gam * r1) / r1
            gtmp = (gam * eg - erfg) / r2
            dgam_sum = dgam_sum + ct * eg * wsw
            cself_sum = cself_sum + ct * wsw

            call dev_dcpair(kbc, vec, rv, capi, capi, dg_c, ds_c)
            do a = 1, 3
               do b = 1, 3
                  sloc(a, b) = sloc(a, b) + (-ct * gtmp * vec(a) * vec(b) &
                     & - erfg * ds_c(a, b)) * wsw * wii * alpha &
                     & - p(iat) * xtmp(iat) * ds_c(a, b) * wsw * beta
               end do
            end do
         end do
      end do
      old = atomicAdd(cnacc(iat), (dgam_sum * 2.0_wp * radi * dradi * gam3) &
         & * wii * alpha)
      vi = vi - cself_sum * p(iat)
   end if

   cii = clist(kat)
   ch = cosh(kqeta(izp) * qloc(iat))
   tq = tanh(kqeta(izp) * qloc(iat))

   qlocacc(iat) = qlocacc(iat) + kqeta_pre * kqeta(izp) / (ch * ch) * wii &
      & * cii * alpha + vi * kqchi(izp) * beta
   old = atomicAdd(cnacc(iat), -sqrt2pi * dradi / (radi * radi) * wii * cii &
      & * alpha + vi * kcnchi(izp) * beta)

   dtmp = (eta(izp) + kqeta_pre * tq + sqrt2pi / radi) * wii
   do a = 1, 3
      old = atomicAdd(grad(a, iat), (dtmp * alpha + p(iat) * xtmp(iat) * beta) &
         & * dcdrdiag(a, iat))
      do b = 1, 3
         sloc(a, b) = sloc(a, b) + (dtmp * alpha + p(iat) * xtmp(iat) * beta) &
            & * dcdL(a, b, iat)
         old = atomicAdd(sigma(a, b), sloc(a, b))
      end do
   end do

end subroutine k_grad_3d_diag

#endif


!> Build the 0D bond capacitance matrix on a CSR neighborlist on GPU
subroutine gpu_cmat_0d_list(mol, list, cap, rvdw, kbc, clist, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Atomic bond capacitance parameters
   real(wp), intent(in) :: cap(:)

   !> Pair van der Waals radii matrix
   real(wp), intent(in) :: rvdw(:, :)

   !> Bond capacitance exponent
   real(wp), intent(in) :: kbc

   !> Output capacitance matrix on the upper triangle of list
   real(wp), intent(out) :: clist(:)

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ngrid_a, ngrid_e, istat
   integer(i8) :: nnz
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :), d_diag(:)

   nat = mol%nat
   nsp = size(cap)
   nnz = size(clist, kind=i8)

   call gpu_sync_csr_list(gpu, list)
   call gpu_sync_atoms(gpu, mol)

   if (allocated(gpu%d_clist)) then
      if (size(gpu%d_clist, kind=i8) /= nnz) deallocate(gpu%d_clist)
   end if
   if (.not. allocated(gpu%d_clist)) allocate(gpu%d_clist(nnz))
   gpu%d_clist = 0.0_wp

   allocate(d_cap(nsp), d_rvdw(nsp, nsp), d_diag(nat))
   d_cap = cap
   d_rvdw = rvdw
   d_diag = 0.0_wp

   if (gpu%n_upper > 0_i8) then
      ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
      call k_cmat_0d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
         & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_cap, d_rvdw, nsp, &
         & kbc, gpu%d_clist, d_diag)
   end if

   ngrid_a = (nat + 255) / 256
   call k_set_csr_diag<<<ngrid_a, 256>>>(nat, gpu%d_inl, d_diag, gpu%d_clist)
   istat = cudaDeviceSynchronize()

   clist = gpu%d_clist
   gpu%has_clist = .true.
   deallocate(d_cap, d_rvdw, d_diag)
#endif

end subroutine gpu_cmat_0d_list


!> Build the 0D Coulomb matrix on a CSR neighborlist on GPU
subroutine gpu_amat_0d_list(mol, list, cn, qloc, clist, rad_sp, avg_cn, &
   & kcnrad, eta, kqeta, kqeta_pre, alist, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Atomic coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Atomic local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix values on the upper triangle of list
   real(wp), intent(in) :: clist(:)

   !> Element parameters
   real(wp), intent(in) :: rad_sp(:), avg_cn(:), kcnrad(:), eta(:), kqeta(:)

   !> Hardness prefactor
   real(wp), intent(in) :: kqeta_pre

   !> Output Coulomb matrix on the upper triangle of list
   real(wp), intent(out) :: alist(:)

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ngrid_a, ngrid_e, istat
   integer(i8) :: nnz
   real(wp), device, allocatable :: d_rad_sp(:), d_avg_cn(:), d_kcnrad(:)
   real(wp), device, allocatable :: d_eta(:), d_kqeta(:), d_rad(:), d_drad(:)

   nat = mol%nat
   nsp = size(rad_sp)
   nnz = size(alist, kind=i8)

   call gpu_sync_csr_list(gpu, list)
   call gpu_sync_atoms(gpu, mol, cn=cn, qloc=qloc)

   if (.not. gpu%has_clist .or. .not. allocated(gpu%d_clist)) then
      if (allocated(gpu%d_clist)) deallocate(gpu%d_clist)
      allocate(gpu%d_clist(size(clist, kind=i8)))
      gpu%d_clist = clist
      gpu%has_clist = .true.
   end if

   if (allocated(gpu%d_alist)) then
      if (size(gpu%d_alist, kind=i8) /= nnz) deallocate(gpu%d_alist)
   end if
   if (.not. allocated(gpu%d_alist)) allocate(gpu%d_alist(nnz))
   gpu%d_alist = 0.0_wp

   allocate(d_rad_sp(nsp), d_avg_cn(nsp), d_kcnrad(nsp), d_eta(nsp), &
      & d_kqeta(nsp), d_rad(nat), d_drad(nat))
   d_rad_sp = rad_sp
   d_avg_cn = avg_cn
   d_kcnrad = kcnrad
   d_eta = eta
   d_kqeta = kqeta

   ngrid_a = (nat + 255) / 256
   call k_compute_rad<<<ngrid_a, 256>>>(nat, gpu%d_id, gpu%d_cn, d_rad_sp, &
      & d_avg_cn, d_kcnrad, d_rad, d_drad)

   if (gpu%n_upper > 0_i8) then
      ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
      call k_amat_0d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
         & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, d_rad, gpu%d_clist, gpu%d_alist)
   end if

   call k_amat_0d_diag<<<ngrid_a, 256>>>(nat, gpu%d_inl, gpu%d_id, d_rad, &
      & gpu%d_qloc, d_eta, d_kqeta, kqeta_pre, gpu%d_clist, gpu%d_alist)
   istat = cudaDeviceSynchronize()

   alist = gpu%d_alist
   gpu%has_alist = .true.
   deallocate(d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, d_rad, d_drad)
#endif

end subroutine gpu_amat_0d_list


!> Compute 0D diagonal capacitance derivatives on a CSR list on GPU
subroutine gpu_dcmat_0d_list(mol, list, cap, rvdw, kbc, dcdrdiag, dcdL, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Element parameters
   real(wp), intent(in) :: cap(:), rvdw(:, :), kbc

   !> Output diagonal capacitance position derivatives (3, nat)
   real(wp), intent(out) :: dcdrdiag(:, :)

   !> Output diagonal capacitance strain derivatives (3, 3, nat)
   real(wp), intent(out) :: dcdL(:, :, :)

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ngrid_e, istat
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_dcdrdiag(:, :), d_dcdL(:, :, :)

   nat = mol%nat
   nsp = size(cap)

   call gpu_sync_csr_list(gpu, list)
   call gpu_sync_atoms(gpu, mol)

   allocate(d_cap(nsp), d_rvdw(nsp, nsp), d_dcdrdiag(3, nat), d_dcdL(3, 3, nat))
   d_cap = cap
   d_rvdw = rvdw
   d_dcdrdiag = 0.0_wp
   d_dcdL = 0.0_wp

   if (gpu%n_upper > 0_i8) then
      ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
      call k_dcmat_0d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
         & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_cap, d_rvdw, nsp, &
         & kbc, d_dcdrdiag, d_dcdL)
   end if
   istat = cudaDeviceSynchronize()

   dcdrdiag(:, :nat) = d_dcdrdiag
   dcdL(:, :, :nat) = d_dcdL
   deallocate(d_cap, d_rvdw, d_dcdrdiag, d_dcdL)
#endif

end subroutine gpu_dcmat_0d_list


!> Compute 0D EEQ-BC gradient, stress, and CN/qloc weights on a CSR list on GPU
subroutine gpu_grad_0d_list(mol, list, cn, qloc, clist, vrhs, xtmp, dcdrdiag, &
   & dcdL, p, rad_sp, avg_cn, kcnrad, eta, kqeta, kcnchi, kqchi, cap, rvdw, &
   & kbc, kqeta_pre, alpha, beta, gradient, sigma, cnacc, qlocacc, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Cached atomic and pair arrays
   real(wp), intent(in) :: cn(:), qloc(:), clist(:), vrhs(:), xtmp(:)
   real(wp), intent(in) :: dcdrdiag(:, :), dcdL(:, :, :), p(:)

   !> Element parameters
   real(wp), intent(in) :: rad_sp(:), avg_cn(:), kcnrad(:), eta(:), kqeta(:)
   real(wp), intent(in) :: kcnchi(:), kqchi(:), cap(:), rvdw(:, :)
   real(wp), intent(in) :: kbc, kqeta_pre, alpha, beta

   !> Accumulated gradient, stress, and CN/qloc weights
   real(wp), intent(inout) :: gradient(:, :), sigma(:, :)
   real(wp), intent(out) :: cnacc(:), qlocacc(:)

   !> Persistent GPU cache (read-only reuse when already resident)
   type(mchrg_gpu_cache), intent(in) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ngrid_a, ngrid_e, ngrid_w, istat
   integer(i8) :: nnz
   logical :: reuse_gpu
   type(mchrg_gpu_cache) :: gpu_loc
   real(wp), allocatable :: h_grad(:, :), h_sigma(:, :)
   real(wp), device, allocatable :: d_rad_sp(:), d_avg_cn(:), d_kcnrad(:)
   real(wp), device, allocatable :: d_eta(:), d_kqeta(:), d_kcnchi(:), d_kqchi(:)
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_rad(:), d_drad(:), d_p(:), d_vrhs(:)
   real(wp), device, allocatable :: d_v(:), d_xtmp(:), d_dcdrdiag(:, :)
   real(wp), device, allocatable :: d_dcdL(:, :, :), d_grad(:, :), d_sigma(:, :)
   real(wp), device, allocatable :: d_cnacc(:), d_qlocacc(:)
   real(wp), device, allocatable :: d_cn(:), d_qloc(:)

   nat = mol%nat
   nsp = size(rad_sp)
   nnz = size(list%nlat, kind=i8)

   reuse_gpu = gpu%has_clist .and. gpu%nat == nat .and. gpu%nnz == nnz &
      & .and. allocated(gpu%d_clist) .and. allocated(gpu%d_xyz) &
      & .and. allocated(gpu%d_id) .and. allocated(gpu%d_edge_i) &
      & .and. (gpu%sig_complete .eqv. list%complete)
   if (.not. reuse_gpu) then
      call gpu_sync_csr_list(gpu_loc, list)
      call gpu_sync_atoms(gpu_loc, mol, cn=cn, qloc=qloc)
      allocate(gpu_loc%d_clist(size(clist, kind=i8)))
      gpu_loc%d_clist = clist
      gpu_loc%has_clist = .true.
   end if

   allocate(d_rad_sp(nsp), d_avg_cn(nsp), d_kcnrad(nsp), d_eta(nsp), &
      & d_kqeta(nsp), d_kcnchi(nsp), d_kqchi(nsp), d_cap(nsp), d_rvdw(nsp, nsp))
   d_rad_sp = rad_sp
   d_avg_cn = avg_cn
   d_kcnrad = kcnrad
   d_eta = eta
   d_kqeta = kqeta
   d_kcnchi = kcnchi
   d_kqchi = kqchi
   d_cap = cap
   d_rvdw = rvdw

   allocate(d_rad(nat), d_drad(nat), d_p(nat), d_vrhs(nat), d_v(nat), &
      & d_xtmp(nat), d_dcdrdiag(3, nat), d_dcdL(3, 3, nat))
   allocate(d_grad(3, nat), d_sigma(3, 3), d_cnacc(nat), d_qlocacc(nat))
   allocate(d_cn(nat), d_qloc(nat))

   d_cn = cn(:nat)
   d_qloc = qloc(:nat)
   d_p = p(:nat)
   d_vrhs = vrhs(:nat)
   d_v = 0.0_wp
   d_xtmp = xtmp(:nat)
   d_dcdrdiag = dcdrdiag(:, :nat)
   d_dcdL = dcdL(:, :, :nat)
   d_grad = 0.0_wp
   d_sigma = 0.0_wp
   d_cnacc = 0.0_wp
   d_qlocacc = 0.0_wp

   ngrid_a = (nat + 255) / 256
   ngrid_w = (nat + 7) / 8

   if (reuse_gpu) then
      call k_spsymv_upper_local<<<ngrid_w, 256>>>(nat, gpu%d_clist, gpu%d_inl, &
         & gpu%d_ufin, gpu%d_nlat, d_p, d_v)
      call k_compute_rad<<<ngrid_a, 256>>>(nat, gpu%d_id, d_cn, d_rad_sp, &
         & d_avg_cn, d_kcnrad, d_rad, d_drad)
      if (gpu%n_upper > 0_i8) then
         ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
         call k_grad_0d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
            & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_rad, d_drad, &
            & d_qloc, gpu%d_clist, d_p, d_vrhs, d_xtmp, d_eta, d_kqeta, d_cap, &
            & d_rvdw, nsp, kbc, kqeta_pre, alpha, beta, d_grad, d_sigma, d_cnacc)
      end if
      call k_grad_0d_diag<<<ngrid_a, 256>>>(nat, gpu%d_inl, gpu%d_id, d_rad, &
         & d_drad, d_qloc, gpu%d_clist, d_p, d_vrhs, d_v, d_xtmp, d_dcdrdiag, &
         & d_dcdL, d_eta, d_kqeta, d_kcnchi, d_kqchi, nsp, kqeta_pre, alpha, &
         & beta, d_grad, d_sigma, d_cnacc, d_qlocacc)
   else
      call k_spsymv_upper_local<<<ngrid_w, 256>>>(nat, gpu_loc%d_clist, &
         & gpu_loc%d_inl, gpu_loc%d_ufin, gpu_loc%d_nlat, d_p, d_v)
      call k_compute_rad<<<ngrid_a, 256>>>(nat, gpu_loc%d_id, d_cn, d_rad_sp, &
         & d_avg_cn, d_kcnrad, d_rad, d_drad)
      if (gpu_loc%n_upper > 0_i8) then
         ngrid_e = int((gpu_loc%n_upper + 255_i8) / 256_i8)
         call k_grad_0d_edges<<<ngrid_e, 256>>>(gpu_loc%n_upper, &
            & gpu_loc%d_edge_i, gpu_loc%d_edge_k, gpu_loc%d_nlat, &
            & gpu_loc%d_xyz, gpu_loc%d_id, d_rad, d_drad, d_qloc, &
            & gpu_loc%d_clist, d_p, d_vrhs, d_xtmp, d_eta, d_kqeta, d_cap, &
            & d_rvdw, nsp, kbc, kqeta_pre, alpha, beta, d_grad, d_sigma, d_cnacc)
      end if
      call k_grad_0d_diag<<<ngrid_a, 256>>>(nat, gpu_loc%d_inl, gpu_loc%d_id, &
         & d_rad, d_drad, d_qloc, gpu_loc%d_clist, d_p, d_vrhs, d_v, d_xtmp, &
         & d_dcdrdiag, d_dcdL, d_eta, d_kqeta, d_kcnchi, d_kqchi, nsp, &
         & kqeta_pre, alpha, beta, d_grad, d_sigma, d_cnacc, d_qlocacc)
   end if
   istat = cudaDeviceSynchronize()

   allocate(h_grad(3, nat), h_sigma(3, 3))
   h_grad = d_grad
   h_sigma = d_sigma
   gradient(:, :nat) = gradient(:, :nat) + h_grad
   sigma(:, :) = sigma(:, :) + h_sigma
   cnacc(:nat) = d_cnacc
   qlocacc(:nat) = d_qlocacc

   deallocate(d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, d_kcnchi, d_kqchi)
   deallocate(d_cap, d_rvdw, d_rad, d_drad, d_p, d_vrhs, d_v, d_xtmp, d_cn, d_qloc)
   deallocate(d_dcdrdiag, d_dcdL, d_grad, d_sigma, d_cnacc, d_qlocacc)
#endif

end subroutine gpu_grad_0d_list


!> Build the 3D periodic bond capacitance matrix on a CSR list on GPU
subroutine gpu_cmat_3d_list(mol, list, wsc, dtrans, cap, rvdw, kbc, clist, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell with pair image lists
   type(wignerseitz_cell), intent(in) :: wsc

   !> Direct lattice translation vectors (3, ntrans)
   real(wp), intent(in) :: dtrans(:, :)

   !> Element parameters
   real(wp), intent(in) :: cap(:), rvdw(:, :), kbc

   !> Output capacitance matrix on the upper triangle of list
   real(wp), intent(out) :: clist(:)

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ntrans, ngrid_a, ngrid_e, istat
   integer(i8) :: nnz
   integer, device, allocatable :: d_nimg(:), d_tridx(:)
   integer(i8), device, allocatable :: d_itr(:)
   real(wp), device, allocatable :: d_wtrans(:, :), d_dtrans(:, :)
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :), d_diag(:)

   nat = mol%nat
   nsp = size(cap)
   ntrans = size(dtrans, 2)
   nnz = size(clist, kind=i8)

   call gpu_sync_csr_list(gpu, list)
   call gpu_sync_atoms(gpu, mol)

   if (allocated(gpu%d_clist)) then
      if (size(gpu%d_clist, kind=i8) /= nnz) deallocate(gpu%d_clist)
   end if
   if (.not. allocated(gpu%d_clist)) allocate(gpu%d_clist(nnz))
   gpu%d_clist = 0.0_wp

   allocate(d_cap(nsp), d_rvdw(nsp, nsp), d_diag(nat))
   allocate(d_nimg(size(wsc%nimg_list, kind=i8)), &
      & d_itr(size(wsc%itr_list, kind=i8)), &
      & d_tridx(max(1_i8, size(wsc%tridx_list, kind=i8))), &
      & d_wtrans(3, max(1, size(wsc%trans, 2))), &
      & d_dtrans(3, ntrans))
   d_cap = cap
   d_rvdw = rvdw
   d_diag = 0.0_wp
   d_nimg = wsc%nimg_list
   d_itr = wsc%itr_list
   if (size(wsc%tridx_list, kind=i8) > 0_i8) d_tridx = wsc%tridx_list
   if (size(wsc%trans, 2) > 0) d_wtrans = wsc%trans
   d_dtrans = dtrans

   if (gpu%n_upper > 0_i8) then
      ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
      call k_cmat_3d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
         & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_cap, d_rvdw, nsp, &
         & kbc, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, ntrans, &
         & gpu%d_clist, d_diag)
   end if

   ngrid_a = (nat + 255) / 256
   call k_cmat_3d_self<<<ngrid_a, 256>>>(nat, gpu%d_inl, gpu%d_id, d_cap, &
      & d_rvdw, nsp, kbc, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, ntrans, &
      & gpu%d_clist, d_diag)
   istat = cudaDeviceSynchronize()

   clist = gpu%d_clist
   gpu%has_clist = .true.
   deallocate(d_cap, d_rvdw, d_diag, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans)
#endif

end subroutine gpu_cmat_3d_list


!> Build the 3D periodic Coulomb matrix on a CSR list on GPU
subroutine gpu_amat_3d_list(mol, list, wsc, dtrans, cn, qloc, clist, rad_sp, &
   & avg_cn, kcnrad, eta, kqeta, cap, rvdw, kbc, kqeta_pre, alist, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell with pair image lists
   type(wignerseitz_cell), intent(in) :: wsc

   !> Direct lattice translation vectors (3, ntrans)
   real(wp), intent(in) :: dtrans(:, :)

   !> Atomic and pair arrays
   real(wp), intent(in) :: cn(:), qloc(:), clist(:)

   !> Element parameters
   real(wp), intent(in) :: rad_sp(:), avg_cn(:), kcnrad(:), eta(:), kqeta(:)
   real(wp), intent(in) :: cap(:), rvdw(:, :), kbc, kqeta_pre

   !> Output Coulomb matrix on the upper triangle of list
   real(wp), intent(out) :: alist(:)

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ntrans, ngrid_a, ngrid_e, istat
   integer(i8) :: nnz
   integer, device, allocatable :: d_nimg(:), d_tridx(:)
   integer(i8), device, allocatable :: d_itr(:)
   real(wp), device, allocatable :: d_wtrans(:, :), d_dtrans(:, :)
   real(wp), device, allocatable :: d_rad_sp(:), d_avg_cn(:), d_kcnrad(:)
   real(wp), device, allocatable :: d_eta(:), d_kqeta(:), d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_rad(:), d_drad(:)

   nat = mol%nat
   nsp = size(rad_sp)
   ntrans = size(dtrans, 2)
   nnz = size(alist, kind=i8)

   call gpu_sync_csr_list(gpu, list)
   call gpu_sync_atoms(gpu, mol, cn=cn, qloc=qloc)
   if (.not. gpu%has_clist .or. .not. allocated(gpu%d_clist)) then
      if (allocated(gpu%d_clist)) deallocate(gpu%d_clist)
      allocate(gpu%d_clist(size(clist, kind=i8)))
      gpu%d_clist = clist
      gpu%has_clist = .true.
   end if
   if (allocated(gpu%d_alist)) then
      if (size(gpu%d_alist, kind=i8) /= nnz) deallocate(gpu%d_alist)
   end if
   if (.not. allocated(gpu%d_alist)) allocate(gpu%d_alist(nnz))
   gpu%d_alist = 0.0_wp

   allocate(d_rad_sp(nsp), d_avg_cn(nsp), d_kcnrad(nsp), d_eta(nsp), &
      & d_kqeta(nsp), d_cap(nsp), d_rvdw(nsp, nsp), d_rad(nat), d_drad(nat))
   allocate(d_nimg(size(wsc%nimg_list, kind=i8)), &
      & d_itr(size(wsc%itr_list, kind=i8)), &
      & d_tridx(max(1_i8, size(wsc%tridx_list, kind=i8))), &
      & d_wtrans(3, max(1, size(wsc%trans, 2))), &
      & d_dtrans(3, ntrans))
   d_rad_sp = rad_sp
   d_avg_cn = avg_cn
   d_kcnrad = kcnrad
   d_eta = eta
   d_kqeta = kqeta
   d_cap = cap
   d_rvdw = rvdw
   d_nimg = wsc%nimg_list
   d_itr = wsc%itr_list
   if (size(wsc%tridx_list, kind=i8) > 0_i8) d_tridx = wsc%tridx_list
   if (size(wsc%trans, 2) > 0) d_wtrans = wsc%trans
   d_dtrans = dtrans

   ngrid_a = (nat + 255) / 256
   call k_compute_rad<<<ngrid_a, 256>>>(nat, gpu%d_id, gpu%d_cn, d_rad_sp, &
      & d_avg_cn, d_kcnrad, d_rad, d_drad)

   if (gpu%n_upper > 0_i8) then
      ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
      call k_amat_3d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
         & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_rad, d_cap, &
         & d_rvdw, nsp, kbc, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, &
         & ntrans, gpu%d_alist)
   end if

   call k_amat_3d_diag<<<ngrid_a, 256>>>(nat, gpu%d_inl, gpu%d_id, d_rad, &
      & gpu%d_qloc, d_eta, d_kqeta, d_cap, d_rvdw, nsp, kbc, kqeta_pre, &
      & d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, ntrans, gpu%d_clist, &
      & gpu%d_alist)
   istat = cudaDeviceSynchronize()

   alist = gpu%d_alist
   gpu%has_alist = .true.
   deallocate(d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, d_cap, d_rvdw)
   deallocate(d_rad, d_drad, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans)
#endif

end subroutine gpu_amat_3d_list


!> Compute 3D periodic diagonal capacitance derivatives on a CSR list on GPU
subroutine gpu_dcmat_3d_list(mol, list, wsc, dtrans, cap, rvdw, kbc, &
   & dcdrdiag, dcdL, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell with pair image lists
   type(wignerseitz_cell), intent(in) :: wsc

   !> Direct lattice translation vectors (3, ntrans)
   real(wp), intent(in) :: dtrans(:, :)

   !> Element parameters
   real(wp), intent(in) :: cap(:), rvdw(:, :), kbc

   !> Output diagonal capacitance derivatives
   real(wp), intent(out) :: dcdrdiag(:, :), dcdL(:, :, :)

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ntrans, ngrid_a, ngrid_e, istat
   integer, device, allocatable :: d_nimg(:), d_tridx(:)
   integer(i8), device, allocatable :: d_itr(:)
   real(wp), device, allocatable :: d_wtrans(:, :), d_dtrans(:, :)
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_dcdrdiag(:, :), d_dcdL(:, :, :)

   nat = mol%nat
   nsp = size(cap)
   ntrans = size(dtrans, 2)

   call gpu_sync_csr_list(gpu, list)
   call gpu_sync_atoms(gpu, mol)

   allocate(d_cap(nsp), d_rvdw(nsp, nsp), d_dcdrdiag(3, nat), d_dcdL(3, 3, nat))
   allocate(d_nimg(size(wsc%nimg_list, kind=i8)), &
      & d_itr(size(wsc%itr_list, kind=i8)), &
      & d_tridx(max(1_i8, size(wsc%tridx_list, kind=i8))), &
      & d_wtrans(3, max(1, size(wsc%trans, 2))), &
      & d_dtrans(3, ntrans))
   d_cap = cap
   d_rvdw = rvdw
   d_dcdrdiag = 0.0_wp
   d_dcdL = 0.0_wp
   d_nimg = wsc%nimg_list
   d_itr = wsc%itr_list
   if (size(wsc%tridx_list, kind=i8) > 0_i8) d_tridx = wsc%tridx_list
   if (size(wsc%trans, 2) > 0) d_wtrans = wsc%trans
   d_dtrans = dtrans

   if (gpu%n_upper > 0_i8) then
      ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
      call k_dcmat_3d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
         & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_cap, d_rvdw, nsp, &
         & kbc, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, ntrans, &
         & d_dcdrdiag, d_dcdL)
   end if

   ngrid_a = (nat + 255) / 256
   call k_dcmat_3d_self<<<ngrid_a, 256>>>(nat, gpu%d_inl, gpu%d_id, d_cap, &
      & d_rvdw, nsp, kbc, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, ntrans, &
      & d_dcdL)
   istat = cudaDeviceSynchronize()

   dcdrdiag(:, :nat) = d_dcdrdiag
   dcdL(:, :, :nat) = d_dcdL
   deallocate(d_cap, d_rvdw, d_dcdrdiag, d_dcdL, d_nimg, d_itr, d_tridx, &
      & d_wtrans, d_dtrans)
#endif

end subroutine gpu_dcmat_3d_list


!> Compute 3D periodic EEQ-BC gradient, stress, and CN/qloc weights on GPU
subroutine gpu_grad_3d_list(mol, list, wsc, dtrans, cn, qloc, clist, vrhs, &
   & xtmp, dcdrdiag, dcdL, p, rad_sp, avg_cn, kcnrad, eta, kqeta, kcnchi, &
   & kqchi, cap, rvdw, kbc, kqeta_pre, alpha, beta, gradient, sigma, cnacc, &
   & qlocacc, gpu)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Wigner-Seitz cell
   type(wignerseitz_cell), intent(in) :: wsc

   !> Direct lattice translation vectors
   real(wp), intent(in) :: dtrans(:, :)

   !> Cached atomic and pair arrays
   real(wp), intent(in) :: cn(:), qloc(:), clist(:), vrhs(:), xtmp(:)
   real(wp), intent(in) :: dcdrdiag(:, :), dcdL(:, :, :), p(:)

   !> Element parameters
   real(wp), intent(in) :: rad_sp(:), avg_cn(:), kcnrad(:), eta(:), kqeta(:)
   real(wp), intent(in) :: kcnchi(:), kqchi(:), cap(:), rvdw(:, :)
   real(wp), intent(in) :: kbc, kqeta_pre, alpha, beta

   !> Accumulated gradient, stress, and CN/qloc weights
   real(wp), intent(inout) :: gradient(:, :), sigma(:, :)
   real(wp), intent(out) :: cnacc(:), qlocacc(:)

   !> Persistent GPU cache (read-only reuse when already resident)
   type(mchrg_gpu_cache), intent(in) :: gpu

#ifdef WITH_CUDA
   integer :: nat, nsp, ntrans, ngrid_a, ngrid_e, ngrid_w, istat
   integer(i8) :: nnz
   logical :: reuse_gpu
   type(mchrg_gpu_cache) :: gpu_loc
   real(wp), allocatable :: h_grad(:, :), h_sigma(:, :)
   integer, device, allocatable :: d_nimg(:), d_tridx(:)
   integer(i8), device, allocatable :: d_itr(:)
   real(wp), device, allocatable :: d_wtrans(:, :), d_dtrans(:, :)
   real(wp), device, allocatable :: d_rad_sp(:), d_avg_cn(:), d_kcnrad(:)
   real(wp), device, allocatable :: d_eta(:), d_kqeta(:), d_kcnchi(:), d_kqchi(:)
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_rad(:), d_drad(:), d_p(:), d_vrhs(:)
   real(wp), device, allocatable :: d_v(:), d_xtmp(:), d_dcdrdiag(:, :)
   real(wp), device, allocatable :: d_dcdL(:, :, :), d_grad(:, :), d_sigma(:, :)
   real(wp), device, allocatable :: d_cnacc(:), d_qlocacc(:), d_cn(:), d_qloc(:)

   nat = mol%nat
   nsp = size(rad_sp)
   ntrans = size(dtrans, 2)
   nnz = size(list%nlat, kind=i8)

   reuse_gpu = gpu%has_clist .and. gpu%nat == nat .and. gpu%nnz == nnz &
      & .and. allocated(gpu%d_clist) .and. allocated(gpu%d_xyz) &
      & .and. allocated(gpu%d_id) .and. allocated(gpu%d_edge_i) &
      & .and. (gpu%sig_complete .eqv. list%complete)
   if (.not. reuse_gpu) then
      call gpu_sync_csr_list(gpu_loc, list)
      call gpu_sync_atoms(gpu_loc, mol, cn=cn, qloc=qloc)
      allocate(gpu_loc%d_clist(size(clist, kind=i8)))
      gpu_loc%d_clist = clist
      gpu_loc%has_clist = .true.
   end if

   allocate(d_rad_sp(nsp), d_avg_cn(nsp), d_kcnrad(nsp), d_eta(nsp), &
      & d_kqeta(nsp), d_kcnchi(nsp), d_kqchi(nsp), d_cap(nsp), d_rvdw(nsp, nsp))
   d_rad_sp = rad_sp
   d_avg_cn = avg_cn
   d_kcnrad = kcnrad
   d_eta = eta
   d_kqeta = kqeta
   d_kcnchi = kcnchi
   d_kqchi = kqchi
   d_cap = cap
   d_rvdw = rvdw

   allocate(d_nimg(size(wsc%nimg_list, kind=i8)), &
      & d_itr(size(wsc%itr_list, kind=i8)), &
      & d_tridx(max(1_i8, size(wsc%tridx_list, kind=i8))), &
      & d_wtrans(3, max(1, size(wsc%trans, 2))), &
      & d_dtrans(3, ntrans))
   d_nimg = wsc%nimg_list
   d_itr = wsc%itr_list
   if (size(wsc%tridx_list, kind=i8) > 0_i8) d_tridx = wsc%tridx_list
   if (size(wsc%trans, 2) > 0) d_wtrans = wsc%trans
   d_dtrans = dtrans

   allocate(d_rad(nat), d_drad(nat), d_p(nat), d_vrhs(nat), d_v(nat), &
      & d_xtmp(nat), d_dcdrdiag(3, nat), d_dcdL(3, 3, nat))
   allocate(d_grad(3, nat), d_sigma(3, 3), d_cnacc(nat), d_qlocacc(nat))
   allocate(d_cn(nat), d_qloc(nat))

   d_cn = cn(:nat)
   d_qloc = qloc(:nat)
   d_p = p(:nat)
   d_vrhs = vrhs(:nat)
   d_v = 0.0_wp
   d_xtmp = xtmp(:nat)
   d_dcdrdiag = dcdrdiag(:, :nat)
   d_dcdL = dcdL(:, :, :nat)
   d_grad = 0.0_wp
   d_sigma = 0.0_wp
   d_cnacc = 0.0_wp
   d_qlocacc = 0.0_wp

   ngrid_a = (nat + 255) / 256
   ngrid_w = (nat + 7) / 8

   if (reuse_gpu) then
      call k_spsymv_upper_local<<<ngrid_w, 256>>>(nat, gpu%d_clist, gpu%d_inl, &
         & gpu%d_ufin, gpu%d_nlat, d_p, d_v)
      call k_compute_rad<<<ngrid_a, 256>>>(nat, gpu%d_id, d_cn, d_rad_sp, &
         & d_avg_cn, d_kcnrad, d_rad, d_drad)
      if (gpu%n_upper > 0_i8) then
         ngrid_e = int((gpu%n_upper + 255_i8) / 256_i8)
         call k_grad_3d_edges<<<ngrid_e, 256>>>(gpu%n_upper, gpu%d_edge_i, &
            & gpu%d_edge_k, gpu%d_nlat, gpu%d_xyz, gpu%d_id, d_rad, d_drad, &
            & d_qloc, d_p, d_vrhs, d_xtmp, d_eta, d_kqeta, d_cap, d_rvdw, &
            & nsp, kbc, kqeta_pre, alpha, beta, d_nimg, d_itr, d_tridx, &
            & d_wtrans, d_dtrans, ntrans, d_grad, d_sigma, d_cnacc)
      end if
      call k_grad_3d_diag<<<ngrid_a, 256>>>(nat, gpu%d_inl, gpu%d_id, d_rad, &
         & d_drad, d_qloc, gpu%d_clist, d_p, d_vrhs, d_v, d_xtmp, d_dcdrdiag, &
         & d_dcdL, d_eta, d_kqeta, d_kcnchi, d_kqchi, d_cap, d_rvdw, nsp, kbc, &
         & kqeta_pre, alpha, beta, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, &
         & ntrans, d_grad, d_sigma, d_cnacc, d_qlocacc)
   else
      call k_spsymv_upper_local<<<ngrid_w, 256>>>(nat, gpu_loc%d_clist, &
         & gpu_loc%d_inl, gpu_loc%d_ufin, gpu_loc%d_nlat, d_p, d_v)
      call k_compute_rad<<<ngrid_a, 256>>>(nat, gpu_loc%d_id, d_cn, d_rad_sp, &
         & d_avg_cn, d_kcnrad, d_rad, d_drad)
      if (gpu_loc%n_upper > 0_i8) then
         ngrid_e = int((gpu_loc%n_upper + 255_i8) / 256_i8)
         call k_grad_3d_edges<<<ngrid_e, 256>>>(gpu_loc%n_upper, &
            & gpu_loc%d_edge_i, gpu_loc%d_edge_k, gpu_loc%d_nlat, &
            & gpu_loc%d_xyz, gpu_loc%d_id, d_rad, d_drad, d_qloc, d_p, d_vrhs, &
            & d_xtmp, d_eta, d_kqeta, d_cap, d_rvdw, nsp, kbc, kqeta_pre, &
            & alpha, beta, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans, ntrans, &
            & d_grad, d_sigma, d_cnacc)
      end if
      call k_grad_3d_diag<<<ngrid_a, 256>>>(nat, gpu_loc%d_inl, gpu_loc%d_id, &
         & d_rad, d_drad, d_qloc, gpu_loc%d_clist, d_p, d_vrhs, d_v, d_xtmp, &
         & d_dcdrdiag, d_dcdL, d_eta, d_kqeta, d_kcnchi, d_kqchi, d_cap, &
         & d_rvdw, nsp, kbc, kqeta_pre, alpha, beta, d_nimg, d_itr, d_tridx, &
         & d_wtrans, d_dtrans, ntrans, d_grad, d_sigma, d_cnacc, d_qlocacc)
   end if
   istat = cudaDeviceSynchronize()

   allocate(h_grad(3, nat), h_sigma(3, 3))
   h_grad = d_grad
   h_sigma = d_sigma
   gradient(:, :nat) = gradient(:, :nat) + h_grad
   sigma(:, :) = sigma(:, :) + h_sigma
   cnacc(:nat) = d_cnacc
   qlocacc(:nat) = d_qlocacc

   deallocate(d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, d_kcnchi, d_kqchi)
   deallocate(d_cap, d_rvdw, d_nimg, d_itr, d_tridx, d_wtrans, d_dtrans)
   deallocate(d_rad, d_drad, d_p, d_vrhs, d_v, d_xtmp, d_dcdrdiag, d_dcdL)
   deallocate(d_grad, d_sigma, d_cnacc, d_qlocacc, d_cn, d_qloc)
#endif

end subroutine gpu_grad_3d_list


end module multicharge_gpu_eeqbc
