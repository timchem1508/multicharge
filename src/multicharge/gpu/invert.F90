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

!> @file multicharge/gpu/invert.F90
!> Batched CUDA Fortran Block-CG sparse inverse on CSR neighborlists

!> GPU-accelerated sparse matrix inversion (invert_list) via batched Block CG
module multicharge_gpu_invert
   use mctc_env, only : wp, i8, error_type, fatal_error
   use mctc_csrlist, only : csr_list, find_lower_start
   use mctc_io_structure_atomsort, only : get_spatial_order
   use multicharge_linal, only : get_transposed_positions
#ifdef WITH_CUDA
   use cudafor
   use multicharge_gpu_state, only : gpu_build_ufin_host
#endif
   implicit none
   private

   public :: gpu_invert_list_csr

   !> Number of columns per block (matches block_size_def in cg.f90)
   integer, parameter :: blk_dim = 16

   !> Positive number used to prevent division by zero
   real(wp), parameter :: eps = tiny(1.0_wp)

   !> Relative eigenvalue threshold of the Gram matrix
   real(wp), parameter :: orth_thr = 1.0e3_wp * epsilon(1.0_wp)


contains


#ifdef WITH_CUDA

!> Device kernel: expand upper-triangle alist on hlist to full symmetric afull on list
attributes(global) subroutine k_inv_expand_a(ndim, inl, ufin, tpos, hinl, &
   & a_upper, a_full, diag)

   integer, value :: ndim
   integer(i8), intent(in) :: inl(ndim + 1), ufin(ndim), tpos(*), hinl(ndim + 1)
   real(wp), intent(in) :: a_upper(*)
   real(wp), intent(out) :: a_full(*), diag(ndim)

   integer :: iat
   integer(i8) :: kat, ist, hoff, uend
   real(wp) :: val

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > ndim) return

   ist = inl(iat)
   hoff = ist - hinl(iat)
   uend = ufin(iat)
   val = a_upper(ist - hoff)
   diag(iat) = val
   a_full(ist) = val
   do kat = ist + 1_i8, uend
      val = a_upper(kat - hoff)
      a_full(kat) = val
      a_full(tpos(kat)) = val
   end do

end subroutine k_inv_expand_a


!> Device kernel: populate per-block global-to-subsystem index map loc(iat, ib)
attributes(global) subroutine k_inv_fill_loc(n_tot, ndim, row_blk, sidx_all, &
   & diag, prec, loc_map)

   integer, value :: n_tot, ndim
   integer, intent(in) :: row_blk(n_tot), sidx_all(n_tot)
   real(wp), intent(in) :: diag(ndim)
   real(wp), intent(out) :: prec(n_tot)
   integer, intent(inout) :: loc_map(ndim, *)

   integer :: isub, iat, ib

   isub = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (isub > n_tot) return

   iat = sidx_all(isub)
   ib = row_blk(isub)
   loc_map(iat, ib) = isub
   prec(isub) = 1.0_wp / (diag(iat) + eps)

end subroutine k_inv_fill_loc


!> Device kernel: initialize diagonal guess X_0 on GPU
attributes(global) subroutine k_inv_init_x0(nbatch, ndim, blk_ncol, blk_cols, &
   & loc_map, prec, xmat)

   integer, value :: nbatch, ndim
   integer, intent(in) :: blk_ncol(nbatch), blk_cols(blk_dim, nbatch)
   integer, intent(in) :: loc_map(ndim, nbatch)
   real(wp), intent(in) :: prec(*)
   real(wp), intent(inout) :: xmat(blk_dim, *)

   integer :: ib, ivec, iat, isub

   ivec = threadIdx%x
   ib = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (ib > nbatch) return
   if (ivec > blk_ncol(ib)) return

   iat = blk_cols(ivec, ib)
   isub = loc_map(iat, ib)
   xmat(ivec, isub) = prec(isub)

end subroutine k_inv_init_x0


!> Device kernel: form initial residual R_0 = I_S - Q_0, Z_0 = prec * R_0, and norms
attributes(global) subroutine k_inv_init_rz_norm(n_tot, row_blk, blk_ncol, &
   & blk_cols, sidx_all, prec, qmat, rmat, zmat, resnorm)

   integer, value :: n_tot
   integer, intent(in) :: row_blk(n_tot), blk_ncol(*), blk_cols(blk_dim, *)
   integer, intent(in) :: sidx_all(n_tot)
   real(wp), intent(in) :: prec(n_tot), qmat(blk_dim, n_tot)
   real(wp), intent(out) :: rmat(blk_dim, n_tot), zmat(blk_dim, n_tot)
   real(wp), intent(inout) :: resnorm(blk_dim, *)

   integer :: ivec, isub, ib
   real(wp) :: ri, old

   ivec = threadIdx%x
   isub = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (isub > n_tot) return

   ib = row_blk(isub)
   if (ivec > blk_ncol(ib)) then
      rmat(ivec, isub) = 0.0_wp
      zmat(ivec, isub) = 0.0_wp
      return
   end if

   if (sidx_all(isub) == blk_cols(ivec, ib)) then
      ri = 1.0_wp - qmat(ivec, isub)
   else
      ri = -qmat(ivec, isub)
   end if
   rmat(ivec, isub) = ri
   zmat(ivec, isub) = prec(isub) * ri
   old = atomicAdd(resnorm(ivec, ib), ri * ri)

end subroutine k_inv_init_rz_norm


!> Zero-copy, zero-atomic batched CSR SpMM directly from global symmetric afull
!> Grid: (n_tot + 15) / 16 blocks of (16, 16) threads; threadIdx%x = col 1..16
attributes(global) subroutine k_batch_sub_spmm(n_tot, ndim, row_blk, sidx_all, &
   & blk_nrank, blk_active, inl, nlat, afull, loc_map, vec, avec)

   integer, value :: n_tot, ndim
   integer, intent(in) :: row_blk(n_tot), sidx_all(n_tot)
   integer, intent(in) :: blk_nrank(*), blk_active(*), nlat(*), loc_map(ndim, *)
   integer(i8), intent(in) :: inl(ndim + 1)
   real(wp), intent(in) :: afull(*), vec(blk_dim, n_tot)
   real(wp), intent(out) :: avec(blk_dim, n_tot)

   integer :: ivec, isub, ib, nrank, iat, jsub
   integer(i8) :: k, kst, kend
   real(wp) :: acc

   ivec = threadIdx%x
   isub = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (isub > n_tot) return

   ib = row_blk(isub)
   if (blk_active(ib) == 0) return
   nrank = blk_nrank(ib)
   if (ivec > nrank) return

   iat = sidx_all(isub)
   acc = 0.0_wp
   kst = inl(iat)
   kend = inl(iat + 1) - 1_i8
   do k = kst, kend
      jsub = loc_map(nlat(k), ib)
      if (jsub /= 0) acc = acc + afull(k) * vec(ivec, jsub)
   end do
   avec(ivec, isub) = acc

end subroutine k_batch_sub_spmm


!> Faster tiled per-block matrix product: out_g(a, b, ib) = sum_s A(a, s) * B(b, s)
!> Grid: dim3(ntiles, nbatch, 1), blockDim = 256 (each thread handles one (a, b) pair)
attributes(global) subroutine k_batch_mat_prod_tiled(nbatch, blk_off, &
   & blk_active, nrows_a, nrows_b, amat, bmat, out_g)

   integer, value :: nbatch
   integer, intent(in) :: blk_off(nbatch + 1), blk_active(nbatch)
   integer, intent(in) :: nrows_a(nbatch), nrows_b(nbatch)
   real(wp), intent(in) :: amat(blk_dim, *), bmat(blk_dim, *)
   real(wp), intent(inout) :: out_g(blk_dim, blk_dim, nbatch)

   integer :: ib, tid, tile, ntiles, i0, i1, nsub, s0, s1, na, nb, a, b, s
   real(wp) :: acc, old

   ib = blockIdx%y
   if (ib > nbatch) return
   if (blk_active(ib) == 0) return

   tid = threadIdx%x
   a = iand(tid - 1, 15) + 1
   b = ishft(tid - 1, -4) + 1
   na = nrows_a(ib)
   nb = nrows_b(ib)
   if (a > na .or. b > nb) return

   i0 = blk_off(ib)
   i1 = blk_off(ib + 1)
   nsub = i1 - i0
   ntiles = gridDim%x
   tile = blockIdx%x - 1

   s0 = i0 + (tile * nsub) / ntiles + 1
   s1 = i0 + ((tile + 1) * nsub) / ntiles
   acc = 0.0_wp
   do s = s0, s1
      acc = acc + amat(a, s) * bmat(b, s)
   end do
   old = atomicAdd(out_g(a, b, ib), acc)

end subroutine k_batch_mat_prod_tiled


!> Zero active (16, 16, nbatch) small matrices
attributes(global) subroutine k_zero_small(nbatch, blk_active, mat)

   integer, value :: nbatch
   integer, intent(in) :: blk_active(nbatch)
   real(wp), intent(inout) :: mat(blk_dim, blk_dim, nbatch)
   integer :: tid, ib, a, b

   ib = blockIdx%y
   if (ib > nbatch) return
   if (blk_active(ib) == 0) return
   tid = threadIdx%x
   a = iand(tid - 1, 15) + 1
   b = ishft(tid - 1, -4) + 1
   mat(a, b, ib) = 0.0_wp

end subroutine k_zero_small


!> Device kernel: in-place Cholesky factorization of dtad(1:nrank, 1:nrank, ib)
!> and solve for rhs(1:nrank, 1:ncol, ib) = dtad^-1 * rhs
attributes(global) subroutine k_batch_chol_solve(nbatch, blk_active, &
   & blk_nrank, blk_ncol, dtad, rhs, do_factor, fail_flag)

   integer, value :: nbatch, do_factor
   integer, intent(in) :: blk_active(nbatch), blk_nrank(nbatch), blk_ncol(nbatch)
   real(wp), intent(inout) :: dtad(blk_dim, blk_dim, nbatch)
   real(wp), intent(inout) :: rhs(blk_dim, blk_dim, nbatch)
   integer, intent(inout) :: fail_flag(1)

   integer :: ib, nr, nc, i, j, k, col, oldi
   real(wp) :: s

   ib = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (ib > nbatch) return
   if (blk_active(ib) == 0) return

   nr = blk_nrank(ib)
   nc = blk_ncol(ib)

   if (do_factor /= 0) then
      do j = 1, nr
         s = dtad(j, j, ib)
         do k = 1, j - 1
            s = s - dtad(j, k, ib) * dtad(j, k, ib)
         end do
         if (s <= 0.0_wp) then
            oldi = atomicAdd(fail_flag(1), 1)
            return
         end if
         dtad(j, j, ib) = sqrt(s)
         do i = j + 1, nr
            s = dtad(i, j, ib)
            do k = 1, j - 1
               s = s - dtad(i, k, ib) * dtad(j, k, ib)
            end do
            dtad(i, j, ib) = s / dtad(j, j, ib)
         end do
      end do
   end if

   do col = 1, nc
      do i = 1, nr
         s = rhs(i, col, ib)
         do k = 1, i - 1
            s = s - dtad(i, k, ib) * rhs(k, col, ib)
         end do
         rhs(i, col, ib) = s / dtad(i, i, ib)
      end do
      do i = nr, 1, -1
         s = rhs(i, col, ib)
         do k = i + 1, nr
            s = s - dtad(k, i, ib) * rhs(k, col, ib)
         end do
         rhs(i, col, ib) = s / dtad(i, i, ib)
      end do
   end do

end subroutine k_batch_chol_solve


!> Device kernel: update X += step^T * P, R -= step^T * Q, Z = prec * R,
!> and accumulate squared residual norms resnorm(1:ncol, ib)
attributes(global) subroutine k_batch_update_xr_z(n_tot, row_blk, blk_active, &
   & blk_nrank, blk_ncol, step, prec, pmat, qmat, xmat, rmat, zmat, resnorm)

   integer, value :: n_tot
   integer, intent(in) :: row_blk(n_tot), blk_active(*), blk_nrank(*), blk_ncol(*)
   real(wp), intent(in) :: step(blk_dim, blk_dim, *), prec(n_tot)
   real(wp), intent(in) :: pmat(blk_dim, n_tot), qmat(blk_dim, n_tot)
   real(wp), intent(inout) :: xmat(blk_dim, n_tot), rmat(blk_dim, n_tot)
   real(wp), intent(out) :: zmat(blk_dim, n_tot)
   real(wp), intent(inout) :: resnorm(blk_dim, *)

   integer :: ivec, isub, ib, nr, nc, k
   real(wp) :: dx, dr, ri, old

   ivec = threadIdx%x
   isub = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (isub > n_tot) return

   ib = row_blk(isub)
   if (blk_active(ib) == 0) return
   nc = blk_ncol(ib)
   if (ivec > nc) return
   nr = blk_nrank(ib)

   dx = 0.0_wp
   dr = 0.0_wp
   do k = 1, nr
      dx = dx + step(k, ivec, ib) * pmat(k, isub)
      dr = dr + step(k, ivec, ib) * qmat(k, isub)
   end do
   xmat(ivec, isub) = xmat(ivec, isub) + dx
   ri = rmat(ivec, isub) - dr
   rmat(ivec, isub) = ri
   zmat(ivec, isub) = prec(isub) * ri
   old = atomicAdd(resnorm(ivec, ib), ri * ri)

end subroutine k_batch_update_xr_z


!> Device kernel: update Z = Z - updfact^T * P
attributes(global) subroutine k_batch_update_z(n_tot, row_blk, blk_active, &
   & blk_nrank, blk_ncol, updfact, pmat, zmat)

   integer, value :: n_tot
   integer, intent(in) :: row_blk(n_tot), blk_active(*), blk_nrank(*), blk_ncol(*)
   real(wp), intent(in) :: updfact(blk_dim, blk_dim, *), pmat(blk_dim, n_tot)
   real(wp), intent(inout) :: zmat(blk_dim, n_tot)

   integer :: ivec, isub, ib, nr, nc, k
   real(wp) :: dz

   ivec = threadIdx%x
   isub = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (isub > n_tot) return

   ib = row_blk(isub)
   if (blk_active(ib) == 0) return
   nc = blk_ncol(ib)
   if (ivec > nc) return
   nr = blk_nrank(ib)

   dz = 0.0_wp
   do k = 1, nr
      dz = dz + updfact(k, ivec, ib) * pmat(k, isub)
   end do
   zmat(ivec, isub) = zmat(ivec, isub) - dz

end subroutine k_batch_update_z


!> Device kernel: check convergence for each block and update blk_active
attributes(global) subroutine k_batch_check_conv(nbatch, tol_square, it, &
   & blk_ncol, resnorm, blk_active, blk_niter, any_active)

   integer, value :: nbatch, it
   real(wp), value :: tol_square
   integer, intent(in) :: blk_ncol(nbatch)
   real(wp), intent(in) :: resnorm(blk_dim, nbatch)
   integer, intent(inout) :: blk_active(nbatch), blk_niter(nbatch), any_active(1)

   integer :: ib, ivec, oldi
   real(wp) :: rmax

   ib = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (ib > nbatch) return
   if (blk_active(ib) == 0) return

   rmax = 0.0_wp
   do ivec = 1, blk_ncol(ib)
      if (resnorm(ivec, ib) > rmax) rmax = resnorm(ivec, ib)
   end do
   if (rmax <= tol_square) then
      blk_active(ib) = 0
      blk_niter(ib) = it
   else
      oldi = atomicAdd(any_active(1), 1)
   end if

end subroutine k_batch_check_conv


!> Device kernel: scale-invariant cyclic Jacobi eigendecomposition of Gram matrices
attributes(global) subroutine k_batch_jacobi_orth(nbatch, blk_active, &
   & blk_ncol, gram, evec, blk_nrank, check_collapse, fail_flag)

   integer, value :: nbatch, check_collapse
   integer, intent(inout) :: blk_active(nbatch)
   integer, intent(in) :: blk_ncol(nbatch)
   real(wp), intent(inout) :: gram(blk_dim, blk_dim, nbatch)
   real(wp), intent(out) :: evec(blk_dim, blk_dim, nbatch)
   integer, intent(out) :: blk_nrank(nbatch)
   integer, intent(inout) :: fail_flag(1)

   integer :: ib, nc, p, q, i, sweep, nr, idx_max, ord(blk_dim), tmp_i, oldi
   real(wp) :: a(blk_dim, blk_dim), v(blk_dim, blk_dim), ev(blk_dim)
   real(wp) :: apq, app, aqq, tau, t, c, s, aip, aiq, vip, viq, emax, thr, gscale

   ib = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (ib > nbatch) return
   if (blk_active(ib) == 0) return

   nc = blk_ncol(ib)
   gscale = 0.0_wp
   do q = 1, nc
      do p = 1, nc
         a(p, q) = 0.5_wp * (gram(p, q, ib) + gram(q, p, ib))
         if (abs(a(p, q)) > gscale) gscale = abs(a(p, q))
         v(p, q) = 0.0_wp
      end do
      v(q, q) = 1.0_wp
   end do

   if (gscale <= eps) then
      blk_nrank(ib) = 0
      if (check_collapse /= 0) then
         oldi = atomicAdd(fail_flag(1), 1)
      else
         blk_active(ib) = 0
      end if
      return
   end if

   do q = 1, nc
      do p = 1, nc
         a(p, q) = a(p, q) / gscale
      end do
   end do

   do sweep = 1, 30
      thr = 0.0_wp
      do p = 1, nc - 1
         do q = p + 1, nc
            apq = a(p, q)
            if (abs(apq) > thr) thr = abs(apq)
         end do
      end do
      if (thr <= 1.0e-15_wp) exit

      do p = 1, nc - 1
         do q = p + 1, nc
            apq = a(p, q)
            app = a(p, p)
            aqq = a(q, q)
            if (abs(apq) <= 1.0e-16_wp * sqrt(abs(app * aqq) + 1.0e-30_wp)) cycle
            tau = (aqq - app) / (2.0_wp * apq)
            if (tau >= 0.0_wp) then
               t = 1.0_wp / (tau + sqrt(1.0_wp + tau * tau))
            else
               t = -1.0_wp / (-tau + sqrt(1.0_wp + tau * tau))
            end if
            c = 1.0_wp / sqrt(1.0_wp + t * t)
            s = t * c

            a(p, p) = app - t * apq
            a(q, q) = aqq + t * apq
            a(p, q) = 0.0_wp
            a(q, p) = 0.0_wp

            do i = 1, nc
               if (i /= p .and. i /= q) then
                  aip = a(i, p)
                  aiq = a(i, q)
                  a(i, p) = c * aip - s * aiq
                  a(p, i) = a(i, p)
                  a(i, q) = s * aip + c * aiq
                  a(q, i) = a(i, q)
               end if
               vip = v(i, p)
               viq = v(i, q)
               v(i, p) = c * vip - s * viq
               v(i, q) = s * vip + c * viq
            end do
         end do
      end do
   end do

   do i = 1, nc
      ev(i) = a(i, i)
      ord(i) = i
   end do
   do i = 1, nc - 1
      idx_max = i
      do q = i + 1, nc
         if (ev(ord(q)) > ev(ord(idx_max))) idx_max = q
      end do
      if (idx_max /= i) then
         tmp_i = ord(i)
         ord(i) = ord(idx_max)
         ord(idx_max) = tmp_i
      end if
   end do

   emax = ev(ord(1))
   nr = 0
   if (emax * gscale > eps) then
      do i = 1, nc
         if (ev(ord(i)) > orth_thr * emax) nr = nr + 1
      end do
   end if
   blk_nrank(ib) = nr

   if (nr == 0) then
      if (check_collapse /= 0) then
         oldi = atomicAdd(fail_flag(1), 1)
      else
         blk_active(ib) = 0
      end if
      return
   end if

   do i = 1, nr
      q = ord(i)
      do p = 1, nc
         evec(i, p, ib) = v(p, q)
      end do
   end do

end subroutine k_batch_jacobi_orth


!> Device kernel: project P = E * Z and accumulate row norms vnorm(1:nrank, ib)
attributes(global) subroutine k_batch_proj_p(n_tot, row_blk, blk_active, &
   & blk_ncol, blk_nrank, evec, zmat, pmat, vnorm)

   integer, value :: n_tot
   integer, intent(in) :: row_blk(n_tot), blk_active(*), blk_ncol(*), blk_nrank(*)
   real(wp), intent(in) :: evec(blk_dim, blk_dim, *), zmat(blk_dim, n_tot)
   real(wp), intent(out) :: pmat(blk_dim, n_tot)
   real(wp), intent(inout) :: vnorm(blk_dim, *)

   integer :: ivec, isub, ib, nc, nr, k
   real(wp) :: val, old

   ivec = threadIdx%x
   isub = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (isub > n_tot) return

   ib = row_blk(isub)
   if (blk_active(ib) == 0) return
   nr = blk_nrank(ib)
   if (ivec > nr) then
      pmat(ivec, isub) = 0.0_wp
      return
   end if
   nc = blk_ncol(ib)

   val = 0.0_wp
   do k = 1, nc
      val = val + evec(ivec, k, ib) * zmat(k, isub)
   end do
   pmat(ivec, isub) = val
   old = atomicAdd(vnorm(ivec, ib), val * val)

end subroutine k_batch_proj_p


!> Device kernel: normalize rows of P by 1 / sqrt(vnorm)
attributes(global) subroutine k_batch_norm_p(n_tot, row_blk, blk_active, &
   & blk_nrank, vnorm, pmat)

   integer, value :: n_tot
   integer, intent(in) :: row_blk(n_tot), blk_active(*), blk_nrank(*)
   real(wp), intent(in) :: vnorm(blk_dim, *)
   real(wp), intent(inout) :: pmat(blk_dim, n_tot)

   integer :: ivec, isub, ib

   ivec = threadIdx%x
   isub = (blockIdx%x - 1) * blockDim%y + threadIdx%y
   if (isub > n_tot) return

   ib = row_blk(isub)
   if (blk_active(ib) == 0) return
   if (ivec > blk_nrank(ib)) return
   pmat(ivec, isub) = pmat(ivec, isub) / sqrt(vnorm(ivec, ib) + eps)

end subroutine k_batch_norm_p

#endif


!> Sort an integer array in ascending order in place (Shell sort)
pure subroutine sort_int(arr)
   integer, intent(inout) :: arr(:)
   integer, parameter :: gaps(9) = [1750, 701, 301, 132, 57, 23, 10, 4, 1]
   integer :: n, igap, gap, i, j, val

   n = size(arr)
   do igap = 1, size(gaps)
      gap = gaps(igap)
      if (gap >= n) cycle
      do i = gap + 1, n
         val = arr(i)
         j = i
         do while (j > gap)
            if (arr(j - gap) <= val) exit
            arr(j) = arr(j - gap)
            j = j - gap
         end do
         arr(j) = val
      end do
   end do
end subroutine sort_int


!> Batched GPU Block-CG inversion of an SPD matrix on a CSR neighborlist
subroutine gpu_invert_list_csr(alist, list, hlist, ainvlist, maxit, invtol, &
   & xyz, error, stats_out)

   !> Coefficient matrix values on the upper triangle of hlist
   real(wp), intent(in) :: alist(:)

   !> Sorted complete neighborlist selecting the subsystems
   type(csr_list), intent(in) :: list

   !> Sorted list holding the matrix and inverse values (half or complete)
   type(csr_list), intent(in) :: hlist

   !> Output inverse values on the upper triangle of hlist
   real(wp), intent(out) :: ainvlist(:)

   !> Maximum Block-CG iterations per subsystem
   integer, intent(in) :: maxit

   !> Convergence tolerance
   real(wp), intent(in) :: invtol

   !> Optional Cartesian coordinates for spatially compact blocks
   real(wp), intent(in), optional :: xyz(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional summary statistics: [nblk, sumsub, maxsub, sumiter, maxiter]
   integer(i8), intent(out), optional :: stats_out(5)

#ifdef WITH_CUDA
   integer :: ndim, nblk, max_batch, ib0, ib1, nbatch, ib, iat, jat, isub, ivec
   integer :: ncol, nsub, n_tot, it, ntiles, ngrid_b, ngrid_a, ngrid_t, istat
   integer :: h_fail(2), h_any(1)
   integer(i8) :: kat, nnz, n_upper, sumsub, sumiter, maxsub, maxiter
   real(wp) :: tol_square
   type(dim3) :: blk2d, grid_rows, grid_cols, grid_small, grid_tiled

   integer, allocatable :: order(:), blk_off(:), blk_ncol(:), blk_nsub(:)
   integer, allocatable :: blk_cols(:, :), blk_niter(:), row_blk(:), sidx_all(:)
   integer, allocatable :: loc_h(:)
   integer(i8), allocatable :: h_ufin(:), h_tpos(:), hfin(:)
   real(wp), allocatable :: xmat(:, :)

   integer(i8), device, allocatable :: d_inl(:), d_ufin(:), d_tpos(:), d_hinl(:)
   integer, device, allocatable :: d_nlat(:)
   real(wp), device, allocatable :: d_aup(:), d_afull(:), d_diag(:)

   integer, device, allocatable :: d_blk_off(:), d_blk_ncol(:), d_blk_nrank(:)
   integer, device, allocatable :: d_blk_active(:), d_blk_niter(:), d_blk_cols(:, :)
   integer, device, allocatable :: d_row_blk(:), d_sidx_all(:), d_loc_map(:, :)
   integer, device, allocatable :: d_fail(:), d_any(:)
   real(wp), device, allocatable :: d_prec(:)
   real(wp), device, allocatable :: d_x(:, :), d_r(:, :), d_z(:, :)
   real(wp), device, allocatable :: d_p(:, :), d_q(:, :)
   real(wp), device, allocatable :: d_dtad(:, :, :), d_step(:, :, :)
   real(wp), device, allocatable :: d_upd(:, :, :), d_gram(:, :, :)
   real(wp), device, allocatable :: d_evec(:, :, :), d_norm(:, :)

   ndim = size(list%inl) - 1
   nnz = size(list%nlat, kind=i8)
   ainvlist(:) = 0.0_wp
   if (ndim <= 0 .or. nnz <= 0_i8) return

   tol_square = invtol**2

   if (present(xyz)) then
      call get_spatial_order(xyz(:, :ndim), order, blk_dim)
   else
      order = [(iat, iat = 1, ndim)]
   end if
   nblk = (ndim + blk_dim - 1) / blk_dim

   ! Upload full symmetric A once for all batches (~50 MB instead of gigabytes)
   call gpu_build_ufin_host(list, h_ufin, n_upper)
   call get_transposed_positions(list, h_tpos)

   allocate(hfin(ndim))
   !$omp parallel do default(none) schedule(static) shared(ndim, hlist, hfin) private(iat)
   do iat = 1, ndim
      hfin(iat) = find_lower_start(hlist, iat) - 1_i8
   end do
   !$omp end parallel do

   allocate(d_inl(ndim + 1), d_ufin(ndim), d_nlat(nnz), d_tpos(nnz), &
      & d_hinl(ndim + 1), d_aup(size(alist, kind=i8)), d_afull(nnz), &
      & d_diag(ndim))
   d_inl = list%inl
   d_ufin = h_ufin
   d_nlat = list%nlat
   d_tpos = h_tpos
   d_hinl = hlist%inl
   d_aup = alist

   ngrid_a = (ndim + 255) / 256
   call k_inv_expand_a<<<ngrid_a, 256>>>(ndim, d_inl, d_ufin, d_tpos, &
      & d_hinl, d_aup, d_afull, d_diag)
   deallocate(d_ufin, d_tpos, d_hinl, d_aup)

   ! Keep loc_map compact (<= 16 MB) so it stays L2-resident
   max_batch = max(1, min(64, int(16777216_i8 / max(1_i8, int(ndim, i8) * 4_i8))))

   sumsub = 0_i8
   sumiter = 0_i8
   maxsub = 0_i8
   maxiter = 0_i8

   do ib0 = 1, nblk, max_batch
      ib1 = min(nblk, ib0 + max_batch - 1)
      nbatch = ib1 - ib0 + 1

      allocate(blk_off(nbatch + 1), blk_ncol(nbatch), blk_nsub(nbatch), &
         & blk_cols(blk_dim, nbatch), blk_niter(nbatch))
      blk_cols = 0

      ! Lightweight host pass: only collect subsystem atom counts (no CSR matrix copy!)
      !$omp parallel default(none) &
      !$omp shared(ib0, nbatch, ndim, order, list, blk_ncol, blk_nsub, blk_cols) &
      !$omp private(ib, ivec, iat, jat, kat, nsub, loc_h)
      allocate(loc_h(ndim), source=0)
      !$omp do schedule(dynamic)
      do ib = 1, nbatch
         blk_ncol(ib) = min(blk_dim, ndim - (ib0 + ib - 2) * blk_dim)
         nsub = 0
         do ivec = 1, blk_ncol(ib)
            iat = order((ib0 + ib - 2) * blk_dim + ivec)
            blk_cols(ivec, ib) = iat
            do kat = list%inl(iat), list%inl(iat + 1) - 1_i8
               jat = list%nlat(kat)
               if (loc_h(jat) == 0) then
                  nsub = nsub + 1
                  loc_h(jat) = 1
               end if
            end do
         end do
         do ivec = 1, blk_ncol(ib)
            iat = blk_cols(ivec, ib)
            do kat = list%inl(iat), list%inl(iat + 1) - 1_i8
               loc_h(list%nlat(kat)) = 0
            end do
         end do
         blk_nsub(ib) = nsub
      end do
      !$omp end do
      deallocate(loc_h)
      !$omp end parallel

      blk_off(1) = 0
      do ib = 1, nbatch
         blk_off(ib + 1) = blk_off(ib) + blk_nsub(ib)
         sumsub = sumsub + int(blk_nsub(ib), i8)
         maxsub = max(maxsub, int(blk_nsub(ib), i8))
      end do
      n_tot = blk_off(nbatch + 1)

      allocate(row_blk(n_tot), sidx_all(n_tot), xmat(blk_dim, n_tot))

      ! Collect sorted subsystem atom indices per block
      !$omp parallel default(none) &
      !$omp shared(nbatch, ndim, list, blk_off, blk_ncol, blk_cols, row_blk, sidx_all) &
      !$omp private(ib, ncol, nsub, ivec, iat, jat, isub, kat, loc_h)
      allocate(loc_h(ndim), source=0)
      !$omp do schedule(dynamic)
      do ib = 1, nbatch
         ncol = blk_ncol(ib)
         nsub = 0
         do ivec = 1, ncol
            iat = blk_cols(ivec, ib)
            do kat = list%inl(iat), list%inl(iat + 1) - 1_i8
               jat = list%nlat(kat)
               if (loc_h(jat) /= 0) cycle
               nsub = nsub + 1
               loc_h(jat) = 1
               sidx_all(blk_off(ib) + nsub) = jat
            end do
         end do
         call sort_int(sidx_all(blk_off(ib) + 1:blk_off(ib) + nsub))
         do isub = 1, nsub
            loc_h(sidx_all(blk_off(ib) + isub)) = 0
            row_blk(blk_off(ib) + isub) = ib
         end do
      end do
      !$omp end do
      deallocate(loc_h)
      !$omp end parallel

      ! Upload tiny batch metadata (~0.3 MB) and solve on GPU
      allocate(d_blk_off(nbatch + 1), d_blk_ncol(nbatch), d_blk_nrank(nbatch), &
         & d_blk_active(nbatch), d_blk_niter(nbatch), d_blk_cols(blk_dim, nbatch), &
         & d_row_blk(n_tot), d_sidx_all(n_tot), d_loc_map(ndim, nbatch), &
         & d_prec(n_tot))
      allocate(d_x(blk_dim, n_tot), d_r(blk_dim, n_tot), d_z(blk_dim, n_tot), &
         & d_p(blk_dim, n_tot), d_q(blk_dim, n_tot))
      allocate(d_dtad(blk_dim, blk_dim, nbatch), d_step(blk_dim, blk_dim, nbatch), &
         & d_upd(blk_dim, blk_dim, nbatch), d_gram(blk_dim, blk_dim, nbatch), &
         & d_evec(blk_dim, blk_dim, nbatch), d_norm(blk_dim, nbatch))
      allocate(d_fail(2), d_any(1))

      d_blk_off = blk_off
      d_blk_ncol = blk_ncol
      d_blk_active = 1
      d_blk_niter = 0
      d_blk_cols = blk_cols
      d_row_blk = row_blk
      d_sidx_all = sidx_all
      d_loc_map = 0
      d_x = 0.0_wp
      d_fail = 0

      blk2d = dim3(blk_dim, 16, 1)
      grid_rows = dim3((n_tot + 15) / 16, 1, 1)
      grid_cols = dim3((nbatch + 15) / 16, 1, 1)
      grid_small = dim3(1, nbatch, 1)
      ntiles = max(1, min(16, (n_tot / max(1, nbatch) + 127) / 128))
      grid_tiled = dim3(ntiles, nbatch, 1)
      ngrid_b = (nbatch + 63) / 64
      ngrid_t = (n_tot + 255) / 256

      ! Build GPU loc_map, diagonal preconditioner, X_0, and R_0 = I_S - A_SS X_0
      call k_inv_fill_loc<<<ngrid_t, 256>>>(n_tot, ndim, d_row_blk, d_sidx_all, &
         & d_diag, d_prec, d_loc_map)
      call k_inv_init_x0<<<grid_cols, blk2d>>>(nbatch, ndim, d_blk_ncol, &
         & d_blk_cols, d_loc_map, d_prec, d_x)
      call k_batch_sub_spmm<<<grid_rows, blk2d>>>(n_tot, ndim, d_row_blk, &
         & d_sidx_all, d_blk_ncol, d_blk_active, d_inl, d_nlat, d_afull, &
         & d_loc_map, d_x, d_q)

      d_norm = 0.0_wp
      call k_inv_init_rz_norm<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
         & d_blk_ncol, d_blk_cols, d_sidx_all, d_prec, d_q, d_r, d_z, d_norm)

      d_any = 0
      call k_batch_check_conv<<<ngrid_b, 64>>>(nbatch, tol_square, 0, &
         & d_blk_ncol, d_norm, d_blk_active, d_blk_niter, d_any)
      h_any = d_any

      if (h_any(1) > 0) then
         call k_zero_small<<<grid_small, 256>>>(nbatch, d_blk_active, d_gram)
         call k_batch_mat_prod_tiled<<<grid_tiled, 256>>>(nbatch, d_blk_off, &
            & d_blk_active, d_blk_ncol, d_blk_ncol, d_z, d_z, d_gram)
         call k_batch_jacobi_orth<<<ngrid_b, 64>>>(nbatch, d_blk_active, &
            & d_blk_ncol, d_gram, d_evec, d_blk_nrank, 0, d_fail(2:2))
         d_norm = 0.0_wp
         call k_batch_proj_p<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
            & d_blk_active, d_blk_ncol, d_blk_nrank, d_evec, d_z, d_p, d_norm)
         call k_batch_norm_p<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
            & d_blk_active, d_blk_nrank, d_norm, d_p)

         do it = 1, maxit
            ! Q = A_SS * P for all active blocks directly from shared L2-cached afull
            call k_batch_sub_spmm<<<grid_rows, blk2d>>>(n_tot, ndim, d_row_blk, &
               & d_sidx_all, d_blk_nrank, d_blk_active, d_inl, d_nlat, d_afull, &
               & d_loc_map, d_p, d_q)

            ! dtad = P * Q^T and step = P * R^T
            call k_zero_small<<<grid_small, 256>>>(nbatch, d_blk_active, d_dtad)
            call k_zero_small<<<grid_small, 256>>>(nbatch, d_blk_active, d_step)
            call k_batch_mat_prod_tiled<<<grid_tiled, 256>>>(nbatch, d_blk_off, &
               & d_blk_active, d_blk_nrank, d_blk_nrank, d_p, d_q, d_dtad)
            call k_batch_mat_prod_tiled<<<grid_tiled, 256>>>(nbatch, d_blk_off, &
               & d_blk_active, d_blk_nrank, d_blk_ncol, d_p, d_r, d_step)

            ! In-place Cholesky factorization & solve for step
            call k_batch_chol_solve<<<ngrid_b, 64>>>(nbatch, d_blk_active, &
               & d_blk_nrank, d_blk_ncol, d_dtad, d_step, 1, d_fail(1:1))

            ! Update X, R, Z and compute residual norms
            d_norm = 0.0_wp
            call k_batch_update_xr_z<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
               & d_blk_active, d_blk_nrank, d_blk_ncol, d_step, d_prec, d_p, &
               & d_q, d_x, d_r, d_z, d_norm)

            d_any = 0
            call k_batch_check_conv<<<ngrid_b, 64>>>(nbatch, tol_square, it, &
               & d_blk_ncol, d_norm, d_blk_active, d_blk_niter, d_any)
            h_any = d_any
            h_fail = d_fail
            if (h_fail(1) /= 0) then
               call fatal_error(error, &
                  & "Block CG: P^T A P is not positive definite.")
               exit
            end if
            if (h_any(1) == 0) exit

            ! updfact = (P Q^T)^-1 (Q Z^T)
            call k_zero_small<<<grid_small, 256>>>(nbatch, d_blk_active, d_upd)
            call k_batch_mat_prod_tiled<<<grid_tiled, 256>>>(nbatch, d_blk_off, &
               & d_blk_active, d_blk_nrank, d_blk_ncol, d_q, d_z, d_upd)
            call k_batch_chol_solve<<<ngrid_b, 64>>>(nbatch, d_blk_active, &
               & d_blk_nrank, d_blk_ncol, d_dtad, d_upd, 0, d_fail(1:1))

            ! Z = Z - updfact^T * P, P = orth(Z)
            call k_batch_update_z<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
               & d_blk_active, d_blk_nrank, d_blk_ncol, d_upd, d_p, d_z)
            call k_zero_small<<<grid_small, 256>>>(nbatch, d_blk_active, d_gram)
            call k_batch_mat_prod_tiled<<<grid_tiled, 256>>>(nbatch, d_blk_off, &
               & d_blk_active, d_blk_ncol, d_blk_ncol, d_z, d_z, d_gram)
            call k_batch_jacobi_orth<<<ngrid_b, 64>>>(nbatch, d_blk_active, &
               & d_blk_ncol, d_gram, d_evec, d_blk_nrank, 1, d_fail(2:2))
            h_fail = d_fail
            if (h_fail(2) /= 0) then
               call fatal_error(error, "Block CG: search space collapsed.")
               exit
            end if
            d_norm = 0.0_wp
            call k_batch_proj_p<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
               & d_blk_active, d_blk_ncol, d_blk_nrank, d_evec, d_z, d_p, d_norm)
            call k_batch_norm_p<<<grid_rows, blk2d>>>(n_tot, d_row_blk, &
               & d_blk_active, d_blk_nrank, d_norm, d_p)

            if (it == maxit) then
               call fatal_error(error, &
                  & "Block CG did not converge within max iterations.")
               exit
            end if
         end do
      end if

      if (.not. allocated(error)) then
         istat = cudaDeviceSynchronize()
         xmat = d_x
         blk_niter = d_blk_niter
         do ib = 1, nbatch
            sumiter = sumiter + int(blk_niter(ib), i8)
            maxiter = max(maxiter, int(blk_niter(ib), i8))
         end do

         ! Scatter solved inverse entries into ainvlist
         !$omp parallel default(none) &
         !$omp shared(nbatch, ndim, hlist, hfin, blk_off, blk_ncol, blk_cols) &
         !$omp shared(blk_nsub, sidx_all, xmat, ainvlist) &
         !$omp private(ib, ncol, nsub, isub, ivec, iat, kat, loc_h)
         allocate(loc_h(ndim), source=0)
         !$omp do schedule(dynamic)
         do ib = 1, nbatch
            ncol = blk_ncol(ib)
            nsub = blk_nsub(ib)
            do isub = 1, nsub
               loc_h(sidx_all(blk_off(ib) + isub)) = isub
            end do
            do ivec = 1, ncol
               iat = blk_cols(ivec, ib)
               do kat = hlist%inl(iat), hfin(iat)
                  ainvlist(kat) = xmat(ivec, blk_off(ib) + loc_h(hlist%nlat(kat)))
               end do
            end do
            do isub = 1, nsub
               loc_h(sidx_all(blk_off(ib) + isub)) = 0
            end do
         end do
         !$omp end do
         deallocate(loc_h)
         !$omp end parallel
      end if

      deallocate(d_blk_off, d_blk_ncol, d_blk_nrank, d_blk_active, d_blk_niter, &
         & d_blk_cols, d_row_blk, d_sidx_all, d_loc_map, d_prec, d_x, d_r, &
         & d_z, d_p, d_q, d_dtad, d_step, d_upd, d_gram, d_evec, d_norm, &
         & d_fail, d_any)
      deallocate(blk_off, blk_ncol, blk_nsub, blk_cols, blk_niter, row_blk, &
         & sidx_all, xmat)

      if (allocated(error)) exit
   end do

   deallocate(d_inl, d_nlat, d_afull, d_diag)
   if (allocated(error)) return

   if (present(stats_out)) then
      stats_out = [int(nblk, i8), sumsub, maxsub, sumiter, maxiter]
   end if
#else
   call fatal_error(error, "GPU invert_list called in non-CUDA build")
#endif

end subroutine gpu_invert_list_csr


end module multicharge_gpu_invert
