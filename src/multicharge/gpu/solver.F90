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

!> @file multicharge/gpu/solver.F90
!> CUDA Fortran kernels for GPU-resident CSR SpMV, SpMM, and (Block) CG solves

!> GPU-accelerated sparse linear algebra and Conjugate Gradient solvers
module multicharge_gpu_solver
   use mctc_env, only : wp, i8, error_type, fatal_error
   use mctc_csrlist, only : csr_list
   use multicharge_gpu_state, only : mchrg_gpu_cache
#ifdef WITH_CUDA
   use cudafor
   use cublas_v2
   use multicharge_gpu_state, only : gpu_sync_csr_list, gpu_build_ufin_host
   use multicharge_lapack, only : potrf, potrs, syevd
#endif
   implicit none
   private

   public :: gpu_spsymv_csr, gpu_cg_solve_csr, gpu_cg_solve_pair_csr
   public :: gpu_cg_solve_block_csr
#ifdef WITH_CUDA
   public :: k_spsymv_upper
#endif

   !> Positive number used to prevent division by zero
   real(wp), parameter :: eps = tiny(1.0_wp)

   !> Relative eigenvalue threshold of the Gram matrix in block CG
   real(wp), parameter :: orth_thr = 1.0e3_wp * epsilon(1.0_wp)


contains


#ifdef WITH_CUDA

!> Warp-per-row symmetric upper-triangle CSR matrix-vector product: y = A * x
attributes(global) subroutine k_spsymv_upper(ndim, a, inl, ufin, nlat, x, y)

   integer, value :: ndim
   real(wp), intent(in) :: a(*), x(ndim)
   integer(i8), intent(in) :: inl(ndim + 1), ufin(ndim)
   integer, intent(in) :: nlat(*)
   real(wp), intent(inout) :: y(ndim)

   real(wp), shared :: sbuf(256)
   integer :: tid, lane, warp_in_blk, iat, jat
   integer(i8) :: ist, iend, kat
   real(wp) :: xi, val, acc, old

   tid = threadIdx%x
   lane = iand(tid - 1, 31)
   warp_in_blk = ishft(tid - 1, -5)
   iat = (blockIdx%x - 1) * 8 + warp_in_blk + 1
   if (iat > ndim) return

   ist = inl(iat)
   iend = ufin(iat)
   xi = x(iat)
   acc = 0.0_wp

   kat = ist + 1_i8 + int(lane, i8)
   do while (kat <= iend)
      jat = nlat(kat)
      val = a(kat)
      acc = acc + val * x(jat)
      old = atomicAdd(y(jat), val * xi)
      kat = kat + 32_i8
   end do

   sbuf(tid) = acc
   call syncthreads()
   if (lane < 16) sbuf(tid) = sbuf(tid) + sbuf(tid + 16)
   call syncthreads()
   if (lane < 8) sbuf(tid) = sbuf(tid) + sbuf(tid + 8)
   call syncthreads()
   if (lane < 4) sbuf(tid) = sbuf(tid) + sbuf(tid + 4)
   call syncthreads()
   if (lane < 2) sbuf(tid) = sbuf(tid) + sbuf(tid + 2)
   call syncthreads()
   if (lane == 0) then
      acc = sbuf(tid) + sbuf(tid + 1) + a(ist) * xi
      old = atomicAdd(y(iat), acc)
   end if

end subroutine k_spsymv_upper


!> Fused 2-RHS warp-per-row symmetric CSR SpMV: y1 = A*x1, y2 = A*x2
attributes(global) subroutine k_spsymv_upper_pair(ndim, a, inl, ufin, nlat, &
   & x1, x2, y1, y2)

   integer, value :: ndim
   real(wp), intent(in) :: a(*), x1(ndim), x2(ndim)
   integer(i8), intent(in) :: inl(ndim + 1), ufin(ndim)
   integer, intent(in) :: nlat(*)
   real(wp), intent(inout) :: y1(ndim), y2(ndim)

   real(wp), shared :: sbuf1(256), sbuf2(256)
   integer :: tid, lane, warp_in_blk, iat, jat
   integer(i8) :: ist, iend, kat
   real(wp) :: xi1, xi2, val, acc1, acc2, old

   tid = threadIdx%x
   lane = iand(tid - 1, 31)
   warp_in_blk = ishft(tid - 1, -5)
   iat = (blockIdx%x - 1) * 8 + warp_in_blk + 1
   if (iat > ndim) return

   ist = inl(iat)
   iend = ufin(iat)
   xi1 = x1(iat)
   xi2 = x2(iat)
   acc1 = 0.0_wp
   acc2 = 0.0_wp

   kat = ist + 1_i8 + int(lane, i8)
   do while (kat <= iend)
      jat = nlat(kat)
      val = a(kat)
      acc1 = acc1 + val * x1(jat)
      acc2 = acc2 + val * x2(jat)
      old = atomicAdd(y1(jat), val * xi1)
      old = atomicAdd(y2(jat), val * xi2)
      kat = kat + 32_i8
   end do

   sbuf1(tid) = acc1
   sbuf2(tid) = acc2
   call syncthreads()
   if (lane < 16) then
      sbuf1(tid) = sbuf1(tid) + sbuf1(tid + 16)
      sbuf2(tid) = sbuf2(tid) + sbuf2(tid + 16)
   end if
   call syncthreads()
   if (lane < 8) then
      sbuf1(tid) = sbuf1(tid) + sbuf1(tid + 8)
      sbuf2(tid) = sbuf2(tid) + sbuf2(tid + 8)
   end if
   call syncthreads()
   if (lane < 4) then
      sbuf1(tid) = sbuf1(tid) + sbuf1(tid + 4)
      sbuf2(tid) = sbuf2(tid) + sbuf2(tid + 4)
   end if
   call syncthreads()
   if (lane < 2) then
      sbuf1(tid) = sbuf1(tid) + sbuf1(tid + 2)
      sbuf2(tid) = sbuf2(tid) + sbuf2(tid + 2)
   end if
   call syncthreads()
   if (lane == 0) then
      val = a(ist)
      acc1 = sbuf1(tid) + sbuf1(tid + 1) + val * xi1
      acc2 = sbuf2(tid) + sbuf2(tid + 1) + val * xi2
      old = atomicAdd(y1(iat), acc1)
      old = atomicAdd(y2(iat), acc2)
   end if

end subroutine k_spsymv_upper_pair


!> Zero a device vector
attributes(global) subroutine k_zero_vec(n, y)

   integer, value :: n
   real(wp), intent(out) :: y(n)
   integer :: i

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (i <= n) y(i) = 0.0_wp

end subroutine k_zero_vec


!> Zero two device vectors
attributes(global) subroutine k_zero_vec2(n, y1, y2)

   integer, value :: n
   real(wp), intent(out) :: y1(n), y2(n)
   integer :: i

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (i <= n) then
      y1(i) = 0.0_wp
      y2(i) = 0.0_wp
   end if

end subroutine k_zero_vec2


!> Initialize CG preconditioner, residual, search direction, and 3 dot products
attributes(global) subroutine k_cg_init(n, a, inl, b, ap, prec, r, z, p, dots)

   integer, value :: n
   real(wp), intent(in) :: a(*), b(n), ap(n)
   integer(i8), intent(in) :: inl(n + 1)
   real(wp), intent(out) :: prec(n), r(n), z(n), p(n)
   real(wp), intent(inout) :: dots(3)

   real(wp), shared :: sb(256), sr(256), sz(256)
   integer :: i, tid, s
   real(wp) :: bi, ri, pi, zi, old

   tid = threadIdx%x
   i = (blockIdx%x - 1) * blockDim%x + tid
   if (i <= n) then
      pi = 1.0_wp / (a(inl(i)) + eps)
      bi = b(i)
      ri = bi - ap(i)
      zi = pi * ri
      prec(i) = pi
      r(i) = ri
      z(i) = zi
      p(i) = zi
      sb(tid) = bi * bi
      sr(tid) = ri * ri
      sz(tid) = ri * zi
   else
      sb(tid) = 0.0_wp
      sr(tid) = 0.0_wp
      sz(tid) = 0.0_wp
   end if
   call syncthreads()

   s = 128
   do while (s > 0)
      if (tid <= s) then
         sb(tid) = sb(tid) + sb(tid + s)
         sr(tid) = sr(tid) + sr(tid + s)
         sz(tid) = sz(tid) + sz(tid + s)
      end if
      call syncthreads()
      s = ishft(s, -1)
   end do

   if (tid == 1) then
      old = atomicAdd(dots(1), sb(1))
      old = atomicAdd(dots(2), sr(1))
      old = atomicAdd(dots(3), sz(1))
   end if

end subroutine k_cg_init


!> Parallel dot product into a 1-element device scalar
attributes(global) subroutine k_dot(n, x, y, res)

   integer, value :: n
   real(wp), intent(in) :: x(n), y(n)
   real(wp), intent(inout) :: res(1)

   real(wp), shared :: sbuf(256)
   integer :: i, tid, s
   real(wp) :: old

   tid = threadIdx%x
   i = (blockIdx%x - 1) * blockDim%x + tid
   if (i <= n) then
      sbuf(tid) = x(i) * y(i)
   else
      sbuf(tid) = 0.0_wp
   end if
   call syncthreads()

   s = 128
   do while (s > 0)
      if (tid <= s) sbuf(tid) = sbuf(tid) + sbuf(tid + s)
      call syncthreads()
      s = ishft(s, -1)
   end do

   if (tid == 1) old = atomicAdd(res(1), sbuf(1))

end subroutine k_dot


!> Parallel 2-RHS dot products into a 2-element device scalar
attributes(global) subroutine k_dot_pair(n, x1, y1, x2, y2, res)

   integer, value :: n
   real(wp), intent(in) :: x1(n), y1(n), x2(n), y2(n)
   real(wp), intent(inout) :: res(2)

   real(wp), shared :: s1(256), s2(256)
   integer :: i, tid, s
   real(wp) :: old

   tid = threadIdx%x
   i = (blockIdx%x - 1) * blockDim%x + tid
   if (i <= n) then
      s1(tid) = x1(i) * y1(i)
      s2(tid) = x2(i) * y2(i)
   else
      s1(tid) = 0.0_wp
      s2(tid) = 0.0_wp
   end if
   call syncthreads()

   s = 128
   do while (s > 0)
      if (tid <= s) then
         s1(tid) = s1(tid) + s1(tid + s)
         s2(tid) = s2(tid) + s2(tid + s)
      end if
      call syncthreads()
      s = ishft(s, -1)
   end do

   if (tid == 1) then
      old = atomicAdd(res(1), s1(1))
      old = atomicAdd(res(2), s2(1))
   end if

end subroutine k_dot_pair


!> Fused CG update: x += step*p, r -= step*ap, res(1) += ||r||^2,
!> z = prec*r, res(2) += r^T z
attributes(global) subroutine k_cg_update_xr_z(n, step, prec, p, ap, x, r, z, &
   & res)

   integer, value :: n
   real(wp), value :: step
   real(wp), intent(in) :: prec(n), p(n), ap(n)
   real(wp), intent(inout) :: x(n), r(n), res(2)
   real(wp), intent(out) :: z(n)

   real(wp), shared :: sr(256), sz(256)
   integer :: i, tid, s
   real(wp) :: ri, zi, old

   tid = threadIdx%x
   i = (blockIdx%x - 1) * blockDim%x + tid
   if (i <= n) then
      x(i) = x(i) + step * p(i)
      ri = r(i) - step * ap(i)
      r(i) = ri
      zi = prec(i) * ri
      z(i) = zi
      sr(tid) = ri * ri
      sz(tid) = ri * zi
   else
      sr(tid) = 0.0_wp
      sz(tid) = 0.0_wp
   end if
   call syncthreads()

   s = 128
   do while (s > 0)
      if (tid <= s) then
         sr(tid) = sr(tid) + sr(tid + s)
         sz(tid) = sz(tid) + sz(tid + s)
      end if
      call syncthreads()
      s = ishft(s, -1)
   end do

   if (tid == 1) then
      old = atomicAdd(res(1), sr(1))
      old = atomicAdd(res(2), sz(1))
   end if

end subroutine k_cg_update_xr_z


!> Fused 2-RHS CG update: x += step*p, r -= step*ap, z = prec*r, norms
attributes(global) subroutine k_cg_update_xr_z_pair(n, step1, step2, act1, &
   & act2, prec, p1, ap1, x1, r1, z1, p2, ap2, x2, r2, z2, res)

   integer, value :: n, act1, act2
   real(wp), value :: step1, step2
   real(wp), intent(in) :: prec(n), p1(n), ap1(n), p2(n), ap2(n)
   real(wp), intent(inout) :: x1(n), r1(n), x2(n), r2(n), res(4)
   real(wp), intent(out) :: z1(n), z2(n)

   real(wp), shared :: sr1(256), sz1(256), sr2(256), sz2(256)
   integer :: i, tid, s
   real(wp) :: ri, zi, pr, old

   tid = threadIdx%x
   i = (blockIdx%x - 1) * blockDim%x + tid
   sr1(tid) = 0.0_wp
   sz1(tid) = 0.0_wp
   sr2(tid) = 0.0_wp
   sz2(tid) = 0.0_wp

   if (i <= n) then
      pr = prec(i)
      if (act1 /= 0) then
         x1(i) = x1(i) + step1 * p1(i)
         ri = r1(i) - step1 * ap1(i)
         r1(i) = ri
         zi = pr * ri
         z1(i) = zi
         sr1(tid) = ri * ri
         sz1(tid) = ri * zi
      end if
      if (act2 /= 0) then
         x2(i) = x2(i) + step2 * p2(i)
         ri = r2(i) - step2 * ap2(i)
         r2(i) = ri
         zi = pr * ri
         z2(i) = zi
         sr2(tid) = ri * ri
         sz2(tid) = ri * zi
      end if
   end if
   call syncthreads()

   s = 128
   do while (s > 0)
      if (tid <= s) then
         sr1(tid) = sr1(tid) + sr1(tid + s)
         sz1(tid) = sz1(tid) + sz1(tid + s)
         sr2(tid) = sr2(tid) + sr2(tid + s)
         sz2(tid) = sz2(tid) + sz2(tid + s)
      end if
      call syncthreads()
      s = ishft(s, -1)
   end do

   if (tid == 1) then
      if (act1 /= 0) then
         old = atomicAdd(res(1), sr1(1))
         old = atomicAdd(res(2), sz1(1))
      end if
      if (act2 /= 0) then
         old = atomicAdd(res(3), sr2(1))
         old = atomicAdd(res(4), sz2(1))
      end if
   end if

end subroutine k_cg_update_xr_z_pair


!> Search direction update: p = z + updfact * p
attributes(global) subroutine k_cg_update_p(n, updfact, z, p)

   integer, value :: n
   real(wp), value :: updfact
   real(wp), intent(in) :: z(n)
   real(wp), intent(inout) :: p(n)
   integer :: i

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (i <= n) p(i) = z(i) + updfact * p(i)

end subroutine k_cg_update_p


!> 2-RHS search direction update
attributes(global) subroutine k_cg_update_p_pair(n, beta1, beta2, act1, act2, &
   & z1, p1, z2, p2)

   integer, value :: n, act1, act2
   real(wp), value :: beta1, beta2
   real(wp), intent(in) :: z1(n), z2(n)
   real(wp), intent(inout) :: p1(n), p2(n)
   integer :: i

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (i <= n) then
      if (act1 /= 0) p1(i) = z1(i) + beta1 * p1(i)
      if (act2 /= 0) p2(i) = z2(i) + beta2 * p2(i)
   end if

end subroutine k_cg_update_p_pair


!> Symmetric upper-triangle CSR SpMM for column-major (ndim, nvec) matrices
!> One threadblock per atom row (for small nvec), or 1 thread per (row, col)
attributes(global) subroutine k_spmm_upper_cm(ndim, nvec, a, inl, ufin, nlat, &
   & x, ldx, y, ldy)

   integer, value :: ndim, nvec, ldx, ldy
   real(wp), intent(in) :: a(*), x(ldx, nvec)
   integer(i8), intent(in) :: inl(ndim + 1), ufin(ndim)
   integer, intent(in) :: nlat(*)
   real(wp), intent(inout) :: y(ldy, nvec)

   integer :: iat, jat, ivec
   integer(i8) :: ist, iend, kat
   real(wp) :: xi, val, acc, old

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   ivec = blockIdx%y
   if (iat > ndim .or. ivec > nvec) return

   ist = inl(iat)
   iend = ufin(iat)
   xi = x(iat, ivec)
   acc = a(ist) * xi

   do kat = ist + 1_i8, iend
      jat = nlat(kat)
      val = a(kat)
      acc = acc + val * x(jat, ivec)
      old = atomicAdd(y(jat, ivec), val * xi)
   end do
   old = atomicAdd(y(iat, ivec), acc)

end subroutine k_spmm_upper_cm


!> Apply diagonal preconditioner to a column-major matrix: Z(:, j) = prec * R(:, j)
attributes(global) subroutine k_apply_prec_mat(ndim, nrhs, prec, r, z)

   integer, value :: ndim, nrhs
   real(wp), intent(in) :: prec(ndim), r(ndim, nrhs)
   real(wp), intent(out) :: z(ndim, nrhs)
   integer :: i, j

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   j = blockIdx%y
   if (i <= ndim .and. j <= nrhs) z(i, j) = prec(i) * r(i, j)

end subroutine k_apply_prec_mat


!> Compute R = B - A*X for column-major matrices
attributes(global) subroutine k_sub_mat(ndim, nrhs, b, y, r)

   integer, value :: ndim, nrhs
   real(wp), intent(in) :: b(ndim, nrhs), y(ndim, nrhs)
   real(wp), intent(out) :: r(ndim, nrhs)
   integer :: i, j

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   j = blockIdx%y
   if (i <= ndim .and. j <= nrhs) r(i, j) = b(i, j) - y(i, j)

end subroutine k_sub_mat


!> Scale columns of a matrix by inverse norms
attributes(global) subroutine k_scale_cols(ndim, nrank, invnorm, mat)

   integer, value :: ndim, nrank
   real(wp), intent(in) :: invnorm(nrank)
   real(wp), intent(inout) :: mat(ndim, nrank)
   integer :: i, j

   i = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   j = blockIdx%y
   if (i <= ndim .and. j <= nrank) mat(i, j) = mat(i, j) * invnorm(j)

end subroutine k_scale_cols

#endif


!> Symmetric upper-triangle CSR matrix-vector product y = A * x on GPU
subroutine gpu_spsymv_csr(ndim, alist, list, x, y, gpu)

   !> Matrix dimension
   integer, intent(in) :: ndim

   !> Matrix values on the upper triangle of list
   real(wp), intent(in) :: alist(:)

   !> Sorted CSR neighborlist (half or complete)
   type(csr_list), intent(in) :: list

   !> Input vector
   real(wp), intent(in) :: x(:)

   !> Output vector
   real(wp), intent(out) :: y(:)

   !> Optional persistent GPU cache
   type(mchrg_gpu_cache), intent(inout), optional :: gpu

#ifdef WITH_CUDA
   integer :: ngrid_v, ngrid_w, istat
   integer(i8) :: nnz, n_upper
   integer(i8), allocatable :: h_ufin(:)
   integer(i8), device, allocatable :: d_inl(:), d_ufin(:)
   integer, device, allocatable :: d_nlat(:)
   real(wp), device, allocatable :: d_a(:), d_x(:), d_y(:)

   if (ndim <= 0) return
   ngrid_v = (ndim + 255) / 256
   ngrid_w = (ndim + 7) / 8

   allocate(d_x(ndim), d_y(ndim))
   d_x = x(:ndim)
   call k_zero_vec<<<ngrid_v, 256>>>(ndim, d_y)

   if (present(gpu)) then
      call gpu_sync_csr_list(gpu, list)
      nnz = size(alist, kind=i8)
      allocate(d_a(nnz))
      d_a = alist
      call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, d_a, gpu%d_inl, gpu%d_ufin, &
         & gpu%d_nlat, d_x, d_y)
      deallocate(d_a)
   else
      nnz = size(alist, kind=i8)
      call gpu_build_ufin_host(list, h_ufin, n_upper)
      allocate(d_inl(ndim + 1), d_ufin(ndim), d_nlat(size(list%nlat, kind=i8)), &
         & d_a(nnz))
      d_inl = list%inl
      d_ufin = h_ufin
      d_nlat = list%nlat
      d_a = alist
      call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, d_a, d_inl, d_ufin, d_nlat, &
         & d_x, d_y)
      deallocate(d_inl, d_ufin, d_nlat, d_a)
   end if

   istat = cudaDeviceSynchronize()
   y(:ndim) = d_y
   deallocate(d_x, d_y)
#else
   y(:ndim) = 0.0_wp
#endif

end subroutine gpu_spsymv_csr


!> GPU-resident diagonally preconditioned Conjugate Gradient solver on CSR list
subroutine gpu_cg_solve_csr(ndim, alist, list, xvec, vrhs, maxit, tol, &
   & error, gpu, niter)

   !> Matrix dimension
   integer, intent(in) :: ndim

   !> Coefficient matrix values on the upper triangle of list
   real(wp), intent(in) :: alist(:)

   !> Sorted CSR neighborlist (half or complete)
   type(csr_list), intent(in) :: list

   !> Right-hand side vector
   real(wp), intent(in) :: xvec(:)

   !> On entry: initial guess; on exit: solution vector
   real(wp), intent(inout) :: vrhs(:)

   !> Maximum number of CG iterations
   integer, intent(in) :: maxit

   !> Relative residual tolerance
   real(wp), intent(in) :: tol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional persistent GPU cache (reuses d_alist/topology if resident)
   type(mchrg_gpu_cache), intent(inout), optional :: gpu

   !> Optional number of iterations taken
   integer, intent(out), optional :: niter

#ifdef WITH_CUDA
   integer :: it, ngrid_v, ngrid_w, istat
   integer(i8) :: nnz, n_upper
   real(wp) :: tol_square, xvecnorm, resnorm, resdot_old, resdot_new
   real(wp) :: denom, step, updfact, rel_resnorm
   real(wp) :: h_dots(3), h_res2(2), h_den(1)
   integer(i8), allocatable :: h_ufin(:)
   integer(i8), device, allocatable :: d_inl_loc(:), d_ufin_loc(:)
   integer, device, allocatable :: d_nlat_loc(:)
   real(wp), device, allocatable :: d_a_loc(:)
   real(wp), device, allocatable :: d_x(:), d_b(:), d_r(:), d_z(:), d_p(:)
   real(wp), device, allocatable :: d_ap(:), d_prec(:)
   real(wp), device, allocatable :: d_dots(:), d_res2(:), d_den(:)
   logical :: use_cache

   if (present(niter)) niter = 0
   if (ndim <= 0) return

   tol_square = tol**2
   ngrid_v = (ndim + 255) / 256
   ngrid_w = (ndim + 7) / 8

   use_cache = present(gpu)
   if (use_cache) then
      call gpu_sync_csr_list(gpu, list)
      nnz = size(alist, kind=i8)
      if (.not. gpu%has_alist .or. .not. allocated(gpu%d_alist)) then
         if (allocated(gpu%d_alist)) deallocate(gpu%d_alist)
         allocate(gpu%d_alist(nnz))
         gpu%d_alist = alist
         gpu%has_alist = .true.
      else if (size(gpu%d_alist, kind=i8) /= nnz) then
         deallocate(gpu%d_alist)
         allocate(gpu%d_alist(nnz))
         gpu%d_alist = alist
         gpu%has_alist = .true.
      end if
   else
      nnz = size(alist, kind=i8)
      call gpu_build_ufin_host(list, h_ufin, n_upper)
      allocate(d_inl_loc(ndim + 1), d_ufin_loc(ndim), &
         & d_nlat_loc(size(list%nlat, kind=i8)), d_a_loc(nnz))
      d_inl_loc = list%inl
      d_ufin_loc = h_ufin
      d_nlat_loc = list%nlat
      d_a_loc = alist
   end if

   allocate(d_x(ndim), d_b(ndim), d_r(ndim), d_z(ndim), d_p(ndim), &
      & d_ap(ndim), d_prec(ndim), d_dots(3), d_res2(2), d_den(1))

   d_x = vrhs(:ndim)
   d_b = xvec(:ndim)
   d_dots = 0.0_wp
   call k_zero_vec<<<ngrid_v, 256>>>(ndim, d_ap)

   if (use_cache) then
      call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, gpu%d_alist, gpu%d_inl, &
         & gpu%d_ufin, gpu%d_nlat, d_x, d_ap)
      call k_cg_init<<<ngrid_v, 256>>>(ndim, gpu%d_alist, gpu%d_inl, d_b, &
         & d_ap, d_prec, d_r, d_z, d_p, d_dots)
   else
      call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, d_a_loc, d_inl_loc, &
         & d_ufin_loc, d_nlat_loc, d_x, d_ap)
      call k_cg_init<<<ngrid_v, 256>>>(ndim, d_a_loc, d_inl_loc, d_b, &
         & d_ap, d_prec, d_r, d_z, d_p, d_dots)
   end if

   h_dots = d_dots
   xvecnorm = h_dots(1)
   if (xvecnorm < tol_square) xvecnorm = 1.0_wp
   resnorm = h_dots(2)
   resdot_old = h_dots(3)

   do it = 1, maxit
      call k_zero_vec<<<ngrid_v, 256>>>(ndim, d_ap)
      if (use_cache) then
         call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, gpu%d_alist, gpu%d_inl, &
            & gpu%d_ufin, gpu%d_nlat, d_p, d_ap)
      else
         call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, d_a_loc, d_inl_loc, &
            & d_ufin_loc, d_nlat_loc, d_p, d_ap)
      end if

      d_den = 0.0_wp
      call k_dot<<<ngrid_v, 256>>>(ndim, d_p, d_ap, d_den)
      h_den = d_den
      denom = h_den(1)
      if (abs(denom) < tol_square) then
         if (present(niter)) niter = it
         exit
      end if

      step = resdot_old / (denom + eps)
      d_res2 = 0.0_wp
      call k_cg_update_xr_z<<<ngrid_v, 256>>>(ndim, step, d_prec, d_p, d_ap, &
         & d_x, d_r, d_z, d_res2)
      h_res2 = d_res2
      resnorm = h_res2(1)
      resdot_new = h_res2(2)

      rel_resnorm = resnorm / xvecnorm
      if (rel_resnorm <= tol_square) then
         if (present(niter)) niter = it
         exit
      end if

      updfact = resdot_new / (resdot_old + eps)
      resdot_old = resdot_new
      call k_cg_update_p<<<ngrid_v, 256>>>(ndim, updfact, d_z, d_p)

      if (it == maxit) then
         call fatal_error(error, "CG did not converge within max iterations.")
         exit
      end if
   end do

   istat = cudaDeviceSynchronize()
   vrhs(:ndim) = d_x

   deallocate(d_x, d_b, d_r, d_z, d_p, d_ap, d_prec, d_dots, d_res2, d_den)
   if (.not. use_cache) deallocate(d_inl_loc, d_ufin_loc, d_nlat_loc, d_a_loc)
#else
   call fatal_error(error, "GPU CG solver called in non-CUDA build")
#endif

end subroutine gpu_cg_solve_csr


!> Fused 2-RHS GPU-resident CG solve: A*x1 = b1 and A*x2 = b2 in one CSR pass
subroutine gpu_cg_solve_pair_csr(ndim, alist, list, b1, x1, b2, x2, maxit, &
   & tol, error, gpu)

   !> Matrix dimension
   integer, intent(in) :: ndim

   !> Coefficient matrix values on the upper triangle of list
   real(wp), intent(in) :: alist(:)

   !> Sorted CSR neighborlist (half or complete)
   type(csr_list), intent(in) :: list

   !> First right-hand side vector
   real(wp), intent(in) :: b1(:)

   !> First solution vector (initial guess on entry)
   real(wp), intent(inout) :: x1(:)

   !> Second right-hand side vector
   real(wp), intent(in) :: b2(:)

   !> Second solution vector (initial guess on entry)
   real(wp), intent(inout) :: x2(:)

   !> Maximum number of CG iterations
   integer, intent(in) :: maxit

   !> Relative residual tolerance
   real(wp), intent(in) :: tol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Persistent GPU cache
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   integer :: it, ngrid_v, ngrid_w, act1, act2, istat
   integer(i8) :: nnz
   real(wp) :: tol_square, bn1, bn2, rd_old1, rd_old2, rd_new1, rd_new2
   real(wp) :: den1, den2, step1, step2, beta1, beta2
   real(wp) :: h_dots1(3), h_dots2(3), h_den(2), h_res(4)
   real(wp), device, allocatable :: d_x1(:), d_b1(:), d_r1(:), d_z1(:), d_p1(:), d_ap1(:)
   real(wp), device, allocatable :: d_x2(:), d_b2(:), d_r2(:), d_z2(:), d_p2(:), d_ap2(:)
   real(wp), device, allocatable :: d_prec(:), d_dots1(:), d_dots2(:), d_den(:), d_res(:)

   if (ndim <= 0) return

   tol_square = tol**2
   ngrid_v = (ndim + 255) / 256
   ngrid_w = (ndim + 7) / 8

   call gpu_sync_csr_list(gpu, list)
   nnz = size(alist, kind=i8)
   if (.not. gpu%has_alist .or. .not. allocated(gpu%d_alist)) then
      if (allocated(gpu%d_alist)) deallocate(gpu%d_alist)
      allocate(gpu%d_alist(nnz))
      gpu%d_alist = alist
      gpu%has_alist = .true.
   else if (size(gpu%d_alist, kind=i8) /= nnz) then
      deallocate(gpu%d_alist)
      allocate(gpu%d_alist(nnz))
      gpu%d_alist = alist
      gpu%has_alist = .true.
   end if

   allocate(d_x1(ndim), d_b1(ndim), d_r1(ndim), d_z1(ndim), d_p1(ndim), d_ap1(ndim))
   allocate(d_x2(ndim), d_b2(ndim), d_r2(ndim), d_z2(ndim), d_p2(ndim), d_ap2(ndim))
   allocate(d_prec(ndim), d_dots1(3), d_dots2(3), d_den(2), d_res(4))

   d_x1 = x1(:ndim)
   d_b1 = b1(:ndim)
   d_x2 = x2(:ndim)
   d_b2 = b2(:ndim)
   d_dots1 = 0.0_wp
   d_dots2 = 0.0_wp

   call k_zero_vec2<<<ngrid_v, 256>>>(ndim, d_ap1, d_ap2)
   call k_spsymv_upper_pair<<<ngrid_w, 256>>>(ndim, gpu%d_alist, gpu%d_inl, &
      & gpu%d_ufin, gpu%d_nlat, d_x1, d_x2, d_ap1, d_ap2)
   call k_cg_init<<<ngrid_v, 256>>>(ndim, gpu%d_alist, gpu%d_inl, d_b1, &
      & d_ap1, d_prec, d_r1, d_z1, d_p1, d_dots1)
   call k_cg_init<<<ngrid_v, 256>>>(ndim, gpu%d_alist, gpu%d_inl, d_b2, &
      & d_ap2, d_prec, d_r2, d_z2, d_p2, d_dots2)

   h_dots1 = d_dots1
   h_dots2 = d_dots2
   bn1 = h_dots1(1)
   if (bn1 < tol_square) bn1 = 1.0_wp
   bn2 = h_dots2(1)
   if (bn2 < tol_square) bn2 = 1.0_wp
   rd_old1 = h_dots1(3)
   rd_old2 = h_dots2(3)

   act1 = 1
   act2 = 1

   do it = 1, maxit
      if (act1 /= 0 .and. act2 /= 0) then
         call k_zero_vec2<<<ngrid_v, 256>>>(ndim, d_ap1, d_ap2)
         call k_spsymv_upper_pair<<<ngrid_w, 256>>>(ndim, gpu%d_alist, gpu%d_inl, &
            & gpu%d_ufin, gpu%d_nlat, d_p1, d_p2, d_ap1, d_ap2)
         d_den = 0.0_wp
         call k_dot_pair<<<ngrid_v, 256>>>(ndim, d_p1, d_ap1, d_p2, d_ap2, d_den)
         h_den = d_den
         den1 = h_den(1)
         den2 = h_den(2)
      else if (act1 /= 0) then
         call k_zero_vec<<<ngrid_v, 256>>>(ndim, d_ap1)
         call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, gpu%d_alist, gpu%d_inl, &
            & gpu%d_ufin, gpu%d_nlat, d_p1, d_ap1)
         d_den = 0.0_wp
         call k_dot<<<ngrid_v, 256>>>(ndim, d_p1, d_ap1, d_den)
         h_den = d_den
         den1 = h_den(1)
         den2 = 0.0_wp
      else
         call k_zero_vec<<<ngrid_v, 256>>>(ndim, d_ap2)
         call k_spsymv_upper<<<ngrid_w, 256>>>(ndim, gpu%d_alist, gpu%d_inl, &
            & gpu%d_ufin, gpu%d_nlat, d_p2, d_ap2)
         d_den = 0.0_wp
         call k_dot<<<ngrid_v, 256>>>(ndim, d_p2, d_ap2, d_den)
         h_den = d_den
         den1 = 0.0_wp
         den2 = h_den(1)
      end if

      if (act1 /= 0 .and. abs(den1) < tol_square) act1 = 0
      if (act2 /= 0 .and. abs(den2) < tol_square) act2 = 0
      if (act1 == 0 .and. act2 == 0) exit

      step1 = 0.0_wp
      step2 = 0.0_wp
      if (act1 /= 0) step1 = rd_old1 / (den1 + eps)
      if (act2 /= 0) step2 = rd_old2 / (den2 + eps)

      d_res = 0.0_wp
      call k_cg_update_xr_z_pair<<<ngrid_v, 256>>>(ndim, step1, step2, act1, &
         & act2, d_prec, d_p1, d_ap1, d_x1, d_r1, d_z1, d_p2, d_ap2, d_x2, &
         & d_r2, d_z2, d_res)
      h_res = d_res

      if (act1 /= 0) then
         if (h_res(1) / bn1 <= tol_square) then
            act1 = 0
         else
            rd_new1 = h_res(2)
            beta1 = rd_new1 / (rd_old1 + eps)
            rd_old1 = rd_new1
         end if
      end if
      if (act2 /= 0) then
         if (h_res(3) / bn2 <= tol_square) then
            act2 = 0
         else
            rd_new2 = h_res(4)
            beta2 = rd_new2 / (rd_old2 + eps)
            rd_old2 = rd_new2
         end if
      end if

      if (act1 == 0 .and. act2 == 0) exit

      call k_cg_update_p_pair<<<ngrid_v, 256>>>(ndim, beta1, beta2, act1, act2, &
         & d_z1, d_p1, d_z2, d_p2)

      if (it == maxit) then
         call fatal_error(error, "CG did not converge within max iterations.")
         exit
      end if
   end do

   istat = cudaDeviceSynchronize()
   x1(:ndim) = d_x1
   x2(:ndim) = d_x2

   deallocate(d_x1, d_b1, d_r1, d_z1, d_p1, d_ap1)
   deallocate(d_x2, d_b2, d_r2, d_z2, d_p2, d_ap2)
   deallocate(d_prec, d_dots1, d_dots2, d_den, d_res)
#else
   call fatal_error(error, "GPU CG pair solver called in non-CUDA build")
#endif

end subroutine gpu_cg_solve_pair_csr


!> GPU-resident Block Conjugate Gradient solver on CSR list
subroutine gpu_cg_solve_block_csr(ndim, nrhs, alist, list, bmat, xmat, maxit, &
   & tol, error, niter)

   !> Matrix dimension
   integer, intent(in) :: ndim

   !> Number of right-hand sides
   integer, intent(in) :: nrhs

   !> Coefficient matrix values on the upper triangle of list
   real(wp), intent(in) :: alist(:)

   !> Sorted CSR neighborlist (half or complete)
   type(csr_list), intent(in) :: list

   !> Block of right-hand sides (ndim, nrhs)
   real(wp), intent(in) :: bmat(:, :)

   !> On entry: initial guess; on exit: solution (ndim, nrhs)
   real(wp), intent(inout) :: xmat(:, :)

   !> Maximum number of iterations
   integer, intent(in) :: maxit

   !> Relative residual tolerance
   real(wp), intent(in) :: tol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional iteration count
   integer, intent(out), optional :: niter

#ifdef WITH_CUDA
   type(cublasHandle) :: handle
   type(dim3) :: grid2d
   integer :: it, iat, ivec, nrank, info, istat, ngrid_v
   integer(i8) :: nnz, n_upper
   real(wp) :: tol_square, rel_resnorm
   integer(i8), allocatable :: h_ufin(:)
   real(wp), allocatable :: h_prec(:), bnorm(:), resnorm(:)
   real(wp), allocatable :: h_dtad(:, :), h_step(:, :), h_upd(:, :)
   real(wp), allocatable :: h_gram(:, :), h_eval(:), h_evec(:, :), h_invn(:)
   integer(i8), device, allocatable :: d_inl(:), d_ufin(:)
   integer, device, allocatable :: d_nlat(:)
   real(wp), device, allocatable :: d_a(:), d_prec(:)
   real(wp), device, allocatable :: d_b(:, :), d_x(:, :), d_r(:, :), d_z(:, :)
   real(wp), device, allocatable :: d_p(:, :), d_q(:, :)
   real(wp), device, allocatable :: d_small(:, :), d_evec(:, :), d_invn(:)

   if (present(niter)) niter = 0
   if (ndim <= 0 .or. nrhs <= 0) return

   tol_square = tol**2
   ngrid_v = (ndim + 255) / 256

   istat = cublasCreate(handle)
   call gpu_build_ufin_host(list, h_ufin, n_upper)
   nnz = size(alist, kind=i8)

   allocate(h_prec(ndim), bnorm(nrhs), resnorm(nrhs), h_invn(nrhs))
   do iat = 1, ndim
      h_prec(iat) = 1.0_wp / (alist(list%inl(iat)) + eps)
   end do

   allocate(d_inl(ndim + 1), d_ufin(ndim), d_nlat(size(list%nlat, kind=i8)), &
      & d_a(nnz), d_prec(ndim))
   d_inl = list%inl
   d_ufin = h_ufin
   d_nlat = list%nlat
   d_a = alist
   d_prec = h_prec

   allocate(d_b(ndim, nrhs), d_x(ndim, nrhs), d_r(ndim, nrhs), &
      & d_z(ndim, nrhs), d_p(ndim, nrhs), d_q(ndim, nrhs))
   allocate(d_small(nrhs, nrhs), d_evec(nrhs, nrhs), d_invn(nrhs))
   d_b = bmat(:ndim, :nrhs)
   d_x = xmat(:ndim, :nrhs)

   ! Initial residual R = B - A*X
   d_q = 0.0_wp
   grid2d = dim3(ngrid_v, nrhs, 1)
   call k_spmm_upper_cm<<<grid2d, 256>>>(ndim, nrhs, d_a, d_inl, d_ufin, &
      & d_nlat, d_x, ndim, d_q, ndim)
   call k_sub_mat<<<grid2d, 256>>>(ndim, nrhs, d_b, d_q, d_r)

   do ivec = 1, nrhs
      istat = cublasDdot_v2(handle, ndim, d_b(:, ivec), 1, d_b(:, ivec), 1, &
         & bnorm(ivec))
      if (bnorm(ivec) < tol_square) bnorm(ivec) = 1.0_wp
      istat = cublasDdot_v2(handle, ndim, d_r(:, ivec), 1, d_r(:, ivec), 1, &
         & resnorm(ivec))
   end do
   rel_resnorm = maxval(resnorm / bnorm)

   ! Initial preconditioned residual Z = M^-1 R and P = orth(Z)
   call k_apply_prec_mat<<<grid2d, 256>>>(ndim, nrhs, d_prec, d_r, d_z)
   call gpu_orth_cols(handle, ndim, nrhs, d_z, d_p, d_small, d_evec, d_invn, &
      & nrank, error)
   if (allocated(error)) goto 999

   if (rel_resnorm <= tol_square .or. nrank == 0) goto 900

   allocate(h_dtad(nrhs, nrhs), h_step(nrhs, nrhs), h_upd(nrhs, nrhs))

   do it = 1, maxit
      ! Q = A * P(:, :nrank)
      d_q(:, :nrank) = 0.0_wp
      grid2d = dim3(ngrid_v, nrank, 1)
      call k_spmm_upper_cm<<<grid2d, 256>>>(ndim, nrank, d_a, d_inl, d_ufin, &
         & d_nlat, d_p, ndim, d_q, ndim)

      ! dtad = P^T Q (nrank x nrank)
      istat = cublasDgemm_v2(handle, CUBLAS_OP_T, CUBLAS_OP_N, nrank, nrank, &
         & ndim, 1.0_wp, d_p, ndim, d_q, ndim, 0.0_wp, d_small, nrhs)
      h_dtad(:nrank, :nrank) = d_small(:nrank, :nrank)
      call potrf(h_dtad(:nrank, :nrank), info=info)
      if (info /= 0) then
         call fatal_error(error, "Block CG: P^T A P is not positive definite.")
         exit
      end if

      ! step = (P^T Q)^-1 (P^T R)
      istat = cublasDgemm_v2(handle, CUBLAS_OP_T, CUBLAS_OP_N, nrank, nrhs, &
         & ndim, 1.0_wp, d_p, ndim, d_r, ndim, 0.0_wp, d_small, nrhs)
      h_step(:nrank, :nrhs) = d_small(:nrank, :nrhs)
      call potrs(h_dtad(:nrank, :nrank), h_step(:nrank, :nrhs))
      d_small(:nrank, :nrhs) = h_step(:nrank, :nrhs)

      ! X = X + P * step, R = R - Q * step
      istat = cublasDgemm_v2(handle, CUBLAS_OP_N, CUBLAS_OP_N, ndim, nrhs, &
         & nrank, 1.0_wp, d_p, ndim, d_small, nrhs, 1.0_wp, d_x, ndim)
      istat = cublasDgemm_v2(handle, CUBLAS_OP_N, CUBLAS_OP_N, ndim, nrhs, &
         & nrank, -1.0_wp, d_q, ndim, d_small, nrhs, 1.0_wp, d_r, ndim)

      do ivec = 1, nrhs
         istat = cublasDdot_v2(handle, ndim, d_r(:, ivec), 1, d_r(:, ivec), 1, &
            & resnorm(ivec))
      end do
      rel_resnorm = maxval(resnorm / bnorm)
      if (rel_resnorm <= tol_square) then
         if (present(niter)) niter = it
         exit
      end if

      ! Z = M^-1 R
      grid2d = dim3(ngrid_v, nrhs, 1)
      call k_apply_prec_mat<<<grid2d, 256>>>(ndim, nrhs, d_prec, d_r, d_z)

      ! updfact = (P^T Q)^-1 (Q^T Z)
      istat = cublasDgemm_v2(handle, CUBLAS_OP_T, CUBLAS_OP_N, nrank, nrhs, &
         & ndim, 1.0_wp, d_q, ndim, d_z, ndim, 0.0_wp, d_small, nrhs)
      h_upd(:nrank, :nrhs) = d_small(:nrank, :nrhs)
      call potrs(h_dtad(:nrank, :nrank), h_upd(:nrank, :nrhs))
      d_small(:nrank, :nrhs) = h_upd(:nrank, :nrhs)

      ! Z = Z - P * updfact, P = orth(Z)
      istat = cublasDgemm_v2(handle, CUBLAS_OP_N, CUBLAS_OP_N, ndim, nrhs, &
         & nrank, -1.0_wp, d_p, ndim, d_small, nrhs, 1.0_wp, d_z, ndim)
      call gpu_orth_cols(handle, ndim, nrhs, d_z, d_p, d_small, d_evec, &
         & d_invn, nrank, error)
      if (allocated(error)) exit

      if (nrank == 0) then
         call fatal_error(error, "Block CG: search space collapsed.")
         exit
      end if
      if (it == maxit) then
         call fatal_error(error, &
            & "Block CG did not converge within max iterations.")
         exit
      end if
   end do

900 continue
   if (.not. allocated(error)) then
      istat = cudaDeviceSynchronize()
      xmat(:ndim, :nrhs) = d_x
   end if

999 continue
   istat = cublasDestroy(handle)
   deallocate(d_inl, d_ufin, d_nlat, d_a, d_prec)
   deallocate(d_b, d_x, d_r, d_z, d_p, d_q, d_small, d_evec, d_invn)
#else
   call fatal_error(error, "GPU Block CG solver called in non-CUDA build")
#endif

end subroutine gpu_cg_solve_block_csr


#ifdef WITH_CUDA

!> Orthonormalize columns of a device matrix d_vec (ndim, nrhs) into d_out
subroutine gpu_orth_cols(handle, ndim, nrhs, d_vec, d_out, d_small, d_evec, &
   & d_invn, nrank, error)

   type(cublasHandle), intent(in) :: handle
   integer, intent(in) :: ndim, nrhs
   real(wp), device, intent(in) :: d_vec(ndim, nrhs)
   real(wp), device, intent(out) :: d_out(ndim, nrhs)
   real(wp), device, intent(inout) :: d_small(nrhs, nrhs), d_evec(nrhs, nrhs)
   real(wp), device, intent(inout) :: d_invn(nrhs)
   integer, intent(out) :: nrank
   type(error_type), allocatable, intent(out) :: error

   integer :: ivec, info, istat, ngrid_v
   type(dim3) :: grid2d
   real(wp) :: vnorm
   real(wp), allocatable :: gram(:, :), eval(:), evec(:, :), invn(:)

   allocate(gram(nrhs, nrhs), eval(nrhs))
   istat = cublasDgemm_v2(handle, CUBLAS_OP_T, CUBLAS_OP_N, nrhs, nrhs, ndim, &
      & 1.0_wp, d_vec, ndim, d_vec, ndim, 0.0_wp, d_small, nrhs)
   gram = d_small
   call syevd(gram, eval, info=info)
   if (info /= 0) then
      call fatal_error(error, "Block CG: eigendecomposition failed.")
      return
   end if

   nrank = 0
   if (eval(nrhs) > eps) nrank = count(eval > orth_thr * eval(nrhs))
   if (nrank == 0) then
      d_out = 0.0_wp
      return
   end if

   allocate(evec(nrhs, nrank), invn(nrank))
   do ivec = 1, nrank
      evec(:, ivec) = gram(:, nrhs - ivec + 1)
   end do
   d_evec(:, :nrank) = evec

   istat = cublasDgemm_v2(handle, CUBLAS_OP_N, CUBLAS_OP_N, ndim, nrank, nrhs, &
      & 1.0_wp, d_vec, ndim, d_evec, nrhs, 0.0_wp, d_out, ndim)

   do ivec = 1, nrank
      istat = cublasDdot_v2(handle, ndim, d_out(:, ivec), 1, d_out(:, ivec), 1, &
         & vnorm)
      invn(ivec) = 1.0_wp / sqrt(vnorm)
   end do
   d_invn(:nrank) = invn
   ngrid_v = (ndim + 255) / 256
   grid2d = dim3(ngrid_v, nrank, 1)
   call k_scale_cols<<<grid2d, 256>>>(ndim, nrank, d_invn, d_out)

end subroutine gpu_orth_cols

#endif


end module multicharge_gpu_solver
