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

!> @file multicharge/gpu/hessian.F90
!> CUDA Fortran kernels for CSR charge derivatives, implicit Hessian, and matvec

!> GPU-accelerated CSR charge response, implicit Hessian, and Hessian matvec
module multicharge_gpu_hessian
   use mctc_env, only : wp, i8
   use mctc_csrlist, only : csr_list, find_lower_start
   use multicharge_linal, only : get_transposed_positions
#ifdef WITH_CUDA
   use cudafor
   use multicharge_gpu_state, only : gpu_build_ufin_host
#endif
   implicit none
   private

   public :: gpu_get_dqdr_list, gpu_add_implicit_blocks_list
   public :: gpu_hessian_matvec_xyz


contains


#ifdef WITH_CUDA

!> Device kernel: expand symmetric upper-triangle values on hlist (with row
!> offsets hinl) to full symmetric CSR values on the complete list
attributes(global) subroutine k_expand_sym_upper(nat, inl, ufin, tpos, hinl, &
   & s_upper, s_full)

   integer, value :: nat
   integer(i8), intent(in) :: inl(nat + 1), ufin(nat), tpos(*), hinl(nat + 1)
   real(wp), intent(in) :: s_upper(*)
   real(wp), intent(out) :: s_full(*)

   integer :: iat
   integer(i8) :: kat, ist, hoff, uend
   real(wp) :: val

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   ist = inl(iat)
   hoff = ist - hinl(iat)
   uend = ufin(iat)
   s_full(ist) = s_upper(ist - hoff)
   do kat = ist + 1_i8, uend
      val = s_upper(kat - hoff)
      s_full(kat) = val
      s_full(tpos(kat)) = val
   end do

end subroutine k_expand_sym_upper


!> Device kernel: warp-coalesced persistent-block dqdrlist = S * dabdrlist
!> Block: 256 threads = 8 warps; each warp traverses one CSR row coalesced
attributes(global) subroutine k_dqdr_fast(nat, inl, nlat, s_full, dabdrlist, &
   & dqdrlist, dab_ws, pos_ws)

   integer, value :: nat
   integer(i8), intent(in) :: inl(nat + 1)
   integer, intent(in) :: nlat(*)
   real(wp), intent(in) :: s_full(*), dabdrlist(3, *)
   real(wp), intent(out) :: dqdrlist(3, *)
   real(wp), intent(inout) :: dab_ws(3, nat, *)
   integer(1), intent(inout) :: pos_ws(nat, *)

   integer :: slot, tid, lane, warp_id, nwarps, xat, bat, cat, off
   integer(i8) :: xst, xend, kat, hat
   real(wp) :: sbc, q1, q2, q3

   slot = blockIdx%x
   tid = threadIdx%x
   lane = iand(tid - 1, 31) + 1
   warp_id = ishft(tid - 1, -5)
   nwarps = ishft(blockDim%x, -5)

   do xat = slot, nat, gridDim%x
      xst = inl(xat)
      xend = inl(xat + 1) - 1_i8

      do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
         cat = nlat(kat)
         pos_ws(cat, slot) = 1_1
         dab_ws(1, cat, slot) = dabdrlist(1, kat)
         dab_ws(2, cat, slot) = dabdrlist(2, kat)
         dab_ws(3, cat, slot) = dabdrlist(3, kat)
      end do
      call syncthreads()

      do kat = xst + int(warp_id, i8), xend, int(nwarps, i8)
         bat = nlat(kat)
         q1 = 0.0_wp
         q2 = 0.0_wp
         q3 = 0.0_wp
         do hat = inl(bat) + int(lane - 1, i8), inl(bat + 1) - 1_i8, 32_i8
            cat = nlat(hat)
            if (pos_ws(cat, slot) == 0_1) cycle
            sbc = s_full(hat)
            q1 = q1 + sbc * dab_ws(1, cat, slot)
            q2 = q2 + sbc * dab_ws(2, cat, slot)
            q3 = q3 + sbc * dab_ws(3, cat, slot)
         end do
         off = 16
         do while (off > 0)
            q1 = q1 + __shfl_down(q1, off)
            q2 = q2 + __shfl_down(q2, off)
            q3 = q3 + __shfl_down(q3, off)
            off = ishft(off, -1)
         end do
         if (lane == 1) then
            dqdrlist(1, kat) = q1
            dqdrlist(2, kat) = q2
            dqdrlist(3, kat) = q3
         end if
      end do
      call syncthreads()

      do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
         pos_ws(nlat(kat), slot) = 0_1
      end do
      call syncthreads()
   end do

end subroutine k_dqdr_fast


!> Device kernel: warp-coalesced fused Stage A + Stage B for electrostatic
!> implicit Hessian blocks — 100% coalesced CSR reads + L1-cached 1-byte pos_ws
attributes(global) subroutine k_implicit_el_fast(nat, inl, nlat, hinl, hfin, &
   & hnlat, s_full, dabdrlist, scale_val, hesslist, dab_ws, q_ws, pos_ws)

   integer, value :: nat
   real(wp), value :: scale_val
   integer(i8), intent(in) :: inl(nat + 1), hinl(nat + 1), hfin(nat)
   integer, intent(in) :: nlat(*), hnlat(*)
   real(wp), intent(in) :: s_full(*), dabdrlist(3, *)
   real(wp), intent(inout) :: hesslist(3, 3, *)
   real(wp), intent(inout) :: dab_ws(3, nat, *), q_ws(3, nat, *)
   integer(1), intent(inout) :: pos_ws(nat, *)

   integer :: slot, tid, lane, warp_id, nwarps, xat, bat, cat, yat, a, b, off
   integer(i8) :: xst, xend, kat, hat, kat_y
   real(wp) :: sbc, q1, q2, q3, dy1, dy2, dy3
   real(wp) :: b11, b21, b31, b12, b22, b32, b13, b23, b33, blk(3, 3)

   slot = blockIdx%x
   tid = threadIdx%x
   lane = iand(tid - 1, 31) + 1
   warp_id = ishft(tid - 1, -5)
   nwarps = ishft(blockDim%x, -5)

   do xat = slot, nat, gridDim%x
      xst = inl(xat)
      xend = inl(xat + 1) - 1_i8

      ! Scatter row xat of dabdrlist into block-private workspace
      do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
         cat = nlat(kat)
         pos_ws(cat, slot) = 1_1
         dab_ws(1, cat, slot) = dabdrlist(1, kat)
         dab_ws(2, cat, slot) = dabdrlist(2, kat)
         dab_ws(3, cat, slot) = dabdrlist(3, kat)
      end do
      call syncthreads()

      ! Stage A: warp-coalesced q_ws(:, bat) = sum_{c in N(bat) cap N(xat)} S(bat, c) * dab(xat, c)
      do kat = xst + int(warp_id, i8), xend, int(nwarps, i8)
         bat = nlat(kat)
         q1 = 0.0_wp
         q2 = 0.0_wp
         q3 = 0.0_wp
         do hat = inl(bat) + int(lane - 1, i8), inl(bat + 1) - 1_i8, 32_i8
            cat = nlat(hat)
            if (pos_ws(cat, slot) == 0_1) cycle
            sbc = s_full(hat)
            q1 = q1 + sbc * dab_ws(1, cat, slot)
            q2 = q2 + sbc * dab_ws(2, cat, slot)
            q3 = q3 + sbc * dab_ws(3, cat, slot)
         end do
         off = 16
         do while (off > 0)
            q1 = q1 + __shfl_down(q1, off)
            q2 = q2 + __shfl_down(q2, off)
            q3 = q3 + __shfl_down(q3, off)
            off = ishft(off, -1)
         end do
         if (lane == 1) then
            q_ws(1, bat, slot) = q1
            q_ws(2, bat, slot) = q2
            q_ws(3, bat, slot) = q3
         end if
      end do
      call syncthreads()

      ! Stage B: warp-coalesced contraction of upper-triangle blocks hat = (xat, yat)
      do hat = hinl(xat) + int(warp_id, i8), hfin(xat), int(nwarps, i8)
         yat = hnlat(hat)
         b11 = 0.0_wp; b21 = 0.0_wp; b31 = 0.0_wp
         b12 = 0.0_wp; b22 = 0.0_wp; b32 = 0.0_wp
         b13 = 0.0_wp; b23 = 0.0_wp; b33 = 0.0_wp
         do kat_y = inl(yat) + int(lane - 1, i8), inl(yat + 1) - 1_i8, 32_i8
            bat = nlat(kat_y)
            if (pos_ws(bat, slot) == 0_1) cycle
            dy1 = dabdrlist(1, kat_y)
            dy2 = dabdrlist(2, kat_y)
            dy3 = dabdrlist(3, kat_y)
            q1 = q_ws(1, bat, slot)
            q2 = q_ws(2, bat, slot)
            q3 = q_ws(3, bat, slot)
            b11 = b11 + dy1 * q1
            b21 = b21 + dy2 * q1
            b31 = b31 + dy3 * q1
            b12 = b12 + dy1 * q2
            b22 = b22 + dy2 * q2
            b32 = b32 + dy3 * q2
            b13 = b13 + dy1 * q3
            b23 = b23 + dy2 * q3
            b33 = b33 + dy3 * q3
         end do
         off = 16
         do while (off > 0)
            b11 = b11 + __shfl_down(b11, off)
            b21 = b21 + __shfl_down(b21, off)
            b31 = b31 + __shfl_down(b31, off)
            b12 = b12 + __shfl_down(b12, off)
            b22 = b22 + __shfl_down(b22, off)
            b32 = b32 + __shfl_down(b32, off)
            b13 = b13 + __shfl_down(b13, off)
            b23 = b23 + __shfl_down(b23, off)
            b33 = b33 + __shfl_down(b33, off)
            off = ishft(off, -1)
         end do
         if (lane == 1) then
            blk(1, 1) = b11; blk(2, 1) = b21; blk(3, 1) = b31
            blk(1, 2) = b12; blk(2, 2) = b22; blk(3, 2) = b32
            blk(1, 3) = b13; blk(2, 3) = b23; blk(3, 3) = b33
            if (yat == xat) then
               do b = 1, 3
                  do a = 1, 3
                     hesslist(a, b, hat) = hesslist(a, b, hat) &
                        & + 0.5_wp * scale_val * (blk(a, b) + blk(b, a))
                  end do
               end do
            else
               do b = 1, 3
                  do a = 1, 3
                     hesslist(a, b, hat) = hesslist(a, b, hat) + scale_val * blk(a, b)
                  end do
               end do
            end if
         end if
      end do
      call syncthreads()

      ! Clear neighbor markers for xat
      do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
         pos_ws(nlat(kat), slot) = 0_1
      end do
      call syncthreads()
   end do

end subroutine k_implicit_el_fast


!> Device kernel: warp-coalesced fused Stage A + Stage B for external
!> implicit Hessian blocks (with optional d2fdq2 coupling)
attributes(global) subroutine k_implicit_ext_fast(nat, has_d2f, inl, nlat, &
   & hinl, hfin, hnlat, s_full, f_inl, f_nlat, f_full, dabdrlist, dafdrlist, &
   & scale_val, hesslist, pan_ws, q_ws, p_ws, pos_ws)

   integer, value :: nat, has_d2f
   real(wp), value :: scale_val
   integer(i8), intent(in) :: inl(nat + 1), hinl(nat + 1), hfin(nat), f_inl(*)
   integer, intent(in) :: nlat(*), hnlat(*), f_nlat(*)
   real(wp), intent(in) :: s_full(*), f_full(*), dabdrlist(3, *), dafdrlist(3, *)
   real(wp), intent(inout) :: hesslist(3, 3, *)
   real(wp), intent(inout) :: pan_ws(3, nat, *), q_ws(3, nat, *), p_ws(3, nat, *)
   integer(1), intent(inout) :: pos_ws(nat, *)

   integer :: slot, tid, lane, warp_id, nwarps, xat, bat, cat, yat, a, b, off
   integer(i8) :: xst, xend, kat, hat, kat_y
   real(wp) :: sbc, fbc, q1, q2, q3, p1, p2, p3
   real(wp) :: d11, d12, d13, d21, d22, d23
   real(wp) :: b11, b21, b31, b12, b22, b32, b13, b23, b33, blk(3, 3)

   slot = blockIdx%x
   tid = threadIdx%x
   lane = iand(tid - 1, 31) + 1
   warp_id = ishft(tid - 1, -5)
   nwarps = ishft(blockDim%x, -5)

   do xat = slot, nat, gridDim%x
      xst = inl(xat)
      xend = inl(xat + 1) - 1_i8

      do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
         cat = nlat(kat)
         pos_ws(cat, slot) = 1_1
         pan_ws(1, cat, slot) = dabdrlist(1, kat)
         pan_ws(2, cat, slot) = dabdrlist(2, kat)
         pan_ws(3, cat, slot) = dabdrlist(3, kat)
      end do
      call syncthreads()

      ! q_ws = S * dab
      do kat = xst + int(warp_id, i8), xend, int(nwarps, i8)
         bat = nlat(kat)
         q1 = 0.0_wp; q2 = 0.0_wp; q3 = 0.0_wp
         do hat = inl(bat) + int(lane - 1, i8), inl(bat + 1) - 1_i8, 32_i8
            cat = nlat(hat)
            if (pos_ws(cat, slot) == 0_1) cycle
            sbc = s_full(hat)
            q1 = q1 + sbc * pan_ws(1, cat, slot)
            q2 = q2 + sbc * pan_ws(2, cat, slot)
            q3 = q3 + sbc * pan_ws(3, cat, slot)
         end do
         off = 16
         do while (off > 0)
            q1 = q1 + __shfl_down(q1, off)
            q2 = q2 + __shfl_down(q2, off)
            q3 = q3 + __shfl_down(q3, off)
            off = ishft(off, -1)
         end do
         if (lane == 1) then
            q_ws(1, bat, slot) = q1
            q_ws(2, bat, slot) = q2
            q_ws(3, bat, slot) = q3
         end if
      end do
      call syncthreads()

      ! pan_ws = dafdrlist (+ F * q_ws if has_d2f)
      if (has_d2f /= 0) then
         do kat = xst + int(warp_id, i8), xend, int(nwarps, i8)
            bat = nlat(kat)
            p1 = 0.0_wp; p2 = 0.0_wp; p3 = 0.0_wp
            do hat = f_inl(bat) + int(lane - 1, i8), f_inl(bat + 1) - 1_i8, 32_i8
               cat = f_nlat(hat)
               if (pos_ws(cat, slot) == 0_1) cycle
               fbc = f_full(hat)
               p1 = p1 + fbc * q_ws(1, cat, slot)
               p2 = p2 + fbc * q_ws(2, cat, slot)
               p3 = p3 + fbc * q_ws(3, cat, slot)
            end do
            off = 16
            do while (off > 0)
               p1 = p1 + __shfl_down(p1, off)
               p2 = p2 + __shfl_down(p2, off)
               p3 = p3 + __shfl_down(p3, off)
               off = ishft(off, -1)
            end do
            if (lane == 1) then
               pan_ws(1, bat, slot) = dafdrlist(1, kat) + p1
               pan_ws(2, bat, slot) = dafdrlist(2, kat) + p2
               pan_ws(3, bat, slot) = dafdrlist(3, kat) + p3
            end if
         end do
      else
         do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
            bat = nlat(kat)
            pan_ws(1, bat, slot) = dafdrlist(1, kat)
            pan_ws(2, bat, slot) = dafdrlist(2, kat)
            pan_ws(3, bat, slot) = dafdrlist(3, kat)
         end do
      end if
      call syncthreads()

      ! p_ws = S * pan_ws
      do kat = xst + int(warp_id, i8), xend, int(nwarps, i8)
         bat = nlat(kat)
         p1 = 0.0_wp; p2 = 0.0_wp; p3 = 0.0_wp
         do hat = inl(bat) + int(lane - 1, i8), inl(bat + 1) - 1_i8, 32_i8
            cat = nlat(hat)
            if (pos_ws(cat, slot) == 0_1) cycle
            sbc = s_full(hat)
            p1 = p1 + sbc * pan_ws(1, cat, slot)
            p2 = p2 + sbc * pan_ws(2, cat, slot)
            p3 = p3 + sbc * pan_ws(3, cat, slot)
         end do
         off = 16
         do while (off > 0)
            p1 = p1 + __shfl_down(p1, off)
            p2 = p2 + __shfl_down(p2, off)
            p3 = p3 + __shfl_down(p3, off)
            off = ishft(off, -1)
         end do
         if (lane == 1) then
            p_ws(1, bat, slot) = p1
            p_ws(2, bat, slot) = p2
            p_ws(3, bat, slot) = p3
         end if
      end do
      call syncthreads()

      ! Stage B: warp-coalesced contraction of upper-triangle blocks hat = (xat, yat)
      do hat = hinl(xat) + int(warp_id, i8), hfin(xat), int(nwarps, i8)
         yat = hnlat(hat)
         b11 = 0.0_wp; b21 = 0.0_wp; b31 = 0.0_wp
         b12 = 0.0_wp; b22 = 0.0_wp; b32 = 0.0_wp
         b13 = 0.0_wp; b23 = 0.0_wp; b33 = 0.0_wp
         do kat_y = inl(yat) + int(lane - 1, i8), inl(yat + 1) - 1_i8, 32_i8
            bat = nlat(kat_y)
            if (pos_ws(bat, slot) == 0_1) cycle
            d11 = dabdrlist(1, kat_y)
            d12 = dabdrlist(2, kat_y)
            d13 = dabdrlist(3, kat_y)
            d21 = dafdrlist(1, kat_y)
            d22 = dafdrlist(2, kat_y)
            d23 = dafdrlist(3, kat_y)
            p1 = p_ws(1, bat, slot)
            p2 = p_ws(2, bat, slot)
            p3 = p_ws(3, bat, slot)
            q1 = q_ws(1, bat, slot)
            q2 = q_ws(2, bat, slot)
            q3 = q_ws(3, bat, slot)
            b11 = b11 + d11 * p1 + d21 * q1
            b21 = b21 + d12 * p1 + d22 * q1
            b31 = b31 + d13 * p1 + d23 * q1
            b12 = b12 + d11 * p2 + d21 * q2
            b22 = b22 + d12 * p2 + d22 * q2
            b32 = b32 + d13 * p2 + d23 * q2
            b13 = b13 + d11 * p3 + d21 * q3
            b23 = b23 + d12 * p3 + d22 * q3
            b33 = b33 + d13 * p3 + d23 * q3
         end do
         off = 16
         do while (off > 0)
            b11 = b11 + __shfl_down(b11, off)
            b21 = b21 + __shfl_down(b21, off)
            b31 = b31 + __shfl_down(b31, off)
            b12 = b12 + __shfl_down(b12, off)
            b22 = b22 + __shfl_down(b22, off)
            b32 = b32 + __shfl_down(b32, off)
            b13 = b13 + __shfl_down(b13, off)
            b23 = b23 + __shfl_down(b23, off)
            b33 = b33 + __shfl_down(b33, off)
            off = ishft(off, -1)
         end do
         if (lane == 1) then
            blk(1, 1) = b11; blk(2, 1) = b21; blk(3, 1) = b31
            blk(1, 2) = b12; blk(2, 2) = b22; blk(3, 2) = b32
            blk(1, 3) = b13; blk(2, 3) = b23; blk(3, 3) = b33
            if (yat == xat) then
               do b = 1, 3
                  do a = 1, 3
                     hesslist(a, b, hat) = hesslist(a, b, hat) &
                        & + 0.5_wp * scale_val * (blk(a, b) + blk(b, a))
                  end do
               end do
            else
               do b = 1, 3
                  do a = 1, 3
                     hesslist(a, b, hat) = hesslist(a, b, hat) + scale_val * blk(a, b)
                  end do
               end do
            end if
         end if
      end do
      call syncthreads()

      do kat = xst + int(tid - 1, i8), xend, int(blockDim%x, i8)
         pos_ws(nlat(kat), slot) = 0_1
      end do
      call syncthreads()
   end do

end subroutine k_implicit_ext_fast


!> Device kernel: flatten upper-triangle entries (including diagonal) of hlist
attributes(global) subroutine k_fill_upper_inc_diag(nat, hinl, hfin, eoff, &
   & edge_x, edge_h)

   integer, value :: nat
   integer(i8), intent(in) :: hinl(nat + 1), hfin(nat), eoff(nat)
   integer, intent(out) :: edge_x(*)
   integer(i8), intent(out) :: edge_h(*)

   integer :: xat
   integer(i8) :: hat, base, pos

   xat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (xat > nat) return

   base = eoff(xat)
   pos = 0_i8
   do hat = hinl(xat), hfin(xat)
      pos = pos + 1_i8
      edge_x(base + pos) = xat
      edge_h(base + pos) = hat
   end do

end subroutine k_fill_upper_inc_diag


!> Device kernel: symmetric 3x3 block-CSR Hessian matrix-vector product
attributes(global) subroutine k_hess_matvec(nblk_h, edge_i, edge_h, hnlat, &
   & hesslist, alp, x, y)

   integer(i8), value :: nblk_h
   real(wp), value :: alp
   integer, intent(in) :: edge_i(*), hnlat(*)
   integer(i8), intent(in) :: edge_h(*)
   real(wp), intent(in) :: hesslist(3, 3, *), x(3, *)
   real(wp), intent(inout) :: y(3, *)

   integer(i8) :: idx, hat
   integer :: iat, jat
   real(wp) :: xi1, xi2, xi3, xj1, xj2, xj3, h1, h2, h3, old

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > nblk_h) return

   iat = edge_i(idx)
   hat = edge_h(idx)
   jat = hnlat(hat)

   xi1 = x(1, iat)
   xi2 = x(2, iat)
   xi3 = x(3, iat)

   h1 = hesslist(1, 1, hat) * xi1 + hesslist(1, 2, hat) * xi2 + hesslist(1, 3, hat) * xi3
   h2 = hesslist(2, 1, hat) * xi1 + hesslist(2, 2, hat) * xi2 + hesslist(2, 3, hat) * xi3
   h3 = hesslist(3, 1, hat) * xi1 + hesslist(3, 2, hat) * xi2 + hesslist(3, 3, hat) * xi3

   old = atomicAdd(y(1, jat), alp * h1)
   old = atomicAdd(y(2, jat), alp * h2)
   old = atomicAdd(y(3, jat), alp * h3)

   if (jat /= iat) then
      xj1 = x(1, jat)
      xj2 = x(2, jat)
      xj3 = x(3, jat)
      h1 = hesslist(1, 1, hat) * xj1 + hesslist(2, 1, hat) * xj2 + hesslist(3, 1, hat) * xj3
      h2 = hesslist(1, 2, hat) * xj1 + hesslist(2, 2, hat) * xj2 + hesslist(3, 2, hat) * xj3
      h3 = hesslist(1, 3, hat) * xj1 + hesslist(2, 3, hat) * xj2 + hesslist(3, 3, hat) * xj3
      old = atomicAdd(y(1, iat), alp * h1)
      old = atomicAdd(y(2, iat), alp * h2)
      old = atomicAdd(y(3, iat), alp * h3)
   end if

end subroutine k_hess_matvec

#endif


!> Compute position derivatives of the charges dqdrlist = S * dabdrlist on GPU
subroutine gpu_get_dqdr_list(nat, list, ainvlist, dabdrlist, dqdrlist)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Sorted complete CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Inverse matrix values on the upper triangle of list
   real(wp), intent(in) :: ainvlist(:)

   !> Partial derivatives dB/dR on list (3, nnz)
   real(wp), intent(in) :: dabdrlist(:, :)

   !> Output charge derivatives dq/dR on list (3, nnz)
   real(wp), intent(out) :: dqdrlist(:, :)

#ifdef WITH_CUDA
   integer :: ngrid_a, n_slots, istat
   integer(i8) :: nnz, n_upper
   integer(i8), allocatable :: h_ufin(:), h_tpos(:)
   integer(i8), device, allocatable :: d_inl(:), d_ufin(:), d_tpos(:)
   integer, device, allocatable :: d_nlat(:)
   integer(1), device, allocatable :: d_pos_ws(:, :)
   real(wp), device, allocatable :: d_sup(:), d_sfull(:)
   real(wp), device, allocatable :: d_dab(:, :), d_q(:, :), d_dab_ws(:, :, :)

   nnz = size(list%nlat, kind=i8)
   if (nat <= 0 .or. nnz <= 0_i8) return

   call gpu_build_ufin_host(list, h_ufin, n_upper)
   call get_transposed_positions(list, h_tpos)

   n_slots = max(1, min(nat, min(64, &
      & int(67108864_i8 / max(1_i8, int(nat, i8) * 28_i8)))))

   allocate(d_inl(nat + 1), d_ufin(nat), d_nlat(nnz), d_tpos(nnz), &
      & d_sup(size(ainvlist, kind=i8)), d_sfull(nnz), d_dab(3, nnz), &
      & d_q(3, nnz), d_dab_ws(3, nat, n_slots), d_pos_ws(nat, n_slots))
   d_inl = list%inl
   d_ufin = h_ufin
   d_nlat = list%nlat
   d_tpos = h_tpos
   d_sup = ainvlist
   d_dab = dabdrlist
   d_pos_ws = 0_1

   ngrid_a = (nat + 255) / 256
   call k_expand_sym_upper<<<ngrid_a, 256>>>(nat, d_inl, d_ufin, d_tpos, &
      & d_inl, d_sup, d_sfull)

   call k_dqdr_fast<<<n_slots, 256>>>(nat, d_inl, d_nlat, d_sfull, d_dab, &
      & d_q, d_dab_ws, d_pos_ws)
   istat = cudaDeviceSynchronize()

   dqdrlist = d_q
   deallocate(d_inl, d_ufin, d_nlat, d_tpos, d_sup, d_sfull, d_dab, d_q, &
      & d_dab_ws, d_pos_ws)
#endif

end subroutine gpu_get_dqdr_list


!> Add implicit Hessian blocks on a CSR neighborlist on GPU (electrostatic or external)
subroutine gpu_add_implicit_blocks_list(nat, list, hlist, ainvlist, dabdrlist, &
   & hesslist, ext, scale_val, times, dafdrlist, d2fdq2, d2fdq2_list)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Sorted complete CSR neighborlist of partial derivatives
   type(csr_list), intent(in) :: list

   !> Sorted CSR list of the Hessian blocks and the inverse (half or complete)
   type(csr_list), intent(in) :: hlist

   !> Inverse matrix values on the upper triangle of hlist
   real(wp), intent(in) :: ainvlist(:)

   !> Partial derivatives dB/dR on list (3, nnz)
   real(wp), intent(in) :: dabdrlist(:, :)

   !> Compressed Hessian blocks on hlist (3, 3, hnnz)
   real(wp), intent(inout) :: hesslist(:, :, :)

   !> Whether to assemble external Hessian blocks
   logical, intent(in) :: ext

   !> Sign/scaling factor (-1 for electrostatic, +1 for external)
   real(wp), intent(in) :: scale_val

   !> Stage timings [setup+expand, fused Stage A+B]
   real(wp), intent(out) :: times(2)

   !> Optional mixed external derivatives on list (3, nnz)
   real(wp), intent(in), optional :: dafdrlist(:, :)

   !> Optional second derivatives w.r.t. charges on d2fdq2_list
   real(wp), intent(in), optional :: d2fdq2(:)

   !> Optional sorted complete list of d2fdq2
   type(csr_list), intent(in), optional :: d2fdq2_list

#ifdef WITH_CUDA
   integer :: iat, ngrid_a, n_slots, has_d2f_i, istat
   integer(i8) :: nnz, hnnz, fnnz, n_upper, tick(3), rate
   logical :: has_d2f
   integer(i8), allocatable :: h_ufin(:), h_tpos(:), h_hfin(:)
   integer(i8), allocatable :: f_ufin(:), f_tpos(:)
   integer(i8), device, allocatable :: d_inl(:), d_ufin(:), d_tpos(:)
   integer(i8), device, allocatable :: d_hinl(:), d_hfin(:)
   integer, device, allocatable :: d_nlat(:), d_hnlat(:)
   integer(1), device, allocatable :: d_pos_ws(:, :)
   real(wp), device, allocatable :: d_sup(:), d_sfull(:)
   real(wp), device, allocatable :: d_dab(:, :), d_daf(:, :), d_hess(:, :, :)
   real(wp), device, allocatable :: d_ws1(:, :, :), d_q_ws(:, :, :), d_p_ws(:, :, :)
   integer(i8), device, allocatable :: d_finl(:), d_fufin(:), d_ftpos(:)
   integer, device, allocatable :: d_fnlat(:)
   real(wp), device, allocatable :: d_fup(:), d_ffull(:)

   times = 0.0_wp
   nnz = size(list%nlat, kind=i8)
   hnnz = size(hlist%nlat, kind=i8)
   if (nat <= 0 .or. nnz <= 0_i8 .or. hnnz <= 0_i8) return

   call system_clock(tick(1), rate)

   has_d2f = ext .and. present(d2fdq2) .and. present(d2fdq2_list)
   has_d2f_i = 0
   if (has_d2f) has_d2f_i = 1

   call gpu_build_ufin_host(list, h_ufin, n_upper)
   call get_transposed_positions(list, h_tpos)

   allocate(h_hfin(nat))
   do iat = 1, nat
      h_hfin(iat) = find_lower_start(hlist, iat) - 1_i8
   end do

   ! Keep workspace compact (<= ~16-48 slots) so pos_ws/dab_ws/q_ws stay L2-resident
   n_slots = max(1, min(nat, min(48, &
      & int(67108864_i8 / max(1_i8, int(nat, i8) * 56_i8)))))

   allocate(d_inl(nat + 1), d_ufin(nat), d_nlat(nnz), d_tpos(nnz))
   allocate(d_hinl(nat + 1), d_hfin(nat), d_hnlat(hnnz))
   allocate(d_sup(size(ainvlist, kind=i8)), d_sfull(nnz))
   allocate(d_dab(3, nnz), d_hess(3, 3, hnnz))
   allocate(d_ws1(3, nat, n_slots), d_q_ws(3, nat, n_slots), d_pos_ws(nat, n_slots))

   d_inl = list%inl
   d_ufin = h_ufin
   d_nlat = list%nlat
   d_tpos = h_tpos
   d_hinl = hlist%inl
   d_hfin = h_hfin
   d_hnlat = hlist%nlat
   d_sup = ainvlist
   d_dab = dabdrlist
   d_hess = hesslist
   d_pos_ws = 0_1

   ngrid_a = (nat + 255) / 256
   call k_expand_sym_upper<<<ngrid_a, 256>>>(nat, d_inl, d_ufin, d_tpos, &
      & d_hinl, d_sup, d_sfull)

   if (ext) then
      allocate(d_daf(3, nnz), d_p_ws(3, nat, n_slots))
      d_daf = dafdrlist
      if (has_d2f) then
         fnnz = size(d2fdq2_list%nlat, kind=i8)
         call gpu_build_ufin_host(d2fdq2_list, f_ufin, n_upper)
         call get_transposed_positions(d2fdq2_list, f_tpos)
         allocate(d_finl(nat + 1), d_fufin(nat), d_fnlat(fnnz), d_ftpos(fnnz), &
            & d_fup(fnnz), d_ffull(fnnz))
         d_finl = d2fdq2_list%inl
         d_fufin = f_ufin
         d_fnlat = d2fdq2_list%nlat
         d_ftpos = f_tpos
         d_fup = d2fdq2
         call k_expand_sym_upper<<<ngrid_a, 256>>>(nat, d_finl, d_fufin, &
            & d_ftpos, d_finl, d_fup, d_ffull)
      else
         allocate(d_finl(1), d_fnlat(1), d_ffull(1))
      end if
   end if

   istat = cudaDeviceSynchronize()
   call system_clock(tick(2))

   ! Fused warp-coalesced Stage A (S*dB/dR) + Stage B (contraction)
   if (ext) then
      call k_implicit_ext_fast<<<n_slots, 256>>>(nat, has_d2f_i, d_inl, &
         & d_nlat, d_hinl, d_hfin, d_hnlat, d_sfull, d_finl, d_fnlat, d_ffull, &
         & d_dab, d_daf, scale_val, d_hess, d_ws1, d_q_ws, d_p_ws, d_pos_ws)
   else
      call k_implicit_el_fast<<<n_slots, 256>>>(nat, d_inl, d_nlat, d_hinl, &
         & d_hfin, d_hnlat, d_sfull, d_dab, scale_val, d_hess, d_ws1, d_q_ws, &
         & d_pos_ws)
   end if

   istat = cudaDeviceSynchronize()
   hesslist = d_hess
   call system_clock(tick(3))
   times = real(tick(2:3) - tick(1:2), wp) / real(rate, wp)

   if (ext) then
      if (has_d2f) then
         deallocate(d_finl, d_fufin, d_fnlat, d_ftpos, d_fup, d_ffull)
      else
         deallocate(d_finl, d_fnlat, d_ffull)
      end if
      deallocate(d_daf, d_p_ws)
   end if
   deallocate(d_inl, d_ufin, d_nlat, d_tpos, d_hinl, d_hfin, d_hnlat, d_sup, &
      & d_sfull, d_dab, d_hess, d_ws1, d_q_ws, d_pos_ws)
#endif

end subroutine gpu_add_implicit_blocks_list


!> Symmetric 3x3 block-CSR Hessian matrix-vector product y += alp * H * x on GPU
subroutine gpu_hessian_matvec_xyz(nat, hlist, hesslist, alp, x, y)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Sorted CSR list of the Hessian blocks
   type(csr_list), intent(in) :: hlist

   !> Hessian 3x3 blocks on the upper triangle of hlist
   real(wp), intent(in) :: hesslist(:, :, :)

   !> Scaling factor alpha
   real(wp), intent(in) :: alp

   !> Input displacement vector (3, nat)
   real(wp), intent(in) :: x(:, :)

   !> Output vector (3, nat), added to
   real(wp), intent(inout) :: y(:, :)

#ifdef WITH_CUDA
   integer :: iat, ngrid_a, ngrid_h, istat
   integer(i8) :: hnnz, acc, n_hblk
   integer(i8), allocatable :: h_hfin(:), h_eoff(:)
   integer(i8), device, allocatable :: d_hinl(:), d_hfin(:), d_eoff(:), d_edge_h(:)
   integer, device, allocatable :: d_hnlat(:), d_edge_i(:)
   real(wp), device, allocatable :: d_hess(:, :, :), d_x(:, :), d_y(:, :)

   hnnz = size(hlist%nlat, kind=i8)
   if (nat <= 0 .or. hnnz <= 0_i8) return

   allocate(h_hfin(nat), h_eoff(nat))
   acc = 0_i8
   do iat = 1, nat
      h_hfin(iat) = find_lower_start(hlist, iat) - 1_i8
      h_eoff(iat) = acc
      acc = acc + (h_hfin(iat) - hlist%inl(iat) + 1_i8)
   end do
   n_hblk = acc

   allocate(d_hinl(nat + 1), d_hfin(nat), d_hnlat(hnnz), d_eoff(nat), &
      & d_edge_i(max(1_i8, n_hblk)), d_edge_h(max(1_i8, n_hblk)), &
      & d_hess(3, 3, hnnz), d_x(3, nat), d_y(3, nat))
   d_hinl = hlist%inl
   d_hfin = h_hfin
   d_hnlat = hlist%nlat
   d_eoff = h_eoff
   d_hess = hesslist
   d_x = x(:, :nat)
   d_y = y(:, :nat)

   ngrid_a = (nat + 255) / 256
   call k_fill_upper_inc_diag<<<ngrid_a, 256>>>(nat, d_hinl, d_hfin, d_eoff, &
      & d_edge_i, d_edge_h)

   if (n_hblk > 0_i8) then
      ngrid_h = int((n_hblk + 255_i8) / 256_i8)
      call k_hess_matvec<<<ngrid_h, 256>>>(n_hblk, d_edge_i, d_edge_h, d_hnlat, &
         & d_hess, alp, d_x, d_y)
   end if

   istat = cudaDeviceSynchronize()
   y(:, :nat) = d_y
   deallocate(d_hinl, d_hfin, d_hnlat, d_eoff, d_edge_i, d_edge_h, d_hess, &
      & d_x, d_y)
#endif

end subroutine gpu_hessian_matvec_xyz


end module multicharge_gpu_hessian
