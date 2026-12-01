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

!> @file multicharge/gpu/eeqbc_deriv.F90
!> CUDA Fortran kernels for 0D EEQ-BC CSR partial derivatives and explicit Hessian

!> GPU-accelerated 0D EEQ-BC CSR dX/dR, dA/dR*p, and explicit Hessian assembly
module multicharge_gpu_eeqbc_deriv
   use mctc_env, only : wp, i8
   use mctc_io, only : structure_type
   use mctc_io_constants, only : pi
   use mctc_csrlist, only : csr_list, spsymv_csr
   use multicharge_linal, only : get_transposed_positions, add_chain_products
#ifdef WITH_CUDA
   use cudafor
   use multicharge_gpu_state, only : gpu_build_ufin_host, dev_find_in_row
   use multicharge_gpu_solver, only : gpu_spsymv_csr
#endif
   implicit none
   private

   public :: gpu_xvec_derivs_0d_list, gpu_damat_0d_list
   public :: gpu_explicit_hessian_0d_list

   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp / pi)
   real(wp), parameter :: cn_mirror = -1.0_wp


contains


#ifdef WITH_CUDA

!> Device helper: bond capacitance derivative w.r.t. displacement vector vec
attributes(device) subroutine dev_dcpair_deriv(kbc, vec, rvdw, capi, capj, &
   & dg, ds)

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

end subroutine dev_dcpair_deriv


!> Device kernel: assign row atom index to every entry of a CSR list
attributes(global) subroutine k_deriv_row_of(nat, inl, row_of)

   integer, value :: nat
   integer(i8), intent(in) :: inl(nat + 1)
   integer, intent(out) :: row_of(*)
   integer :: iat
   integer(i8) :: kat

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return
   do kat = inl(iat), inl(iat + 1) - 1_i8
      row_of(kat) = iat
   end do

end subroutine k_deriv_row_of


!> Device kernel: flatten strict upper-triangle edges of a CSR list
attributes(global) subroutine k_deriv_upper_edges(nat, inl, ufin, eoff, &
   & edge_i, edge_k)

   integer, value :: nat
   integer(i8), intent(in) :: inl(nat + 1), ufin(nat), eoff(nat)
   integer, intent(out) :: edge_i(*)
   integer(i8), intent(out) :: edge_k(*)
   integer :: iat
   integer(i8) :: kat, base, pos

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return
   base = eoff(iat)
   pos = 0_i8
   do kat = inl(iat) + 1_i8, ufin(iat)
      pos = pos + 1_i8
      edge_i(base + pos) = iat
      edge_k(base + pos) = kat
   end do

end subroutine k_deriv_upper_edges


!> Device kernel: 0D electronegativity derivatives beta * dX/dR on CSR list
attributes(global) subroutine k_xvec_derivs_0d_edges(nnz, nsp, beta, kbc, &
   & row_of, inl, ufin, nlat, tpos, hinl, cninl, cnpos, cnmap, xyz, id, &
   & clist, xtmp, dcdrdiag, dcdL, dcndrlist, dqlocdrlist, dcndL, dqlocdL, &
   & kcnchi, kqchi, cap, rvdw, dabdrlist, dabdL)

   integer(i8), value :: nnz
   integer, value :: nsp
   real(wp), value :: beta, kbc
   integer, intent(in) :: row_of(*), nlat(*), id(*), cnmap(*)
   integer(i8), intent(in) :: inl(*), ufin(*), tpos(*), hinl(*)
   integer(i8), intent(in) :: cninl(*), cnpos(*)
   real(wp), intent(in) :: xyz(3, *), clist(*), xtmp(*)
   real(wp), intent(in) :: dcdrdiag(3, *), dcdL(3, 3, *)
   real(wp), intent(in) :: dcndrlist(3, *), dqlocdrlist(3, *)
   real(wp), intent(in) :: dcndL(3, 3, *), dqlocdL(3, 3, *)
   real(wp), intent(in) :: kcnchi(nsp), kqchi(nsp), cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(inout) :: dabdrlist(3, *), dabdL(3, 3, *)

   integer(i8) :: kat, ist, iend, iuf, hat, cent, cat, pos_x, hat_c, tk
   integer :: iat, jat, izp, jzp, xat, idx_c, a, b
   real(wp) :: cij, sgn, bcij, kc, kq, old
   real(wp) :: vec(3), dgc(3), dsc(3, 3), val(3)

   kat = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (kat > nnz) return

   iat = row_of(kat)
   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   ist = inl(iat)
   iuf = ufin(iat)
   iend = inl(iat + 1) - 1_i8

   if (jat >= iat) then
      hat = kat - ist + hinl(iat)
   else
      hat = tpos(kat) - inl(jat) + hinl(jat)
   end if
   cij = clist(hat)
   bcij = beta * cij
   kc = kcnchi(jzp)
   kq = kqchi(jzp)

   do cent = cninl(jat), cninl(jat + 1) - 1_i8
      cat = cnpos(cent)
      xat = nlat(cat)
      pos_x = dev_find_in_row(iat, xat, ist, iuf, iend, nlat)
      if (pos_x == 0_i8) cycle
      if (jat >= xat) then
         hat_c = tpos(cat) - inl(xat) + hinl(xat)
         sgn = 1.0_wp
      else
         hat_c = cat - inl(jat) + hinl(jat)
         sgn = cn_mirror
      end if
      idx_c = cnmap(hat_c) + 1
      val(1) = bcij * (kc * sgn * dcndrlist(1, idx_c) + kq * dqlocdrlist(1, idx_c))
      val(2) = bcij * (kc * sgn * dcndrlist(2, idx_c) + kq * dqlocdrlist(2, idx_c))
      val(3) = bcij * (kc * sgn * dcndrlist(3, idx_c) + kq * dqlocdrlist(3, idx_c))
      tk = tpos(pos_x)
      old = atomicAdd(dabdrlist(1, tk), val(1))
      old = atomicAdd(dabdrlist(2, tk), val(2))
      old = atomicAdd(dabdrlist(3, tk), val(3))
   end do

   do b = 1, 3
      do a = 1, 3
         old = atomicAdd(dabdL(a, b, iat), &
            & bcij * (kc * dcndL(a, b, jat) + kq * dqlocdL(a, b, jat)))
      end do
   end do

   if (kat /= ist) then
      vec(1) = xyz(1, jat) - xyz(1, iat)
      vec(2) = xyz(2, jat) - xyz(2, iat)
      vec(3) = xyz(3, jat) - xyz(3, iat)
      call dev_dcpair_deriv(kbc, vec, rvdw(izp, jzp), cap(izp), cap(jzp), dgc, dsc)
      tk = tpos(ist)
      old = atomicAdd(dabdrlist(1, tk), beta * xtmp(jat) * dgc(1))
      old = atomicAdd(dabdrlist(2, tk), beta * xtmp(jat) * dgc(2))
      old = atomicAdd(dabdrlist(3, tk), beta * xtmp(jat) * dgc(3))
      tk = tpos(kat)
      old = atomicAdd(dabdrlist(1, tk), -beta * (xtmp(jat) - xtmp(iat)) * dgc(1))
      old = atomicAdd(dabdrlist(2, tk), -beta * (xtmp(jat) - xtmp(iat)) * dgc(2))
      old = atomicAdd(dabdrlist(3, tk), -beta * (xtmp(jat) - xtmp(iat)) * dgc(3))
      do b = 1, 3
         do a = 1, 3
            old = atomicAdd(dabdL(a, b, iat), -beta * xtmp(jat) * dsc(a, b))
         end do
      end do
   else
      tk = tpos(ist)
      old = atomicAdd(dabdrlist(1, tk), beta * xtmp(iat) * dcdrdiag(1, iat))
      old = atomicAdd(dabdrlist(2, tk), beta * xtmp(iat) * dcdrdiag(2, iat))
      old = atomicAdd(dabdrlist(3, tk), beta * xtmp(iat) * dcdrdiag(3, iat))
      do b = 1, 3
         do a = 1, 3
            old = atomicAdd(dabdL(a, b, iat), beta * xtmp(iat) * dcdL(a, b, iat))
         end do
      end do
   end if

end subroutine k_xvec_derivs_0d_edges


!> Device kernel: precompute atomic radii, derivatives, and hardness for damat_0d
attributes(global) subroutine k_damat_0d_atoms(nat, nsp, id, cn, qloc, &
   & rad_sp, avg_cn, kcnrad, eta, kqeta, kqeta_pre, rad, drad, hard, wcni)

   integer, value :: nat, nsp
   real(wp), value :: kqeta_pre
   integer, intent(in) :: id(nat)
   real(wp), intent(in) :: cn(nat), qloc(nat)
   real(wp), intent(in) :: rad_sp(nsp), avg_cn(nsp), kcnrad(nsp)
   real(wp), intent(in) :: eta(nsp), kqeta(nsp)
   real(wp), intent(out) :: rad(nat), drad(nat), hard(nat), wcni(nat)

   integer :: iat, izp
   real(wp) :: norm_cn, ri

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   izp = id(iat)
   norm_cn = 1.0_wp / avg_cn(izp)
   ri = rad_sp(izp) * exp(-kcnrad(izp) * cn(iat) * norm_cn)
   rad(iat) = ri
   drad(iat) = -kcnrad(izp) * norm_cn * ri
   hard(iat) = eta(izp) + kqeta_pre * tanh(kqeta(izp) * qloc(iat)) + sqrt2pi / ri
   wcni(iat) = 0.0_wp

end subroutine k_damat_0d_atoms


!> Device kernel: pairwise off-diagonal contributions to alpha * dA/dR*p (0D)
attributes(global) subroutine k_damat_0d_edges(nnz, nsp, alpha, kbc, row_of, &
   & inl, ufin, nlat, tpos, hinl, cninl, cnpos, cnmap, xyz, id, rad, drad, &
   & hard, clist, p, dcndrlist, dcndL, cap, rvdw, wcni, dlist, dadL)

   integer(i8), value :: nnz
   integer, value :: nsp
   real(wp), value :: alpha, kbc
   integer, intent(in) :: row_of(*), nlat(*), id(*), cnmap(*)
   integer(i8), intent(in) :: inl(*), ufin(*), tpos(*), hinl(*)
   integer(i8), intent(in) :: cninl(*), cnpos(*)
   real(wp), intent(in) :: xyz(3, *), rad(*), drad(*), hard(*), clist(*), p(*)
   real(wp), intent(in) :: dcndrlist(3, *), dcndL(3, 3, *)
   real(wp), intent(in) :: cap(nsp), rvdw(nsp, nsp)
   real(wp), intent(inout) :: wcni(*), dlist(3, *), dadL(3, 3, *)

   integer(i8) :: kat, ist, iuf, iend, hat, cent, cat, pos_x, hat_c
   integer(i8) :: tk_i, tk_j, tk_x
   integer :: iat, jat, izp, jzp, xat, idx_c, a, b
   real(wp) :: vec(3), dgc(3), dsc(3, 3), dg(3), ds(3, 3)
   real(wp) :: r2, r1, radi, radj, dradi, dradj, gam, gam3, arg, cij
   real(wp) :: dtmp, wtmp, sgn, dt_c, dt_h, old

   kat = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (kat > nnz) return

   iat = row_of(kat)
   ist = inl(iat)
   if (kat == ist) return

   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   iuf = ufin(iat)
   iend = inl(iat + 1) - 1_i8

   vec(1) = xyz(1, jat) - xyz(1, iat)
   vec(2) = xyz(2, jat) - xyz(2, iat)
   vec(3) = xyz(3, jat) - xyz(3, iat)
   r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
   r1 = sqrt(r2)

   if (jat >= iat) then
      hat = kat - ist + hinl(iat)
   else
      hat = tpos(kat) - inl(jat) + hinl(jat)
   end if
   cij = clist(hat)

   radi = rad(iat)
   dradi = drad(iat)
   radj = rad(jat)
   dradj = drad(jat)

   call dev_dcpair_deriv(kbc, vec, rvdw(izp, jzp), cap(izp), cap(jzp), dgc, dsc)

   gam = 1.0_wp / sqrt(radi**2 + radj**2)
   gam3 = gam * gam * gam
   arg = gam * gam * r2

   ! Explicit derivative
   dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) - erf(sqrt(arg)) / (r2 * r1)
   dg(1) = alpha * dtmp * vec(1) * p(jat) * cij
   dg(2) = alpha * dtmp * vec(2) * p(jat) * cij
   dg(3) = alpha * dtmp * vec(3) * p(jat) * cij
   do b = 1, 3
      do a = 1, 3
         ds(a, b) = vec(a) * dg(b)
      end do
   end do

   ! Capacitance derivative off-diagonal & diagonal weights
   dt_c = alpha * erf(r1 * gam) / r1 * p(jat)
   dt_h = alpha * hard(iat) * p(iat)

   ! Effective charge width derivative
   wtmp = alpha * 2.0_wp * exp(-arg) / sqrtpi * p(jat) * cij
   old = atomicAdd(wcni(iat), -wtmp * radi * dradi * gam3)
   dtmp = -wtmp * radj * dradj * gam3

   idx_c = cnmap(hinl(jat)) + 1
   tk_i = tpos(ist)
   tk_j = tpos(kat)
   old = atomicAdd(dlist(1, tk_i), -dg(1) + dt_c * dgc(1))
   old = atomicAdd(dlist(2, tk_i), -dg(2) + dt_c * dgc(2))
   old = atomicAdd(dlist(3, tk_i), -dg(3) + dt_c * dgc(3))

   old = atomicAdd(dlist(1, tk_j), dg(1) + dtmp * dcndrlist(1, idx_c) + (dt_h - dt_c) * dgc(1))
   old = atomicAdd(dlist(2, tk_j), dg(2) + dtmp * dcndrlist(2, idx_c) + (dt_h - dt_c) * dgc(2))
   old = atomicAdd(dlist(3, tk_j), dg(3) + dtmp * dcndrlist(3, idx_c) + (dt_h - dt_c) * dgc(3))

   do b = 1, 3
      do a = 1, 3
         old = atomicAdd(dadL(a, b, iat), ds(a, b) + dtmp * dcndL(a, b, jat) - dt_c * dsc(a, b))
      end do
   end do

   do cent = cninl(jat) + 1_i8, cninl(jat + 1) - 1_i8
      cat = cnpos(cent)
      xat = nlat(cat)
      pos_x = dev_find_in_row(iat, xat, ist, iuf, iend, nlat)
      if (pos_x == 0_i8) cycle
      if (jat >= xat) then
         hat_c = tpos(cat) - inl(xat) + hinl(xat)
         sgn = 1.0_wp
      else
         hat_c = cat - inl(jat) + hinl(jat)
         sgn = cn_mirror
      end if
      idx_c = cnmap(hat_c) + 1
      tk_x = tpos(pos_x)
      old = atomicAdd(dlist(1, tk_x), dtmp * sgn * dcndrlist(1, idx_c))
      old = atomicAdd(dlist(2, tk_x), dtmp * sgn * dcndrlist(2, idx_c))
      old = atomicAdd(dlist(3, tk_x), dtmp * sgn * dcndrlist(3, idx_c))
   end do

end subroutine k_damat_0d_edges


!> Device kernel: post-loop row & diagonal terms of alpha * dA/dR*p (0D)
!> Race-free: every entry kat maps to a unique transposed entry tpos(kat)
attributes(global) subroutine k_damat_0d_row_terms(nnz, nsp, alpha, kqeta_pre, &
   & row_of, inl, nlat, tpos, hinl, cnmap, id, rad, drad, hard, wcni, qloc, &
   & clist, p, dcdrdiag, dcdL, dcndrlist, dqlocdrlist, dcndL, dqlocdL, kqeta, &
   & dlist, dadL)

   integer(i8), value :: nnz
   integer, value :: nsp
   real(wp), value :: alpha, kqeta_pre
   integer, intent(in) :: row_of(*), nlat(*), id(*), cnmap(*)
   integer(i8), intent(in) :: inl(*), tpos(*), hinl(*)
   real(wp), intent(in) :: rad(*), drad(*), hard(*), wcni(*), qloc(*), clist(*), p(*)
   real(wp), intent(in) :: dcdrdiag(3, *), dcdL(3, 3, *)
   real(wp), intent(in) :: dcndrlist(3, *), dqlocdrlist(3, *)
   real(wp), intent(in) :: dcndL(3, 3, *), dqlocdL(3, 3, *), kqeta(nsp)
   real(wp), intent(inout) :: dlist(3, *), dadL(3, 3, *)

   integer(i8) :: kat, ist, hat, tk
   integer :: iat, jat, izp, idx_c, a, b
   real(wp) :: ch, dt_q, dt_c, dt_h, sgn, cii

   kat = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (kat > nnz) return

   iat = row_of(kat)
   jat = nlat(kat)
   ist = inl(iat)
   izp = id(iat)
   cii = clist(hinl(iat))

   ch = cosh(kqeta(izp) * qloc(iat))
   dt_q = alpha * kqeta_pre * kqeta(izp) / (ch * ch) * p(iat) * cii
   dt_c = -alpha * sqrt2pi * drad(iat) / (rad(iat)**2) * p(iat) * cii + wcni(iat)
   tk = tpos(kat)

   if (kat == ist) then
      idx_c = cnmap(hinl(iat)) + 1
      dt_h = alpha * hard(iat) * p(iat)
      dlist(1, tk) = dlist(1, tk) + dt_q * dqlocdrlist(1, idx_c) &
         & + dt_c * dcndrlist(1, idx_c) + dt_h * dcdrdiag(1, iat)
      dlist(2, tk) = dlist(2, tk) + dt_q * dqlocdrlist(2, idx_c) &
         & + dt_c * dcndrlist(2, idx_c) + dt_h * dcdrdiag(2, iat)
      dlist(3, tk) = dlist(3, tk) + dt_q * dqlocdrlist(3, idx_c) &
         & + dt_c * dcndrlist(3, idx_c) + dt_h * dcdrdiag(3, iat)
      do b = 1, 3
         do a = 1, 3
            dadL(a, b, iat) = dadL(a, b, iat) + dt_q * dqlocdL(a, b, iat) &
               & + dt_c * dcndL(a, b, iat) + dt_h * dcdL(a, b, iat)
         end do
      end do
   else
      if (iat >= jat) then
         hat = tk - inl(jat) + hinl(jat)
         sgn = 1.0_wp
      else
         hat = kat - ist + hinl(iat)
         sgn = cn_mirror
      end if
      idx_c = cnmap(hat) + 1
      dlist(1, tk) = dlist(1, tk) + dt_q * dqlocdrlist(1, idx_c) &
         & + dt_c * sgn * dcndrlist(1, idx_c)
      dlist(2, tk) = dlist(2, tk) + dt_q * dqlocdrlist(2, idx_c) &
         & + dt_c * sgn * dcndrlist(2, idx_c)
      dlist(3, tk) = dlist(3, tk) + dt_q * dqlocdrlist(3, idx_c) &
         & + dt_c * sgn * dcndrlist(3, idx_c)
   end if

end subroutine k_damat_0d_row_terms


!> Device helper: 0D pairwise explicit Hessian radial & CN/qloc quantities
attributes(device) subroutine dev_hessian_pair_0d(vec, kbc, rvdw, capi, capj, &
   & radi, radj, rdradi, rdradj, drdradi, drdradj, cij, aWij, wcap_sum, &
   & wcni, wcnj, wqloci, wqlocj, d2pair, cni, cnj, wk_ij, wk_ji, wq_ij, &
   & wq_ji, kii, kjj, kij)

   real(wp), intent(in) :: vec(3)
   real(wp), value :: kbc, rvdw, capi, capj, radi, radj
   real(wp), value :: rdradi, rdradj, drdradi, drdradj, cij, aWij, wcap_sum
   real(wp), value :: wcni, wcnj, wqloci, wqlocj
   real(wp), intent(out) :: d2pair(3, 3)
   real(wp), intent(out) :: cni, cnj, wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij

   integer :: ic, jc
   real(wp) :: r2, r1, evec(3), gam, gam2, gam3, gam5, arg, gtmp, dgdgam
   real(wp) :: dgdr, d2gdr2, d2gdrdgam, d2gdgam2, dc_dr, dcdr, d2cdr2
   real(wp) :: wcap_ij, d2iso, d2rad, dgamdcni, dgamdcnj, dvdr

   r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
   r1 = sqrt(r2)
   evec(1) = vec(1) / r1
   evec(2) = vec(2) / r1
   evec(3) = vec(3) / r1

   gam = 1.0_wp / sqrt(radi**2 + radj**2)
   gam2 = gam * gam
   gam3 = gam2 * gam
   gam5 = gam3 * gam2
   arg = gam2 * r2
   gtmp = erf(gam * r1) / r1
   dgdgam = 2.0_wp * exp(-arg) / sqrtpi
   dgdr = (gam * dgdgam - gtmp) / r1
   d2gdr2 = -2.0_wp * (dgdr / r1 + gam3 * dgdgam)
   d2gdrdgam = -2.0_wp * gam2 * r1 * dgdgam
   d2gdgam2 = -2.0_wp * gam * r2 * dgdgam

   arg = -(kbc * (r1 - rvdw) / rvdw)**2
   dc_dr = -sqrt(capi * capj) * kbc * exp(arg) / (sqrtpi * rvdw)
   dcdr = dc_dr / r1
   d2cdr2 = -2.0_wp * kbc**2 * (r1 - rvdw) / (rvdw * rvdw) * dc_dr

   wcap_ij = wcap_sum - aWij * gtmp
   d2iso = wcap_ij * dcdr + aWij * cij * (dgdr / r1)
   d2rad = wcap_ij * (d2cdr2 - dcdr) &
      & + aWij * (cij * (d2gdr2 - dgdr / r1) - 2.0_wp * dgdr * dc_dr)
   do jc = 1, 3
      do ic = 1, 3
         d2pair(ic, jc) = d2rad * evec(ic) * evec(jc)
      end do
      d2pair(jc, jc) = d2pair(jc, jc) + d2iso
   end do

   dgamdcni = -rdradi * gam3
   dgamdcnj = -rdradj * gam3

   cni = aWij * cij * dgdgam * dgamdcni
   cnj = aWij * cij * dgdgam * dgamdcnj

   dvdr = aWij * (cij * d2gdrdgam / r1 - dgdgam * dcdr)
   wk_ij = dgamdcni * dvdr + wcni * dcdr
   wk_ji = dgamdcnj * dvdr + wcnj * dcdr
   wq_ij = wqloci * dcdr
   wq_ji = wqlocj * dcdr

   kii = aWij * cij * (d2gdgam2 * dgamdcni**2 &
      & + dgdgam * (3.0_wp * rdradi**2 * gam5 - drdradi * gam3))
   kjj = aWij * cij * (d2gdgam2 * dgamdcnj**2 &
      & + dgdgam * (3.0_wp * rdradj**2 * gam5 - drdradj * gam3))
   kij = aWij * cij * rdradi * rdradj * gam5 * (gam * d2gdgam2 + 3.0_wp * dgdgam)

end subroutine dev_hessian_pair_0d


!> Device kernel: Phase 1 atomic precomputation for explicit 0D Hessian
attributes(global) subroutine k_exp_hess_atoms(nat, nsp, alpha, beta, &
   & kqeta_pre, id, cn, qloc, vrhs, xtmp, p, v, clist, hinl, rad_sp, avg_cn, &
   & kcnrad, eta, kqeta, kcnchi, kqchi, radius, rdrad, drdrad, wcap, wcn, &
   & wqloc, cnacc, qlocacc, d2cndiag, d2qlocacc)

   integer, value :: nat, nsp
   real(wp), value :: alpha, beta, kqeta_pre
   integer, intent(in) :: id(nat)
   integer(i8), intent(in) :: hinl(nat + 1)
   real(wp), intent(in) :: cn(nat), qloc(nat), vrhs(nat), xtmp(nat), p(nat), v(nat)
   real(wp), intent(in) :: clist(*)
   real(wp), intent(in) :: rad_sp(nsp), avg_cn(nsp), kcnrad(nsp)
   real(wp), intent(in) :: eta(nsp), kqeta(nsp), kcnchi(nsp), kqchi(nsp)
   real(wp), intent(out) :: radius(nat), rdrad(nat), drdrad(nat)
   real(wp), intent(out) :: wcap(nat), wcn(nat), wqloc(nat)
   real(wp), intent(out) :: cnacc(nat), qlocacc(nat), d2cndiag(nat), d2qlocacc(nat)

   integer :: iat, izp
   real(wp) :: norm_cn_i, radi, dradi, d2radi, tqeta, hardi, dhdcni, d2hdcni2
   real(wp) :: detai, d2etai, wii, cij

   iat = (blockIdx%x - 1) * blockDim%x + threadIdx%x
   if (iat > nat) return

   izp = id(iat)
   norm_cn_i = 1.0_wp / avg_cn(izp)
   radi = rad_sp(izp) * exp(-kcnrad(izp) * cn(iat) * norm_cn_i)
   dradi = -kcnrad(izp) * norm_cn_i * radi
   d2radi = -kcnrad(izp) * norm_cn_i * dradi

   tqeta = tanh(kqeta(izp) * qloc(iat))
   hardi = eta(izp) + kqeta_pre * tqeta + sqrt2pi / radi
   dhdcni = -sqrt2pi * dradi / (radi * radi)
   d2hdcni2 = sqrt2pi * (2.0_wp * dradi * dradi / (radi**3) - d2radi / (radi * radi))
   detai = kqeta_pre * kqeta(izp) * (1.0_wp - tqeta * tqeta)
   d2etai = -2.0_wp * kqeta(izp) * tqeta * detai

   wii = p(iat) * vrhs(iat)

   radius(iat) = radi
   rdrad(iat) = radi * dradi
   drdrad(iat) = dradi * dradi + radi * d2radi
   wcap(iat) = alpha * wii * hardi + beta * p(iat) * xtmp(iat)
   wcn(iat) = alpha * wii * dhdcni + beta * p(iat) * kcnchi(izp)
   wqloc(iat) = alpha * wii * detai + beta * p(iat) * kqchi(izp)

   cij = clist(hinl(iat))
   cnacc(iat) = alpha * wii * cij * dhdcni + beta * kcnchi(izp) * v(iat)
   qlocacc(iat) = alpha * wii * cij * detai + beta * kqchi(izp) * v(iat)
   d2cndiag(iat) = alpha * wii * cij * d2hdcni2
   d2qlocacc(iat) = alpha * wii * cij * d2etai

end subroutine k_exp_hess_atoms


!> Device kernel: Phase 2 pairwise explicit 0D Hessian blocks and pair weights
attributes(global) subroutine k_exp_hess_pairs(n_upper, nsp, alpha, beta, kbc, &
   & do_elst, edge_i, edge_k, inl, hinl, nlat, tpos, xyz, id, clist, vrhs, &
   & xtmp, p, radius, rdrad, drdrad, wcap, wcn, wqloc, cap, rvdw, kcnchi, &
   & kqchi, hesslist, cnacc, dcndiag, dqlocdiag, d2cndiag, wpair, el4, mlcn, mlq)

   integer(i8), value :: n_upper
   integer, value :: nsp, do_elst
   real(wp), value :: alpha, beta, kbc
   integer, intent(in) :: edge_i(*), nlat(*), id(*)
   integer(i8), intent(in) :: edge_k(*), inl(*), hinl(*), tpos(*)
   real(wp), intent(in) :: xyz(3, *), clist(*), vrhs(*), xtmp(*), p(*)
   real(wp), intent(in) :: radius(*), rdrad(*), drdrad(*), wcap(*), wcn(*), wqloc(*)
   real(wp), intent(in) :: cap(nsp), rvdw(nsp, nsp), kcnchi(nsp), kqchi(nsp)
   real(wp), intent(inout) :: hesslist(3, 3, *), cnacc(*), dcndiag(3, *)
   real(wp), intent(inout) :: dqlocdiag(3, *), d2cndiag(*), wpair(3, *)
   real(wp), intent(inout) :: el4(3, 3, 3, 3), mlcn(3, 3, *), mlq(3, 3, *)

   integer(i8) :: idx, kat, hat, tat, hi, hj
   integer :: iat, jat, izp, jzp, a, b, c, d
   real(wp) :: vec(3), d2pair(3, 3), aWij, wcap_sum, cij, wcni, wcnj
   real(wp) :: wqloci, wqlocj, cni, cnj, wk_ij, wk_ji, wq_ij, wq_ji
   real(wp) :: kii, kjj, kij, vv, old

   idx = int(blockIdx%x - 1, i8) * int(blockDim%x, i8) + int(threadIdx%x, i8)
   if (idx > n_upper) return

   iat = edge_i(idx)
   kat = edge_k(idx)
   jat = nlat(kat)
   izp = id(iat)
   jzp = id(jat)
   hat = kat - inl(iat) + hinl(iat)

   vec(1) = xyz(1, jat) - xyz(1, iat)
   vec(2) = xyz(2, jat) - xyz(2, iat)
   vec(3) = xyz(3, jat) - xyz(3, iat)

   aWij = alpha * (p(iat) * vrhs(jat) + p(jat) * vrhs(iat))
   wcap_sum = wcap(iat) + wcap(jat) - beta * (p(iat) * xtmp(jat) + p(jat) * xtmp(iat))
   cij = clist(hat)
   wcni = wcn(iat) - beta * kcnchi(izp) * p(jat)
   wcnj = wcn(jat) - beta * kcnchi(jzp) * p(iat)
   wqloci = wqloc(iat) - beta * kqchi(izp) * p(jat)
   wqlocj = wqloc(jat) - beta * kqchi(jzp) * p(iat)

   call dev_hessian_pair_0d(vec, kbc, rvdw(izp, jzp), cap(izp), cap(jzp), &
      & radius(iat), radius(jat), rdrad(iat), rdrad(jat), drdrad(iat), &
      & drdrad(jat), cij, aWij, wcap_sum, wcni, wcnj, wqloci, wqlocj, &
      & d2pair, cni, cnj, wk_ij, wk_ji, wq_ij, wq_ji, kii, kjj, kij)

   hi = hinl(iat)
   hj = hinl(jat)
   do b = 1, 3
      do a = 1, 3
         hesslist(a, b, hat) = hesslist(a, b, hat) - d2pair(a, b)
         old = atomicAdd(hesslist(a, b, hi), d2pair(a, b))
         old = atomicAdd(hesslist(a, b, hj), d2pair(a, b))
      end do
   end do

   old = atomicAdd(cnacc(iat), cni)
   old = atomicAdd(cnacc(jat), cnj)
   do a = 1, 3
      old = atomicAdd(dcndiag(a, iat), -wk_ij * vec(a))
      old = atomicAdd(dcndiag(a, jat), wk_ji * vec(a))
      old = atomicAdd(dqlocdiag(a, iat), -wq_ij * vec(a))
      old = atomicAdd(dqlocdiag(a, jat), wq_ji * vec(a))
   end do
   old = atomicAdd(d2cndiag(iat), kii)
   old = atomicAdd(d2cndiag(jat), kjj)

   tat = tpos(kat)
   wpair(1, kat) = wk_ij
   wpair(2, kat) = wq_ij
   wpair(3, kat) = kij
   wpair(1, tat) = wk_ji
   wpair(2, tat) = wq_ji
   wpair(3, tat) = kij

   if (do_elst /= 0) then
      do d = 1, 3
         do c = 1, 3
            do b = 1, 3
               do a = 1, 3
                  old = atomicAdd(el4(a, b, c, d), &
                     & d2pair(a, c) * vec(b) * vec(d))
               end do
            end do
         end do
      end do
      do b = 1, 3
         do a = 1, 3
            vv = vec(a) * vec(b)
            old = atomicAdd(mlcn(a, b, iat), wk_ij * vv)
            old = atomicAdd(mlcn(a, b, jat), wk_ji * vv)
            old = atomicAdd(mlq(a, b, iat), wq_ij * vv)
            old = atomicAdd(mlq(a, b, jat), wq_ji * vv)
         end do
      end do
   end if

end subroutine k_exp_hess_pairs


!> Device kernel: Phase 3 persistent-threadblock chain-rule CN & qloc contraction
!> Grid: n_slots blocks of 256 threads; each block processes jat = slot, nat, n_slots
attributes(global) subroutine k_exp_hess_chain(nat, inl, ufin, hinl, nlat, &
   & tpos, cninl, cnpos, cnmap, xyz, dcndrlist, dqlocdrlist, dcndiag, &
   & dqlocdiag, d2cndiag, d2qlocacc, wpair, hesslist, gcn_ws, gqloc_ws, &
   & hmap_ws, mark_ws, touch_ws)

   integer, value :: nat
   integer(i8), intent(in) :: inl(nat + 1), ufin(nat), hinl(nat + 1)
   integer, intent(in) :: nlat(*), cnmap(*)
   integer(i8), intent(in) :: tpos(*), cninl(nat + 1), cnpos(*)
   real(wp), intent(in) :: xyz(3, nat), dcndrlist(3, *), dqlocdrlist(3, *)
   real(wp), intent(in) :: dcndiag(3, nat), dqlocdiag(3, nat)
   real(wp), intent(in) :: d2cndiag(nat), d2qlocacc(nat), wpair(3, *)
   real(wp), intent(inout) :: hesslist(3, 3, *)
   real(wp), intent(inout) :: gcn_ws(3, nat, *), gqloc_ws(3, nat, *)
   integer(i8), intent(inout) :: hmap_ws(nat, *)
   integer, intent(inout) :: mark_ws(nat, *), touch_ws(nat, *)

   integer, shared :: ntouch_s
   integer :: slot, tid, jat, iat, kkat, xat, ic, a, it, pos_t, prev_m, idx_c
   integer(i8) :: nfin, hoff, hat, cent, cat, pat, kat, tat, ist_k
   real(wp) :: dcn(3), dqloc(3), dx(3), gk(3), gq(3), w1, w2, w3, sgn, old

   slot = blockIdx%x
   tid = threadIdx%x

   do jat = slot, nat, gridDim%x
      nfin = ufin(jat)
      hoff = inl(jat) - hinl(jat)

      if (tid == 1) ntouch_s = 0
      do hat = inl(jat) + int(tid - 1, i8), nfin, int(blockDim%x, i8)
         hmap_ws(nlat(hat), slot) = hat - hoff
      end do
      call syncthreads()

      ! 1. Accumulate CN-CN couplings into gcn_ws and contract U * D^T
      do cent = cninl(jat), cninl(jat + 1) - 1_i8
         cat = cnpos(cent)
         iat = nlat(cat)
         if (iat >= jat) then
            pat = cat - hoff
            sgn = 1.0_wp
         else
            pat = tpos(cat) - inl(iat) + hinl(iat)
            sgn = cn_mirror
         end if
         idx_c = cnmap(pat) + 1
         dcn(1) = sgn * dcndrlist(1, idx_c)
         dcn(2) = sgn * dcndrlist(2, idx_c)
         dcn(3) = sgn * dcndrlist(3, idx_c)
         dqloc(1) = dqlocdrlist(1, idx_c)
         dqloc(2) = dqlocdrlist(2, idx_c)
         dqloc(3) = dqlocdrlist(3, idx_c)

         if (tid == 1) then
            prev_m = atomicCAS(mark_ws(iat, slot), 0, 1)
            if (prev_m == 0) then
               pos_t = atomicAdd(ntouch_s, 1) + 1
               touch_ws(pos_t, slot) = iat
            end if
            gcn_ws(1, iat, slot) = gcn_ws(1, iat, slot) + d2cndiag(iat) * dcn(1)
            gcn_ws(2, iat, slot) = gcn_ws(2, iat, slot) + d2cndiag(iat) * dcn(2)
            gcn_ws(3, iat, slot) = gcn_ws(3, iat, slot) + d2cndiag(iat) * dcn(3)
            hat = hmap_ws(iat, slot)
            if (hat > 0_i8) then
               do ic = 1, 3
                  do a = 1, 3
                     hesslist(a, ic, hat) = hesslist(a, ic, hat) &
                        & + dcndiag(a, iat) * dcn(ic) &
                        & + dqlocdiag(a, iat) * dqloc(ic)
                  end do
               end do
            end if
         end if

         do kat = inl(iat) + int(tid, i8), inl(iat + 1) - 1_i8, int(blockDim%x, i8)
            kkat = nlat(kat)
            prev_m = atomicCAS(mark_ws(kkat, slot), 0, 1)
            if (prev_m == 0) then
               pos_t = atomicAdd(ntouch_s, 1) + 1
               touch_ws(pos_t, slot) = kkat
            end if
            w3 = wpair(3, kat)
            gcn_ws(1, kkat, slot) = gcn_ws(1, kkat, slot) + w3 * dcn(1)
            gcn_ws(2, kkat, slot) = gcn_ws(2, kkat, slot) + w3 * dcn(2)
            gcn_ws(3, kkat, slot) = gcn_ws(3, kkat, slot) + w3 * dcn(3)

            hat = hmap_ws(kkat, slot)
            if (hat > 0_i8) then
               dx(1) = xyz(1, kkat) - xyz(1, iat)
               dx(2) = xyz(2, kkat) - xyz(2, iat)
               dx(3) = xyz(3, kkat) - xyz(3, iat)
               w1 = wpair(1, kat)
               w2 = wpair(2, kat)
               do ic = 1, 3
                  w3 = w1 * dcn(ic) + w2 * dqloc(ic)
                  hesslist(1, ic, hat) = hesslist(1, ic, hat) + w3 * dx(1)
                  hesslist(2, ic, hat) = hesslist(2, ic, hat) + w3 * dx(2)
                  hesslist(3, ic, hat) = hesslist(3, ic, hat) + w3 * dx(3)
               end do
            end if
         end do
         call syncthreads()
      end do

      ! 2. Add mixed position-CN/qloc weights for neighbors of jat
      if (tid == 1) then
         prev_m = atomicCAS(mark_ws(jat, slot), 0, 1)
         if (prev_m == 0) then
            pos_t = atomicAdd(ntouch_s, 1) + 1
            touch_ws(pos_t, slot) = jat
         end if
         gcn_ws(1, jat, slot) = gcn_ws(1, jat, slot) + dcndiag(1, jat)
         gcn_ws(2, jat, slot) = gcn_ws(2, jat, slot) + dcndiag(2, jat)
         gcn_ws(3, jat, slot) = gcn_ws(3, jat, slot) + dcndiag(3, jat)
         idx_c = cnmap(hinl(jat)) + 1
         gqloc_ws(1, jat, slot) = dqlocdiag(1, jat) + d2qlocacc(jat) * dqlocdrlist(1, idx_c)
         gqloc_ws(2, jat, slot) = dqlocdiag(2, jat) + d2qlocacc(jat) * dqlocdrlist(2, idx_c)
         gqloc_ws(3, jat, slot) = dqlocdiag(3, jat) + d2qlocacc(jat) * dqlocdrlist(3, idx_c)
      end if
      do kat = inl(jat) + int(tid, i8), inl(jat + 1) - 1_i8, int(blockDim%x, i8)
         kkat = nlat(kat)
         prev_m = atomicCAS(mark_ws(kkat, slot), 0, 1)
         if (prev_m == 0) then
            pos_t = atomicAdd(ntouch_s, 1) + 1
            touch_ws(pos_t, slot) = kkat
         end if
         tat = tpos(kat)
         dx(1) = xyz(1, jat) - xyz(1, kkat)
         dx(2) = xyz(2, jat) - xyz(2, kkat)
         dx(3) = xyz(3, jat) - xyz(3, kkat)
         w1 = wpair(1, tat)
         w2 = wpair(2, tat)
         gcn_ws(1, kkat, slot) = gcn_ws(1, kkat, slot) + w1 * dx(1)
         gcn_ws(2, kkat, slot) = gcn_ws(2, kkat, slot) + w1 * dx(2)
         gcn_ws(3, kkat, slot) = gcn_ws(3, kkat, slot) + w1 * dx(3)
         if (kkat >= jat) then
            pat = kat - hoff
         else
            pat = tat - inl(kkat) + hinl(kkat)
         end if
         idx_c = cnmap(pat) + 1
         gqloc_ws(1, kkat, slot) = w2 * dx(1) + d2qlocacc(kkat) * dqlocdrlist(1, idx_c)
         gqloc_ws(2, kkat, slot) = w2 * dx(2) + d2qlocacc(kkat) * dqlocdrlist(2, idx_c)
         gqloc_ws(3, kkat, slot) = w2 * dx(3) + d2qlocacc(kkat) * dqlocdrlist(3, idx_c)
      end do
      call syncthreads()

      ! 3. Contract D * G^T into hesslist and reset touched workspace entries
      do it = tid, ntouch_s, blockDim%x
         kkat = touch_ws(it, slot)
         gk(1) = gcn_ws(1, kkat, slot)
         gk(2) = gcn_ws(2, kkat, slot)
         gk(3) = gcn_ws(3, kkat, slot)
         gq(1) = gqloc_ws(1, kkat, slot)
         gq(2) = gqloc_ws(2, kkat, slot)
         gq(3) = gqloc_ws(3, kkat, slot)

         gcn_ws(1, kkat, slot) = 0.0_wp
         gcn_ws(2, kkat, slot) = 0.0_wp
         gcn_ws(3, kkat, slot) = 0.0_wp
         gqloc_ws(1, kkat, slot) = 0.0_wp
         gqloc_ws(2, kkat, slot) = 0.0_wp
         gqloc_ws(3, kkat, slot) = 0.0_wp
         mark_ws(kkat, slot) = 0

         ist_k = cninl(kkat)
         do cent = ist_k, cninl(kkat + 1) - 1_i8
            cat = cnpos(cent)
            xat = nlat(cat)
            if (cent > ist_k .and. xat < jat) exit
            hat = hmap_ws(xat, slot)
            if (hat == 0_i8) cycle
            if (kkat >= xat) then
               pat = tpos(cat) - inl(xat) + hinl(xat)
               sgn = 1.0_wp
            else
               pat = cat - inl(kkat) + hinl(kkat)
               sgn = cn_mirror
            end if
            idx_c = cnmap(pat) + 1
            dcn(1) = sgn * dcndrlist(1, idx_c)
            dcn(2) = sgn * dcndrlist(2, idx_c)
            dcn(3) = sgn * dcndrlist(3, idx_c)
            dqloc(1) = dqlocdrlist(1, idx_c)
            dqloc(2) = dqlocdrlist(2, idx_c)
            dqloc(3) = dqlocdrlist(3, idx_c)
            do ic = 1, 3
               do a = 1, 3
                  old = atomicAdd(hesslist(a, ic, hat), &
                     & dcn(a) * gk(ic) + dqloc(a) * gq(ic))
               end do
            end do
         end do
      end do
      call syncthreads()

      ! 4. Clear hmap for this jat
      do hat = inl(jat) + int(tid - 1, i8), nfin, int(blockDim%x, i8)
         hmap_ws(nlat(hat), slot) = 0_i8
      end do
      call syncthreads()
   end do

end subroutine k_exp_hess_chain

#endif


!> GPU 0D electronegativity derivatives beta * dX/dR on a sorted complete CSR list
subroutine gpu_xvec_derivs_0d_list(mol, list, beta, kbc, tpos, hinl, cninl, &
   & cnpos, cnmap, clist, xtmp, dcdrdiag, dcdL, dcndrlist, dqlocdrlist, &
   & dcndL, dqlocdL, kcnchi, kqchi, cap, rvdw, dabdrlist, dabdL)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighborlist
   type(csr_list), intent(in) :: list

   !> dX/dR multiplier
   real(wp), intent(in) :: beta

   !> Bond capacitance exponent
   real(wp), intent(in) :: kbc

   !> Transposed entry positions on list
   integer(i8), intent(in) :: tpos(:)

   !> Row offsets of the pair arrays in cache
   integer(i8), intent(in) :: hinl(:)

   !> CN neighbor entry offsets and positions
   integer(i8), intent(in) :: cninl(:), cnpos(:)

   !> Compression map for CN and local charge derivatives
   integer, intent(in) :: cnmap(:)

   !> Capacitance matrix, EN helper, and derivative arrays
   real(wp), intent(in) :: clist(:), xtmp(:), dcdrdiag(:, :), dcdL(:, :, :)
   real(wp), intent(in) :: dcndrlist(:, :), dqlocdrlist(:, :)
   real(wp), intent(in) :: dcndL(:, :, :), dqlocdL(:, :, :)

   !> Element-wise EEQ-BC parameters
   real(wp), intent(in) :: kcnchi(:), kqchi(:), cap(:), rvdw(:, :)

   !> Output partial derivatives w.r.t. positions and strain (added to)
   real(wp), intent(inout) :: dabdrlist(:, :), dabdL(:, :, :)

#ifdef WITH_CUDA
   integer :: nat, nsp, ngrid_a, ngrid_e, istat
   integer(i8) :: nnz, n_upper, hnnz, ncn_e, ncn_m
   integer(i8), allocatable :: h_ufin(:)
   integer(i8), device, allocatable :: d_inl(:), d_ufin(:), d_tpos(:), d_hinl(:)
   integer(i8), device, allocatable :: d_cninl(:), d_cnpos(:)
   integer, device, allocatable :: d_nlat(:), d_row_of(:), d_id(:), d_cnmap(:)
   real(wp), device, allocatable :: d_xyz(:, :), d_clist(:), d_xtmp(:)
   real(wp), device, allocatable :: d_dcdrdiag(:, :), d_dcdL(:, :, :)
   real(wp), device, allocatable :: d_dcndr(:, :), d_dqlocdr(:, :)
   real(wp), device, allocatable :: d_dcndL(:, :, :), d_dqlocdL(:, :, :)
   real(wp), device, allocatable :: d_kcnchi(:), d_kqchi(:), d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_dabdr(:, :), d_dabdL(:, :, :)

   nat = mol%nat
   nsp = size(cap)
   nnz = size(list%nlat, kind=i8)
   if (nat <= 0 .or. nnz <= 0_i8) return

   hnnz = size(clist, kind=i8)
   ncn_e = size(cnpos, kind=i8)
   ncn_m = size(dcndrlist, 2, kind=i8)
   call gpu_build_ufin_host(list, h_ufin, n_upper)

   allocate(d_inl(nat + 1), d_ufin(nat), d_nlat(nnz), d_row_of(nnz), d_tpos(nnz), &
      & d_hinl(nat + 1), d_cninl(nat + 1), d_cnpos(max(1_i8, ncn_e)), &
      & d_cnmap(size(cnmap, kind=i8)), d_xyz(3, nat), d_id(nat))
   allocate(d_clist(hnnz), d_xtmp(nat), d_dcdrdiag(3, nat), d_dcdL(3, 3, nat), &
      & d_dcndr(3, max(1_i8, ncn_m)), d_dqlocdr(3, max(1_i8, ncn_m)), &
      & d_dcndL(3, 3, nat), d_dqlocdL(3, 3, nat), &
      & d_kcnchi(nsp), d_kqchi(nsp), d_cap(nsp), d_rvdw(nsp, nsp), &
      & d_dabdr(3, nnz), d_dabdL(3, 3, nat))

   d_inl = list%inl
   d_ufin = h_ufin
   d_nlat = list%nlat
   d_tpos = tpos
   d_hinl = hinl
   d_cninl = cninl
   if (ncn_e > 0_i8) d_cnpos = cnpos
   d_cnmap = cnmap
   d_xyz = mol%xyz(:, :nat)
   d_id = mol%id(:nat)
   d_clist = clist
   d_xtmp = xtmp(:nat)
   d_dcdrdiag = dcdrdiag(:, :nat)
   d_dcdL = dcdL(:, :, :nat)
   if (ncn_m > 0_i8) then
      d_dcndr = dcndrlist
      d_dqlocdr = dqlocdrlist
   end if
   d_dcndL = dcndL(:, :, :nat)
   d_dqlocdL = dqlocdL(:, :, :nat)
   d_kcnchi = kcnchi
   d_kqchi = kqchi
   d_cap = cap
   d_rvdw = rvdw
   d_dabdr = dabdrlist
   d_dabdL = dabdL(:, :, :nat)

   ngrid_a = (nat + 255) / 256
   call k_deriv_row_of<<<ngrid_a, 256>>>(nat, d_inl, d_row_of)

   ngrid_e = int((nnz + 255_i8) / 256_i8)
   call k_xvec_derivs_0d_edges<<<ngrid_e, 256>>>(nnz, nsp, beta, kbc, &
      & d_row_of, d_inl, d_ufin, d_nlat, d_tpos, d_hinl, d_cninl, d_cnpos, &
      & d_cnmap, d_xyz, d_id, d_clist, d_xtmp, d_dcdrdiag, d_dcdL, d_dcndr, &
      & d_dqlocdr, d_dcndL, d_dqlocdL, d_kcnchi, d_kqchi, d_cap, d_rvdw, &
      & d_dabdr, d_dabdL)

   istat = cudaDeviceSynchronize()
   dabdrlist = d_dabdr
   dabdL(:, :, :nat) = d_dabdL

   deallocate(d_inl, d_ufin, d_nlat, d_row_of, d_tpos, d_hinl, d_cninl, &
      & d_cnpos, d_cnmap, d_xyz, d_id, d_clist, d_xtmp, d_dcdrdiag, d_dcdL, &
      & d_dcndr, d_dqlocdr, d_dcndL, d_dqlocdL, d_kcnchi, d_kqchi, d_cap, &
      & d_rvdw, d_dabdr, d_dabdL)
#endif

end subroutine gpu_xvec_derivs_0d_list


!> GPU 0D Coulomb matrix derivatives alpha * dA/dR*p on a sorted complete CSR list
subroutine gpu_damat_0d_list(mol, list, alpha, kbc, kqeta_pre, tpos, hinl, &
   & cninl, cnpos, cnmap, cn, qloc, clist, p, dcdrdiag, dcdL, dcndrlist, &
   & dqlocdrlist, dcndL, dqlocdL, rad_sp, avg_cn, kcnrad, eta, kqeta, cap, &
   & rvdw, dlist, dadL)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Prefactor and model scalars
   real(wp), intent(in) :: alpha, kbc, kqeta_pre

   !> CSR indexing arrays from cache
   integer(i8), intent(in) :: tpos(:), hinl(:), cninl(:), cnpos(:)

   !> Compression map for CN and local charge derivatives
   integer, intent(in) :: cnmap(:)

   !> Atomic & pair quantities from cache
   real(wp), intent(in) :: cn(:), qloc(:), clist(:), p(:)
   real(wp), intent(in) :: dcdrdiag(:, :), dcdL(:, :, :)
   real(wp), intent(in) :: dcndrlist(:, :), dqlocdrlist(:, :)
   real(wp), intent(in) :: dcndL(:, :, :), dqlocdL(:, :, :)

   !> Element-wise EEQ-BC parameters
   real(wp), intent(in) :: rad_sp(:), avg_cn(:), kcnrad(:), eta(:), kqeta(:)
   real(wp), intent(in) :: cap(:), rvdw(:, :)

   !> Output partial derivatives w.r.t. positions and strain (added to)
   real(wp), intent(inout) :: dlist(:, :), dadL(:, :, :)

#ifdef WITH_CUDA
   integer :: nat, nsp, ngrid_a, ngrid_e, istat
   integer(i8) :: nnz, n_upper, hnnz, ncn_e, ncn_m
   integer(i8), allocatable :: h_ufin(:)
   integer(i8), device, allocatable :: d_inl(:), d_ufin(:), d_tpos(:), d_hinl(:)
   integer(i8), device, allocatable :: d_cninl(:), d_cnpos(:)
   integer, device, allocatable :: d_nlat(:), d_row_of(:), d_id(:), d_cnmap(:)
   real(wp), device, allocatable :: d_xyz(:, :), d_cn(:), d_qloc(:), d_clist(:), d_p(:)
   real(wp), device, allocatable :: d_rad(:), d_drad(:), d_hard(:), d_wcni(:)
   real(wp), device, allocatable :: d_dcdrdiag(:, :), d_dcdL(:, :, :)
   real(wp), device, allocatable :: d_dcndr(:, :), d_dqlocdr(:, :)
   real(wp), device, allocatable :: d_dcndL(:, :, :), d_dqlocdL(:, :, :)
   real(wp), device, allocatable :: d_rad_sp(:), d_avg_cn(:), d_kcnrad(:)
   real(wp), device, allocatable :: d_eta(:), d_kqeta(:), d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_dlist(:, :), d_dadL(:, :, :)

   nat = mol%nat
   nsp = size(cap)
   nnz = size(list%nlat, kind=i8)
   if (nat <= 0 .or. nnz <= 0_i8) return

   hnnz = size(clist, kind=i8)
   ncn_e = size(cnpos, kind=i8)
   ncn_m = size(dcndrlist, 2, kind=i8)
   call gpu_build_ufin_host(list, h_ufin, n_upper)

   allocate(d_inl(nat + 1), d_ufin(nat), d_nlat(nnz), d_row_of(nnz), d_tpos(nnz), &
      & d_hinl(nat + 1), d_cninl(nat + 1), d_cnpos(max(1_i8, ncn_e)), &
      & d_cnmap(size(cnmap, kind=i8)), d_xyz(3, nat), d_id(nat))
   allocate(d_cn(nat), d_qloc(nat), d_clist(hnnz), d_p(nat), &
      & d_rad(nat), d_drad(nat), d_hard(nat), d_wcni(nat), &
      & d_dcdrdiag(3, nat), d_dcdL(3, 3, nat), &
      & d_dcndr(3, max(1_i8, ncn_m)), d_dqlocdr(3, max(1_i8, ncn_m)), &
      & d_dcndL(3, 3, nat), d_dqlocdL(3, 3, nat), &
      & d_rad_sp(nsp), d_avg_cn(nsp), d_kcnrad(nsp), d_eta(nsp), d_kqeta(nsp), &
      & d_cap(nsp), d_rvdw(nsp, nsp), d_dlist(3, nnz), d_dadL(3, 3, nat))

   d_inl = list%inl
   d_ufin = h_ufin
   d_nlat = list%nlat
   d_tpos = tpos
   d_hinl = hinl
   d_cninl = cninl
   if (ncn_e > 0_i8) d_cnpos = cnpos
   d_cnmap = cnmap
   d_xyz = mol%xyz(:, :nat)
   d_id = mol%id(:nat)
   d_cn = cn(:nat)
   d_qloc = qloc(:nat)
   d_clist = clist
   d_p = p(:nat)
   d_dcdrdiag = dcdrdiag(:, :nat)
   d_dcdL = dcdL(:, :, :nat)
   if (ncn_m > 0_i8) then
      d_dcndr = dcndrlist
      d_dqlocdr = dqlocdrlist
   end if
   d_dcndL = dcndL(:, :, :nat)
   d_dqlocdL = dqlocdL(:, :, :nat)
   d_rad_sp = rad_sp
   d_avg_cn = avg_cn
   d_kcnrad = kcnrad
   d_eta = eta
   d_kqeta = kqeta
   d_cap = cap
   d_rvdw = rvdw
   d_dlist = dlist
   d_dadL = dadL(:, :, :nat)

   ngrid_a = (nat + 255) / 256
   call k_deriv_row_of<<<ngrid_a, 256>>>(nat, d_inl, d_row_of)
   call k_damat_0d_atoms<<<ngrid_a, 256>>>(nat, nsp, d_id, d_cn, d_qloc, &
      & d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, kqeta_pre, d_rad, &
      & d_drad, d_hard, d_wcni)

   ngrid_e = int((nnz + 255_i8) / 256_i8)
   call k_damat_0d_edges<<<ngrid_e, 256>>>(nnz, nsp, alpha, kbc, d_row_of, &
      & d_inl, d_ufin, d_nlat, d_tpos, d_hinl, d_cninl, d_cnpos, d_cnmap, &
      & d_xyz, d_id, d_rad, d_drad, d_hard, d_clist, d_p, d_dcndr, d_dcndL, &
      & d_cap, d_rvdw, d_wcni, d_dlist, d_dadL)

   call k_damat_0d_row_terms<<<ngrid_e, 256>>>(nnz, nsp, alpha, kqeta_pre, &
      & d_row_of, d_inl, d_nlat, d_tpos, d_hinl, d_cnmap, d_id, d_rad, d_drad, &
      & d_hard, d_wcni, d_qloc, d_clist, d_p, d_dcdrdiag, d_dcdL, d_dcndr, &
      & d_dqlocdr, d_dcndL, d_dqlocdL, d_kqeta, d_dlist, d_dadL)

   istat = cudaDeviceSynchronize()
   dlist = d_dlist
   dadL(:, :, :nat) = d_dadL

   deallocate(d_inl, d_ufin, d_nlat, d_row_of, d_tpos, d_hinl, d_cninl, &
      & d_cnpos, d_cnmap, d_xyz, d_id, d_cn, d_qloc, d_clist, d_p, d_rad, &
      & d_drad, d_hard, d_wcni, d_dcdrdiag, d_dcdL, d_dcndr, d_dqlocdr, &
      & d_dcndL, d_dqlocdL, d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, &
      & d_cap, d_rvdw, d_dlist, d_dadL)
#endif

end subroutine gpu_damat_0d_list


!> GPU 0D explicit Hessian assembly (pair blocks + CN/qloc chain rule) on CSR list
subroutine gpu_explicit_hessian_0d_list(mol, list, hlist, alpha, beta, kbc, &
   & kqeta_pre, hinl, cninl, cnpos, cnmap, cn, qloc, clist, vrhs, xtmp, p, &
   & dcndrlist, dqlocdrlist, dcndL, dqlocdL, rad_sp, avg_cn, kcnrad, eta, &
   & kqeta, kcnchi, kqchi, cap, rvdw, hesslist, cnacc, qlocacc, el4, want_elst)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Sorted complete CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Sorted list of the Hessian blocks (half or complete)
   type(csr_list), intent(in) :: hlist

   !> Prefactors and model scalars
   real(wp), intent(in) :: alpha, beta, kbc, kqeta_pre

   !> CSR indexing arrays from cache
   integer(i8), intent(in) :: hinl(:), cninl(:), cnpos(:)

   !> Compression map for CN and local charge derivatives
   integer, intent(in) :: cnmap(:)

   !> Atomic & pair arrays from cache
   real(wp), intent(in) :: cn(:), qloc(:), clist(:), vrhs(:), xtmp(:), p(:)
   real(wp), intent(in) :: dcndrlist(:, :), dqlocdrlist(:, :)
   real(wp), intent(in) :: dcndL(:, :, :), dqlocdL(:, :, :)

   !> Element-wise EEQ-BC parameters
   real(wp), intent(in) :: rad_sp(:), avg_cn(:), kcnrad(:), eta(:), kqeta(:)
   real(wp), intent(in) :: kcnchi(:), kqchi(:), cap(:), rvdw(:, :)

   !> Compressed Hessian blocks on hlist (added to)
   real(wp), intent(inout) :: hesslist(:, :, :)

   !> Output scalar weights for CN and local-charge Hessian terms
   real(wp), intent(out) :: cnacc(:), qlocacc(:)

   !> Output strain Hessian accumulator (populated when want_elst is true)
   real(wp), intent(out) :: el4(3, 3, 3, 3)

   !> Whether strain Hessian terms are requested
   logical, intent(in) :: want_elst

#ifdef WITH_CUDA
   integer :: nat, nsp, iat, jat, ic, jc, kc, lc, ngrid_a, ngrid_u, n_slots, do_elst, istat
   integer(i8) :: nnz, hnnz, n_upper, ncn_e, ncn_m, acc, kat
   integer(i8), allocatable :: h_ufin(:), h_tpos(:), h_eoff(:)
   real(wp), allocatable :: v(:), d2cndiag(:), d2qlocacc(:), wpair_h(:, :)
   real(wp), allocatable :: mlcn(:, :, :), mlq(:, :, :)
   real(wp) :: el9(9, 9)

   integer(i8), device, allocatable :: d_inl(:), d_ufin(:), d_hinl(:), d_tpos(:)
   integer(i8), device, allocatable :: d_eoff(:), d_edge_k(:)
   integer(i8), device, allocatable :: d_cninl(:), d_cnpos(:)
   integer, device, allocatable :: d_nlat(:), d_edge_i(:), d_id(:), d_cnmap(:)
   real(wp), device, allocatable :: d_xyz(:, :), d_cn(:), d_qloc(:), d_clist(:)
   real(wp), device, allocatable :: d_vrhs(:), d_xtmp(:), d_p(:), d_v(:)
   real(wp), device, allocatable :: d_dcndr(:, :), d_dqlocdr(:, :)
   real(wp), device, allocatable :: d_rad_sp(:), d_avg_cn(:), d_kcnrad(:)
   real(wp), device, allocatable :: d_eta(:), d_kqeta(:), d_kcnchi(:), d_kqchi(:)
   real(wp), device, allocatable :: d_cap(:), d_rvdw(:, :)
   real(wp), device, allocatable :: d_radius(:), d_rdrad(:), d_drdrad(:)
   real(wp), device, allocatable :: d_wcap(:), d_wcn(:), d_wqloc(:)
   real(wp), device, allocatable :: d_cnacc(:), d_qlocacc(:), d_d2cndiag(:), d_d2qlocacc(:)
   real(wp), device, allocatable :: d_dcndiag(:, :), d_dqlocdiag(:, :), d_wpair(:, :)
   real(wp), device, allocatable :: d_hess(:, :, :), d_el4(:, :, :, :)
   real(wp), device, allocatable :: d_mlcn(:, :, :), d_mlq(:, :, :)
   real(wp), device, allocatable :: d_gcn_ws(:, :, :), d_gqloc_ws(:, :, :)
   integer(i8), device, allocatable :: d_hmap_ws(:, :)
   integer, device, allocatable :: d_mark_ws(:, :), d_touch_ws(:, :)

   nat = mol%nat
   nsp = size(cap)
   nnz = size(list%nlat, kind=i8)
   hnnz = size(hlist%nlat, kind=i8)
   cnacc = 0.0_wp
   qlocacc = 0.0_wp
   el4 = 0.0_wp
   if (nat <= 0 .or. nnz <= 0_i8 .or. hnnz <= 0_i8) return

   allocate(v(nat))
   call spsymv_csr(nat, clist, hlist%inl, hlist%nlat, p, v, uplo='U')

   call gpu_build_ufin_host(list, h_ufin, n_upper)
   call get_transposed_positions(list, h_tpos)

   allocate(h_eoff(nat))
   acc = 0_i8
   do iat = 1, nat
      h_eoff(iat) = acc
      acc = acc + (h_ufin(iat) - list%inl(iat))
   end do

   ncn_e = size(cnpos, kind=i8)
   ncn_m = size(dcndrlist, 2, kind=i8)
   do_elst = 0
   if (want_elst) do_elst = 1

   ! Bound persistent-block workspace to ~128 MB regardless of system size
   n_slots = max(1, min(nat, min(128, &
      & int(134217728_i8 / max(1_i8, int(nat, i8) * 64_i8)))))

   allocate(d_inl(nat + 1), d_ufin(nat), d_hinl(nat + 1), d_nlat(nnz), &
      & d_tpos(nnz), d_eoff(nat), d_edge_i(max(1_i8, n_upper)), &
      & d_edge_k(max(1_i8, n_upper)), d_cninl(nat + 1), &
      & d_cnpos(max(1_i8, ncn_e)), d_cnmap(size(cnmap, kind=i8)), &
      & d_xyz(3, nat), d_id(nat))
   allocate(d_cn(nat), d_qloc(nat), d_clist(hnnz), d_vrhs(nat), d_xtmp(nat), &
      & d_p(nat), d_v(nat), d_dcndr(3, max(1_i8, ncn_m)), &
      & d_dqlocdr(3, max(1_i8, ncn_m)), d_rad_sp(nsp), d_avg_cn(nsp), &
      & d_kcnrad(nsp), d_eta(nsp), d_kqeta(nsp), d_kcnchi(nsp), d_kqchi(nsp), &
      & d_cap(nsp), d_rvdw(nsp, nsp))
   allocate(d_radius(nat), d_rdrad(nat), d_drdrad(nat), d_wcap(nat), d_wcn(nat), &
      & d_wqloc(nat), d_cnacc(nat), d_qlocacc(nat), d_d2cndiag(nat), &
      & d_d2qlocacc(nat), d_dcndiag(3, nat), d_dqlocdiag(3, nat), &
      & d_wpair(3, nnz), d_hess(3, 3, hnnz), d_el4(3, 3, 3, 3), &
      & d_mlcn(3, 3, nat), d_mlq(3, 3, nat))
   allocate(d_gcn_ws(3, nat, n_slots), d_gqloc_ws(3, nat, n_slots), &
      & d_hmap_ws(nat, n_slots), d_mark_ws(nat, n_slots), d_touch_ws(nat, n_slots))

   d_inl = list%inl
   d_ufin = h_ufin
   d_hinl = hinl
   d_nlat = list%nlat
   d_tpos = h_tpos
   d_eoff = h_eoff
   d_cninl = cninl
   if (ncn_e > 0_i8) d_cnpos = cnpos
   d_cnmap = cnmap
   d_xyz = mol%xyz(:, :nat)
   d_id = mol%id(:nat)
   d_cn = cn(:nat)
   d_qloc = qloc(:nat)
   d_clist = clist
   d_vrhs = vrhs(:nat)
   d_xtmp = xtmp(:nat)
   d_p = p(:nat)
   d_v = v
   if (ncn_m > 0_i8) then
      d_dcndr = dcndrlist
      d_dqlocdr = dqlocdrlist
   end if
   d_rad_sp = rad_sp
   d_avg_cn = avg_cn
   d_kcnrad = kcnrad
   d_eta = eta
   d_kqeta = kqeta
   d_kcnchi = kcnchi
   d_kqchi = kqchi
   d_cap = cap
   d_rvdw = rvdw
   d_hess = hesslist
   d_dcndiag = 0.0_wp
   d_dqlocdiag = 0.0_wp
   d_wpair = 0.0_wp
   d_el4 = 0.0_wp
   d_mlcn = 0.0_wp
   d_mlq = 0.0_wp
   d_gcn_ws = 0.0_wp
   d_gqloc_ws = 0.0_wp
   d_hmap_ws = 0_i8
   d_mark_ws = 0

   ngrid_a = (nat + 255) / 256
   call k_deriv_upper_edges<<<ngrid_a, 256>>>(nat, d_inl, d_ufin, d_eoff, &
      & d_edge_i, d_edge_k)

   ! Phase 1: atomic radii, hardness derivatives, diagonal weights
   call k_exp_hess_atoms<<<ngrid_a, 256>>>(nat, nsp, alpha, beta, kqeta_pre, &
      & d_id, d_cn, d_qloc, d_vrhs, d_xtmp, d_p, d_v, d_clist, d_hinl, &
      & d_rad_sp, d_avg_cn, d_kcnrad, d_eta, d_kqeta, d_kcnchi, d_kqchi, &
      & d_radius, d_rdrad, d_drdrad, d_wcap, d_wcn, d_wqloc, d_cnacc, &
      & d_qlocacc, d_d2cndiag, d_d2qlocacc)

   ! Phase 2: pairwise explicit blocks & pair weights
   if (n_upper > 0_i8) then
      ngrid_u = int((n_upper + 255_i8) / 256_i8)
      call k_exp_hess_pairs<<<ngrid_u, 256>>>(n_upper, nsp, alpha, beta, kbc, &
         & do_elst, d_edge_i, d_edge_k, d_inl, d_hinl, d_nlat, d_tpos, d_xyz, &
         & d_id, d_clist, d_vrhs, d_xtmp, d_p, d_radius, d_rdrad, d_drdrad, &
         & d_wcap, d_wcn, d_wqloc, d_cap, d_rvdw, d_kcnchi, d_kqchi, d_hess, &
         & d_cnacc, d_dcndiag, d_dqlocdiag, d_d2cndiag, d_wpair, d_el4, &
         & d_mlcn, d_mlq)
   end if

   ! Phase 3: persistent-threadblock chain-rule CN & qloc contractions
   call k_exp_hess_chain<<<n_slots, 256>>>(nat, d_inl, d_ufin, d_hinl, d_nlat, &
      & d_tpos, d_cninl, d_cnpos, d_cnmap, d_xyz, d_dcndr, d_dqlocdr, &
      & d_dcndiag, d_dqlocdiag, d_d2cndiag, d_d2qlocacc, d_wpair, d_hess, &
      & d_gcn_ws, d_gqloc_ws, d_hmap_ws, d_mark_ws, d_touch_ws)

   istat = cudaDeviceSynchronize()
   hesslist = d_hess
   cnacc(:nat) = d_cnacc
   qlocacc(:nat) = d_qlocacc

   if (want_elst) then
      allocate(mlcn(3, 3, nat), mlq(3, 3, nat), d2cndiag(nat), d2qlocacc(nat), &
         & wpair_h(3, nnz))
      el4 = d_el4
      mlcn = d_mlcn
      mlq = d_mlq
      d2cndiag = d_d2cndiag
      d2qlocacc = d_d2qlocacc
      wpair_h = d_wpair
      do iat = 1, nat
         mlcn(:, :, iat) = mlcn(:, :, iat) + 0.5_wp * d2cndiag(iat) * dcndL(:, :, iat)
         mlq(:, :, iat) = mlq(:, :, iat) + 0.5_wp * d2qlocacc(iat) * dqlocdL(:, :, iat)
         do kat = list%inl(iat) + 1_i8, h_ufin(iat)
            jat = list%nlat(kat)
            mlcn(:, :, iat) = mlcn(:, :, iat) &
               & + 0.5_wp * wpair_h(3, kat) * dcndL(:, :, jat)
            mlcn(:, :, jat) = mlcn(:, :, jat) &
               & + 0.5_wp * wpair_h(3, kat) * dcndL(:, :, iat)
         end do
      end do
      el9 = 0.0_wp
      call add_chain_products(dcndL, mlcn, el9)
      call add_chain_products(dqlocdL, mlq, el9)
      do lc = 1, 3
         do kc = 1, 3
            do jc = 1, 3
               do ic = 1, 3
                  el4(ic, jc, kc, lc) = el4(ic, jc, kc, lc) &
                     & + el9(ic + 3 * (jc - 1), kc + 3 * (lc - 1))
               end do
            end do
         end do
      end do
      deallocate(mlcn, mlq, d2cndiag, d2qlocacc, wpair_h)
   end if

   deallocate(d_inl, d_ufin, d_hinl, d_nlat, d_tpos, d_eoff, d_edge_i, &
      & d_edge_k, d_cninl, d_cnpos, d_cnmap, d_xyz, d_id, d_cn, d_qloc, &
      & d_clist, d_vrhs, d_xtmp, d_p, d_v, d_dcndr, d_dqlocdr, d_rad_sp, &
      & d_avg_cn, d_kcnrad, d_eta, d_kqeta, d_kcnchi, d_kqchi, d_cap, d_rvdw, &
      & d_radius, d_rdrad, d_drdrad, d_wcap, d_wcn, d_wqloc, d_cnacc, &
      & d_qlocacc, d_d2cndiag, d_d2qlocacc, d_dcndiag, d_dqlocdiag, d_wpair, &
      & d_hess, d_el4, d_mlcn, d_mlq, d_gcn_ws, d_gqloc_ws, d_hmap_ws, &
      & d_mark_ws, d_touch_ws)
#endif

end subroutine gpu_explicit_hessian_0d_list


end module multicharge_gpu_eeqbc_deriv
