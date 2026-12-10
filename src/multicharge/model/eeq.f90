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

!> @file multicharge/model/eeq.f90
!> Provides implementation of the electronegativity equilibration model (EEQ)

!> Electronegativity equlibration charge model published in
!>
!> E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C. Bannwarth
!> and S. Grimme, *J. Chem. Phys.*, **2019**, 150, 154122.
!> DOI: [10.1063/1.5090222](https://dx.doi.org/10.1063/1.5090222)
module multicharge_model_eeq
   use mctc_csrlist, only: csr_list, new_csr_list
   use mctc_cutoff, only: get_lattice_points
   use mctc_env, only: error_type, fatal_error, wp
   use mctc_io, only: structure_type
   use mctc_io_constants, only: pi
   use mctc_io_math, only: matdet_3x3, matinv_3x3, outerprod
   use mctc_ncoord, only: new_ncoord, cn_count
   use mctc_wignerseitz, only: wignerseitz_cell, new_wignerseitz_cell
   use multicharge_blas, only: gemm
   use multicharge_coulomb, only: coulomb_input, coulomb_method, new_coulomb_operator
   use multicharge_ewald, only: get_alpha, get_dir_cutoff, get_rec_cutoff
   use multicharge_model_cache, only: mchrg_cache, ensure_shape
   use multicharge_model_hessian, only: coulomb_kernel, radial_hessian, add_pair_hessian, add_pair_block
   use multicharge_model_type, only: mchrg_model_type, get_rec_trans
   use multicharge_solver_precond, only: precond_kind
   implicit none
   private

   public :: eeq_model, new_eeq_model

   type, extends(mchrg_model_type) :: eeq_model
      !> Representation of the Coulomb matrix, absent selects the dense matrix
      type(coulomb_input), allocatable :: coulomb
   contains
      !> Update and allocate cache
      procedure :: update
      !> Matrix-free Coulomb operator replacing the dense Coulomb matrix
      procedure :: get_coulomb_operator
      !> Calculate capacitance matrix
      procedure :: get_capacitance_matrix
      !> Calculate Coulomb matrix
      procedure :: get_coulomb_matrix
      !> Calculate derivatives of Coulomb matrix
      procedure :: get_coulomb_derivs
      !> Calculate right-hand side (electronegativity vector)
      procedure :: get_xvec
      !> Calculate EN vector derivatives
      procedure :: get_xvec_derivs
      !> Cartesian second-response curvature at fixed lattice
      procedure :: add_model_hessian
      !> Contract the explicit system derivatives with a charge-like vector
      procedure :: get_grad
   end type eeq_model

   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp/pi)
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))

   !> Tolerance for a single term of the real and reciprocal Ewald sums
   real(wp), parameter :: conv = epsilon(0.0_wp)

contains

!> Construct an EEQ model from element-wise parameters
subroutine new_eeq_model(self, mol, error, chi, rad, eta, kcnchi, &
   & cutoff, cn_exp, rcov, cn_max, coulomb)
   !> Electronegativity equilibration model
   type(eeq_model), intent(out) :: self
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
   !> Cutoff radius for coordination number
   real(wp), intent(in), optional :: cutoff
   !> Steepness of the CN counting function
   real(wp), intent(in), optional :: cn_exp
   !> Covalent radii for CN
   real(wp), intent(in), optional :: rcov(:)
   !> Maximum CN cutoff for CN
   real(wp), intent(in), optional :: cn_max
   !> Representation of the Coulomb matrix
   type(coulomb_input), intent(in), optional :: coulomb

   if (present(coulomb)) then
      if (coulomb%method /= coulomb_method%dense) then
         if (.not. coulomb%accuracy > 0.0_wp) then
            call fatal_error(error, "Accuracy of the Coulomb operator must be positive")
            return
         end if
         self%coulomb = coulomb
      end if
   end if

   self%chi = chi
   self%rad = rad
   self%eta = eta
   self%kcnchi = kcnchi

   ! The nearly uniform diagonal of the Coulomb matrix renders the Jacobi
   ! preconditioner ineffective, the sparse approximate inverse captures the
   ! coupling of neighbouring atoms
   self%precond = precond_kind%fsai

   ! The Coulomb interaction of the Gaussian charges decays as 1/r, the smooth
   ! long-range modes of molecules are deflated by the preconditioner
   self%long_range = .true.

   call new_ncoord(self%ncoord, mol, cn_count%erf, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, cut=cn_max)

end subroutine new_eeq_model

!> Update coordination numbers and, if needed, the Wigner-Seitz cell and alpha
subroutine update(self, mol, cache, trans, grad, list)

   !> EEQ model type
   class(eeq_model), intent(in) :: self

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Flag to compute derivatives
   logical, intent(in) :: grad

   !> CSR neighbour list, not supported by the long-range EEQ model
   type(csr_list), intent(in), optional :: list

   type(error_type), allocatable :: error

   call ensure_shape(cache%cn, mol%nat)

   cache%trans = trans

   ! The matrix-free operator contracts the CN derivatives directly with a
   ! neighbour list, the dense derivatives and the Wigner-Seitz cell are skipped
   if (allocated(self%coulomb)) then
      if (.not. allocated(cache%cnlist)) allocate(cache%cnlist)
      call new_csr_list(cache%cnlist, mol, error, cutoff=self%ncoord%cutoff)
      if (.not. allocated(error)) then
         call self%ncoord%get_coordination_number(mol, trans, cache%cn, &
            & list=cache%cnlist)
         if (any(mol%periodic)) call get_alpha(mol%lattice, cache%alpha)
         return
      end if
      deallocate(cache%cnlist)
   end if

   ! Refer CN arrays in cache
   if (grad) then
      call ensure_shape(cache%dcndr, 3, mol%nat, mol%nat)
      call ensure_shape(cache%dcndL, 3, 3, mol%nat)
      call self%ncoord%get_coordination_number(mol, trans, cache%cn, &
         & cache%dcndr, cache%dcndL)
   else
      call self%ncoord%get_coordination_number(mol, trans, cache%cn)
   end if

   if (any(mol%periodic)) then
      ! Create WSC
      call new_wignerseitz_cell(cache%wsc, mol)
      call get_alpha(mol%lattice, cache%alpha)
   end if

end subroutine update


!> Matrix-free Coulomb operator replacing the dense Coulomb matrix
subroutine get_coulomb_operator(self, mol, cache, error)
   !> EEQ model type
   class(eeq_model), intent(in) :: self
   !> Structure type
   type(structure_type), intent(in) :: mol
   !> Multicharge cache
   type(mchrg_cache), intent(inout) :: cache
   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp) :: alpha_ref

   if (allocated(cache%coulomb)) deallocate(cache%coulomb)
   if (.not. allocated(self%coulomb)) return
   if (.not. allocated(cache%cnlist)) then
      call fatal_error(error, "Matrix-free Coulomb operator requires a cache "//&
         & "updated by the model with the same Coulomb representation")
      return
   end if

   alpha_ref = 0.0_wp
   if (any(mol%periodic)) alpha_ref = cache%alpha
   call new_coulomb_operator(cache%coulomb, mol, error, self%coulomb, &
      & self%rad, self%eta, alpha_ref)

end subroutine get_coulomb_operator


!> No-op override: the EEQ model does not use a capacitance matrix.
subroutine get_capacitance_matrix(self, mol, ndim, cache, list)

   !> EEQ model type
   class(eeq_model), intent(in) :: self

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> System size
   integer, intent(in) :: ndim

   !> Multicharge cache
   type(mchrg_cache), intent(inout) :: cache

   !> CSR neighbour list, not supported by the long-range EEQ model
   type(csr_list), intent(in), optional :: list
end subroutine get_capacitance_matrix

!> Electronegativity vector with the CN-dependent correction
subroutine get_xvec(self, mol, ndim, cache, list)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Dimension of the linear system
   integer, intent(in) :: ndim
   !> Reusable data container
   type(mchrg_cache), intent(inout) :: cache
   !> CSR neighbour list, absent selects the dense representation
   type(csr_list), intent(in), optional :: list
   real(wp), parameter :: reg = 1.0e-14_wp

   integer :: iat, izp
   real(wp) :: tmp

   call ensure_shape(cache%xvec, ndim)

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, self, cache) private(iat, izp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      tmp = self%kcnchi(izp) / sqrt(cache%cn(iat) + reg)
      cache%xvec(iat) = -self%chi(izp) + tmp * cache%cn(iat)
   end do

   if (ndim == mol%nat + 1) cache%xvec(mol%nat + 1) = mol%charge

end subroutine get_xvec

!> Derivatives of the electronegativity vector w.r.t. positions and lattice
subroutine get_xvec_derivs(self, mol, ndim, cache)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Dimension of the linear system
   integer, intent(in) :: ndim
   !> Reusable data container
   type(mchrg_cache), intent(inout) :: cache
   real(wp), parameter :: reg = 1.0e-14_wp

   integer :: iat, izp
   real(wp) :: tmp

   call ensure_shape(cache%dxdr, 3, mol%nat, ndim)
   call ensure_shape(cache%dxdL, 3, 3, ndim)

   cache%dxdr(:, :, :) = 0.0_wp
   cache%dxdL(:, :, :) = 0.0_wp

   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, self, cache) &
   !$omp private(iat, izp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      tmp = self%kcnchi(izp) * (0.5_wp*cache%cn(iat) + reg) / (cache%cn(iat) + reg)**1.5_wp
      cache%dxdr(:, :, iat) = tmp * cache%dcndr(:, :, iat)
      cache%dxdL(:, :, iat) = tmp * cache%dcndL(:, :, iat)
   end do

end subroutine get_xvec_derivs

!> u^T(x_ab-A_ab q), with u and q held fixed.
subroutine add_model_hessian(self, mol, error, cache, adj, hessian)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Error handling
   type(error_type), allocatable, intent(out) :: error
   !> Reusable data container
   type(mchrg_cache), intent(inout) :: cache
   !> Adjoint vector contracted with the model derivatives
   real(wp), intent(in) :: adj(:)
   !> Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   integer :: iat, jat, izp, jzp, nat, ipair, npair, ii
   real(wp), parameter :: reg = 1.0e-14_wp
   real(wp) :: c, vec(3), r, gam, val, dr, drr, weight
   real(wp), allocatable :: dEdcn(:), dcndr(:, :), work(:, :), trans(:, :)
   real(wp), allocatable :: diagonal(:, :, :)

   if (.not. allocated(cache%dcndr)) then
      call fatal_error(error, "Incompatible EEQ response cache")
      return
   end if
   nat = mol%nat
   allocate(dEdcn(nat), work(3*nat, nat))
   dcndr = reshape(cache%dcndr, [3*nat, nat])
   do iat = 1, nat
      izp = mol%id(iat)
      c = cache%cn(iat)
      dEdcn(iat) = adj(iat)*self%kcnchi(izp)*(0.5_wp*c+reg)/(c+reg)**1.5_wp
      weight = -adj(iat)*self%kcnchi(izp)*(0.25_wp*c+reg)/(c+reg)**2.5_wp
      work(:, iat) = weight*dcndr(:, iat)
   end do
   call get_lattice_points(mol%periodic, mol%lattice, self%ncoord%cutoff, trans)
   call self%ncoord%add_coordination_number_hessian(mol, trans, dEdcn, hessian)
   call gemm(work, dcndr, hessian, transb="t", beta=1.0_wp)

   allocate(diagonal(3, 3, nat), source=0.0_wp)
   if (any(mol%periodic)) then
      call add_periodic_hessian(self, mol, cache%wsc, cache%alpha, cache%vrhs, adj, hessian, diagonal)
   else
      npair = nat*(nat+1)/2
      !$omp parallel do default(none) schedule(runtime) &
      !$omp shared(self, mol, cache, adj, hessian, npair) &
      !$omp private(iat, jat, izp, jzp, vec, r, gam, val, dr, drr, weight) &
      !$omp reduction(+:diagonal)
      do ipair = 1, npair
         iat = int(0.5_wp*(sqrt(8.0_wp*real(ipair, wp)+1.0_wp)-1.0_wp))
         if (iat*(iat+1)/2 < ipair) iat = iat+1
         jat = ipair-iat*(iat-1)/2
         if (iat == jat) cycle
         izp = mol%id(iat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, iat)-mol%xyz(:, jat)
         r = norm2(vec)
         gam = 1.0_wp/sqrt(self%rad(izp)**2+self%rad(jzp)**2)
         call coulomb_kernel(r, gam, val, dr, drr)
         weight = -(adj(iat)*cache%vrhs(jat)+adj(jat)*cache%vrhs(iat))
         call add_pair_hessian(iat, jat, vec, weight*dr, weight*drr, hessian, diagonal)
      end do
      !$omp end parallel do
   end if

   !$omp parallel do default(none) schedule(static) shared(nat, hessian, diagonal) private(ii)
   do iat = 1, nat
      ii = 3*(iat-1)
      hessian(ii+1:ii+3, ii+1:ii+3) = hessian(ii+1:ii+3, ii+1:ii+3)+diagonal(:, :, iat)
   end do
   !$omp end parallel do
end subroutine add_model_hessian

!> Curvature of the same finite Ewald sums and WS average used for A.
!> The lattice, Ewald parameter, and self-image distances are fixed here.
subroutine add_periodic_hessian(self, mol, wsc, alpha, qvec, adj, hessian, diagonal)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Wigner-Seitz cell
   type(wignerseitz_cell), intent(in) :: wsc
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Atomic charges
   real(wp), intent(in) :: qvec(:)
   !> Adjoint vector contracted with the model derivatives
   real(wp), intent(in) :: adj(:)
   !> Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)
   !> Diagonal 3x3 blocks accumulated per atom
   real(wp), intent(inout) :: diagonal(:, :, :)
   integer :: iat, jat, izp, jzp, img, itr, ipair, npair
   real(wp) :: rij(3), vec(3), box(3, 3), gam, r, weight, wsw
   real(wp) :: val, dr, drr, ar, arr
   real(wp), allocatable :: dtrans(:, :), rtrans(:, :), rec_weight(:)

   call get_ewald_trans(self, mol, wsc, alpha, dtrans, rtrans)
   call get_rec_weights(abs(matdet_3x3(mol%lattice)), alpha, rtrans, rec_weight)

   ! Each pair owns its off-diagonal blocks. Only the diagonal blocks are
   ! reduced, avoiding a full (3N, 3N) Hessian copy for every OpenMP thread.
   npair = mol%nat*(mol%nat+1)/2
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(self, mol, wsc, alpha, qvec, adj, hessian, dtrans, rtrans, rec_weight, npair) &
   !$omp private(iat, jat, izp, jzp, img, itr, rij, vec, box, gam, r, weight, wsw, val, dr, drr, ar, arr) &
   !$omp reduction(+:diagonal)
   do ipair = 1, npair
      iat = int(0.5_wp*(sqrt(8.0_wp*real(ipair, wp)+1.0_wp)-1.0_wp))
      if (iat*(iat+1)/2 < ipair) iat = iat+1
      jat = ipair-iat*(iat-1)/2
      if (iat == jat) cycle
      izp = mol%id(iat)
      jzp = mol%id(jat)
      gam = 1.0_wp/sqrt(self%rad(izp)**2+self%rad(jzp)**2)
      weight = -(adj(iat)*qvec(jat)+adj(jat)*qvec(iat))
      wsw = 1.0_wp/real(wsc%nimg(jat, iat), wp)
      box = 0.0_wp
      do img = 1, wsc%nimg(jat, iat)
         rij = mol%xyz(:, iat)-mol%xyz(:, jat)-wsc%trans(:, wsc%tridx(img, jat, iat))
         do itr = 1, size(dtrans, 2)
            vec = rij+dtrans(:, itr)
            r = norm2(vec)
            if (r < eps) cycle
            call coulomb_kernel(r, gam, val, dr, drr)
            call coulomb_kernel(r, alpha, val, ar, arr)
            box = box+wsw*radial_hessian(vec, dr-ar, drr-arr)
         end do
         do itr = 1, size(rtrans, 2)
            vec = rtrans(:, itr)
            box = box-wsw*rec_weight(itr)*cos(dot_product(rij, vec)) &
               & *outerprod(vec, vec)
         end do
      end do
      call add_pair_block(iat, jat, weight*box, hessian, diagonal)
   end do
   !$omp end parallel do
end subroutine add_periodic_hessian


!> Coulomb matrix of a molecular or periodic system
subroutine get_coulomb_matrix(self, mol, ndim, cache, list)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Dimension of the linear system
   integer, intent(in) :: ndim
   !> Reusable data container
   type(mchrg_cache), intent(inout) :: cache
   !> CSR neighbour list, absent selects the dense representation
   type(csr_list), intent(in), optional :: list

   call ensure_shape(cache%amat, ndim, ndim)

   if (any(mol%periodic)) then
      call get_amat_3d(self, mol, cache%wsc, cache%alpha, cache%amat)
   else
      call get_amat_0d(self, mol, cache%amat)
   end if
end subroutine get_coulomb_matrix

!> Coulomb matrix of a molecular system
subroutine get_amat_0d(self, mol, amat)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp, ipair, npair
   real(wp) :: vec(3), r2, gam, tmp

   ! Every matrix element belongs to one pair; no thread-local matrix is needed.
   npair = mol%nat*(mol%nat+1)/2
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(amat, mol, self, npair) &
   !$omp private(iat, jat, izp, jzp, gam, vec, r2, tmp)
   do ipair = 1, npair
      iat = int(0.5_wp*(sqrt(8.0_wp*real(ipair, wp)+1.0_wp)-1.0_wp))
      if (iat*(iat+1)/2 < ipair) iat = iat+1
      jat = ipair-iat*(iat-1)/2
      izp = mol%id(iat)
      if (iat == jat) then
         tmp = self%eta(izp) + sqrt2pi / self%rad(izp)
      else
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / (self%rad(izp)**2 + self%rad(jzp)**2)
         tmp = erf(sqrt(r2 * gam)) / sqrt(r2)
      end if
      amat(jat, iat) = tmp
      amat(iat, jat) = tmp
   end do
   !$omp end parallel do

   if (size(amat, 1) == mol%nat + 1) then
      amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
      amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
      amat(mol%nat + 1, mol%nat + 1) = 0.0_wp
   end if
end subroutine get_amat_0d

!> Coulomb matrix of a periodic system from the Ewald summation
subroutine get_amat_3d(self, mol, wsc, alpha, amat)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Wigner-Seitz cell
   type(wignerseitz_cell), intent(in) :: wsc
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp, img, ipair, npair
   real(wp) :: vec(3), gam, wsw, dtmp, rtmp, tmp
   real(wp), allocatable :: dtrans(:, :), rtrans(:, :), rec_weight(:)

   call get_ewald_trans(self, mol, wsc, alpha, dtrans, rtrans)
   call get_rec_weights(abs(matdet_3x3(mol%lattice)), alpha, rtrans, rec_weight)

   npair = mol%nat*(mol%nat+1)/2
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(amat, mol, self, wsc, dtrans, rtrans, rec_weight, alpha, npair) &
   !$omp private(iat, jat, izp, jzp, img, gam, wsw, vec, dtmp, rtmp, tmp)
   do ipair = 1, npair
      iat = int(0.5_wp*(sqrt(8.0_wp*real(ipair, wp)+1.0_wp)-1.0_wp))
      if (iat*(iat+1)/2 < ipair) iat = iat+1
      jat = ipair-iat*(iat-1)/2
      izp = mol%id(iat)
      jzp = mol%id(jat)
      gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
      wsw = 1.0_wp / real(wsc%nimg(jat, iat), wp)
      tmp = 0.0_wp
      do img = 1, wsc%nimg(jat, iat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat) + wsc%trans(:, wsc%tridx(img, jat, iat))
         call get_amat_dir_3d(vec, gam, alpha, dtrans, dtmp)
         call get_amat_rec_3d(vec, rtrans, rec_weight, rtmp)
         tmp = tmp + (dtmp + rtmp) * wsw
      end do
      if (iat == jat) tmp = tmp + self%eta(izp) + sqrt2pi / self%rad(izp) - 2 * alpha / sqrtpi
      amat(jat, iat) = tmp
      amat(iat, jat) = tmp
   end do
   !$omp end parallel do

   if (size(amat, 1) == mol%nat + 1) then
      amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
      amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
      amat(mol%nat + 1, mol%nat + 1) = 0.0_wp
   end if
end subroutine get_amat_3d

!> Real-space Ewald contribution to a Coulomb matrix element
subroutine get_amat_dir_3d(rij, gam, alp, trans, amat)
   !> Distance vector between the two atoms
   real(wp), intent(in) :: rij(3)
   !> Gaussian width parameter of the pair
   real(wp), intent(in) :: gam
   !> Ewald splitting parameter
   real(wp), intent(in) :: alp
   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)
   !> Coulomb matrix element
   real(wp), intent(out) :: amat

   integer :: itr
   real(wp) :: vec(3), r1, tmp

   amat = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      tmp = erf(gam * r1) / r1 - erf(alp * r1) / r1
      amat = amat + tmp
   end do

end subroutine get_amat_dir_3d

!> Reciprocal-space Ewald contribution to a Coulomb matrix element
subroutine get_amat_rec_3d(rij, trans, weight, amat)
   !> Distance vector between the two atoms
   real(wp), intent(in) :: rij(3)
   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)
   !> Reciprocal-space weights
   real(wp), intent(in) :: weight(:)
   !> Coulomb matrix element
   real(wp), intent(out) :: amat
   integer :: itr

   amat = 0.0_wp
   do itr = 1, size(trans, 2)
      amat = amat + weight(itr) * cos(dot_product(rij, trans(:, itr)))
   end do
end subroutine get_amat_rec_3d

!> Derivatives of the Coulomb matrix contracted with the charges
subroutine get_coulomb_derivs(self, mol, ndim, cache)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Dimension of the linear system
   integer, intent(in) :: ndim
   !> Reusable data container
   type(mchrg_cache), intent(inout) :: cache

   integer :: iat
   real(wp), allocatable :: atrace(:, :)

   allocate(atrace(3, mol%nat))
   call ensure_shape(cache%dadr, 3, mol%nat, ndim)
   call ensure_shape(cache%dadL, 3, 3, ndim)

   if (any(mol%periodic)) then
      call get_damat_3d(self, mol, cache%wsc, cache%alpha, cache%vrhs, cache%dadr, cache%dadL, atrace)
   else
      call get_damat_0d(self, mol, cache%vrhs, cache%dadr, cache%dadL, atrace)
   end if
   do iat = 1, mol%nat
      cache%dadr(:, iat, iat) = atrace(:, iat) + cache%dadr(:, iat, iat)
   end do
end subroutine get_coulomb_derivs

!> Charge-contracted Coulomb matrix derivatives of a molecular system
subroutine get_damat_0d(self, mol, qvec, dadr, dadL, atrace)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Atomic charges
   real(wp), intent(in) :: qvec(:)
   !> Coulomb matrix derivative w.r.t. positions
   real(wp), intent(out) :: dadr(:, :, :)
   !> Coulomb matrix derivative w.r.t. lattice vectors
   real(wp), intent(out) :: dadL(:, :, :)
   !> Trace of the Coulomb matrix derivative per atom
   real(wp), intent(out) :: atrace(:, :)

   integer :: iat, jat, izp, jzp, ipair, npair
   real(wp) :: vec(3), r2, gam, arg, dtmp, dG(3), dS(3, 3)

   atrace(:, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp
   npair = mol%nat*(mol%nat+1)/2
   ! Pair derivatives have unique owners. Only atom-wise traces and strain
   ! derivatives need reduction, with O(N) storage per thread.
   !$omp parallel default(none) shared(dadr, mol, self, qvec, npair) &
   !$omp private(iat, jat, izp, jzp, ipair, gam, r2, vec, dG, dS, dtmp, arg) &
   !$omp reduction(+:atrace, dadL)
   !$omp do schedule(static)
   do iat = 1, size(dadr, 3)
      dadr(:, :, iat) = 0.0_wp
   end do
   !$omp end do
   !$omp do schedule(runtime)
   do ipair = 1, npair
      iat = int(0.5_wp*(sqrt(8.0_wp*real(ipair, wp)+1.0_wp)-1.0_wp))
      if (iat*(iat+1)/2 < ipair) iat = iat+1
      jat = ipair-iat*(iat-1)/2
      if (iat == jat) cycle
      izp = mol%id(iat)
      jzp = mol%id(jat)
      vec = mol%xyz(:, jat) - mol%xyz(:, iat)
      r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
      gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
      arg = gam * gam * r2
      dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) - erf(sqrt(arg)) / (r2 * sqrt(r2))
      dG = dtmp * vec
      dS = outerprod(vec, dG)
      atrace(:, iat) = atrace(:, iat) - dG * qvec(jat)
      atrace(:, jat) = atrace(:, jat) + dG * qvec(iat)
      dadr(:, iat, jat) = -dG * qvec(iat)
      dadr(:, jat, iat) = +dG * qvec(jat)
      dadL(:, :, jat) = dadL(:, :, jat) + dS * qvec(iat)
      dadL(:, :, iat) = dadL(:, :, iat) + dS * qvec(jat)
   end do
   !$omp end do
   !$omp end parallel
end subroutine get_damat_0d

!> Charge-contracted Coulomb matrix derivatives of a periodic system
subroutine get_damat_3d(self, mol, wsc, alpha, qvec, dadr, dadL, atrace)
   !> Instance of the EEQ model
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Wigner-Seitz cell
   type(wignerseitz_cell), intent(in) :: wsc
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Atomic charges
   real(wp), intent(in) :: qvec(:)
   !> Coulomb matrix derivative w.r.t. positions
   real(wp), intent(out) :: dadr(:, :, :)
   !> Coulomb matrix derivative w.r.t. lattice vectors
   real(wp), intent(out) :: dadL(:, :, :)
   !> Trace of the Coulomb matrix derivative per atom
   real(wp), intent(out) :: atrace(:, :)

   integer :: iat, jat, izp, jzp, img, ipair, npair
   real(wp) :: gam, wsw, vec(3), dG(3), dS(3, 3)
   real(wp) :: dGd(3), dSd(3, 3), dGr(3), dSr(3, 3)
   real(wp), allocatable :: dtrans(:, :), rtrans(:, :), rec_weight(:), rec_strain(:, :, :)

   atrace(:, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp
   call get_ewald_trans(self, mol, wsc, alpha, dtrans, rtrans)
   call get_rec_weights(abs(matdet_3x3(mol%lattice)), alpha, rtrans, rec_weight, rec_strain)

   npair = mol%nat*(mol%nat+1)/2
   !$omp parallel default(none) &
   !$omp shared(mol, self, wsc, alpha, dtrans, rtrans, rec_weight, rec_strain, qvec, dadr, npair) &
   !$omp private(iat, jat, izp, jzp, img, ipair, gam, wsw, vec, dG, dS, dGr, dSr, dGd, dSd) &
   !$omp reduction(+:atrace, dadL)
   !$omp do schedule(static)
   do iat = 1, size(dadr, 3)
      dadr(:, :, iat) = 0.0_wp
   end do
   !$omp end do
   !$omp do schedule(runtime)
   do ipair = 1, npair
      iat = int(0.5_wp*(sqrt(8.0_wp*real(ipair, wp)+1.0_wp)-1.0_wp))
      if (iat*(iat+1)/2 < ipair) iat = iat+1
      jat = ipair-iat*(iat-1)/2
      izp = mol%id(iat)
      jzp = mol%id(jat)
      dG(:) = 0.0_wp
      dS(:, :) = 0.0_wp
      gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
      wsw = 1.0_wp / real(wsc%nimg(jat, iat), wp)
      do img = 1, wsc%nimg(jat, iat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat) + wsc%trans(:, wsc%tridx(img, jat, iat))
         call get_damat_dir_3d(vec, gam, alpha, dtrans, dGd, dSd)
         call get_damat_rec_3d(vec, rtrans, rec_weight, rec_strain, dGr, dSr)
         dG = dG + (dGd + dGr) * wsw
         dS = dS + (dSd + dSr) * wsw
      end do
      if (iat == jat) then
         dadL(:, :, iat) = dadL(:, :, iat) + dS * qvec(iat)
      else
         atrace(:, iat) = atrace(:, iat) - dG * qvec(jat)
         atrace(:, jat) = atrace(:, jat) + dG * qvec(iat)
         dadr(:, iat, jat) = -dG * qvec(iat)
         dadr(:, jat, iat) = +dG * qvec(jat)
         dadL(:, :, jat) = dadL(:, :, jat) + dS * qvec(iat)
         dadL(:, :, iat) = dadL(:, :, iat) + dS * qvec(jat)
      end if
   end do
   !$omp end do
   !$omp end parallel
end subroutine get_damat_3d

!> Real-space Ewald derivatives of a Coulomb matrix element
subroutine get_damat_dir_3d(rij, gam, alp, trans, dg, ds)
   !> Distance vector between the two atoms
   real(wp), intent(in) :: rij(3)
   !> Gaussian width parameter of the pair
   real(wp), intent(in) :: gam
   !> Ewald splitting parameter
   real(wp), intent(in) :: alp
   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)
   !> Gradient of the pair term
   real(wp), intent(out) :: dg(3)
   !> Strain derivative of the pair term
   real(wp), intent(out) :: ds(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, r2, gtmp, atmp, gam2, alp2

   dg(:) = 0.0_wp
   ds(:, :) = 0.0_wp

   gam2 = gam * gam
   alp2 = alp * alp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      r2 = r1 * r1
      gtmp = +2 * gam * exp(-r2 * gam2) / (sqrtpi * r2) - erf(r1 * gam) / (r2 * r1)
      atmp = -2 * alp * exp(-r2 * alp2) / (sqrtpi * r2) + erf(r1 * alp) / (r2 * r1)
      dg(:) = dg + (gtmp + atmp) * vec
      ds(:, :) = ds + (gtmp + atmp) * outerprod(vec, vec)
   end do

end subroutine get_damat_dir_3d

!> Reciprocal-space Ewald derivatives of a Coulomb matrix element
subroutine get_damat_rec_3d(rij, trans, weight, strain, dg, ds)
   !> Distance vector between the two atoms
   real(wp), intent(in) :: rij(3)
   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)
   !> Reciprocal-space weights
   real(wp), intent(in) :: weight(:)
   !> Strain derivatives of the reciprocal-space weights
   real(wp), intent(in) :: strain(:, :, :)
   !> Gradient of the pair term
   real(wp), intent(out) :: dg(3)
   !> Strain derivative of the pair term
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

!> Real-space and reciprocal lattice translations converging the Ewald sums
!> for all Wigner-Seitz pair vectors up to the tolerance of a single term
subroutine get_ewald_trans(self, mol, wsc, alpha, dtrans, rtrans)
   !> EEQ model type
   class(eeq_model), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Wigner-Seitz cell
   type(wignerseitz_cell), intent(in) :: wsc
   !> Parameter of the Ewald summation
   real(wp), intent(in) :: alpha
   !> Real-space lattice translations
   real(wp), allocatable, intent(out) :: dtrans(:, :)
   !> Reciprocal lattice translations
   real(wp), allocatable, intent(out) :: rtrans(:, :)

   integer :: iat, jat, img, itr, rep(3)
   real(wp) :: inv_lat(3, 3), vec(3), smax(3), gam, rcut, gcut

   ! The real-space kernel (erfc(alpha*r) - erfc(gam*r))/r decays with the
   ! smaller of the Ewald parameter and the widest charge distribution
   gam = 1.0_wp / (sqrt(2.0_wp) * maxval(self%rad))
   rcut = get_dir_cutoff(min(alpha, gam), conv)
   gcut = get_rec_cutoff(alpha, abs(matdet_3x3(mol%lattice)), conv)

   ! Largest fractional components of the Wigner-Seitz pair vectors, which
   ! shift the real-space sum away from the origin
   inv_lat = matinv_3x3(mol%lattice)
   smax(:) = 0.0_wp
   do iat = 1, mol%nat
      do jat = 1, mol%nat
         do img = 1, wsc%nimg(jat, iat)
            vec = mol%xyz(:, jat) - mol%xyz(:, iat) &
               & + wsc%trans(:, wsc%tridx(img, jat, iat))
            smax(:) = max(smax, abs(matmul(inv_lat, vec)))
         end do
      end do
   end do

   ! Include every translation T with |r_ij + T| <= rcut. The rows of the
   ! inverse lattice are the normals of the lattice planes with a length of
   ! one over the plane spacing.
   rep(:) = floor(rcut * norm2(inv_lat, dim=2) + smax)
   call get_lattice_points(mol%lattice, rep, .true., dtrans)

   ! Only reciprocal vectors within the cutoff sphere contribute
   call get_rec_trans(mol, rtrans, gcut)
   rtrans = rtrans(:, pack([(itr, itr = 1, size(rtrans, 2))], &
      & norm2(rtrans, dim=1) <= gcut))

end subroutine get_ewald_trans

!> Reciprocal-space factors independent of the atom pair.
!> Prepare once for each matrix/response evaluation, including strain when needed.
subroutine get_rec_weights(vol, alpha, trans, weight, strain)
   !> Volume of the unit cell
   real(wp), intent(in) :: vol
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)
   !> Reciprocal-space weights
   real(wp), allocatable, intent(out) :: weight(:)
   !> Strain derivatives of the reciprocal-space weights
   real(wp), allocatable, intent(out), optional :: strain(:, :, :)
   integer :: itr
   real(wp) :: g2, fac, vec(3)
   real(wp), parameter :: unity(3, 3) = reshape(&
      & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])

   fac = 4 * pi / vol
   allocate(weight(size(trans, 2)), source=0.0_wp)
   if (present(strain)) allocate(strain(3, 3, size(trans, 2)), source=0.0_wp)
   do itr = 1, size(trans, 2)
      vec = trans(:, itr)
      g2 = dot_product(vec, vec)
      if (g2 < eps) cycle
      weight(itr) = fac * exp(-0.25_wp * g2 / alpha**2) / g2
      if (present(strain)) then
         strain(:, :, itr) = weight(itr) * ((2.0_wp / g2 + 0.5_wp / alpha**2) &
            & * outerprod(vec, vec) - unity)
      end if
   end do
end subroutine get_rec_weights


!> Accumulate the gradient and stress contributions of the EEQ model
subroutine get_grad(self, mol, cache, p, gradient, sigma, alpha, beta, error, list)

   !> EEQ model type
   class(eeq_model), intent(in) :: self

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian gradient
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout) :: sigma(:, :)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in), optional :: alpha

   !> Scaling factor of the electronegativity derivatives
   real(wp), intent(in), optional :: beta

   !> Error type
   type(error_type), allocatable, intent(out) :: error

   !> CSR neighbour list, not supported by the long-range EEQ model
   type(csr_list), intent(in), optional :: list

   if (present(list)) then
      call fatal_error(error, "The neighbour list representation is not "//&
         & "supported by the EEQ model")
      return
   end if

   if (allocated(cache%coulomb)) then
      call get_grad_op(self, mol, cache, p, gradient, sigma, error, &
         & alphain=alpha, betain=beta)
      return
   end if

   if (any(mol%periodic)) then
      call get_grad_3d(self, mol, cache, p, gradient, sigma, &
         & alphain=alpha, betain=beta)
   else
      call get_grad_0d(self, mol, cache, p, gradient, sigma, &
         & alphain=alpha, betain=beta)
   end if

end subroutine get_grad


!> Accumulate gradient and stress contributions with the matrix-free operator
subroutine get_grad_op(self, mol, cache, p, gradient, sigma, error, alphain, betain)

   !> EEQ model type
   class(eeq_model), intent(in) :: self

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian gradient
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout) :: sigma(:, :)

   !> Error type
   type(error_type), allocatable, intent(out) :: error

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in), optional :: alphain

   !> Scaling factor of the electronegativity derivatives
   real(wp), intent(in), optional :: betain

   integer :: iat, izp
   real(wp) :: alpha, beta
   real(wp), allocatable :: cnacc(:), gradient_local(:, :), sigma_local(:, :)

   real(wp), parameter :: reg = 1.0e-14_wp

   alpha = 1.0_wp
   if (present(alphain)) alpha = alphain
   beta = 1.0_wp
   if (present(betain)) beta = betain

   ! Coulomb matrix derivatives contracted with the charges and the vector p
   call cache%coulomb%add_gradient(p, cache%vrhs(:mol%nat), gradient, sigma, &
      & alpha, error)
   if (allocated(error)) return

   ! Electronegativity derivatives via the coordination number
   allocate(cnacc(mol%nat))
   do iat = 1, mol%nat
      izp = mol%id(iat)
      cnacc(iat) = p(iat) * self%kcnchi(izp) * (0.5_wp * cache%cn(iat) + reg) &
         & / (cache%cn(iat) + reg)**1.5_wp
   end do
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)
   call self%ncoord%add_coordination_number_derivs_list(mol, cache%trans, cnacc, &
      & gradient_local, sigma_local, cache%cnlist)

   gradient = gradient + beta * gradient_local
   sigma = sigma + beta * sigma_local

end subroutine get_grad_op


!> Accumulate gradient and stress contributions for a non-periodic system
subroutine get_grad_0d(self, mol, cache, p, gradient, sigma, alphain, betain)

   !> EEQ model type
   class(eeq_model), intent(in) :: self

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian gradient
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout) :: sigma(:, :)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in), optional :: alphain

   !> Scaling factor of the electronegativity derivatives
   real(wp), intent(in), optional :: betain

   integer :: iat, jat, izp, jzp
   real(wp) :: alpha, beta
   real(wp) :: vec(3), r2, gam, arg, dtmp, tmp
   real(wp) :: dG(3), dS(3, 3)
   real(wp) :: W_ij
   real(wp), allocatable :: cnacc(:), gradient_local(:, :), sigma_local(:, :)

   real(wp), parameter :: reg = 1.0e-14_wp

   alpha = 1.0_wp
   if (present(alphain)) alpha = alphain
   beta = 1.0_wp
   if (present(betain)) beta = betain
   allocate(cnacc(mol%nat), source=0.0_wp)

   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, p, cnacc, gradient, sigma, alpha) &
   !$omp private(iat, izp, jat, jzp, gam, vec, r2, dtmp, arg, tmp) &
   !$omp private(W_ij, gradient_local, sigma_local, dG, dS)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)

   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = dot_product(vec, vec)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         dG = dtmp * vec
         dS = outerprod(vec, dG)

         ! Weights for the pair
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         gradient_local(:, iat) = gradient_local(:, iat) - dG * W_ij * alpha
         gradient_local(:, jat) = gradient_local(:, jat) + dG * W_ij * alpha
         sigma_local(:, :) = sigma_local(:, :) + dS * W_ij * alpha
      end do

      tmp = self%kcnchi(izp) * (0.5_wp * cache%cn(iat) + reg) &
         & / (cache%cn(iat) + reg)**1.5_wp
      cnacc(iat) = tmp * p(iat)
   end do
   !$omp end do

   !$omp critical (get_grad_0d_)
   gradient = gradient + gradient_local
   sigma = sigma + sigma_local
   !$omp end critical (get_grad_0d_)

   deallocate(gradient_local, sigma_local)
   !$omp end parallel

   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)

   call self%ncoord%add_coordination_number_derivs(mol, cache%trans, cnacc, &
      & gradient_local, sigma_local)

   gradient = gradient + beta * gradient_local
   sigma = sigma + beta * sigma_local

end subroutine get_grad_0d


!> Accumulate gradient and stress contributions for a periodic system
subroutine get_grad_3d(self, mol, cache, p, gradient, sigma, alphain, betain)

   !> EEQ model type
   class(eeq_model), intent(in) :: self

   !> Structure type
   type(structure_type), intent(in) :: mol

   !> Multicharge cache
   type(mchrg_cache), intent(in) :: cache

   !> Charge-like contraction vector
   real(wp), intent(in) :: p(:)

   !> Cartesian gradient
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative
   real(wp), intent(inout) :: sigma(:, :)

   !> Scaling factor of the Coulomb matrix derivatives
   real(wp), intent(in), optional :: alphain

   !> Scaling factor of the electronegativity derivatives
   real(wp), intent(in), optional :: betain

   integer :: iat, jat, izp, jzp, img
   real(wp) :: alpha, beta
   real(wp) :: vec(3), gam, tmp
   real(wp) :: dG(3), dS(3, 3), dGd(3), dSd(3, 3), dGr(3), dSr(3, 3)
   real(wp) :: W_ij, W_ii, wsw
   real(wp), allocatable :: cnacc(:), gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: dtrans(:, :), rtrans(:, :), rec_weight(:), rec_strain(:, :, :)

   real(wp), parameter :: reg = 1.0e-14_wp

   call get_ewald_trans(self, mol, cache%wsc, cache%alpha, dtrans, rtrans)
   call get_rec_weights(abs(matdet_3x3(mol%lattice)), cache%alpha, rtrans, &
      & rec_weight, rec_strain)

   alpha = 1.0_wp
   if (present(alphain)) alpha = alphain
   beta = 1.0_wp
   if (present(betain)) beta = betain
   allocate(cnacc(mol%nat), source=0.0_wp)

   !$omp parallel default(none) &
   !$omp shared(cache, mol, self, p, gradient, sigma, dtrans, rtrans) &
   !$omp shared(rec_weight, rec_strain, alpha, cnacc) &
   !$omp private(iat, izp, jat, jzp, gam, vec, wsw, tmp) &
   !$omp private(W_ii, W_ij, gradient_local, sigma_local) &
   !$omp private(dG, dS, dGd, dSd, dGr, dSr)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)

   !$omp do schedule(runtime)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         dG(:) = 0.0_wp
         dS(:, :) = 0.0_wp
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         wsw = 1.0_wp / real(cache%wsc%nimg(jat, iat), wp)
         do img = 1, cache%wsc%nimg(jat, iat)
            vec = mol%xyz(:, jat) - mol%xyz(:, iat) &
               & + cache%wsc%trans(:, cache%wsc%tridx(img, jat, iat))
            call get_damat_dir_3d(vec, gam, cache%alpha, dtrans, dGd, dSd)
            call get_damat_rec_3d(vec, rtrans, rec_weight, rec_strain, dGr, dSr)
            dG = dG + (dGd + dGr) * wsw
            dS = dS + (dSd + dSr) * wsw
         end do
         ! Weights for the pair
         W_ij = p(iat) * cache%vrhs(jat) + p(jat) * cache%vrhs(iat)

         gradient_local(:, iat) = gradient_local(:, iat) - dG * W_ij * alpha
         gradient_local(:, jat) = gradient_local(:, jat) + dG * W_ij * alpha
         sigma_local(:, :) = sigma_local(:, :) + dS * W_ij * alpha
      end do

      dS(:, :) = 0.0_wp
      W_ii = p(iat) * cache%vrhs(iat)
      gam = 1.0_wp / sqrt(2.0_wp * self%rad(izp)**2)
      wsw = 1.0_wp / real(cache%wsc%nimg(iat, iat), wp)
      do img = 1, cache%wsc%nimg(iat, iat)
         vec = cache%wsc%trans(:, cache%wsc%tridx(img, iat, iat))
         call get_damat_dir_3d(vec, gam, cache%alpha, dtrans, dGd, dSd)
         call get_damat_rec_3d(vec, rtrans, rec_weight, rec_strain, dGr, dSr)
         dS = dS + (dSd + dSr) * wsw
      end do
      sigma_local(:, :) = sigma_local(:, :) + dS * W_ii * alpha

      tmp = self%kcnchi(izp) * (0.5_wp * cache%cn(iat) + reg) &
         & / (cache%cn(iat) + reg)**1.5_wp
      cnacc(iat) = tmp * p(iat)
   end do
   !$omp end do

   !$omp critical (get_grad_3d_)
   gradient = gradient + gradient_local
   sigma = sigma + sigma_local
   !$omp end critical (get_grad_3d_)

   deallocate(gradient_local, sigma_local)
   !$omp end parallel

   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)

   call self%ncoord%add_coordination_number_derivs(mol, cache%trans, cnacc, &
      & gradient_local, sigma_local)

   gradient = gradient + beta * gradient_local
   sigma = sigma + beta * sigma_local

end subroutine get_grad_3d

end module multicharge_model_eeq
