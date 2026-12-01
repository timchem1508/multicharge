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

!> @file multicharge/gpu/state.F90
!> Persistent GPU device cache and runtime dispatch for CSR-based routines

!> Runtime GPU control and persistent device-side CSR state
module multicharge_gpu_state
   use mctc_env, only : wp, i8
   use mctc_io, only : structure_type
   use mctc_csrlist, only : csr_list, find_lower_start
#ifdef WITH_CUDA
   use cudafor
#endif
   implicit none
   private

   public :: mchrg_gpu_cache
   public :: gpu_is_enabled, gpu_offload_csr, set_gpu_enabled, set_gpu_threshold
   public :: clear_gpu_cache, clear_gpu_solve
#ifdef WITH_CUDA
   public :: gpu_sync_csr_list, gpu_sync_atoms, gpu_sync_full_list
   public :: gpu_build_ufin_host, dev_find_in_row
#endif

   !> Default minimum atom count for automatic GPU offload on CSR lists
   integer, parameter :: default_nat_threshold = 256

   !> Runtime state for GPU dispatch
   logical :: gpu_initialized = .false.
   logical :: gpu_available = .false.
   logical :: gpu_user_enabled = .true.
   integer :: gpu_nat_threshold = default_nat_threshold


   !> Persistent GPU device cache for CSR topology and model arrays
   type :: mchrg_gpu_cache
#ifdef WITH_CUDA
      !> Cached atom count and list size of the primary (update) CSR list
      integer :: nat = 0
      integer(i8) :: nnz = 0_i8
      integer(i8) :: n_upper = 0_i8
      integer(i8) :: sig_inl2 = -1_i8
      integer :: sig_nlat_first = -1
      integer :: sig_nlat_last = -1
      logical :: sig_complete = .false.

      !> Primary CSR list topology on device
      integer(i8), device, allocatable :: d_inl(:)
      integer(i8), device, allocatable :: d_ufin(:)
      integer, device, allocatable :: d_nlat(:)

      !> Flattened upper-triangle off-diagonal edge list (j > i) on device
      integer, device, allocatable :: d_edge_i(:)
      integer(i8), device, allocatable :: d_edge_k(:)

      !> Cached complete CSR list for Hessian and partial derivatives
      integer :: full_nat = 0
      integer(i8) :: full_nnz = 0_i8
      integer(i8) :: full_sig_inl2 = -1_i8
      integer(i8), device, allocatable :: d_full_inl(:)
      integer(i8), device, allocatable :: d_full_ufin(:)
      integer, device, allocatable :: d_full_nlat(:)
      integer(i8), device, allocatable :: d_tpos(:)
      integer(i8), device, allocatable :: d_hinl(:)

      !> Atomic coordinates, species indices, CN and local charges on device
      real(wp), device, allocatable :: d_xyz(:, :)
      integer, device, allocatable :: d_id(:)
      real(wp), device, allocatable :: d_cn(:)
      real(wp), device, allocatable :: d_qloc(:)

      !> Pair arrays on the primary CSR list on device
      real(wp), device, allocatable :: d_clist(:)
      real(wp), device, allocatable :: d_alist(:)
      real(wp), device, allocatable :: d_ainvlist(:)
      real(wp), device, allocatable :: d_dabdrlist(:, :)
      real(wp), device, allocatable :: d_dafdrlist(:, :)

      !> Device residency flags
      logical :: has_clist = .false.
      logical :: has_alist = .false.
      logical :: has_ainvlist = .false.
      logical :: has_dabdrlist = .false.
      logical :: has_dafdrlist = .false.
#else
      !> Placeholder component for non-CUDA builds
      integer :: unused = 0
#endif
   end type mchrg_gpu_cache


contains


!> Initialize GPU availability and environment overrides once
subroutine gpu_init_runtime()

#ifdef WITH_CUDA
   integer :: ndev, istat, io_stat, thr_val
   character(len=64) :: env_val
   integer :: env_len

   if (gpu_initialized) return
   gpu_initialized = .true.

   istat = cudaGetDeviceCount(ndev)
   gpu_available = (istat == 0 .and. ndev > 0)

   call get_environment_variable("MCHRG_GPU", env_val, length=env_len)
   if (env_len > 0) then
      if (trim(adjustl(env_val)) == "0" .or. &
         & trim(adjustl(env_val)) == "false" .or. &
         & trim(adjustl(env_val)) == "off") then
         gpu_user_enabled = .false.
      else if (trim(adjustl(env_val)) == "1" .or. &
         & trim(adjustl(env_val)) == "true" .or. &
         & trim(adjustl(env_val)) == "on") then
         gpu_user_enabled = .true.
      end if
   end if

   call get_environment_variable("MCHRG_GPU_THRESHOLD", env_val, length=env_len)
   if (env_len > 0) then
      read(env_val, *, iostat=io_stat) thr_val
      if (io_stat == 0 .and. thr_val >= 0) then
         gpu_nat_threshold = thr_val
      end if
   end if
#else
   gpu_initialized = .true.
   gpu_available = .false.
#endif

end subroutine gpu_init_runtime


!> Query whether CUDA GPU acceleration is available and enabled
logical function gpu_is_enabled()

   if (.not. gpu_initialized) call gpu_init_runtime()
   gpu_is_enabled = gpu_available .and. gpu_user_enabled

end function gpu_is_enabled


!> Decide whether a CSR operation of size (nat, nnz) should run on GPU
logical function gpu_offload_csr(nat, nnz)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Number of CSR entries
   integer(i8), intent(in) :: nnz

   if (.not. gpu_initialized) call gpu_init_runtime()
   gpu_offload_csr = gpu_available .and. gpu_user_enabled &
      & .and. nat > 0 .and. nnz > 0_i8 .and. nat >= gpu_nat_threshold

end function gpu_offload_csr


!> Enable or disable GPU offload at runtime
subroutine set_gpu_enabled(flag)

   !> Whether GPU offload should be enabled
   logical, intent(in) :: flag

   if (.not. gpu_initialized) call gpu_init_runtime()
   gpu_user_enabled = flag

end subroutine set_gpu_enabled


!> Set minimum atom count for automatic CSR GPU offload
subroutine set_gpu_threshold(nat_min)

   !> Minimum number of atoms required to offload CSR work to GPU
   integer, intent(in) :: nat_min

   if (.not. gpu_initialized) call gpu_init_runtime()
   gpu_nat_threshold = max(0, nat_min)

end subroutine set_gpu_threshold


!> Release all solve-dependent GPU buffers (inverse and partial derivatives)
subroutine clear_gpu_solve(gpu)

   !> GPU cache container
   type(mchrg_gpu_cache), intent(inout) :: gpu

#ifdef WITH_CUDA
   gpu%has_ainvlist = .false.
   gpu%has_dabdrlist = .false.
   gpu%has_dafdrlist = .false.
   if (allocated(gpu%d_ainvlist)) deallocate(gpu%d_ainvlist)
   if (allocated(gpu%d_dabdrlist)) deallocate(gpu%d_dabdrlist)
   if (allocated(gpu%d_dafdrlist)) deallocate(gpu%d_dafdrlist)
#else
   gpu%unused = 0
#endif

end subroutine clear_gpu_solve


!> Release all structure-dependent GPU buffers
subroutine clear_gpu_cache(gpu)

   !> GPU cache container
   type(mchrg_gpu_cache), intent(inout) :: gpu

   call clear_gpu_solve(gpu)
#ifdef WITH_CUDA
   gpu%nat = 0
   gpu%nnz = 0_i8
   gpu%n_upper = 0_i8
   gpu%sig_inl2 = -1_i8
   gpu%full_nat = 0
   gpu%full_nnz = 0_i8
   gpu%full_sig_inl2 = -1_i8
   gpu%has_clist = .false.
   gpu%has_alist = .false.
   if (allocated(gpu%d_inl)) deallocate(gpu%d_inl)
   if (allocated(gpu%d_ufin)) deallocate(gpu%d_ufin)
   if (allocated(gpu%d_nlat)) deallocate(gpu%d_nlat)
   if (allocated(gpu%d_edge_i)) deallocate(gpu%d_edge_i)
   if (allocated(gpu%d_edge_k)) deallocate(gpu%d_edge_k)
   if (allocated(gpu%d_full_inl)) deallocate(gpu%d_full_inl)
   if (allocated(gpu%d_full_ufin)) deallocate(gpu%d_full_ufin)
   if (allocated(gpu%d_full_nlat)) deallocate(gpu%d_full_nlat)
   if (allocated(gpu%d_tpos)) deallocate(gpu%d_tpos)
   if (allocated(gpu%d_hinl)) deallocate(gpu%d_hinl)
   if (allocated(gpu%d_xyz)) deallocate(gpu%d_xyz)
   if (allocated(gpu%d_id)) deallocate(gpu%d_id)
   if (allocated(gpu%d_cn)) deallocate(gpu%d_cn)
   if (allocated(gpu%d_qloc)) deallocate(gpu%d_qloc)
   if (allocated(gpu%d_clist)) deallocate(gpu%d_clist)
   if (allocated(gpu%d_alist)) deallocate(gpu%d_alist)
#endif

end subroutine clear_gpu_cache


#ifdef WITH_CUDA

!> Compute upper-triangle row end indices on host
subroutine gpu_build_ufin_host(list, ufin, n_upper)

   !> Sorted CSR neighborlist (half or complete)
   type(csr_list), intent(in) :: list

   !> Upper-triangle row end indices (size nat)
   integer(i8), allocatable, intent(out) :: ufin(:)

   !> Total count of strict upper-triangle off-diagonal entries (j > i)
   integer(i8), intent(out) :: n_upper

   integer :: nat, iat
   integer(i8) :: cnt

   nat = size(list%inl) - 1
   allocate(ufin(nat))
   cnt = 0_i8
   !$omp parallel do default(none) schedule(static) reduction(+:cnt) &
   !$omp shared(nat, list, ufin) private(iat)
   do iat = 1, nat
      ufin(iat) = find_lower_start(list, iat) - 1_i8
      cnt = cnt + max(0_i8, ufin(iat) - list%inl(iat))
   end do
   !$omp end parallel do
   n_upper = cnt

end subroutine gpu_build_ufin_host


!> Device kernel to flatten upper-triangle CSR edges into (edge_i, edge_k)
attributes(global) subroutine k_fill_upper_edges(nat, inl, ufin, eoff, &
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

end subroutine k_fill_upper_edges


!> Ensure the primary CSR neighborlist and its flattened upper edges are on GPU
subroutine gpu_sync_csr_list(gpu, list)

   !> GPU cache container
   type(mchrg_gpu_cache), intent(inout) :: gpu

   !> Sorted CSR neighborlist (half or complete)
   type(csr_list), intent(in) :: list

   integer :: nat, iat, first_nlat, last_nlat, istat, ngrid
   integer(i8) :: nnz, inl2, n_upper, acc
   integer(i8), allocatable :: h_ufin(:), h_eoff(:)
   integer(i8), device, allocatable :: d_eoff(:)

   nat = size(list%inl) - 1
   nnz = size(list%nlat, kind=i8)
   if (nat <= 0 .or. nnz <= 0_i8) return

   inl2 = list%inl(2)
   first_nlat = list%nlat(1)
   last_nlat = list%nlat(nnz)

   if (allocated(gpu%d_inl) .and. gpu%nat == nat .and. gpu%nnz == nnz &
      & .and. gpu%sig_inl2 == inl2 .and. gpu%sig_nlat_first == first_nlat &
      & .and. gpu%sig_nlat_last == last_nlat &
      & .and. (gpu%sig_complete .eqv. list%complete)) then
      return
   end if

   call gpu_build_ufin_host(list, h_ufin, n_upper)

   if (allocated(gpu%d_inl)) deallocate(gpu%d_inl)
   if (allocated(gpu%d_ufin)) deallocate(gpu%d_ufin)
   if (allocated(gpu%d_nlat)) deallocate(gpu%d_nlat)
   if (allocated(gpu%d_edge_i)) deallocate(gpu%d_edge_i)
   if (allocated(gpu%d_edge_k)) deallocate(gpu%d_edge_k)

   allocate(gpu%d_inl(nat + 1), gpu%d_ufin(nat), gpu%d_nlat(nnz))
   gpu%d_inl = list%inl
   gpu%d_ufin = h_ufin
   gpu%d_nlat = list%nlat

   allocate(gpu%d_edge_i(max(1_i8, n_upper)), gpu%d_edge_k(max(1_i8, n_upper)))
   if (n_upper > 0_i8) then
      allocate(h_eoff(nat), d_eoff(nat))
      acc = 0_i8
      do iat = 1, nat
         h_eoff(iat) = acc
         acc = acc + max(0_i8, h_ufin(iat) - list%inl(iat))
      end do
      d_eoff = h_eoff
      ngrid = (nat + 255) / 256
      call k_fill_upper_edges<<<ngrid, 256>>>(nat, gpu%d_inl, gpu%d_ufin, &
         & d_eoff, gpu%d_edge_i, gpu%d_edge_k)
      istat = cudaDeviceSynchronize()
      deallocate(h_eoff, d_eoff)
   end if

   gpu%nat = nat
   gpu%nnz = nnz
   gpu%n_upper = n_upper
   gpu%sig_inl2 = inl2
   gpu%sig_nlat_first = first_nlat
   gpu%sig_nlat_last = last_nlat
   gpu%sig_complete = list%complete
   gpu%has_clist = .false.
   gpu%has_alist = .false.
   gpu%has_ainvlist = .false.

end subroutine gpu_sync_csr_list


!> Ensure a sorted complete CSR list and its transposed positions are on GPU
subroutine gpu_sync_full_list(gpu, list, hinl, tpos)

   !> GPU cache container
   type(mchrg_gpu_cache), intent(inout) :: gpu

   !> Sorted complete CSR neighborlist
   type(csr_list), intent(in) :: list

   !> Row offsets of the pair arrays in cache
   integer(i8), intent(in), optional :: hinl(:)

   !> Transposed positions on the complete list
   integer(i8), intent(in), optional :: tpos(:)

   integer :: nat
   integer(i8) :: nnz, inl2, n_upper
   integer(i8), allocatable :: h_ufin(:)

   nat = size(list%inl) - 1
   nnz = size(list%nlat, kind=i8)
   if (nat <= 0 .or. nnz <= 0_i8) return

   inl2 = list%inl(2)
   if (.not. (allocated(gpu%d_full_inl) .and. gpu%full_nat == nat &
      & .and. gpu%full_nnz == nnz .and. gpu%full_sig_inl2 == inl2)) then
      call gpu_build_ufin_host(list, h_ufin, n_upper)
      if (allocated(gpu%d_full_inl)) deallocate(gpu%d_full_inl)
      if (allocated(gpu%d_full_ufin)) deallocate(gpu%d_full_ufin)
      if (allocated(gpu%d_full_nlat)) deallocate(gpu%d_full_nlat)
      allocate(gpu%d_full_inl(nat + 1), gpu%d_full_ufin(nat), &
         & gpu%d_full_nlat(nnz))
      gpu%d_full_inl = list%inl
      gpu%d_full_ufin = h_ufin
      gpu%d_full_nlat = list%nlat
      gpu%full_nat = nat
      gpu%full_nnz = nnz
      gpu%full_sig_inl2 = inl2
   end if

   if (present(hinl)) then
      if (allocated(gpu%d_hinl)) then
         if (size(gpu%d_hinl) /= size(hinl)) deallocate(gpu%d_hinl)
      end if
      if (.not. allocated(gpu%d_hinl)) allocate(gpu%d_hinl(size(hinl)))
      gpu%d_hinl = hinl
   end if

   if (present(tpos)) then
      if (allocated(gpu%d_tpos)) then
         if (size(gpu%d_tpos, kind=i8) /= size(tpos, kind=i8)) &
            & deallocate(gpu%d_tpos)
      end if
      if (.not. allocated(gpu%d_tpos)) &
         & allocate(gpu%d_tpos(size(tpos, kind=i8)))
      gpu%d_tpos = tpos
   end if

end subroutine gpu_sync_full_list


!> Upload atomic coordinates, species IDs, and optional CN/qloc to GPU
subroutine gpu_sync_atoms(gpu, mol, cn, qloc)

   !> GPU cache container
   type(mchrg_gpu_cache), intent(inout) :: gpu

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Optional coordination numbers
   real(wp), intent(in), optional :: cn(:)

   !> Optional local charges
   real(wp), intent(in), optional :: qloc(:)

   integer :: nat

   nat = mol%nat
   if (allocated(gpu%d_xyz)) then
      if (size(gpu%d_xyz, 2) /= nat) deallocate(gpu%d_xyz)
   end if
   if (.not. allocated(gpu%d_xyz)) allocate(gpu%d_xyz(3, nat))
   gpu%d_xyz = mol%xyz

   if (allocated(gpu%d_id)) then
      if (size(gpu%d_id) /= nat) deallocate(gpu%d_id)
   end if
   if (.not. allocated(gpu%d_id)) allocate(gpu%d_id(nat))
   gpu%d_id = mol%id

   if (present(cn)) then
      if (allocated(gpu%d_cn)) then
         if (size(gpu%d_cn) /= nat) deallocate(gpu%d_cn)
      end if
      if (.not. allocated(gpu%d_cn)) allocate(gpu%d_cn(nat))
      gpu%d_cn = cn
   end if

   if (present(qloc)) then
      if (allocated(gpu%d_qloc)) then
         if (size(gpu%d_qloc) /= nat) deallocate(gpu%d_qloc)
      end if
      if (.not. allocated(gpu%d_qloc)) allocate(gpu%d_qloc(nat))
      gpu%d_qloc = qloc
   end if

end subroutine gpu_sync_atoms


!> Device helper: binary search for target atom in a descending-sorted CSR row
!> Returns the CSR entry index kat (1-based), or 0 if not present.
attributes(device) integer(i8) function dev_find_in_row(iat, target, ist, &
   & ufin, iend, nlat) result(kat)

   integer, value :: iat, target
   integer(i8), value :: ist, ufin, iend
   integer, intent(in) :: nlat(*)

   integer(i8) :: lo, hi, mid
   integer :: val

   if (target == iat) then
      kat = ist
      return
   end if

   if (target > iat) then
      lo = ist + 1_i8
      hi = ufin
   else
      lo = ufin + 1_i8
      hi = iend
   end if

   kat = 0_i8
   do while (lo <= hi)
      mid = ishft(lo + hi, -1)
      val = nlat(mid)
      if (val == target) then
         kat = mid
         return
      else if (val > target) then
         lo = mid + 1_i8
      else
         hi = mid - 1_i8
      end if
   end do

end function dev_find_in_row

#endif


end module multicharge_gpu_state
