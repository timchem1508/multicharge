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

program main
   use, intrinsic :: iso_fortran_env, only: output_unit, error_unit, input_unit
   use mctc_env, only: error_type, fatal_error, get_argument, wp, timer_type, format_time
   use mctc_io, only: structure_type, read_structure, filetype, get_filetype
   use mctc_cutoff, only: get_lattice_points
   use mctc_csrlist, only: csr_list, new_csr_list, distance_screening, sort_neighborlist
   use mctc_wignerseitz, only: wignerseitz_cell
   use multicharge, only: mchrg_model_type, mchrg_model, mchrg_cache, new_eeq2019_model, &
   & new_eeqbc2025_model, get_multicharge_version, &
   & write_ascii_model, write_ascii_properties, write_ascii_results
   use multicharge_model_type, only: hess_index, mchrg_hessian
   use multicharge_gpu_state, only: set_gpu_enabled
   use multicharge_output, only: json_results
   use multicharge_solver, only: new_mchrg_solver, mchrg_solver_type, direct_solver, &
   & cg_solver, mchrg_solver_input, cg_input, direct_input


   implicit none
   character(len=*), parameter :: prog_name = "multicharge"
   character(len=*), parameter :: json_output = "multicharge.json"

   character(len=:), allocatable :: input, chargeinput
   integer, allocatable :: input_format
   integer :: stat, unit, model_id, idx, jdx
   type(error_type), allocatable :: error
   type(structure_type) :: mol
   type(csr_list), allocatable :: list, full
   type(wignerseitz_cell), allocatable :: wsc
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache), allocatable :: cache
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   logical :: egrad, qgrad, json, exist, use_nlist, numeric_hessian
   logical :: analytic_hessian, full_list
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: hess(:), press(:, :, :, :), hessian(:, :)
   type(mchrg_hessian), allocatable :: hesslist
   type(distance_screening) :: screen
   real(wp), allocatable :: qvec(:)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: charge
   real(wp), allocatable :: efield(:)
   integer, allocatable :: verbosity
   real(wp) :: cutoff
   type(timer_type) :: timer

   full_list = .false.

   call timer%push("total")

   call get_arguments(input, model_id, use_nlist, cutoff, input_format, egrad, qgrad, &
   & numeric_hessian, analytic_hessian, charge, efield, json, solver_input, verbosity, &
   & error)
   if (allocated(error)) then
      write(error_unit, '(a)') error%message
      error stop
   end if

   call new_mchrg_solver(solver, solver_input, error)

   if (input == "-") then
      if (.not. allocated(input_format)) input_format = filetype%xyz
      call read_structure(mol, input_unit, input_format, error)
   else
      call read_structure(mol, input, error, input_format)
   end if
   if (allocated(error)) then
      write(error_unit, '(a)') error%message
      error stop
   end if

   if (qgrad) full_list = .true.

   if (analytic_hessian) then
      if (model_id == mchrg_model%eeq2019 .and. use_nlist) then
         call fatal_error(error, &
         & "Analytical Hessian of the EEQ model is not available on a neighborlist")
      else if (any(mol%periodic) .and. use_nlist) then
         call fatal_error(error, &
         & "Analytical Hessian on a neighborlist is not available for periodic systems")
      end if
      if (allocated(error)) then
         write(error_unit, '(a)') error%message
         error stop
      end if
   end if

   if (allocated(charge)) then
      mol%charge = charge
   else
      chargeinput = ".CHRG"
      inquire(file=chargeinput, exist=exist)
      if (exist) then
         open(file=chargeinput, newunit=unit)
         allocate(charge)
         read(unit, *, iostat=stat) charge
         if (stat == 0) then
            mol%charge = charge
            write(output_unit, '(a,/)') &
               "[Info] Molecular charge read from '"//chargeinput//"'"
         else
            write(output_unit, '(a,/)') &
               "[Warn] Could not read molecular charge read from '"//chargeinput//"'"
         end if
         close(unit)
      end if
   end if

   allocate(cache)

   if (use_nlist) then
      call timer%push("nlist")
      allocate(list)
      if (any(mol%periodic)) then
         call new_csr_list(list, screen, mol, error, cache%wsc, cutoff, complete=full_list)
         if (.not. allocated(error)) call sort_neighborlist(list, cache%wsc)
      else
         call new_csr_list(list, screen, mol, error, cutoff=cutoff, complete=full_list)
         if (.not. allocated(error)) call sort_neighborlist(list)
         ! The analytical Hessian keeps its pair arrays on the half list and
         ! walks the complete rows of a second, sorted complete list
         if (analytic_hessian .and. .not. full_list .and. .not. allocated(error)) then
            allocate(full)
            call new_csr_list(full, screen, mol, error, cutoff=cutoff, complete=.true.)
            if (.not. allocated(error)) call sort_neighborlist(full)
         end if
      end if
      if (allocated(error)) then
         write(error_unit, '(a)') error%message
         error stop
      end if
      call timer%pop
      write(output_unit, '(a, 1x, a)') "Neighborlist generation time :", &
      & format_time(timer%get("nlist"))
   end if

   call timer%push("model_setup")

   if (model_id == mchrg_model%eeq2019) then
      call new_eeq2019_model(mol, model, error)
   else if (model_id == mchrg_model%eeqbc2025) then
      call new_eeqbc2025_model(mol, model, error)
   else
      call fatal_error(error, "Invalid model was choosen.")
   end if
   if (allocated(error)) then
      write(error_unit, '(a)') error%message
      error stop
   end if

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans)

   call timer%pop

   call write_ascii_model(output_unit, mol, model, verbosity, timer%get("model_setup"))

   allocate(energy(mol%nat), qvec(mol%nat))
   energy(:) = 0.0_wp
   qvec(:) = 0.0_wp

   if (egrad) then
      allocate(gradient(3, mol%nat), sigma(3, 3))
      gradient(:, :) = 0.0_wp
      sigma(:, :) = 0.0_wp
   end if

   if (qgrad) then
      allocate(dqdL(3, 3, mol%nat), source=0.0_wp)
      if (.not. use_nlist) allocate(dqdr(3, mol%nat, mol%nat), source=0.0_wp)
   end if

   call timer%push("update")
   call model%update(mol, cache, trans, list)
   call timer%pop
   if (verbosity > 1) then
      write(output_unit, '(a, 1x, a)') "Get coordination number time : ", &
      & format_time(timer%get("update"))
   end if
   if (numeric_hessian) then
      if (.not. allocated(gradient)) allocate(gradient(3, mol%nat), sigma(3, 3))
      gradient(:, :) = 0.0_wp
      sigma(:, :) = 0.0_wp
      allocate(hess(3 * mol%nat * (3 * mol%nat + 1) / 2), press(3, 3, 3, 3))
      call timer%push("numhess")
      call model%get_numhess(mol, solver, cache, error, qvec, energy, gradient, sigma, &
      & hess, press, list=list, unit=output_unit, verbosity=verbosity)
      call timer%pop
      if (verbosity > 1) then
         write(output_unit, '(a, 1x, a)') "Get numerical Hessian time : ", &
         & format_time(timer%get("numhess"))
      end if
   else if (analytic_hessian .and. use_nlist) then
      allocate(hesslist, press(3, 3, 3, 3))
      press(:, :, :, :) = 0.0_wp
      call timer%push("hess")
      call model%solve(mol, solver, cache, error, energy, qvec, list, efield=efield, &
      & verbosity=verbosity, unit=output_unit)
      if (allocated(error)) then
         write(error_unit, '(a)') error%message
         error stop
      end if
      call model%update(mol, cache, trans, list, qcp=.true.)
      if (allocated(full)) then
         ! The blocks are formed on the half list of the update
         call model%get_electrostatic_hessian(mol, solver, cache, error, hesslist, &
         & full, elst=press, half=list, gradient=gradient, sigma=sigma, &
         & unit=output_unit, verbosity=verbosity)
         deallocate(full)
      else
         call model%get_electrostatic_hessian(mol, solver, cache, error, hesslist, &
         & list, elst=press, gradient=gradient, sigma=sigma, unit=output_unit, &
         & verbosity=verbosity)
      end if
      call timer%pop
      if (verbosity > 1) then
         write(output_unit, '(a, 1x, a)') "Get analytical Hessian time : ", &
         & format_time(timer%get("hess"))
      end if
   else if (analytic_hessian) then
      allocate(hessian(3 * mol%nat, 3 * mol%nat), press(3, 3, 3, 3))
      press(:, :, :, :) = 0.0_wp
      call timer%push("hess")
      call model%solve(mol, solver, cache, error, energy, qvec, efield=efield, &
      & verbosity=verbosity, unit=output_unit)
      if (allocated(error)) then
         write(error_unit, '(a)') error%message
         error stop
      end if
      call model%update(mol, cache, trans, qcp=.true.)
      call model%get_electrostatic_hessian(mol, solver, cache, error, hessian, &
      & press, gradient=gradient, sigma=sigma, unit=output_unit, verbosity=verbosity)
      call timer%pop
      if (verbosity > 1) then
         write(output_unit, '(a, 1x, a)') "Get analytical Hessian time : ", &
         & format_time(timer%get("hess"))
      end if

      ! Symmetric part in packed lower-triangle storage for the output
      allocate(hess(3 * mol%nat * (3 * mol%nat + 1) / 2))
      do idx = 1, 3 * mol%nat
         do jdx = 1, idx
            hess(hess_index(idx, jdx)) = 0.5_wp &
            & * (hessian(idx, jdx) + hessian(jdx, idx))
         end do
      end do
   else
      call model%solve(mol, solver, cache, error, energy, qvec, list, efield=efield, &
      & verbosity=verbosity, unit=output_unit)
      if (.not. allocated(error) .and. egrad) then
         call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma, &
         & list, output_unit, verbosity)
      end if
      if (.not. allocated(error) .and. qgrad) then
         call model%update(mol, cache, trans, list, qcp=.true.)
         call model%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, &
         & dqdL=dqdL, list=list, unit=output_unit, verbosity=verbosity)
      end if
   end if

   if (allocated(error)) then
      write(error_unit, '(a)') error%message
      error stop
   end if

   call write_ascii_properties(output_unit, mol, model, cache%cn, qvec)
   call timer%push("output")
   call write_ascii_results(output_unit, mol, energy, gradient, sigma, dqdr, dqdL, hess, &
   & press, cache, hesslist, list)
   call timer%pop
   if (verbosity > 1) then
      write(output_unit, '(a, 1x, a)') "Output time : ", &
      & format_time(timer%get("output"))
   end if

   call timer%pop
   if (verbosity > 1) then
      write(output_unit, '(a, 1x, a)') "Total execution time : ", &
      & format_time(timer%get("total"))
   end if

   if (json) then
      open(file=json_output, newunit=unit)
      call json_results(unit, "  ", energy=sum(energy), gradient=gradient, dqdr=dqdr, &
      & charges=qvec, cn=cache%cn, cache=cache, list=list)
      close(unit)
      write(output_unit, '(a)') &
         "[Info] JSON dump of results written to '"//json_output//"'"
   end if


contains


subroutine help(unit)
   integer, intent(in) :: unit

   write(unit, '(a, *(1x, a))') &
      "Usage: "//prog_name//" [options] <input>"

   write(unit, '(a)') &
      "", &
      "Electronegativity equilibration model for atomic charges and", &
      "higher multipole moments", &
      ""

   write(unit, '(2x, a, t45, a)') &
      "-m, -model, --model <model>", "Choose the charge model (eeq or eeqbc)", &
      "-i, -input, --input <format>", "Hint for the format of the input file", &
      "-c, -charge, --charge <value>", "Provide the molecular charge", &
      "-e, -efield, --efield <x>,<y>,<z>", &
      & "Provide the external electric field in atomic units", &
      "-solver, --solver <type>", &
      & "Provide the partial charge solver: 'cg' or 'direct' (default, cg with nlist)", &
      "-it, -maxiter, --maxiter <int>", "Provide the maximal number of CG iterations", &
      "-tol, -tolerance, --tolerance <real>", "Provide the tolerance of the solver", &
      "-invtol, --invtol <real>", &
      & "Tolerance of the inverse on the neighborlist (cg, default: 1e-11)", &
      "-g, -eg, -grad, --grad, -egrad, --egrad", &
      & "Evaluate molecular energy gradient and virial.", &
      "-qg, -qgrad, --qgrad", "Evaluate molecular charge gradient and virial.", &
      "-hess, --hess", &
      & "Evaluate analytical Hessian (periodic only without neighborlist).", &
      "-numhess, --numhess", &
      & "Evaluate semi-numerical Hessian and pressure tensor.", &
      "-list, -nlist, --nlist", &
      & "Use neighborlist for solver", &
      "-cut, -cutoff, --cutoff <real>", &
      & "Cutoff for neighborlist generation in Bohrs (default: 29.0 Bohr,", &
      "", "33.0 Bohr with charge gradient or Hessian)", &
      "-gpu, --gpu / -no-gpu, --no-gpu", &
      & "Enable or disable CUDA GPU acceleration (default: on if built with CUDA)", &
      "-v, -verbose, --verbose", "Show more", &
      "-s, -silent, --silent", "Show less", &
      "-j, -json, --json", &
      & "Provide output in JSON format to the file 'multicharge.json'", &
      "-version, --version", "Print program version and exit", &
      "-h, -help, --help", "Show this help message"

   write(unit, '(a)')

end subroutine help

subroutine version(unit)
   integer, intent(in) :: unit
   character(len=:), allocatable :: version_string

   call get_multicharge_version(string=version_string)
   write(unit, '(a, *(1x, a))') &
   & prog_name, "version", version_string

end subroutine version

subroutine get_arguments(input, model_id, use_nlist, cutoff,  &
& input_format, egrad, qgrad, numeric_hessian, analytic_hessian, charge, efield, json, &
& solver_input, verbosity, error)

   !> Input file name
   character(len=:), allocatable :: input

   !> ID of choosen model type
   integer, intent(out) :: model_id

   !> Flag for neighborlist creation
   logical, intent(out) :: use_nlist

   !> Nlist cutoff
   real(wp), intent(out) :: cutoff

   !> Input file format
   integer, allocatable, intent(out) :: input_format

   !> Evaluate energy gradient
   logical, intent(out) :: egrad

   !> Evaluate charge gradient
   logical, intent(out) :: qgrad

   !> Evaluate semi-numerical Hessian and pressure tensor
   logical, intent(out) :: numeric_hessian

   !> Evaluate analytical Hessian
   logical, intent(out) :: analytic_hessian

   !> Charge
   real(wp), allocatable, intent(out) :: charge

   !> External electric field
   real(wp), allocatable, intent(out) :: efield(:)

   !> Provide JSON output
   logical, intent(out) :: json

   !> Solver args
   class(mchrg_solver_input), allocatable, intent(out) :: solver_input

   !> Verbosity number
   integer, allocatable :: verbosity

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer :: iarg, narg, iostat
   character(len=:), allocatable :: arg
   logical :: cutoff_set

   character(len=:), allocatable :: solver_name
   integer, allocatable :: maxiter
   real(wp), allocatable :: tol, invtol

   model_id = mchrg_model%eeq2019
   use_nlist = .false.
   egrad = .false.
   qgrad = .false.
   numeric_hessian = .false.
   analytic_hessian = .false.
   json = .false.
   cutoff = 29.0_wp
   cutoff_set = .false.
   iarg = 0
   verbosity = 1
   narg = command_argument_count()

   do while(iarg < narg)
      iarg = iarg + 1
      call get_argument(iarg, arg)
      select case(arg)
         case("-h", "-help", "--help")
         call help(output_unit)
         stop
         case("-version", "--version")
         call version(output_unit)
         stop
         case("-v", "-verbose", "--verbose")
         verbosity = verbosity + 1
         case("-s", "-silent", "--silent")
         verbosity = verbosity - 1
         case default
         if (.not. allocated(input)) then
            input = arg
            cycle
         end if
         call fatal_error(error, "Too many positional arguments present")
         exit
         case("-m", "-model", "--model")
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for model")
            exit
         end if
         if (arg == "eeq2019" .or. arg == "eeq") then
            model_id = mchrg_model%eeq2019
         else if (arg == "eeqbc2025" .or. arg == "eeqbc") then
            model_id = mchrg_model%eeqbc2025
         else
            call fatal_error(error, "Invalid model")
            exit
         end if
         case("-i", "-input", "--input")
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for input format")
            exit
         end if
         input_format = get_filetype("."//arg)
         case("-c", "-charge", "--charge")
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for charge")
            exit
         end if
         allocate(charge)
         read(arg, *, iostat=iostat) charge
         if (iostat /= 0) then
            call fatal_error(error, "Invalid charge value")
            exit
         end if
         case("-e", "-efield", "--efield")
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for electric field")
            exit
         end if
         allocate(efield(3))
         read(arg, *, iostat=iostat) efield
         if (iostat /= 0) then
            call fatal_error(error, "Invalid electric field value")
            exit
         end if
         case("-g", "-eg", "-grad", "--grad", "-egrad", "--egrad")
         egrad = .true.
         case("-qg", "-qgrad", "--qgrad")
         qgrad = .true.
         case("-hess", "--hess")
         analytic_hessian = .true.
         case("-numhess", "--numhess")
         numeric_hessian = .true.
         case("-j", "-json", "--json")
         json = .true.
         case("-solver", "--solver")
         if (allocated(solver_name)) then
            call fatal_error(error, "Cannot use multiple solvers")
            exit
         end if
         iarg = iarg + 1
         call get_argument(iarg, solver_name)
         if (solver_name == "DIRECT" .or. solver_name == "direct") then
            allocate(direct_input :: solver_input)
         end if
         if (solver_name == "CG" .or. solver_name == "cg") then
            allocate(cg_input :: solver_input)
         end if
         case("-it", "-maxiter", "--maxiter")
         allocate(maxiter)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         read(arg, *, iostat=iostat) maxiter
         if (iostat /= 0) then
            call fatal_error(error, "Invalid maximal number of iterations")
            exit
         end if
         case("-tol", "-tolerance", "--tolerance")
         allocate(tol)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         read(arg, *, iostat=iostat) tol
         if (iostat /= 0) then
            call fatal_error(error, "Invalid tolerance")
            exit
         end if
         case("-invtol", "--invtol")
         allocate(invtol)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         read(arg, *, iostat=iostat) invtol
         if (iostat /= 0) then
            call fatal_error(error, "Invalid tolerance of the inverse")
            exit
         end if
         case("-nlist", "-list", "--nlist")
         use_nlist = .true.
         case("-gpu", "--gpu")
         call set_gpu_enabled(.true.)
         case("-no-gpu", "--no-gpu")
         call set_gpu_enabled(.false.)
         case("-cut", "-cutoff", "--cutoff")
         iarg = iarg + 1
         call get_argument(iarg, arg)
         read(arg, *, iostat=iostat) cutoff
         if (iostat /= 0) then
            call fatal_error(error, "Invalid neighborlist cutoff")
            exit
         end if
         cutoff_set = .true.
      end select
   end do

   if (numeric_hessian .and. analytic_hessian .and. .not. allocated(error)) then
      call fatal_error(error, "Numerical and analytical Hessian cannot be combined.")
   end if

   if (use_nlist .and. (qgrad .or. analytic_hessian) .and. .not. cutoff_set) then
      cutoff = 33.0_wp
   end if

   ! Default solver is direct, only the cg solver supports a neighborlist
   if (.not. allocated(solver_input)) then
      if (use_nlist) then
         allocate(cg_input :: solver_input)
      else
         allocate(direct_input :: solver_input)
      end if
   end if

   select type(solver_input)
      type is (cg_input)
      if (allocated(maxiter)) then
         solver_input%cgmiter = maxiter
      end if
      if (allocated(tol)) then
         solver_input%cgtol = tol
      end if
      if (allocated(invtol)) then
         solver_input%invtol = invtol
      end if
      if (allocated(verbosity)) then
         solver_input%verbosity = verbosity
      end if
      solver_input%use_nlist = use_nlist
      type is (direct_input)
      if (allocated(verbosity)) then
         solver_input%verbosity = verbosity
      end if
      if (allocated(error)) return
      if (allocated(maxiter) .or. allocated(tol) .or. allocated(invtol)) then
         call fatal_error(error, &
            & "Maximal number of iterations and tolerance require the cg solver.")
         return
      end if
      if (use_nlist) then
         call fatal_error(error, "The direct solver does not support a neighborlist.")
         return
      end if
   end select


   if (.not. allocated(input)) then
      if (.not. allocated(error)) then
         call help(output_unit)
         error stop
      end if
   end if

end subroutine get_arguments

end program main
