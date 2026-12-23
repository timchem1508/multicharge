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
   use, intrinsic :: iso_fortran_env, only : output_unit, error_unit, input_unit
   use mctc_csrlist, only : csr_list, new_csr_list, distance_screening, &
      & sort_neighborlist
   use mctc_cutoff, only : get_lattice_points
   use mctc_env, only : error_type, fatal_error, get_argument, wp, timer_type, &
      & format_time
   use mctc_io, only : structure_type, read_structure, filetype, get_filetype
   use multicharge, only : mchrg_model_type, mchrg_model, mchrg_cache, &
      & new_eeq2019_model, new_eeqbc2025_model, get_multicharge_version, &
      & write_ascii_model, write_ascii_properties, write_ascii_results
   use multicharge_model_type, only : hess_index, mchrg_hessian
   use multicharge_output, only : json_results
   use multicharge_solver, only : mchrg_solver_type, new_mchrg_solver, &
      & mchrg_solver_input, cg_input, direct_input
   implicit none
   character(len=*), parameter :: prog_name = "multicharge"
   character(len=*), parameter :: json_output = "multicharge.json"

   character(len=:), allocatable :: input, chargeinput
   integer, allocatable :: input_format
   integer :: stat, unit, model_id, idx, jdx
   type(error_type), allocatable :: error
   type(structure_type) :: mol
   type(csr_list), allocatable :: list, full
   type(distance_screening) :: screen
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   logical :: egrad, qgrad, json, exist, numeric_hessian, analytic_hessian
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: hess(:), press(:, :, :, :), hessian(:, :)
   type(mchrg_hessian), allocatable :: hesslist
   real(wp), allocatable :: qvec(:)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: charge
   real(wp), allocatable :: efield(:)
   real(wp), allocatable :: cutoff
   integer, allocatable :: verbosity
   type(timer_type) :: timer

   call timer%push("total")

   call get_arguments(input, model_id, input_format, egrad, qgrad, &
      & numeric_hessian, analytic_hessian, charge, efield, json, solver_input, &
      & cutoff, verbosity, error)
   call check_error(error)

   call new_mchrg_solver(solver, solver_input, error)
   call check_error(error)

   if (input == "-") then
      if (.not. allocated(input_format)) input_format = filetype%xyz
      call read_structure(mol, input_unit, input_format, error)
   else
      call read_structure(mol, input, error, input_format)
   end if
   call check_error(error)

   if (analytic_hessian .and. allocated(cutoff) .and. any(mol%periodic)) then
      call fatal_error(error, "Analytical Hessian on a neighbour list is not "//&
         & "available for periodic systems.")
      call check_error(error)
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
            write(output_unit, "(a,/)") &
               "[Info] Molecular charge read from '"//chargeinput//"'"
         else
            write(output_unit, "(a,/)") &
               "[Warn] Could not read molecular charge from '"//chargeinput//"'"
         end if
         close(unit)
      end if
   end if

   ! The cutoff is only set if the neighbour list representation is requested
   if (allocated(cutoff)) then
      call timer%push("nlist")
      allocate(list)
      ! The charge derivatives need the complete rows of the neighbour list, the
      ! Wigner-Seitz cell keeps the images of a pair beyond the cutoff
      if (any(mol%periodic)) then
         call new_csr_list(list, screen, mol, error, cache%wsc, cutoff, &
            & complete=qgrad)
         call check_error(error)
         call sort_neighborlist(list, cache%wsc)
      else
         call new_csr_list(list, screen, mol, error, cutoff=cutoff, complete=qgrad)
         call check_error(error)
         call sort_neighborlist(list)
      end if
      ! The analytical Hessian keeps its pair arrays on the half list and
      ! walks the complete rows of a second, sorted complete list
      if (analytic_hessian .and. .not. qgrad) then
         allocate(full)
         call new_csr_list(full, screen, mol, error, cutoff=cutoff, complete=.true.)
         call check_error(error)
         call sort_neighborlist(full)
      end if
      call timer%pop
      if (verbosity > 1) then
         write(output_unit, "(a, 1x, a)") "Neighbour list generation time :", &
            & format_time(timer%get("nlist"))
      end if
   end if

   call timer%push("model_setup")
   if (model_id == mchrg_model%eeq2019) then
      call new_eeq2019_model(mol, model, error)
   else if (model_id == mchrg_model%eeqbc2025) then
      call new_eeqbc2025_model(mol, model, error)
   else
      call fatal_error(error, "Invalid model was chosen.")
   end if
   call check_error(error)

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans, error)
   call check_error(error)
   call timer%pop

   call write_ascii_model(output_unit, mol, model, verbosity, timer%get("model_setup"))

   allocate(energy(mol%nat), qvec(mol%nat))
   energy(:) = 0.0_wp
   qvec(:) = 0.0_wp

   if (egrad .or. numeric_hessian) then
      allocate(gradient(3, mol%nat), sigma(3, 3))
      gradient(:, :) = 0.0_wp
      sigma(:, :) = 0.0_wp
   end if

   if (qgrad) then
      allocate(dqdL(3, 3, mol%nat), source=0.0_wp)
      ! The position derivatives stay in the cache with the neighbour list
      if (.not. allocated(list)) allocate(dqdr(3, mol%nat, mol%nat), source=0.0_wp)
   end if

   call timer%push("update")
   call model%update(mol, error, cache, trans, qcp=qgrad .or. analytic_hessian, &
      & list=list)
   call check_error(error)
   call timer%pop
   if (verbosity > 1) then
      write(output_unit, "(a, 1x, a)") "Get coordination number time : ", &
         & format_time(timer%get("update"))
   end if

   if (numeric_hessian) then
      allocate(hess(3 * mol%nat * (3 * mol%nat + 1) / 2), press(3, 3, 3, 3))
      call timer%push("numhess")
      call model%get_numhess(mol, solver, cache, error, qvec, energy, gradient, sigma, &
         & hess, press, list=list, unit=output_unit, verbosity=verbosity)
      call check_error(error)
      call timer%pop
      if (verbosity > 1) then
         write(output_unit, "(a, 1x, a)") "Get numerical Hessian time : ", &
            & format_time(timer%get("numhess"))
      end if
   else
      call model%solve(mol, solver, cache, error, energy=energy, qvec=qvec, list=list, &
         & efield=efield, verbosity=verbosity, unit=output_unit)
      call check_error(error)
   end if

   if (analytic_hessian) then
      allocate(press(3, 3, 3, 3), source=0.0_wp)
      call timer%push("hess")
      if (allocated(full)) then
         ! The blocks are formed on the half list of the update
         allocate(hesslist)
         call model%get_electrostatic_hessian(mol, solver, cache, error, hesslist, &
            & full, elst=press, half=list, gradient=gradient, sigma=sigma, &
            & unit=output_unit, verbosity=verbosity)
      else if (allocated(list)) then
         allocate(hesslist)
         call model%get_electrostatic_hessian(mol, solver, cache, error, hesslist, &
            & list, elst=press, gradient=gradient, sigma=sigma, unit=output_unit, &
            & verbosity=verbosity)
      else
         allocate(hessian(3 * mol%nat, 3 * mol%nat), source=0.0_wp)
         call model%get_electrostatic_hessian(mol, solver, cache, error, hessian, &
            & press, gradient=gradient, sigma=sigma, unit=output_unit, &
            & verbosity=verbosity)
      end if
      call check_error(error)
      call timer%pop
      if (verbosity > 1) then
         write(output_unit, "(a, 1x, a)") "Get analytical Hessian time : ", &
            & format_time(timer%get("hess"))
      end if

      ! Symmetric part in packed lower-triangle storage for the output
      if (allocated(hessian)) then
         allocate(hess(3 * mol%nat * (3 * mol%nat + 1) / 2))
         do idx = 1, 3 * mol%nat
            do jdx = 1, idx
               hess(hess_index(idx, jdx)) = 0.5_wp &
                  & * (hessian(idx, jdx) + hessian(jdx, idx))
            end do
         end do
      end if
   else if (egrad .and. .not. numeric_hessian) then
      call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma, &
         & list, output_unit, verbosity)
      call check_error(error)
   end if

   if (qgrad) then
      call model%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, &
         & dqdL=dqdL, list=list, unit=output_unit, verbosity=verbosity)
      call check_error(error)
   end if

   call write_ascii_properties(output_unit, mol, model, cache%cn, qvec)
   call timer%push("output")
   call write_ascii_results(output_unit, mol, energy, gradient, sigma, dqdr, dqdL, &
      & hess, press, cache, hesslist, list)
   call timer%pop
   if (verbosity > 1) then
      write(output_unit, "(a, 1x, a)") "Output time : ", &
         & format_time(timer%get("output"))
   end if

   call timer%pop
   if (verbosity > 1) then
      write(output_unit, "(a, 1x, a)") "Total execution time : ", &
         & format_time(timer%get("total"))
   end if

   if (json) then
      open(file=json_output, newunit=unit)
      call json_results(unit, "  ", energy=sum(energy), gradient=gradient, dqdr=dqdr, &
         & dqdL=dqdL, charges=qvec, cn=cache%cn, cache=cache, list=list)
      close(unit)
      write(output_unit, "(a)") &
         "[Info] JSON dump of results written to '"//json_output//"'"
   end if


contains


!> Print the message of an error and stop the program
subroutine check_error(error)

   !> Error handling
   type(error_type), allocatable, intent(in) :: error

   if (allocated(error)) then
      write(error_unit, "(a)") error%message
      error stop
   end if

end subroutine check_error


!> Print the command line help
subroutine help(unit)

   !> Unit for output
   integer, intent(in) :: unit

   write(unit, "(a, *(1x, a))") &
      "Usage: "//prog_name//" [options] <input>"

   write(unit, "(a)") &
      "", &
      "Electronegativity equilibration model for atomic charges and", &
      "higher multipole moments", &
      ""

   write(unit, "(2x, a, t45, a)") &
      "-m, -model, --model <model>", "Choose the charge model (eeq or eeqbc)", &
      "-i, -input, --input <format>", "Hint for the format of the input file", &
      "-c, -charge, --charge <value>", "Provide the molecular charge", &
      "-e, -efield, --efield <x>,<y>,<z>", &
      & "Provide the external electric field in atomic units", &
      "-solver, --solver <type>", &
      & "Provide the partial charge solver: 'cg' or 'direct' (default, cg with nlist)", &
      "-it, -maxiter, --maxiter <int>", "Provide the maximal number of CG iterations", &
      "-acc, --acc <real>", &
      & "Factor scaling the CG residual tolerance of 1.0e-12 (default: 1.0)", &
      "-tol, -tolerance, --tolerance <real>", &
      & "Absolute CG residual tolerance, not compatible with --acc", &
      "-invtol, --invtol <real>", &
      & "Tolerance of the inverse on the neighbour list (default: 1.0e-11)", &
      "-list, -nlist, --nlist", &
      & "Use the sparse neighbour list with the cg solver (eeqbc only)", &
      "-cut, -cutoff, --cutoff <real>", &
      & "Neighbour list cutoff in Bohr (default: 29.0,", &
      "", "33.0 with charge gradient or Hessian)", &
      "-g, -eg, -grad, --grad, -egrad, --egrad", &
      & "Evaluate molecular energy gradient and virial.", &
      "-qg, -qgrad, --qgrad", "Evaluate molecular charge gradient and virial.", &
      "-hess, --hess", &
      & "Evaluate analytical Hessian (periodic only without neighbour list).", &
      "-numhess, --numhess", &
      & "Evaluate semi-numerical Hessian and pressure tensor.", &
      "-v, -verbose, --verbose", "Show more", &
      "-s, -silent, --silent", "Show less", &
      "-j, -json, --json", &
      & "Provide output in JSON format to the file 'multicharge.json'", &
      "-version, --version", "Print program version and exit", &
      "-h, -help, --help", "Show this help message"

   write(unit, "(a)")

end subroutine help


!> Print the program version
subroutine version(unit)

   !> Unit for output
   integer, intent(in) :: unit
   character(len=:), allocatable :: version_string

   call get_multicharge_version(string=version_string)
   write(unit, "(a, *(1x, a))") &
      & prog_name, "version", version_string

end subroutine version


!> Read the command line arguments
subroutine get_arguments(input, model_id, input_format, egrad, qgrad, &
   & numeric_hessian, analytic_hessian, charge, efield, json, solver_input, &
   & cutoff, verbosity, error)

   !> Input file name
   character(len=:), allocatable, intent(out) :: input

   !> ID of choosen model type
   integer, intent(out) :: model_id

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

   !> Solver input configuration
   class(mchrg_solver_input), allocatable, intent(out) :: solver_input

   !> Neighbour list cutoff, only allocated if the neighbour list is requested
   real(wp), allocatable, intent(out) :: cutoff

   !> Verbosity level
   integer, allocatable, intent(out) :: verbosity

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Default neighbour list cutoff
   real(wp), parameter :: cutoff_def = 29.0_wp

   !> Default neighbour list cutoff for the response of the charges
   real(wp), parameter :: cutoff_response_def = 33.0_wp

   integer :: iarg, narg, iostat
   logical :: use_nlist
   character(len=:), allocatable :: arg, solver_name
   integer, allocatable :: maxiter
   real(wp), allocatable :: accuracy, tol, invtol

   model_id = mchrg_model%eeq2019
   egrad = .false.
   qgrad = .false.
   numeric_hessian = .false.
   analytic_hessian = .false.
   json = .false.
   use_nlist = .false.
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
            call move_alloc(arg, input)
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
         if (allocated(charge)) then
            call fatal_error(error, "Cannot use multiple charges")
            exit
         end if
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
      case("-g", "-eg", "-grad", "--grad", "-egrad", "--egrad")
         egrad = .true.
      case("-qg", "-qgrad", "--qgrad")
         qgrad = .true.
      case("-hess", "--hess")
         analytic_hessian = .true.
      case("-numhess", "--numhess")
         numeric_hessian = .true.
      case("-e", "-efield", "--efield")
         if (.not. allocated(efield)) allocate(efield(3))
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for electric field")
            exit
         end if
         read(arg, *, iostat=iostat) efield
         if (iostat /= 0) then
            call fatal_error(error, "Invalid electric field value")
            exit
         end if
      case("-j", "-json", "--json")
         json = .true.
      case("-solver", "--solver")
         if (allocated(solver_name)) then
            call fatal_error(error, "Cannot use multiple solvers")
            exit
         end if
         iarg = iarg + 1
         call get_argument(iarg, solver_name)
         if (.not. allocated(solver_name)) then
            call fatal_error(error, "Missing argument for solver")
            exit
         end if
         select case(solver_name)
         case("direct", "DIRECT")
            allocate(direct_input :: solver_input)
         case("cg", "CG")
            allocate(cg_input :: solver_input)
         case default
            call fatal_error(error, "Invalid solver '"//solver_name//"'")
            exit
         end select
      case("-it", "-maxiter", "--maxiter")
         if (.not. allocated(maxiter)) allocate(maxiter)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for maximal number of iterations")
            exit
         end if
         read(arg, *, iostat=iostat) maxiter
         if (iostat /= 0 .or. maxiter <= 0) then
            call fatal_error(error, "Invalid maximal number of iterations")
            exit
         end if
      case("-acc", "--acc")
         if (.not. allocated(accuracy)) allocate(accuracy)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for accuracy")
            exit
         end if
         read(arg, *, iostat=iostat) accuracy
         if (iostat /= 0 .or. .not. accuracy > 0.0_wp) then
            call fatal_error(error, "Invalid accuracy")
            exit
         end if
      case("-tol", "-tolerance", "--tolerance")
         if (.not. allocated(tol)) allocate(tol)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for tolerance")
            exit
         end if
         read(arg, *, iostat=iostat) tol
         if (iostat /= 0 .or. .not. tol > 0.0_wp) then
            call fatal_error(error, "Invalid tolerance")
            exit
         end if
      case("-invtol", "--invtol")
         if (.not. allocated(invtol)) allocate(invtol)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for tolerance of the inverse")
            exit
         end if
         read(arg, *, iostat=iostat) invtol
         if (iostat /= 0 .or. .not. invtol > 0.0_wp) then
            call fatal_error(error, "Invalid tolerance of the inverse")
            exit
         end if
      case("-nlist", "-list", "--nlist")
         use_nlist = .true.
      case("-cut", "-cutoff", "--cutoff")
         if (.not. allocated(cutoff)) allocate(cutoff)
         iarg = iarg + 1
         call get_argument(iarg, arg)
         if (.not. allocated(arg)) then
            call fatal_error(error, "Missing argument for neighbour list cutoff")
            exit
         end if
         read(arg, *, iostat=iostat) cutoff
         if (iostat /= 0 .or. .not. cutoff > 0.0_wp) then
            call fatal_error(error, "Invalid neighbour list cutoff")
            exit
         end if
      end select
   end do
   if (allocated(error)) return

   if (numeric_hessian .and. analytic_hessian) then
      call fatal_error(error, "Numerical and analytical Hessian cannot be combined.")
      return
   end if
   if (numeric_hessian .and. qgrad) then
      call fatal_error(error, "Numerical Hessian and charge gradient cannot be "//&
         & "combined.")
      return
   end if
   if (numeric_hessian .and. allocated(efield)) then
      call fatal_error(error, "Numerical Hessian is not available with an "//&
         & "external electric field.")
      return
   end if
   if (allocated(tol) .and. allocated(accuracy)) then
      call fatal_error(error, "Tolerance and accuracy cannot be combined.")
      return
   end if

   if (allocated(cutoff) .and. .not. use_nlist) then
      call fatal_error(error, "Neighbour list cutoff can only be used "//&
         & "together with the neighbour list.")
      return
   end if
   if (use_nlist .and. .not. allocated(cutoff)) then
      cutoff = merge(cutoff_response_def, cutoff_def, qgrad .or. analytic_hessian)
   end if

   ! Default solver is direct, the neighbour list requires the cg solver
   if (.not. allocated(solver_input)) then
      if (use_nlist) then
         allocate(cg_input :: solver_input)
      else
         allocate(direct_input :: solver_input)
      end if
   end if

   if (allocated(verbosity)) solver_input%verbosity = verbosity

   select type (solver_input)
   type is (cg_input)
      if (allocated(maxiter)) then
         solver_input%cgmiter = maxiter
      end if
      if (allocated(accuracy)) then
         solver_input%accuracy = accuracy
      end if
      if (allocated(tol)) then
         solver_input%cgtol = tol
      end if
      if (allocated(invtol)) then
         solver_input%invtol = invtol
      end if
   type is (direct_input)
      if (use_nlist) then
         call fatal_error(error, &
            & "The neighbour list can only be used with the cg solver.")
         return
      end if
      if (allocated(maxiter) .or. allocated(accuracy) .or. allocated(tol) &
         & .or. allocated(invtol)) then
         call fatal_error(error, "Maximal number of iterations, accuracy, and "//&
            & "tolerance can only be used with the cg solver.")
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
