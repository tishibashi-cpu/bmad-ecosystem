!+
! Program qex_dump <lattice.bmad> <regions.txt> <out.txt> [fringe|steps] [end]
!
! Quantum excitation (stochastic) matrices of regions of a ring, for comparison with SAD
! (OneTurnExcitation of Emittance[Region->{a,b}]).
! The RF is kept on and the closed orbit is the 6D one with radiation damping, as in emit_6d.
! For every tracking element the stochastic matrix at its exit (rad1_damp_and_stoc_mats, without the
! opening angle) is transported back to the start of the ring with the inverse of the transfer
! matrix from the start to the exit of the element, and summed over the elements whose center is
! in the region.
!
! regions.txt: one line per region with s_start and s_end (other columns are ignored).
! out.txt:     s_start s_end D0(1:6,1:6) (row by row) for each region.
! [5th argument "end"]: the matrices are transported to the end of the ring instead of the start.
! The header has the one-turn transfer matrix without damping (# M, row by row).
! "fringe":    bend edges as linear field ramps (rad_int_bend_fringe_ramp).
! "steps":     bend edges as SAD's two-step ramps (rad_int_bend_fringe_sad_steps).
!-
program qex_dump
use bmad
use rad_6d_mod
use rad_int_common, only: rad_int_bend_fringe_ramp, rad_int_bend_fringe_sad_steps
implicit none
type (lat_struct), target :: lat
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele
type (coord_struct), allocatable :: orb(:)
type (rad_map_struct) rm
type (normal_modes_struct) mode
real(rp) sigma_mat(6,6), m(6,6), mi(6,6), d0(6,6), tol, sc
real(rp), allocatable :: s1(:), s2(:), dsum(:,:,:)
character(400) lat_file, reg_file, out_file, opt, line, opt2
integer i, j, nr, ios
logical err
!
call get_command_argument(1, lat_file)
call get_command_argument(2, reg_file)
call get_command_argument(3, out_file)
call get_command_argument(4, opt)
call get_command_argument(5, opt2)
rad_int_bend_fringe_ramp = (opt == 'fringe' .or. opt == 'steps')
rad_int_bend_fringe_sad_steps = (opt == 'steps')

! Regions

open (1, file = reg_file)
nr = 0
do
  read (1, '(a)', iostat = ios) line
  if (ios /= 0) exit
  if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
  nr = nr + 1
enddo
allocate (s1(nr), s2(nr), dsum(6,6,nr))
rewind (1)
i = 0
do
  read (1, '(a)', iostat = ios) line
  if (ios /= 0) exit
  if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
  i = i + 1
  read (line, *) s1(i), s2(i)
enddo
close (1)
dsum = 0

call bmad_parser (lat_file, lat)
branch => lat%branch(0)

! emit_6d for reference (also sets up the lattice).

call emit_6d (lat%ele(0), .false., mode, sigma_mat)
print '(a, 3es14.6)', 'emit_6d emit a, b, z:', mode%a%emittance_no_vert, mode%b%emittance_no_vert, mode%z%emittance_no_vert
print '(a, 3es14.6)', 'alpha_damp a, b, z:  ', mode%a%alpha_damp, mode%b%alpha_damp, mode%z%alpha_damp

! 6D closed orbit with damping, and transfer matrices about it (as in rad_damp_and_stoc_mats).

bmad_com%radiation_damping_on = .true.
bmad_com%radiation_fluctuations_on = .false.
call closed_orbit_calc (lat, orb, 6, +1, 0, err)
if (err) stop 'closed orbit failed'
bmad_com%radiation_damping_on = .false.
call lat_make_mat6 (lat, -1, orb, 0, err)

tol = 1d-4 / branch%param%total_length
call mat_make_unit (m)
do i = 1, branch%n_ele_track
  ele => branch%ele(i)
  m = matmul(ele%mat6, m)
  call rad1_damp_and_stoc_mats (ele, .false., orb(i-1), orb(i), rm, tol * branch%param%g2_integral, &
                    tol * branch%param%g3_integral, err, bend_fringe_ramp = rad_int_bend_fringe_ramp)
  if (err) stop 'rad1_damp_and_stoc_mats failed'
  if (all(rm%stoc_mat == 0)) cycle
  call mat_inverse (m, mi)
  d0 = matmul(matmul(mi, rm%stoc_mat), transpose(mi))
  sc = 0.5_rp * (ele%s_start + ele%s)
  do j = 1, nr
    if (sc >= s1(j) .and. sc < s2(j)) then
      dsum(:,:,j) = dsum(:,:,j) + d0
      exit
    endif
  enddo
enddo

if (opt2 == 'end') then
  do j = 1, nr
    dsum(:,:,j) = matmul(matmul(m, dsum(:,:,j)), transpose(m))
  enddo
endif

open (2, file = out_file)
write (2, '(a, 3es24.15)') '# alpha_damp ', mode%a%alpha_damp, mode%b%alpha_damp, mode%z%alpha_damp
write (2, '(a, 3es24.15)') '# emit_6d    ', mode%a%emittance_no_vert, mode%b%emittance_no_vert, mode%z%emittance_no_vert
write (2, '(a, 36es24.15)') '# M ', transpose(m)
do j = 1, nr
  write (2, '(2f20.10, 36es24.15)') s1(j), s2(j), transpose(dsum(:,:,j))
enddo
close (2)
end program
