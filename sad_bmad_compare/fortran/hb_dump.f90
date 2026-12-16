!+
! Program hb_dump <lattice.bmad> <out.txt> [fringe]
!
! Transfer matrices from the start of the ring to the entrance of each element, about the 6D closed
! orbit with radiation damping (as in emit_6d), for elements within 3.5 m of the ring ends and in
! 1500 m < s < 1520 m. For comparison of the normal-mode dispersion (H_b) with SAD
! (TransferMatrices of Emittance[Matrix->True]).
! Each line: index s_start name key length M(1:6,1:6) (row by row) D0(1:6,1:6), where D0 is the
! stochastic matrix of the element (without opening angle) transported to the start of the ring.
! The header has the one-turn transfer matrix (# M).
!-
program hb_dump
use bmad
use rad_6d_mod
use rad_int_common, only: rad_int_bend_fringe_ramp
implicit none
type (lat_struct), target :: lat
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele
type (coord_struct), allocatable :: orb(:)
type (rad_map_struct) rm
type (normal_modes_struct) mode
real(rp) sigma_mat(6,6), m(6,6), m_in(6,6), mi(6,6), d0(6,6), tol, ll
character(400) lat_file, out_file, opt
integer i
logical err, keep
!
call get_command_argument(1, lat_file)
call get_command_argument(2, out_file)
call get_command_argument(3, opt)
rad_int_bend_fringe_ramp = (opt == 'fringe')
call bmad_parser (lat_file, lat)
branch => lat%branch(0)
call emit_6d (lat%ele(0), .false., mode, sigma_mat)
bmad_com%radiation_damping_on = .true.
bmad_com%radiation_fluctuations_on = .false.
call closed_orbit_calc (lat, orb, 6, +1, 0, err)
if (err) stop 'closed orbit failed'
bmad_com%radiation_damping_on = .false.
call lat_make_mat6 (lat, -1, orb, 0, err)
open (2, file = out_file)
write (2, '(a, 3es24.15)') '# alpha_damp ', mode%a%alpha_damp, mode%b%alpha_damp, mode%z%alpha_damp
write (2, '(a, 3es24.15)') '# emit_6d    ', mode%a%emittance_no_vert, mode%b%emittance_no_vert, mode%z%emittance_no_vert
call mat_make_unit (m)
do i = 1, branch%n_ele_track
  m = matmul(branch%ele(i)%mat6, m)
enddo
write (2, '(a, 36es24.15)') '# M ', transpose(m)
call mat_make_unit (m)
ll = branch%param%total_length
tol = 1d-4 / ll
do i = 1, branch%n_ele_track
  ele => branch%ele(i)
  m_in = m
  m = matmul(ele%mat6, m)
  keep = (ele%s_start < 3.5_rp .or. ele%s_start > ll - 3.5_rp .or. (ele%s_start > 1500 .and. ele%s_start < 1520))
  if (.not. keep) cycle
  call rad1_damp_and_stoc_mats (ele, .false., orb(i-1), orb(i), rm, tol * branch%param%g2_integral, &
                    tol * branch%param%g3_integral, err, bend_fringe_ramp = rad_int_bend_fringe_ramp)
  call mat_inverse (m, mi)
  d0 = matmul(matmul(mi, rm%stoc_mat), transpose(mi))
  write (2, '(i6, f20.10, 1x, a, 1x, a, es20.10, 72es24.15)') i, ele%s_start, trim(ele%name), trim(key_name(ele%key)), &
                    ele%value(l$), transpose(m_in), transpose(d0)
enddo
end program
