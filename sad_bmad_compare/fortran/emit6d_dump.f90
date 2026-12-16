!+
! Program emit6d_dump <lattice.bmad> [fringe|steps] [rf]
! Emittances from emit_6d (include_opening_angle = F, to compare with SAD Emittance[]) and,
! without RF, from radiation_integrals.
! "fringe": the bend edges are linear field ramps of length 12*fint*hgap (rad_int_bend_fringe_ramp).
! "steps":  the ramps are SAD's two steps (rad_int_bend_fringe_sad_steps) instead of linear.
! "rf":     keep the RF on (6D closed orbit with radiation damping). Otherwise the RF is turned off
!           and the closed orbit is the 4D on-momentum one.
!-
program emit6d_dump
use bmad
use rad_6d_mod
use rad_int_common, only: rad_int_bend_fringe_ramp, rad_int_bend_fringe_sad_steps
implicit none
type (lat_struct), target :: lat
type (coord_struct), allocatable :: orb(:)
type (normal_modes_struct) mode, mri
type (rad_int_all_ele_struct) ri
real(rp) sigma_mat(6,6)
character(200) lat_file, arg
logical rf_on
integer i, status
!
call get_command_argument(1, lat_file)
rf_on = .false.
do i = 2, command_argument_count()
  call get_command_argument(i, arg)
  if (arg == 'fringe') rad_int_bend_fringe_ramp = .true.
  if (arg == 'steps') then
    rad_int_bend_fringe_ramp = .true.
    rad_int_bend_fringe_sad_steps = .true.
  endif
  if (arg == 'rf') rf_on = .true.
enddo
call bmad_parser (lat_file, lat)
if (.not. rf_on) then
  do i = 1, lat%n_ele_max
    if (lat%ele(i)%key == rfcavity$) lat%ele(i)%is_on = .false.
  enddo
  call lattice_bookkeeper (lat)
endif

print '(a, 3l2)', 'bend fringe ramps, SAD steps, RF on:', rad_int_bend_fringe_ramp, rad_int_bend_fringe_sad_steps, rf_on
call emit_6d (lat%ele(0), .false., mode, sigma_mat, rad_int_by_ele = ri)
print '(a)', 'emit_6d (no opening angle):'
print '(a, f12.6)',   '  U0 [MeV]:          ', mode%e_loss * 1e-6
print '(a, 3f10.5)',  '  J_a, J_b, J_z:     ', mode%a%j_damp, mode%b%j_damp, mode%z%j_damp
print '(a, es12.5)',  '  sigma_E/E:         ', mode%sigE_E
print '(a, 3es12.5)', '  emit_a, b, z [m]:  ', mode%a%emittance_no_vert, mode%b%emittance_no_vert, mode%z%emittance_no_vert
print '(a, 4es12.4)', '  I0..I3 (by ele):   ', mode%synch_int(0:3)

if (.not. rf_on) then
  call twiss_and_track (lat, orb, status)
  if (status /= ok$) stop 'closed orbit/twiss failed'
  call radiation_integrals (lat, orb, mri)
  print '(a)', 'radiation_integrals:'
  print '(a, f12.6)',   '  U0 [MeV]:          ', mri%e_loss * 1e-6
  print '(a, 3f10.5)',  '  J_a, J_b, J_z:     ', mri%a%j_damp, mri%b%j_damp, mri%z%j_damp
  print '(a, es12.5)',  '  sigma_E/E:         ', mri%sigE_E
  print '(a, 2es12.5)', '  emit_a, b [m]:     ', mri%a%emittance_no_vert, mri%b%emittance_no_vert
  print '(a, 4es12.4)', '  I0..I3:            ', mri%synch_int(0:3)
endif
end program
