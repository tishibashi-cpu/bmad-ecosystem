!+
! Program rad_int_dump <lattice.bmad> <out.txt> [fringe|steps]
! Writes, for each tracking element of branch 0, the closed-orbit radiation integrals
! i0 (= integral of gamma*g ds) and i2 (= integral of g^2 ds), with the element name and s at its exit.
! RF is turned off so the closed orbit is the 4D on-momentum one, as in the SAD comparison.
! With the third argument "fringe", the bend edges are linear field ramps of length 12*fint*hgap
! (rad_int_bend_fringe_ramp); with "steps", they are SAD's two-step ramps (rad_int_bend_fringe_sad_steps). Prints U0, damping partition numbers, energy spread and emittances.
!-
program rad_int_dump
use bmad
use rad_int_common, only: rad_int_bend_fringe_ramp, rad_int_bend_fringe_sad_steps
implicit none
type (lat_struct), target :: lat
type (coord_struct), allocatable :: orb(:)
type (normal_modes_struct) modes
type (rad_int_all_ele_struct) ri
type (ele_struct), pointer :: ele
character(200) lat_file, out_file, opt
integer i, status
!
call get_command_argument(1, lat_file)
call get_command_argument(2, out_file)
call get_command_argument(3, opt)
rad_int_bend_fringe_ramp = (opt == 'fringe' .or. opt == 'steps')
rad_int_bend_fringe_sad_steps = (opt == 'steps')
call bmad_parser (lat_file, lat)
do i = 1, lat%n_ele_max
  if (lat%ele(i)%key == rfcavity$) lat%ele(i)%is_on = .false.
enddo
call lattice_bookkeeper (lat)
call twiss_and_track (lat, orb, status)
if (status /= ok$) stop 'closed orbit/twiss failed'
call radiation_integrals (lat, orb, modes, rad_int_by_ele = ri)
print '(a, l2)',      'bend fringe ramps:  ', rad_int_bend_fringe_ramp
print '(a, f12.6)',   'U0 [MeV]:          ', modes%e_loss * 1e-6
print '(a, 3f10.5)',  'J_a, J_b, J_z:     ', modes%a%j_damp, modes%b%j_damp, modes%z%j_damp
print '(a, es12.5)',  'sigma_E/E:         ', modes%sigE_E
print '(a, 2es12.5)', 'emit_a, emit_b [m]:', modes%a%emittance, modes%b%emittance
! emit_b above includes the vertical opening angle of the photons (13/55 I6b). SAD Emittance[] and
! emit_6d (include_opening_angle = F) do not, so compare with the value without it:
print '(a, 2es12.5)', 'without opening angle:', modes%a%emittance_no_vert, modes%b%emittance_no_vert
print '(a, 6es12.4)', 'I1..I5a:           ', modes%synch_int(1:3), modes%a%synch_int(4), modes%a%synch_int(5)
open (1, file = out_file)
write (1, '(a, es22.14, a, es22.14)') '# gamma = ', lat%ele(0)%value(e_tot$)/mass_of(lat%param%particle), '  i2_ring = ', modes%synch_int(2)
write (1, '(a)') '# ix name s i0 i2'
do i = 1, lat%n_ele_track
  ele => lat%ele(i)
  write (1, '(i6, 1x, a, 3es22.14)') i, trim(ele%name), ele%s, ri%branch(0)%ele(i)%i0, ri%branch(0)%ele(i)%i2
enddo
close (1)
end program
