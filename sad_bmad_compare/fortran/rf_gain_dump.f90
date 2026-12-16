!+
! Program rf_gain_dump <lattice.bmad> [fringe]
! z, pz and energy gain at every RF cavity on the 6D closed orbit with radiation damping
! (for comparison with sad/rf_gain_dump.sad), the sum of the fshift time patches
! made by sad_to_bmad, and the emittances from emit_6d (no opening angle).
! "fringe": the bend edges are linear field ramps of length 12*fint*hgap (rad_int_bend_fringe_ramp),
!           both in the tracking with radiation and in emit_6d.
!-
program rf_gain_dump
use bmad
use rad_6d_mod
use rad_int_common, only: rad_int_bend_fringe_ramp
implicit none
type (lat_struct), target :: lat
type (coord_struct), allocatable :: orb(:)
type (normal_modes_struct) mode
real(rp) sigma_mat(6,6), tsum
integer i
character(200) lat_file, arg
logical err
!
call get_command_argument(1, lat_file)
call get_command_argument(2, arg)
rad_int_bend_fringe_ramp = (arg == 'fringe')
call bmad_parser(lat_file, lat)

tsum = 0
do i = 1, lat%n_ele_track
  if (lat%ele(i)%key == patch$ .and. index(lat%ele(i)%name, '_PATCH') /= 0) tsum = tsum + lat%ele(i)%value(t_offset$)
enddo
print '(a, f10.4, a, es14.6)', 'sum of the fshift time patches [mm]:', tsum*c_light*1e3, &
                               '  equivalent fshift:', -tsum*c_light/lat%param%total_length

bmad_com%radiation_damping_on = .true.
call closed_orbit_calc (lat, orb, 6, +1, 0, err)
if (err) stop 'closed orbit failed'
print '(a)', '   name          s [m]          z            pz        gain [eV]'
do i = 1, lat%n_ele_track
  if (lat%ele(i)%key /= rfcavity$) cycle
  print '(a, a10, f12.4, 2es16.7, f12.1)', 'C ', lat%ele(i)%name, lat%ele(i)%s, orb(i-1)%vec(5), orb(i-1)%vec(6), &
        (orb(i)%vec(6)-orb(i-1)%vec(6)) * lat%ele(0)%value(p0c$)
enddo
print '(a, 2es16.7)', 'start of the lattice z, pz:', orb(0)%vec(5), orb(0)%vec(6)

bmad_com%radiation_damping_on = .false.
call emit_6d (lat%ele(0), .false., mode, sigma_mat)
print '(a, f12.6)',   'U0 [MeV]:          ', mode%e_loss * 1e-6
print '(a, es12.5)',  'sigma_E/E:         ', mode%sigE_E
print '(a, 3es12.5)', 'emit_a, b, z [m]:  ', mode%a%emittance_no_vert, mode%b%emittance_no_vert, mode%z%emittance_no_vert
end program
