!+
! Program rad_int_dump <lattice.bmad> <out.txt>
! Writes, for each tracking element of branch 0, the closed-orbit radiation integrals
! i0 (= integral of gamma*g ds) and i2 (= integral of g^2 ds), with the element name and s at its exit.
! RF is turned off so the closed orbit is the 4D on-momentum one, as in the SAD comparison.
!-
program rad_int_dump
use bmad
implicit none
type (lat_struct), target :: lat
type (coord_struct), allocatable :: orb(:)
type (normal_modes_struct) modes
type (rad_int_all_ele_struct) ri
type (ele_struct), pointer :: ele
character(200) lat_file, out_file
integer i, status
!
call get_command_argument(1, lat_file)
call get_command_argument(2, out_file)
call bmad_parser (lat_file, lat)
do i = 1, lat%n_ele_max
  if (lat%ele(i)%key == rfcavity$) lat%ele(i)%is_on = .false.
enddo
call lattice_bookkeeper (lat)
call twiss_and_track (lat, orb, status)
if (status /= ok$) stop 'closed orbit/twiss failed'
call radiation_integrals (lat, orb, modes, rad_int_by_ele = ri)
open (1, file = out_file)
write (1, '(a, es22.14, a, es22.14)') '# gamma = ', lat%ele(0)%value(e_tot$)/mass_of(lat%param%particle), '  i2_ring = ', modes%synch_int(2)
write (1, '(a)') '# ix name s i0 i2'
do i = 1, lat%n_ele_track
  ele => lat%ele(i)
  write (1, '(i6, 1x, a, 3es22.14)') i, trim(ele%name), ele%s, ri%branch(0)%ele(i)%i0, ri%branch(0)%ele(i)%i2
enddo
close (1)
end program
