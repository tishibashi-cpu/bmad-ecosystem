! +
! Program sad_to_bmad_postprocess
!
! Program to process a bmad lattice file after it has been created by the 
! sad_to_bmad.py script. 
!
! Syntax:
!   sad_to_bmad_postprocess <bmad-lattice-file> <calc_fshift_for> [geometric]
!
! <calc_fshift_for> is "ptc" or "bmad": which code is used to find the path length of the
! closed orbit (RF off) that the time patches in front of the RF cavities must make up.
!
! SAD applies fshift as a time shift proportional to the length of every element, so the
! z of the closed orbit drifts linearly with s and the RF phase seen by a cavity depends on
! where the cavity is. To reproduce this, the total time shift is distributed over the
! patches in proportion to the s distance from the previous patch, and the path length
! that the orbit gains in between (chicanes, wigglers, ...) is left in z.
! With the optional third argument "geometric", the old behaviour is kept: each patch puts
! z back to its value at the start of the lattice, so all cavities see the same z.
!-

program sad_to_bmad_postprocess

use bmad
use pointer_lattice, lat_ptc => lat, dpe => dp
use ptc_layout_mod

implicit none

type (lat_struct), target :: lat
type (coord_struct), allocatable :: orbit(:)
type (ele_struct), pointer :: ele

real(rp) f_shift, z_old, t_per_s, s_prev
real(rp), allocatable :: t_shift(:), s_patch(:)
logical, allocatable :: is_rf(:)

integer nn, i, ios, ix

logical fshift_found, geometric

character(40), allocatable :: name(:)
character(40) pname, calc_fshift_for, opt
character(100) lat_file
character(200) line

! Read in lattice file 

if (command_argument_count() /= 2 .and. command_argument_count() /= 3) then
  print *, 'Command line syntax:'
  print *, '  sad_to_bmad_postprocess <lattice-file-name> <calc_fshift_for> [geometric]'
  stop
endif

call get_command_argument (1, lat_file)
call get_command_argument (2, calc_fshift_for)
geometric = .false.
if (command_argument_count() == 3) then
  call get_command_argument (3, opt)
  geometric = (downcase(opt) == 'geometric')
endif
call bmad_parser (lat_file, lat)

calc_fshift_for = upcase(calc_fshift_for)

nn = 0
do i = 1, lat%n_ele_track
  ele => lat%ele(i)
  if (ele%key == patch$) nn = nn + 1
enddo

allocate (name(nn))
allocate (t_shift(nn))
allocate (s_patch(nn))

!-------------
! PTC way
! Note: find_time_patch looks for rfcavities and assumes the patch is the element before the cavity.

if (calc_fshift_for == 'PTC') then
  call lat_to_ptc_layout (lat)
  call in_ptc_units() ! find_time_patch does not work with Bmad units
  call find_time_patch (lat%branch(0)%ptc%m_t_layout, DEFAULT, 1d40)

  nn = 0
  do i = 1, lat%n_ele_track
    ele => lat%ele(i)
    if (ele%key == patch$) then
!      print '(a, i6, 2x, a20, i2, 2es13.4)', 'Patch:', i, ele%name, &
!                              ele%ptc_fibre%patch%time, ele%ptc_fibre%patch%a_t, ele%ptc_fibre%patch%b_t
      if (ele%ptc_fibre%patch%time /= 0) then
        nn = nn + 1
        name(nn) = downcase(ele%name)
        s_patch(nn) = ele%s
        t_shift(nn) = (ele%ptc_fibre%patch%a_t + ele%ptc_fibre%patch%b_t) / c_light
      endif

    elseif (ele%ptc_fibre%patch%time /= 0) then
      print '(a, i6, 2x, a20, i2, 2es13.4)', 'ERROR IN SAD_TO_BMAD_POSTPROCESS: ', &
                              i, ele%name, ele%ptc_fibre%patch%time, ele%ptc_fibre%patch%a_t, ele%ptc_fibre%patch%b_t
    endif
  enddo

!-------------
! Bmad way

else

  call set_on_off (rfcavity$, lat, off$)
  call reallocate_coord (orbit, lat)
  call twiss_and_track (lat, orbit)

  z_old = 0
  
  nn = 0
  do i = 1, lat%n_ele_track
    ele => lat%ele(i)
    if (ele%key /= patch$) cycle
    if (lat%ele(i-1)%key /= rfcavity$ .and. lat%ele(i+1)%key /= rfcavity$) cycle
    nn = nn + 1
    name(nn) = downcase(ele%name)
    s_patch(nn) = ele%s
    t_shift(nn) = (z_old - orbit(i)%vec(5)) / c_light
    z_old = orbit(i)%vec(5)
  enddo

  ! Last patch must time offset to the end of the cavity
  ix = lat%n_ele_track
  t_shift(nn) = t_shift(nn) + (z_old - orbit(ix)%vec(5)) / c_light

endif

!-------------
! Distribute the total time shift in proportion to s, as SAD's fshift does.
! The last patch also takes the part from its position to the end of the lattice.

if (.not. geometric .and. nn > 0) then
  ! Only the time patches made by sad_to_bmad.py (in front of the cavities and after the last one).
  ! With PTC, other patches (with offsets) can also show up in the list. They are left alone.
  allocate (is_rf(nn))
  do i = 1, nn
    is_rf(i) = (index(name(i), '_patch') /= 0)
  enddo
  if (.not. any(is_rf)) then
    print *, 'ERROR IN SAD_TO_BMAD_POSTPROCESS: NO RF TIME PATCHES FOUND.'
    call err_exit
  endif
  t_per_s = sum(t_shift(1:nn), mask = is_rf) / lat%param%total_length
  s_prev = 0
  do i = 1, nn
    if (.not. is_rf(i)) cycle
    t_shift(i) = t_per_s * (s_patch(i) - s_prev)
    s_prev = s_patch(i)
    ix = i
  enddo
  t_shift(ix) = t_shift(ix) + t_per_s * (lat%param%total_length - s_patch(ix))
  print '(a, es16.8)', 'Time shift distributed in proportion to s. Equivalent fshift: ', -t_per_s * c_light
endif

!-------------
! Create file with t_offset values

open (1, file = lat_file)
open (2, file = 'temp.temp')

do
  read (1, '(a)', iostat = ios) line
  if (ios /= 0) exit

  if (index(line, '! Will be replaced by sad_to_bmad_postprocess') /= 0) then
    ix = index(line, '=')
    pname = line(3:ix-1)
    do i = 1, nn
      if (name(i) == pname) exit
      if (i == nn) then
        print *, 'ERROR IN SAD_TO_BMAD_POSTPROCESS: CANNOT MATCH PATCH NAME: ', pname
        call err_exit
      endif
    enddo
    write (2, '(a, es16.8)') line(1:ix), t_shift(i)
    print '(i4, 2x, a, 2x, a20, es16.8)', i, 'Time Patch:', pname, t_shift(i)
  else
    write (2, '(a)') trim(line)    
  endif
enddo

close(1)
close(2)

! And now move temp file to lattice file

call system_command ('mv temp.temp ' // trim(lat_file))
print *, 'Sad_to_bmad_postprocess: Modified file: ', trim(lat_file)

end program
