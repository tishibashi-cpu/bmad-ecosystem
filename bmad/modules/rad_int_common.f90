!+
! Module rad_int_common
!-

module rad_int_common               

use multipole_mod
use attribute_mod, only: attribute_index

! The "cache" is for saving values for g, etc through an element to speed
! up the calculation.

integer, parameter :: no_cache$ = 0, cache_no_misalign$ = 2

type rad_int_track_point_struct
  real(rp) :: s_body = 0
  real(rp) :: mat6(6,6) = 0
  real(rp) :: vec0(6) = 0
  type (coord_struct) :: ref_orb_in = coord_struct()
  type (coord_struct) :: ref_orb_out = coord_struct()
  real(rp) :: g_x0 = 0, g_y0 = 0      ! Additional g factors for bends.
  real(rp) :: dgx_dx = 0, dgx_dy = 0  ! bending strength gradient
  real(rp) :: dgy_dx = 0, dgy_dy = 0  ! bending strength gradient
end type

! Note: The points may not be evenly spaced.

type rad_int_cache1_struct
  type (rad_int_track_point_struct), allocatable :: pt(:)   ! pt(0:n_pt)
  integer :: n_pt = -1              ! Upper bound of pt(0:n_pt)
  integer :: cache_type = no_cache$
end type

type rad_int_cache_struct
  type (rad_int_cache1_struct), allocatable :: c_ele(:)
  logical :: in_use = .false.
end type

type (rad_int_cache_struct), allocatable, target, save :: rad_int_cache_common(:)

! If True, radiation_integrals models the field at each bend edge as a linear ramp of length
! F1 = 12 * fint * hgap centered on the edge instead of a hard edge. See bend_fringe_ramp_info.

logical, save :: rad_int_bend_fringe_ramp = .false.

! If True (and rad_int_bend_fringe_ramp is True), the ramp is replaced by SAD's model for it: two steps
! of length F1/2 with the field 1/2 - 1/sqrt(12) and 1/2 + 1/sqrt(12) times the full field (rbl and rbh
! in SAD's tbend.f). The integrals of g, g^2 and g^3 over the ramp are the same as for the linear ramp,
! but I5 differs where the dispersion changes quickly (a few percent in a short wiggler pole).
! For comparison with SAD only. See bend_fringe_ramp_point.

logical, save :: rad_int_bend_fringe_sad_steps = .false.

!

type rad_int_info_struct
  type (branch_struct), pointer :: branch
  type (ele_struct), pointer :: ele
  type (coord_struct), pointer :: orbit(:)
  type (twiss_struct)  a, b
  type (rad_int_cache1_struct), pointer :: cache_ele ! pointer to cache in use
  real(rp) eta_a(4), eta_b(4)
  real(rp) g, g2          ! bending strength (1/bending_radius)
  real(rp) g_x, g_y       ! components in x-y plane
  real(rp) dg2_x, dg2_y
end type

contains

!-------------------------------------------------------------------------
!-------------------------------------------------------------------------
!-------------------------------------------------------------------------
!+
! Subroutine bend_fringe_ramp_info (branch, ix_ele, s_ent, s_ext, f1_ent, f1_ext, first_slice, last_slice, g_dip)
!
! Routine to get the field ramps used to model radiation from the fringe fields at the ends of a bend
! (used by synrad3d with sr3d_params%bend_fringe_radiation and by radiation_integrals
! with rad_int_bend_fringe_ramp).
!
! The bend field is modeled, for radiation only, as a linear ramp of length F1 centered on each edge:
! zero at F1/2 outside the edge and full at F1/2 inside. This is the model SAD uses (F1 parameter).
! F1 is taken from the Bmad fringe integral: F1 = 12 * fint * hgap (a linear ramp of length F1 has
! fint * hgap = F1 / 12). The tracking itself is not changed.
!
! No ramp is applied at an edge where:
!   - fint * hgap = 0, the bend has zero field, fringe_type = none, or fringe_at excludes that edge.
!   - The nearest element with non-zero length on the other side of the edge is also a bend.
!     The two fields are then taken as continuous (as SAD does).
!
! Input:
!   branch      -- branch_struct: Lattice branch.
!   ix_ele      -- integer: Index of the tracking element. May be a super_slave of a bend.
!
! Output:
!   s_ent, s_ext  -- real(rp): s-positions of the upstream and downstream edges of the bend (lord).
!   f1_ent        -- real(rp): Ramp length at the upstream edge. Zero if no ramp. 
!   f1_ext        -- real(rp): Ramp length at the downstream edge. Zero if no ramp.
!   first_slice   -- logical: True if branch%ele(ix_ele) contains the upstream edge.
!   last_slice    -- logical: True if branch%ele(ix_ele) contains the downstream edge.
!   g_dip(2)      -- real(rp): (gx, gy) of the dipole field of the bend in the laboratory frame.
!-

subroutine bend_fringe_ramp_info (branch, ix_ele, s_ent, s_ext, f1_ent, f1_ext, first_slice, last_slice, g_dip)

implicit none

type (branch_struct), target :: branch
type (ele_struct), pointer :: ele, lord, slave

real(rp) s_ent, s_ext, f1_ent, f1_ext, g_dip(2), g_mag, tilt
integer ix_ele, ix_first, ix_last, i, fa
logical first_slice, last_slice, ent_on, ext_on

!

f1_ent = 0;  f1_ext = 0
first_slice = .false.;  last_slice = .false.
g_dip = 0
s_ent = 0;  s_ext = 0

ele => branch%ele(ix_ele)
if (ele%key /= sbend$ .and. ele%key /= rbend$) return

lord => ele
ix_first = ix_ele
ix_last = ix_ele

if (ele%slave_status == super_slave$) then
  nullify(lord)
  do i = 1, ele%n_lord
    lord => pointer_to_lord(ele, i)
    if (lord%key == sbend$ .or. lord%key == rbend$) exit
    nullify(lord)
  enddo
  if (.not. associated(lord)) return
  slave => pointer_to_slave(lord, 1)
  ix_first = slave%ix_ele
  slave => pointer_to_slave(lord, lord%n_slave)
  ix_last = slave%ix_ele
endif

first_slice = (ix_ele == ix_first)
last_slice  = (ix_ele == ix_last)
s_ent = lord%s_start
s_ext = lord%s

g_mag = lord%value(g$) + lord%value(dg$)
if (g_mag == 0 .or. lord%value(l$) <= 0) return
if (nint(lord%value(fringe_type$)) == none$) return

tilt = lord%value(ref_tilt_tot$)
g_dip = g_mag * [cos(tilt), sin(tilt)]

! Upstream/downstream edges are the entrance/exit ends unless the element is reversed.

fa = nint(lord%value(fringe_at$))
if (lord%orientation == 1) then
  ent_on = (fa == entrance_end$ .or. fa == both_ends$)
  ext_on = (fa == exit_end$ .or. fa == both_ends$)
  f1_ent = 12 * abs(lord%value(fint$) * lord%value(hgap$))
  f1_ext = 12 * abs(lord%value(fintx$) * lord%value(hgapx$))
else
  ent_on = (fa == exit_end$ .or. fa == both_ends$)
  ext_on = (fa == entrance_end$ .or. fa == both_ends$)
  f1_ent = 12 * abs(lord%value(fintx$) * lord%value(hgapx$))
  f1_ext = 12 * abs(lord%value(fint$) * lord%value(hgap$))
endif

if (.not. ent_on) f1_ent = 0
if (.not. ext_on) f1_ext = 0
if (f1_ent > 0 .and. neighbor_is_bend(ix_first, -1)) f1_ent = 0
if (f1_ext > 0 .and. neighbor_is_bend(ix_last,  +1)) f1_ext = 0

! The inner halves of the ramps must fit inside the bend.

if ((f1_ent + f1_ext) / 2 > lord%value(l$)) then
  g_mag = 2 * lord%value(l$) / (f1_ent + f1_ext)
  f1_ent = f1_ent * g_mag
  f1_ext = f1_ext * g_mag
endif

!-------------------------------
contains

! Is the nearest element with non-zero length next to branch%ele(ix) in the given direction a bend?

function neighbor_is_bend (ix, dir) result (is_bend)

type (ele_struct), pointer :: ele2
integer ix, dir, j, n
logical is_bend

is_bend = .false.
j = ix
do n = 1, branch%n_ele_track
  j = j + dir
  if (j < 1 .or. j > branch%n_ele_track) then
    if (branch%param%geometry /= closed$) return
    if (j < 1) j = branch%n_ele_track
    if (j > branch%n_ele_track) j = 1
  endif
  ele2 => branch%ele(j)
  if (ele2%value(l$) == 0) cycle
  is_bend = (ele2%key == sbend$ .or. ele2%key == rbend$)
  return
enddo

end function neighbor_is_bend

end subroutine bend_fringe_ramp_info

!-------------------------------------------------------------------------
!-------------------------------------------------------------------------
!-------------------------------------------------------------------------
!+
! Subroutine bend_fringe_ramp_point (entrance, f1, length, ih, k, r, sh, wt)
!
! Integration point for the radiation from a bend edge modeled as a ramp (see bend_fringe_ramp_info).
! The correction to the hard edge result is the integral over the ramp minus the integral over the
! inner half of the ramp with the hard edge. Each part is integrated with 8-point Gauss quadrature.
!
! At a point in the ramp the field is the hard edge g times r. The other quantities (Twiss, dispersion)
! are taken from the hard edge point inside the bend that has accumulated the same bending angle:
! sh = Integral of r from the start of the ramp (entrance) or length - f1/2 + the same (exit).
!
! The ramp is linear unless rad_int_bend_fringe_sad_steps is True (two steps as in SAD).
! For the linear ramp, ih = 1 is the whole ramp and ih = 2 is not used (wt = 0). For the steps, ih = 1
! and 2 are the outer and inner halves of the ramp. ih = 3 is the inner half with the hard edge (wt < 0).
!
! Input:
!   entrance  -- logical: True for the upstream edge.
!   f1        -- real(rp): Ramp length.
!   length    -- real(rp): Length of the bend (or of the part of it being integrated).
!   ih        -- integer: 1, 2 or 3 (see above).
!   k         -- integer: Gauss point index, 1 to 8.
!
! Output:
!   r         -- real(rp): Field scale factor.
!   sh        -- real(rp): Position inside the bend, from its start, where the other quantities are taken.
!   wt        -- real(rp): Integration weight (length).
!-

subroutine bend_fringe_ramp_point (entrance, f1, length, ih, k, r, sh, wt)

implicit none

real(rp) f1, length, r, sh, wt, u, ra, rb, ha
integer ih, k
logical entrance

real(rp), parameter :: xg(8) = [-0.9602898564975363_rp, -0.7966664774136267_rp, -0.5255324099163290_rp, &
                                 -0.1834346424956498_rp,  0.1834346424956498_rp,  0.5255324099163290_rp, &
                                  0.7966664774136267_rp,  0.9602898564975363_rp]
real(rp), parameter :: wg(8) = [ 0.1012285362903763_rp,  0.2223810344533745_rp,  0.3137066458778873_rp, &
                                  0.3626837833783620_rp,  0.3626837833783620_rp,  0.3137066458778873_rp, &
                                  0.2223810344533745_rp,  0.1012285362903763_rp]
real(rp), parameter :: rbh = 0.5_rp + 1 / sqrt(12.0_rp), rbl = 1 / (6 * rbh)

!

r = 0; sh = 0; wt = 0

if (ih == 3) then
  u = f1 * (xg(k) + 1) / 4
  wt = -wg(k) * f1 / 4
  r = 1
  if (entrance) then
    sh = u
  else
    sh = length - f1 / 2 + u
  endif

elseif (.not. rad_int_bend_fringe_sad_steps) then
  if (ih /= 1) return
  u = f1 * (xg(k) + 1) / 2
  wt = wg(k) * f1 / 2
  if (entrance) then
    r = u / f1
    sh = u**2 / (2 * f1)
  else
    r = 1 - u / f1
    sh = length - f1 / 2 + (u - u**2 / (2 * f1))
  endif

else
  ! Steps in the order the beam sees them: ra over the first half of the ramp, rb over the second.
  if (entrance) then
    ra = rbl; rb = rbh
  else
    ra = rbh; rb = rbl
  endif
  ha = f1 / 2
  u = ha * (xg(k) + 1) / 2
  wt = wg(k) * ha / 2
  if (ih == 1) then
    r = ra
    sh = ra * u
  else
    r = rb
    sh = ra * ha + rb * u
  endif
  if (.not. entrance) sh = length - f1 / 2 + sh
endif

sh = min(max(sh, 0.0_rp), length)

end subroutine bend_fringe_ramp_point

!---------------------------------------------------------------------
!---------------------------------------------------------------------
!---------------------------------------------------------------------
!+
! Subroutine qromb_rad_int(param, do_int, pt, info, int_tot, rad_int)
!
! Function to do integration using Romberg's method on the 7 radiation integrals.
! This is a modified version of QROMB from Num. Rec.
! See the Num. Rec. book for further details.
!
! This routine is only meant to be called by radiation_integrals and
! is not meant for general use.
!
! There are up to 9 integrals that are calculated:
!          I1, I2, I3, I4a, I4b, I5a, I5b, i0, i6b
! If do_int(1:7) is False for an integral that means that the integral has
! been calculated by the calling routine using a formula and therefore does
! not have to be done by this routine.
!-

subroutine qromb_rad_int (param, do_int, pt, info, int_tot, rad_int1)

use precision_def
use super_recipes_mod, only: super_polint

implicit none

integer, parameter :: num_int = 9

type ri_array_struct
  real(rp) h
  real(rp) sum(num_int)
end type

real(rp) d_err(num_int)

type (ri_array_struct) ri_array(0:4) ! ri_array(n) holds info for the integrals for a particular step.
type (ele_struct), pointer :: ele
type (ele_struct) runt
type (coord_struct) start, end
type (rad_int_track_point_struct) pt
type (rad_int_info_struct) info
type (rad_int1_struct) rad_int1, int_tot
type (lat_param_struct) param

integer n,  j, j1, j_min_test, j_max, n_pts

real(rp) :: eps_int, eps_sum, gamma
real(rp) :: ll, del_z, l_ref, z_pos, dint(num_int), d0(num_int), d_max
real(rp) i_sum(num_int), rad_int_vec(num_int), int_tot_vec(num_int)

logical do_int(num_int), converged

character(*), parameter :: r_name = 'qromb_rad_int'

!

ele => info%ele

eps_int = 1d-4
eps_sum = 1d-6

ri_array(0)%h = 4
ri_array(0)%sum = 0
rad_int_vec = 0
int_tot_vec = [int_tot%i1, int_tot%i2, int_tot%i3, int_tot%i4a, &
               int_tot%i4b, int_tot%i5a, int_tot%i5b, int_tot%i0,int_tot%i6b]

ll = ele%value(l$)

start = info%orbit(ele%ix_ele-1)
end   = info%orbit(ele%ix_ele)
gamma = ele%value(e_tot$) / mass_of(param%particle)
call transfer_ele (ele, runt)

! For j >= 3 we test if the integral calculation has converged.
! Exception: Since wigglers have a planar or helical field, the calculation can 
! fool itself if we stop before j = 5.

j_min_test = 3
j_max = 14

if (ele%key == wiggler$ .or. ele%key == undulator$) then
  if (ele%field_calc == planar_model$ .or. ele%field_calc == helical_model$) then
    j_min_test = 4 + log(max(1.0_rp, ele%value(n_period$))) / log(2.0_rp)
    j_max = j_min_test + 8
  else
    j_min_test = 5
    j_max = 16
  endif
endif

!---------------
! Loop until integrals converge.
! This is trapzd from Numerical Recipes.

do j = 1, j_max

  if (j == 1) then
    n_pts = 2
    del_z = ll
    l_ref = 0
  else
    n_pts = 2**(j-2)
    del_z = ll / n_pts
    l_ref = del_z / 2
  endif

  i_sum = 0

  do n = 1, n_pts
    z_pos = l_ref + (n-1) * del_z
    call propagate_part_way (start, param, pt, info, z_pos, runt)
    i_sum(1) = i_sum(1) + info%g_x * (info%eta_a(1) + info%eta_b(1)) + &
                          info%g_y * (info%eta_a(3) + info%eta_b(3))
    i_sum(2) = i_sum(2) + info%g2
    i_sum(3) = i_sum(3) + info%g2 * info%g
    i_sum(4) = i_sum(4) + info%g2 * (info%g_x * info%eta_a(1) + info%g_y * info%eta_a(3)) + &
                                   info%dg2_x * info%eta_a(1) + info%dg2_y * info%eta_a(3)
    i_sum(5) = i_sum(5) + info%g2 * (info%g_x * info%eta_b(1) + info%g_y * info%eta_b(3)) + &
                                   info%dg2_x * info%eta_b(1) + info%dg2_y * info%eta_b(3)
    ! The curly H uses deta_ds = d(x')/dpz and not etap = d(px)/dpz: An emitted photon leaves the
    ! direction x' of the particle unchanged, so the betatron jump is -(eta, deta_ds) * dpz.
    ! The two differ by the closed orbit px, e.g. inside a wiggler made of bends with zero
    ! reference angle where the closed orbit swings by many mrad.
    i_sum(6) = i_sum(6) + info%g2 * info%g * (info%a%gamma * info%a%eta**2 + &
                      2 * info%a%alpha * info%a%eta * info%a%deta_ds + info%a%beta * info%a%deta_ds**2)
    i_sum(7) = i_sum(7) + info%g2 * info%g * (info%b%gamma * info%b%eta**2 + &
                      2 * info%b%alpha * info%b%eta * info%b%deta_ds + info%b%beta * info%b%deta_ds**2)
    i_sum(8) = i_sum(8) + gamma * info%g
    i_sum(9) = i_sum(9) + info%g2 * info%g * info%b%beta
  enddo

  if (j <= 4) then
    j1 = j
  else
    ri_array(0:3) = ri_array(1:4)
    j1 = 4
  endif

  ri_array(j1)%h = ri_array(j1-1)%h / 4
  ri_array(j1)%sum = (ri_array(j1-1)%sum + del_z * i_sum) / 2

  !--------------
  ! Back to qromb.

  if (j < j_min_test) cycle

  d_max = 0

  do n = 1, num_int
    if (.not. do_int(n)) cycle
    call super_polint (ri_array(1:j1)%h, ri_array(1:j1)%sum(n), 0.0_rp, rad_int_vec(n), dint(n))
    d0(n) = eps_int * abs(rad_int_vec(n)) + eps_sum * abs(int_tot_vec(n)) + 1d-30
    d_err(n) = abs(dint(n)) / d0(n)
    d_max = max(d_max, d_err(n))
  enddo

  ! If we have convergance or we are giving up (when j = j_max) then 
  ! stuff the results in the proper places.

  converged = (d_max <= 1)
  if (converged .or. j == j_max) then

    rad_int1%n_steps = j

    ! Note that rad_int%i... may already contain a contribution from edge
    ! affects (Eg bend face angles) so add it on to rad_int_vec(i)

    rad_int1%i1  = rad_int1%i1  + rad_int_vec(1)
    rad_int1%i2  = rad_int1%i2  + rad_int_vec(2)
    rad_int1%i3  = rad_int1%i3  + rad_int_vec(3)
    rad_int1%i4a = rad_int1%i4a + rad_int_vec(4)
    rad_int1%i4b = rad_int1%i4b + rad_int_vec(5)
    rad_int1%i5a = rad_int1%i5a + rad_int_vec(6)
    rad_int1%i5b = rad_int1%i5b + rad_int_vec(7)
    rad_int1%i0  = rad_int1%i0  + rad_int_vec(8)
    rad_int1%i6b = rad_int1%i6b + rad_int_vec(9)

    int_tot%i1  = int_tot_vec(1) + rad_int1%i1
    int_tot%i2  = int_tot_vec(2) + rad_int1%i2
    int_tot%i3  = int_tot_vec(3) + rad_int1%i3
    int_tot%i4a = int_tot_vec(4) + rad_int1%i4a
    int_tot%i4b = int_tot_vec(5) + rad_int1%i4b
    int_tot%i5a = int_tot_vec(6) + rad_int1%i5a
    int_tot%i5b = int_tot_vec(7) + rad_int1%i5b
    int_tot%i0  = int_tot_vec(8) + rad_int1%i0
    int_tot%i6b = int_tot_vec(9) + rad_int1%i6b

  endif

  if (converged) return

end do

! We should not be here

call out_io (s_warn$, r_name, 'Note: Radiation Integral is not converging \es12.3\ ', 'For element: ' // &
                              ele_full_name(ele), r_array = [d_max])

end subroutine qromb_rad_int

!---------------------------------------------------------------------
!---------------------------------------------------------------------
!---------------------------------------------------------------------

subroutine propagate_part_way (orb_start, param, pt, info, z_here, runt)

implicit none

type (coord_struct) orb, orb_start, orb0, orb1, orb_end, orb_end1
type (ele_struct), pointer :: ele0, ele, field_ele
type (ele_struct) :: runt, ele_end
type (twiss_struct) a0, b0, a1, b1, x0, y0, x1, y1
type (rad_int_info_struct) info
type (rad_int_track_point_struct) pt, pt0, pt1
type (lat_param_struct) param

real(rp) z_here, v(4,4), v_inv(4,4), s1, s2, error
real(rp) f0, f1, del_z, c, s, x, y
real(rp) dz, z1
real(rp) a_pole(0:n_pole_maxx), b_pole(0:n_pole_maxx), dk(2,2), kx, ky
real(rp) eta_a0(4), eta_a1(4), eta_b0(4), eta_b1(4)

integer i0, i1, tm_saved, m6cm_saved
integer i, ix, ip, j_loop, n_pt, n, n1, n2, ix_pole_max

logical is_special_wiggler

! Init

ele0 => info%branch%ele(info%ele%ix_ele-1)
ele  => info%ele

if (runt%ix_ele /= info%ele%ix_ele) then
  runt = ele
  runt%ix_ele = info%ele%ix_ele
endif

!--------------------------------------
! With caching
! Remember that here the start and stop coords, etc. are in the local ref frame.

if (associated(info%cache_ele)) then

  ! Find cached point info near present z position.
  ! Note: There may be a jump at the element end due to fringe fields. 
  ! We want to exclude any points outside the fringe.

  n_pt = info%cache_ele%n_pt
  i0 = bracket_index(z_here, info%cache_ele%pt(0:n_pt)%s_body, 0)
  i0 = min(i0, n_pt-1)
  ! Downstream fringe if s_body is same for n_pt-1 and n_pt.
  ! Note: bracket_index is such that upstream fringe does not have to be checked.
  if (i0 == n_pt-1 .and. info%cache_ele%pt(n_pt-1)%s_body == info%cache_ele%pt(n_pt)%s_body) i0 = n_pt - 2
  i1 = i0 + 1
  pt0 = info%cache_ele%pt(i0)
  pt1 = info%cache_ele%pt(i1)
  del_z = pt1%s_body - pt0%s_body 
  if (del_z == 0) then
    f1 = 1
    f0 = 0
  else
    f1 = (z_here - pt0%s_body) / del_z 
    f0 = 1 - f1
  endif

  orb0%vec = matmul(pt0%mat6, orb_start%vec) + pt0%vec0
  orb1%vec = matmul(pt1%mat6, orb_start%vec) + pt1%vec0

  ! Interpolate information

  pt%dgx_dx = f0 * pt0%dgx_dx + f1 * pt1%dgx_dx
  pt%dgx_dy = f0 * pt0%dgx_dy + f1 * pt1%dgx_dy
  pt%dgy_dx = f0 * pt0%dgy_dx + f1 * pt1%dgy_dx
  pt%dgy_dy = f0 * pt0%dgy_dy + f1 * pt1%dgy_dy

  info%g_x  = f0 * (pt0%g_x0 + pt0%dgx_dx * (orb0%vec(1) - pt0%ref_orb_out%vec(1)) + &
                               pt0%dgx_dy * (orb0%vec(3) - pt0%ref_orb_out%vec(3))) + &
              f1 * (pt1%g_x0 + pt1%dgx_dx * (orb1%vec(1) - pt1%ref_orb_out%vec(1)) + &
                               pt1%dgx_dy * (orb1%vec(3) - pt1%ref_orb_out%vec(3)))
  info%g_y  = f0 * (pt0%g_y0 + pt0%dgy_dx * (orb0%vec(1) - pt0%ref_orb_out%vec(1)) + &
                               pt0%dgy_dy * (orb0%vec(3) - pt0%ref_orb_out%vec(3))) + &
              f1 * (pt1%g_y0 + pt1%dgy_dx * (orb1%vec(1) - pt1%ref_orb_out%vec(1)) + &
                               pt1%dgy_dy * (orb1%vec(3) - pt1%ref_orb_out%vec(3)))
               
  info%dg2_x = 2 * (info%g_x * pt%dgx_dx + info%g_y * pt%dgy_dx)
  info%dg2_y = 2 * (info%g_x * pt%dgx_dy + info%g_y * pt%dgy_dy) 
  info%g2 = info%g_x**2 + info%g_y**2
  info%g  = sqrt(info%g2)

  ! Interpolate the dispersions

  runt%mat6 = pt0%mat6
  runt%vec0 = pt0%vec0
  runt%map_ref_orb_in  = pt0%ref_orb_in
  runt%map_ref_orb_out = pt0%ref_orb_out

  call twiss_propagate1 (ele0, runt)
  a0 = runt%a; b0 = runt%b

  call make_v_mats (runt, v, v_inv)
  eta_a0 = matmul(v, [runt%a%eta, runt%a%etap, 0.0_rp,   0.0_rp    ])
  eta_b0 = matmul(v, [0.0_rp,   0.0_rp,    runt%b%eta, runt%b%etap ])

  !

  runt%mat6 = pt1%mat6
  runt%vec0 = pt1%vec0
  runt%map_ref_orb_in  = pt1%ref_orb_in
  runt%map_ref_orb_out = pt1%ref_orb_out

  call twiss_propagate1 (ele0, runt)
  a1 = runt%a; b1 = runt%b

  call make_v_mats (runt, v, v_inv)
  eta_a1 = matmul(v, [runt%a%eta, runt%a%etap, 0.0_rp,   0.0_rp    ])
  eta_b1 = matmul(v, [0.0_rp,   0.0_rp,    runt%b%eta, runt%b%etap ])

  !

  info%a%beta  = a0%beta  * f0 + a1%beta  * f1
  info%a%alpha = a0%alpha * f0 + a1%alpha * f1
  info%a%gamma = a0%gamma * f0 + a1%gamma * f1
  info%a%eta   = a0%eta   * f0 + a1%eta   * f1
  info%a%etap  = a0%etap  * f0 + a1%etap  * f1
  info%a%deta_ds = a0%deta_ds * f0 + a1%deta_ds * f1

  info%b%beta  = b0%beta  * f0 + b1%beta  * f1
  info%b%alpha = b0%alpha * f0 + b1%alpha * f1
  info%b%gamma = b0%gamma * f0 + b1%gamma * f1
  info%b%eta   = b0%eta   * f0 + b1%eta   * f1
  info%b%etap  = b0%etap  * f0 + b1%etap  * f1
  info%b%deta_ds = b0%deta_ds * f0 + b1%deta_ds * f1

  info%eta_a = eta_a0 * f0 + eta_a1 * f1
  info%eta_b = eta_b0 * f0 + eta_b1 * f1

  return
endif

!--------------------------------------
! No caching...
! Note: calc_wiggler_g_params assumes that orb is lab (not element) coords.

! z1 is the companion point used to form the finite difference estimate of g. z1 is placed upstream
! of z_here when z_here is at (or near) the downstream end. Note: z_here itself must not be shifted.
! Shifting z_here would evaluate the integrands 1 mm inside the element at the downstream end and,
! since qromb_rad_int always samples the element ends, this biases all of the integrals.

dz = min(1d-3, ele%value(l$) / 2)
z1 = z_here + dz
if (z1 > ele%value(l$)) z1 = z_here - dz

! If wiggler/undulator with Taylor tracking then switch to symp_lie_bmad tracking 

field_ele => pointer_to_field_ele(ele, 1)
is_special_wiggler = ((ele%key == wiggler$ .or. ele%key == undulator$) .and. ele%tracking_method == taylor$ .and. &
                                  (field_ele%field_calc == planar_model$ .or. field_ele%field_calc == helical_model$))

if (is_special_wiggler) then
  tm_saved = ele%tracking_method  
  m6cm_saved = ele%mat6_calc_method  
  ele%tracking_method = symp_lie_bmad$
  ele%mat6_calc_method = symp_lie_bmad$
endif

call twiss_and_track_intra_ele (ele, info%branch%param, 0.0_rp, z_here, .true., .false., orb_start, orb_end, ele0, ele_end)

info%a = ele_end%a
info%b = ele_end%b

if (is_special_wiggler) then
  ele%tracking_method  = tm_saved 
  ele%mat6_calc_method = m6cm_saved 
endif

!

call make_v_mats (ele_end, v, v_inv)

info%eta_a = matmul(v, [info%a%eta, info%a%etap, 0.0_rp,   0.0_rp ])
info%eta_b = matmul(v, [0.0_rp,   0.0_rp,    info%b%eta, info%b%etap ])

is_special_wiggler = ((ele%key == wiggler$ .or. ele%key == undulator$) .and. ele%tracking_method /= custom$)

! bmad_standard will not properly do partial tracking through a planar or helical wiggler so
! use special calculation

if (is_special_wiggler) then
  call calc_wiggler_g_params (ele, info%branch%param, z_here, orb_end, pt, info)
else
  if (z1 > z_here) then
    call twiss_and_track_intra_ele (ele, info%branch%param, z_here, z1, .false., .false., orb_end, orb_end1)
  else  ! z1 is upstream of z_here so track to z1 from the start of the element.
    call twiss_and_track_intra_ele (ele, info%branch%param, 0.0_rp, z1, .true., .false., orb_start, orb_end1, ele0)
  endif
  info%g_x = pt%g_x0 - (orb_end1%vec(2) - orb_end%vec(2)) / (z1 - z_here)
  info%g_y = pt%g_y0 - (orb_end1%vec(4) - orb_end%vec(4)) / (z1 - z_here)
  info%dg2_x = 0
  info%dg2_y = 0
endif

info%g2 = info%g_x**2 + info%g_y**2
info%g = sqrt(info%g2)

! Add in multipole gradient

if (.not. is_special_wiggler) then
  call multipole_ele_to_ab (ele, .true., ix_pole_max, a_pole, b_pole, include_kicks = include_kicks$)
  do ip = 0, ix_pole_max
    if (a_pole(ip) == 0 .and. b_pole(ip) == 0) cycle
    call ab_multipole_kick (a_pole(ip), b_pole(ip), ip, param%particle, ele%orientation, orb_end, kx, ky, dk)
    info%dg2_x = info%dg2_x - 2 * (info%g_x * dk(1,1) + info%g_y * dk(2,1)) / ele%value(l$)
    info%dg2_y = info%dg2_y - 2 * (info%g_x * dk(1,2) + info%g_y * dk(2,2)) / ele%value(l$)
  enddo
endif

end subroutine propagate_part_way

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------

subroutine calc_wiggler_g_params (ele, param, s_rel, orb, pt, info)

implicit none

type (coord_struct) orb
type (lat_param_struct) param
type (rad_int_track_point_struct) pt
type (rad_int_info_struct), optional :: info
type (ele_struct) ele

real(rp) s_rel, g(3), dg(3,3)
real(rp) f0, k_z, sinh_x, cosh_x, sinh_y, cosh_y, sin_z, cos_z

! Note: Using lab (not element) coords here.

call g_bending_strength_from_em_field (ele, param, s_rel, orb, .false., g, dg)

pt%g_x0 = g(1)
pt%g_y0 = g(2)
pt%dgx_dx = dg(1,1)
pt%dgx_dy = dg(1,2)
pt%dgy_dx = dg(2,1)
pt%dgy_dy = dg(2,2)

if (present(info)) then
  info%g_x = g(1)
  info%g_y = g(2)
endif

end subroutine calc_wiggler_g_params

end module
