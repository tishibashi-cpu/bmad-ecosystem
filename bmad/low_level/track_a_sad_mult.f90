!+
! Subroutine track_a_sad_mult (orbit, ele, param, mat6, make_matrix)
!
! Bmad_standard tracking of a particle through a sad_mult element.
!
! Input:
!   ele          -- Ele_struct: Sad_mult element.
!   param        -- lat_param_struct: Lattice parameters.
!   orbit        -- coord_struct: Starting position.
!   mat6(6,6)    -- real(rp), optional: Transfer matrix up to the sad_mult.
!   make_matrix  -- logical, optional: Propagate the transfer matrix? Default is false.
!
! Output:
!   orbit        -- coord_struct: End position.
!   mat6(6,6)    -- real(rp), optional: Transfer matrix. 
!-

subroutine track_a_sad_mult (orbit, ele, param, mat6, make_matrix)

use bmad_interface, dummy1 => track_a_sad_mult

implicit none

type (coord_struct) :: orbit
type (ele_struct), target :: ele
type (lat_param_struct) :: param
type (fringe_field_info_struct) fringe_info

real(rp), optional :: mat6(6,6)
real(rp) rel_pc, dz4_coef(4,4), mass, e_tot
real(rp) ks, k1, tilt1, length, z_start, t_start, charge_dir, kx, ky, sol_center(2)
real(rp) xp_start, yp_start, mat4(4,4), mat1(6,6), f1, f2, ll, r_scale
real(rp) a_pole(0:n_pole_maxx), b_pole(0:n_pole_maxx), a2_pole(0:n_pole_maxx), b2_pole(0:n_pole_maxx)
real(rp) :: vec0(6), kmat(6,6)

integer n, nd, n_div, np_max, physical_end, fringe_at, ix_pole_max
logical, optional :: make_matrix

character(*), parameter :: r_name = 'track_a_sad_mult'

!

if (ele%value(rf_frequency$) /= 0) then
  call out_io (s_fatal$, r_name, 'RF CAVITY NOT YET IMPLEMENTED FOR SAD_MULT ELEMENTS!')
  if (global_com%exit_on_error) call err_exit
  return
endif

!

z_start = orbit%vec(5)
t_start = orbit%t
length = orbit%time_dir * ele%value(l$)
rel_pc = 1 + orbit%vec(6)
n_div = nint(ele%value(num_steps$))

rel_pc = 1 + orbit%vec(6)
charge_dir = rel_tracking_charge_to_mass(orbit, param%particle) * ele%orientation * orbit%direction

call multipole_ele_to_ab (ele, .false., ix_pole_max, a_pole, b_pole)

! If element has zero length then the SAD ignores f1 and f2.

if (length == 0) then
  if (ele%bookkeeping_state%has_misalign) call offset_particle (ele, set$, orbit, set_hvkicks = .false., mat6 = mat6, make_matrix = make_matrix)
  call ab_multipole_kicks (a_pole, b_pole, ix_pole_max, ele, orbit, magnetic$, 1.0_rp, mat6, make_matrix)
  if (ele%bookkeeping_state%has_misalign) call offset_particle (ele, unset$, orbit, set_hvkicks = .false., mat6 = mat6, make_matrix = make_matrix)

  orbit%s = ele%s
  orbit%location = downstream_end$
  return
endif

! 

call multipole1_ab_to_kt(a_pole(1), b_pole(1), 1, k1, tilt1)
k1 = charge_dir * k1 / ele%value(l$)
ks = rel_tracking_charge_to_mass(orbit, param%particle) * ele%value(ks$)
sol_center = rot_2d ([ele%value(x_offset_mult$), ele%value(y_offset_mult$)], -ele%value(tilt$))

if (ele%bookkeeping_state%has_misalign) call offset_particle (ele, set$, orbit, set_hvkicks = .false., mat6 = mat6, make_matrix = make_matrix)

orbit%vec(2) = orbit%vec(2) + 0.5_rp * sol_center(2) * ks
orbit%vec(4) = orbit%vec(4) - 0.5_rp * sol_center(1) * ks

! Entrance edge kicks
! The multipole hard edge routine takes care of the quadrupole hard edge.

call init_fringe_info (fringe_info, ele)
call apply_element_edge_kick(orbit, fringe_info, ele, param, .false., mat6, make_matrix, apply_sol_fringe = .false.)

! Body

r_scale = rp8(orbit%time_dir) / n_div
a2_pole = a_pole;  a2_pole(1) = 0  ! Quad term taken care of by sol_quad_mat6_calc.
b2_pole = b_pole;  b2_pole(1) = 0

do nd = 0, n_div

  ll = length / n_div
  if (nd == 0 .or. nd == n_div) ll = ll / 2

  ! 

  if (abs(k1) < 1d-40) then
    call solenoid_track_and_mat (ele, ll, param, orbit, orbit, mat6, make_matrix)
  else
    ! sol_quad_mat6_calc is paraxial. Sandwich it between half steps of the kinematic
    ! correction (exact minus paraxial kinetic Hamiltonian) as SAD does in tsolqu.
    call sad_sol_kinematic_corr (orbit, ks, ll/2, mat6, make_matrix)
    call sol_quad_mat6_calc (ks, k1, tilt1, ll, ele, orbit, mat6, make_matrix)
    call sad_sol_kinematic_corr (orbit, ks, ll/2, mat6, make_matrix)
  endif

  ! multipole kicks

  if (nd == n_div) exit
  call ab_multipole_kicks (a2_pole, b2_pole, ix_pole_max, ele, orbit, magnetic$, r_scale, mat6, make_matrix)
  if (orbit_too_large (orbit)) return
enddo

! Exit edge kicks

fringe_info%particle_at = second_track_edge$
call apply_element_edge_kick(orbit, fringe_info, ele, param, .false., mat6, make_matrix, apply_sol_fringe = .false.)

! End stuff

orbit%vec(2) = orbit%vec(2) - 0.5_rp * sol_center(2) * ks
orbit%vec(4) = orbit%vec(4) + 0.5_rp * sol_center(1) * ks

if (ele%bookkeeping_state%has_misalign) call offset_particle (ele, unset$, orbit, set_hvkicks = .false., mat6 = mat6, make_matrix = make_matrix)

orbit%t = t_start + length * ele%value(E_tot$) / (c_light * ele%value(p0c$)) - (orbit%vec(5) - z_start) / (orbit%beta * c_light)

!

if (orbit%direction*orbit%time_dir == 1) then
  orbit%s = ele%s
else
  orbit%s = ele%s_start
endif
orbit%location = downstream_end$

!-------------------------------------------------------------------------------
contains

!+
! Subroutine sad_sol_kinematic_corr (orbit, ks0, length, mat6, make_matrix)
!
! Exact flow of the correction Hamiltonian
!   H_c = -sqrt(P^2 - pi_x^2 - pi_y^2) + P - (pi_x^2 + pi_y^2) / (2 P)
! in a uniform solenoid field. Here P = 1 + pz and pi = (px + ks0 y/2, py - ks0 x/2) is the
! kinetic momentum. H_c is the difference between the exact and the paraxial kinetic terms,
! so a paraxial sol_quad step sandwiched between two half steps of H_c gives a symplectic,
! second order approximation of the exact sol_quad map (same scheme as SAD's tsolqu).
! |pi| is conserved so g = 1/p_z - 1/P is constant and the flow is a rotation of pi by
! phi = ks0 * g * length.
!-

subroutine sad_sol_kinematic_corr (orbit, ks0, length, mat6, make_matrix)

type (coord_struct) orbit
real(rp) ks0, length
real(rp), optional :: mat6(6,6)
logical, optional :: make_matrix

real(rp) h, pix, piy, pp, pi2, ff, pzk, g, phi, c, s, aa, bb, pix1, piy1, x1, y1
real(rp) gw(6), dw(6,6), jin(6,6), jout(6,6), kmat(6,6)

!

h = ks0 / 2
pp = 1 + orbit%vec(6)
pix = orbit%vec(2) + h * orbit%vec(3)
piy = orbit%vec(4) - h * orbit%vec(1)
pi2 = pix**2 + piy**2
ff = pp**2 - pi2
if (ff <= 0) then
  orbit%state = lost_pz$
  return
endif
pzk = sqrt(ff)
g = pi2 / (pp * pzk * (pp + pzk))   ! = 1/pzk - 1/pp without cancellation.
phi = ks0 * g * length
c = cos(phi)
s = sin(phi)
aa = g * length * sinc(phi)           ! = sin(phi)/ks0
bb = g * length * phi * cosc(phi)     ! = (1 - cos(phi))/ks0

pix1 =  c * pix + s * piy
piy1 = -s * pix + c * piy
x1 = orbit%vec(1) + aa * pix + bb * piy
y1 = orbit%vec(3) - bb * pix + aa * piy

if (logic_option(.false., make_matrix)) then
  ! w = (x, pi_x, y, pi_y, z, P)
  call mat_make_unit (jin)
  jin(2,3) = h;  jin(4,1) = -h
  gw = [0.0_rp, pix / pzk**3, 0.0_rp, piy / pzk**3, 0.0_rp, -pp / pzk**3 + 1 / pp**2]   ! dg/dw
  call mat_make_unit (dw)
  dw(1,:) = dw(1,:) + length * pix1 * gw;  dw(1,2) = dw(1,2) + aa;  dw(1,4) = dw(1,4) + bb
  dw(2,:) = ks0 * length * piy1 * gw;      dw(2,2) = dw(2,2) + c;   dw(2,4) = dw(2,4) + s
  dw(3,:) = dw(3,:) + length * piy1 * gw;  dw(3,2) = dw(3,2) - bb;  dw(3,4) = dw(3,4) + aa
  dw(4,:) = -ks0 * length * pix1 * gw;     dw(4,2) = dw(4,2) - s;   dw(4,4) = dw(4,4) + c
  dw(5,2) = length * pix * (1 / pp**2 - pp / pzk**3)
  dw(5,4) = length * piy * (1 / pp**2 - pp / pzk**3)
  dw(5,6) = length * pi2 * (1 / pzk**3 - 1 / pp**3)
  call mat_make_unit (jout)
  jout(2,3) = -h;  jout(4,1) = h
  kmat = matmul(jout, matmul(dw, jin))
  mat6 = matmul(kmat, mat6)
endif

orbit%vec(5) = orbit%vec(5) + length * (1 - pp / pzk + pi2 / (2 * pp**2))
orbit%vec(1) = x1
orbit%vec(3) = y1
orbit%vec(2) = pix1 - h * y1
orbit%vec(4) = piy1 + h * x1

end subroutine sad_sol_kinematic_corr

end subroutine track_a_sad_mult 
