import numpy as np
from constants import electron_mass, elementary_charge, vacuum_permittivity
from scipy.optimize import brentq

# plasma_transit_angle = omega_p d / v_0
# d / v_0 is transit time, so plasma_transit_angle is radians swept in one transit

def compute_plasma_transit_angle(initial_beam_plasma_frequency, width, initial_beam_speed):
    return initial_beam_plasma_frequency * width / initial_beam_speed

def is_below_space_charge_limit(plasma_transit_angle):
    return plasma_transit_angle < 4. / 3.

# plasma_transit_angle = 2 sqrt(2) / 3 sqrt(1 - v_m / v_0) (1 + 2 v_m / v_0)
def plasma_transit_angle_from_minimum_speed_ratio(speed_ratio):
    return 2. * np.sqrt(2) / 3. * np.sqrt(1 - speed_ratio) * (1. + 2. * speed_ratio)

# Returns v_m / v_0
def solve_for_minimum_speed_ratio(plasma_transit_angle):
    assert(is_below_space_charge_limit(plasma_transit_angle))

    func = lambda speed_ratio : plasma_transit_angle_from_minimum_speed_ratio(speed_ratio) - plasma_transit_angle
    # Bracket on the branch v_m / v_0 in [1/2, 1], which connects to the vacuum solution
    return brentq(func, 0.5, 1.)

# Steady state, with the potential minimum at the center of the gap
# plasma_transit_angle |x / d - 1/2| = sqrt(2) / 3 sqrt(v / v_0 - v_m / v_0) (v / v_0 + 2 v_m / v_0)
# With w = sqrt(v / v_0 - v_m / v_0) this is the cubic w^3 + 3 (v_m / v_0) w - q = 0,
# q = 3 / sqrt(2) plasma_transit_angle |x / d - 1/2|, which has one real root
# Returns v / v_0 at x / d
def solve_for_speed_ratio(plasma_transit_angle, position_ratio):
    minimum_speed_ratio = solve_for_minimum_speed_ratio(plasma_transit_angle)

    q = 3. / np.sqrt(2) * plasma_transit_angle * np.abs(position_ratio - 0.5)
    discriminant = np.sqrt(q**2 / 4. + minimum_speed_ratio**3)
    w = np.cbrt(q / 2. + discriminant) + np.cbrt(q / 2. - discriminant)
    return minimum_speed_ratio + w**2

# Returns v at x
def solve_for_speed(initial_beam_plasma_frequency, width, initial_beam_speed, position):
    plasma_transit_angle = compute_plasma_transit_angle(initial_beam_plasma_frequency, width, initial_beam_speed)
    return initial_beam_speed * solve_for_speed_ratio(plasma_transit_angle, position / width)

# Energy conservation for an electron, with phi = 0 at the walls
# 1/2 m v^2 - e phi = 1/2 m v_0^2
# Returns phi at x
def solve_for_potential(initial_beam_plasma_frequency, width, initial_beam_speed, position):
    speed = solve_for_speed(initial_beam_plasma_frequency, width, initial_beam_speed, position)
    return electron_mass / (2. * elementary_charge) * (speed**2 - initial_beam_speed**2)

# Continuity, n v = n_0 v_0, with n_0 from omega_p^2 = n_0 e^2 / (m epsilon_0)
# Returns n at x
def solve_for_number_density(initial_beam_plasma_frequency, width, initial_beam_speed, position):
    initial_number_density = vacuum_permittivity * electron_mass * initial_beam_plasma_frequency**2 / elementary_charge**2
    speed = solve_for_speed(initial_beam_plasma_frequency, width, initial_beam_speed, position)
    return initial_number_density * initial_beam_speed / speed
