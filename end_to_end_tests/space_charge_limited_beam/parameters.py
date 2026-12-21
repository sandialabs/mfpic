import numpy as np
import space_charge_theory
from constants import electron_mass, elementary_charge, electron_volt_in_kelvin, vacuum_permittivity

def speed_from_eV(energy_in_eV):
    joules = energy_in_eV * elementary_charge
    return np.sqrt(2. * joules / electron_mass)

width = 6e-4
# Cell size at refinement level 0, which is halved at each level
base_dx = 2e-5

beam_current_density = 1e6 # 1e6 -> 100 A/cm^2
beam_energy = 1e3 # eV
beam_speed = speed_from_eV(beam_energy)
# Small enough that the beam is nearly cold, u_n / sigma is about 140, so the cold-beam theory applies.
beam_temperature = 0.1 * electron_volt_in_kelvin # K
cfl_beam = 0.9

# beam_current_density = beam_speed * beam_number_density * elementary_charge
beam_number_density = beam_current_density / (beam_speed * elementary_charge)
beam_flux_density = beam_current_density / elementary_charge
beam_plasma_frequency = np.sqrt(beam_number_density * elementary_charge**2 / (electron_mass * vacuum_permittivity))
beam_plasma_period = 2. * np.pi / beam_plasma_frequency
beam_plasma_frequency_dt = 0.1 * beam_plasma_period

plasma_transit_angle = beam_plasma_frequency * width / beam_speed
assert(space_charge_theory.is_below_space_charge_limit(plasma_transit_angle))

final_time = 10.0 * width / beam_speed

desired_beam_particles_per_cell = 200

debug_output = False

def compute_parameters(refinement):
    dx = base_dx / 2**refinement
    num_cells = round(width / dx)

    beam_dt = cfl_beam * dx / beam_speed
    max_dt = min(beam_plasma_frequency_dt, beam_dt)

    num_time_steps = int(np.ceil(final_time / max_dt))
    dt = final_time / num_time_steps

    beam_injection_count = max(1, int(desired_beam_particles_per_cell * beam_speed * dt / dx))

    output_stride = max(1, num_time_steps // 10) if debug_output else num_time_steps

    return {
        'width': width,
        'dx': dx,
        'dt': dt,
        'num_cells': num_cells,
        'final_time': final_time,
        'num_time_steps': num_time_steps,
        'beam_injection_count': beam_injection_count,
        'beam_energy': beam_energy,
        'beam_speed': beam_speed,
        'beam_temperature': beam_temperature,
        'beam_current_density': beam_current_density,
        'beam_flux_density': beam_flux_density,
        'beam_plasma_frequency': beam_plasma_frequency,
        'output_stride': output_stride,
        'debug_output': debug_output
    }
