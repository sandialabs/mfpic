import sys

sys.path.append("../python")

import os
import numpy as np
from scipy.constants import electron_mass, proton_mass, elementary_charge, epsilon_0, electron_volt, Boltzmann

# A 1D ion sheath with Boltzmann electrons and BGK ion collisions, run with variance reduction against
# an Euler fluid. Ions are lost to the absorbing left wall and resupplied through the right wall, which
# absorbs and injects a Maxwellian flux for both particles and fluid. BGK relaxes toward the variance
# reduced moments and stamps relaxed particles with the Smoothed Weight update, which keeps the
# variance reduced estimate effective through repeated collisions. The test checks, in a single run,
# that the variance reduced proton density is much less noisy than the standard one, without bias.
number_density = 1.0e20
temperature = 10.0 * electron_volt / Boltzmann
debye_length = np.sqrt(epsilon_0 * Boltzmann * temperature / (number_density * elementary_charge**2))
num_elements = 60
domain_length = num_elements * debye_length
particles_per_element = 100
most_probable_ion_speed = np.sqrt(2.0 * Boltzmann * temperature / proton_mass)
ion_plasma_frequency = np.sqrt(number_density * elementary_charge**2 / (proton_mass * epsilon_0))
dt = min(debye_length / (3.0 * most_probable_ion_speed), 0.1 / ion_plasma_frequency)
num_timesteps = int(np.ceil(domain_length / most_probable_ion_speed / dt))
output_stride = 5
collision_frequency = 0.1 / dt

bohm_speed = np.sqrt(Boltzmann * temperature / proton_mass)
wall_ion_flux = number_density * bohm_speed * np.exp(-0.5)
reservoir_outflux = number_density * bohm_speed / np.sqrt(2.0 * np.pi)
right_wall_influx = wall_ion_flux + reservoir_outflux
source_macroparticles_per_timestep = int(right_wall_influx * dt / domain_length / number_density * particles_per_element * num_elements)
electron_mean_speed = np.sqrt(8.0 * Boltzmann * temperature / (np.pi * electron_mass))
electron_reference_number_density = wall_ion_flux / (electron_mean_speed / 4.0)

distribution_function_update = "Smoothed Weight"

def get_input_deck():
  return f"""
Fields:
  Basis Order: 1
  Boltzmann Electrons:
    Reference Number Density: {electron_reference_number_density}
    Temperature: {temperature}
  Boundary Conditions:
    - Side: left
      Value: 0.0

Mesh:
  Type: line
  Lengths: [{domain_length}]
  Number of Elements: [{num_elements}]

Time Stepping:
  Number of Time Steps: {num_timesteps}
  Time Step Size: {dt}

Species:
  proton:
    Mass: {proton_mass}
    Charge: {elementary_charge}

Particles:
  Seed: 1000
  Boundary Conditions:
    - Side: left
      Type: Absorbing
    - Side: right
      Type: Absorbing
  Default Boundary Condition: Reflecting
  Initial Conditions:
    - Species: [proton]
      Number of Macroparticles per Species: {particles_per_element * num_elements}
      Constant:
        Temperature: {temperature}
        Number Density: {number_density}
  Boundary Sources:
    - Species: [proton]
      Side: right
      Number of Macroparticles per Species per Timestep: {source_macroparticles_per_timestep}
      Maxwellian:
        Temperature: {temperature}
        Flux Density: {right_wall_influx}

Euler Fluids:
  Basis Order: 0
  Initial Conditions:
    - Species: [proton]
      Constant:
        Temperature: {temperature}
        Number Density: {number_density}
  Boundary Conditions:
    - Side: left
      Type: Absorbing
    - Side: right
      Type: Maxwellian Influx
      Number Flux Density: {right_wall_influx}
      Temperature: {temperature}

Collisions:
  - BGK Relaxation:
      Species: proton
      Collision Frequency: {collision_frequency}
      Distribution Function Update: {distribution_function_update}

Variance Reduction:
  Strategy: Euler Fluid
  Use VR BGK Moments: true
  Cell Limiting: Variance

Output:
  Stride: {output_stride}
  Particles: False
  Mesh Data: False
"""

def run(mfpic_executable):
  import subprocess

  yaml = "input.yaml"
  with open(yaml, 'w') as input_deck:
    input_deck.write(get_input_deck())

  result = subprocess.run([mfpic_executable, "-i", yaml])
  result.check_returncode()

def read_number_density(prefix, steps):
  filename = f"{prefix}_proton.csv"
  assert os.path.isfile(filename), f"{filename} was not written"
  data = np.genfromtxt(filename, delimiter=",", names=True)
  return np.array([data["number_density"][data["step"] == step] for step in steps])

def analyze():
  # The last 20 outputs, over the cells between the sheath and the source cell at the right wall
  steps = np.arange(num_timesteps - 19 * output_stride, num_timesteps + 1, output_stride)
  bulk = slice(15, num_elements - 2)
  standard = read_number_density("particle_moments", steps)[:, bulk]
  variance_reduced = read_number_density("variance_reduced_particle_moments", steps)[:, bulk]

  # Second differences remove the smooth sheath profile and leave the cell-to-cell noise
  def noise_power(density):
    return np.mean(np.diff(density, 2, axis=1)**2)
  noise_ratio = noise_power(standard) / noise_power(variance_reduced)
  assert noise_ratio > 5.0, f"Variance reduced density noise is only {noise_ratio:.2f} times below the standard one"

  active_fraction = np.mean(variance_reduced != standard)
  assert active_fraction > 0.9, f"Variance reduction is used in only {active_fraction:.0%} of the bulk cells"

  relative_difference = np.mean(variance_reduced) / np.mean(standard) - 1.0
  assert abs(relative_difference) < 0.05, f"Variance reduced density differs from the standard one by {relative_difference:+.2%}"

if __name__ == "__main__":
  if "run" in sys.argv[1:]:
    run(sys.argv[2])
  else:
    analyze()
