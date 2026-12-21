import os
import sys

sys.path.append("../python")

import numpy as np
import parameters
import space_charge_theory
import subprocess
from constants import electron_mass, elementary_charge

refinement_levels = [0, 1, 2]

# Both dx and dt halve with each refinement level. The error is first order: it is dominated by the time step,
# so the observed rate is about 1 rather than the 2 of linear elements in space.
expected_convergence_rate = 1.0
convergence_rate_tolerance = 0.2
# Measured as 0.39% on the finest level, in the L2 norm relative to the exact potential.
finest_relative_error_tolerance = 0.006


def format_output_name(refinement_level):
    return f"refinement_{refinement_level:02}"


def get_input_deck(refinement_level):
    p = parameters.compute_parameters(refinement_level)
    output_name = format_output_name(refinement_level)

    input_deck_contents = f"""
Fields:
  Basis Order: 1
  Boundary Conditions:
    - Side: left
      Value: 0.0
    - Side: right
      Value: 0.0

Mesh:
  Type: line
  Lengths: [{p['width']}]
  Number of Elements: [{p['num_cells']}]
  Number of Velocity Dimensions: 1

Time Stepping:
  Number of Time Steps: {p['num_time_steps']}
  Time Step Size: {p['dt']}

Species:
  electron:
    Mass: {electron_mass}
    Charge: {-elementary_charge}

Particles:
  Default Boundary Condition: Absorbing
  Boundary Sources:
    - Species: [electron]
      Side: left
      Number of Macroparticles per Species per Timestep: {p['beam_injection_count']}
      Maxwellian:
        Flux Density: {p['beam_flux_density']}
        Temperature: {p['beam_temperature']}
        Bulk Velocity: [{p['beam_speed']}, 0.0, 0.0]

Output:
  Stride: {p['output_stride']}
  Particles: {'true' if p['debug_output'] else 'false'}
  Mesh Output Folder: {output_name}/MeshOutput
"""
    return input_deck_contents


def run(mfpic_executable):
    for refinement_level in refinement_levels:
        output_name = format_output_name(refinement_level)
        os.makedirs(output_name, exist_ok=True)

        yaml = f"{output_name}/space_charge_limited_beam.yaml"
        with open(yaml, "w") as input_deck:
            input_deck.write(get_input_deck(refinement_level))

        result = subprocess.run([mfpic_executable, "-i", yaml], capture_output=True, text=True)

        with open(f"{output_name}/execute.log", "w") as execute_log:
            execute_log.write(result.stdout)
            execute_log.write(result.stderr)

        for filename in ["particle_moments_electron.csv", "output.csv"]:
            if os.path.exists(filename):
                os.replace(filename, f"{output_name}/{filename}")

        result.check_returncode()


def read_final_potential(refinement_level):
    import read_mesh_data

    _, mesh_data = read_mesh_data.read_mesh_data(f"{format_output_name(refinement_level)}/MeshOutput")
    final_mesh_data = mesh_data[-1]
    x = final_mesh_data["points"][:, 0]
    potential = final_mesh_data["electrostatic_potential"]
    order = np.argsort(x, kind="stable")
    return x[order], potential[order]


def read_final_particle_moments(refinement_level):
    particle_moments = np.genfromtxt(
        f"{format_output_name(refinement_level)}/particle_moments_electron.csv", delimiter=",", names=True)
    final_particle_moments = particle_moments[particle_moments["step"] == np.max(particle_moments["step"])]
    order = np.argsort(final_particle_moments["x"], kind="stable")
    return final_particle_moments[order]


def exact_potential(x):
    return space_charge_theory.solve_for_potential(
        parameters.beam_plasma_frequency, parameters.width, parameters.beam_speed, x)


def exact_speed(x):
    return space_charge_theory.solve_for_speed(
        parameters.beam_plasma_frequency, parameters.width, parameters.beam_speed, x)


def exact_number_density(x):
    return space_charge_theory.solve_for_number_density(
        parameters.beam_plasma_frequency, parameters.width, parameters.beam_speed, x)


def compute_errors():
    import verification

    errors = []
    dx_list = []
    for refinement_level in refinement_levels:
        x, simulated_potential = read_final_potential(refinement_level)
        simulated_potential_function = verification.create_1D_interpolater(simulated_potential, x)
        errors.append(verification.compute_L2_relative_error_1D(simulated_potential_function, exact_potential, x))
        dx_list.append(parameters.compute_parameters(refinement_level)['dx'])
    return np.array(errors), np.array(dx_list)


def analyze():
    import verification

    errors, dx_list = compute_errors()
    rates = verification.compute_convergence_rates(errors, dx_list)
    for refinement_level, error in zip(refinement_levels, errors):
        print(f"refinement {refinement_level}: L2 relative error of the potential {error:.4e}")
    print(f"convergence rates {rates}")

    verification.plot_errors_and_expected_convergence_rate(
        dx_list, errors, expected_convergence_rate, "space_charge_limited_beam_convergence.png")

    assert np.all(np.abs(rates - expected_convergence_rate) < convergence_rate_tolerance), \
        f"Expected convergence rates near {expected_convergence_rate}, but computed {rates}"
    assert errors[-1] < finest_relative_error_tolerance, \
        f"Expected the finest-level relative error below {finest_relative_error_tolerance}, but computed {errors[-1]}"


def plot_against_theory(exact_solution, simulated_solutions, ylabel, filename):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    x_fine = np.linspace(0.0, parameters.width, 1000)
    ax.plot(x_fine * 1e3, exact_solution(x_fine), color="black", label="steady-state theory")
    for refinement_level, (x, simulated_solution, marker) in zip(refinement_levels, simulated_solutions):
        label = f"mfpic, {parameters.compute_parameters(refinement_level)['num_cells']} cells"
        ax.plot(x * 1e3, simulated_solution, marker=marker, label=label)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel(ylabel)
    ax.legend()
    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def plot():
    potentials = []
    speeds = []
    number_densities = []
    for refinement_level in refinement_levels:
        x, simulated_potential = read_final_potential(refinement_level)
        potentials.append((x, simulated_potential, None))

        # Particle moments are cell averages, plotted at the cell centers.
        particle_moments = read_final_particle_moments(refinement_level)
        x_centers = particle_moments["x"]
        speeds.append((x_centers, particle_moments["bulk_velocity_0"] / parameters.beam_speed, "."))
        number_densities.append((x_centers, particle_moments["number_density"] / parameters.beam_number_density, "."))

    plot_against_theory(
        exact_potential, potentials, "electrostatic potential (V)", "space_charge_limited_beam_potential.png")
    plot_against_theory(
        lambda x: exact_speed(x) / parameters.beam_speed, speeds,
        "particle speed / injection speed", "space_charge_limited_beam_speed.png")
    plot_against_theory(
        lambda x: exact_number_density(x) / parameters.beam_number_density, number_densities,
        "number density / injected number density", "space_charge_limited_beam_number_density.png")


if __name__ == "__main__":
    if "run" in sys.argv[1:]:
        run(sys.argv[2])
    elif "plot" in sys.argv[1:]:
        plot()
    else:
        analyze()
