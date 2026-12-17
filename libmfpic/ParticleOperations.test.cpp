#include <libmfpic/DGEulerAssembly.hpp>
#include <libmfpic/DGEulerOperations.hpp>
#include <libmfpic/DGEulerInitialConditionsFactory.hpp>
#include <libmfpic/Discretization.hpp>
#include <libmfpic/BuildVarianceReductionParametersFromYaml.hpp>
#include <libmfpic/ElectromagneticFieldsEvaluator.hpp>
#include <libmfpic/LoadParticles.hpp>
#include <libmfpic/LowFidelityState.hpp>
#include <libmfpic/ParticleContainer.hpp>
#include <libmfpic/ParticleOperations.hpp>
#include <libmfpic/ReflectingParticleBoundary.hpp>
#include <libmfpic/SourcesFactory.hpp>
#include <libmfpic/Species.hpp>

#include <gtest/gtest.h>
#include <mfem/mfem.hpp>

#include <ranges>
#include <unordered_map>

namespace {

using namespace mfpic;

class ZeroElectromagneticFieldsEvaluator : public ElectromagneticFieldsEvaluator {
public:
  virtual mfem::Vector getEFieldAt(const mfem::Vector&, const int) const {
    return mfem::Vector({0.0, 0.0, 0.0});
  }
  virtual mfem::Vector getBFieldAt(const mfem::Vector&, const int) const {
    return mfem::Vector({0.0, 0.0, 0.0});
  }
};

const Species default_species{.charge = 1.0, .mass = 1.0};
const std::vector<std::shared_ptr<ParticleBoundaryFactory>> empty_particle_boundary_factory_list;
const std::shared_ptr<ParticleBoundaryFactory> default_reflecting_particle_boundary_factory
  = std::make_shared<ReflectingParticleBoundaryFactory>();
const std::unordered_map<std::string, Species> one_species {{"one", default_species}};

struct MomentsInCell {
  double number_density;
  mfem::Vector bulk_velocity;
  double temperature;
};

TEST(ParticleOperations, AccelerateDoesNothingWithZeroFields) {
  ParticleContainer static_particles;
  static_particles.addParticle(Particle{
    .element = 0,
    .species = default_species
  });

  constexpr int num_elems = 4;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems,1.0);
  constexpr int order = 1;
  Discretization disc(&mesh,order);

  ParticleOperations particle_operations(
    disc,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer accelerated_particles = particle_operations.accelerate(1.0, static_particles, ZeroElectromagneticFieldsEvaluator());

  for (Particle accelerated_particle : accelerated_particles) {
    EXPECT_DOUBLE_EQ(accelerated_particle.velocity[0], 0.0);
  }
}

TEST(ParticleOperations, AccelerateDoesNothingWithDeadParticles) {
  ParticleContainer static_particles;
  static_particles.addParticle(Particle{
    .element = 0,
    .species = default_species,
    .is_alive = false,
  });

  constexpr int num_elems = 4;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems,1.0);
  constexpr int order = 1;
  Discretization disc(&mesh,order);

  ParticleOperations particle_operations(
    disc,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer accelerated_particles = particle_operations.accelerate(1.0, static_particles, ZeroElectromagneticFieldsEvaluator());

  for (Particle accelerated_particle : accelerated_particles) {
    EXPECT_DOUBLE_EQ(accelerated_particle.velocity[0], 0.0);
  }
}

TEST(ParticleOperations, AssembleChargeIgnoresDeadParticles) {
  constexpr int num_elements = 4;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elements);

  constexpr int order = 1;
  Discretization discretization(&mesh, order);

  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector({0.125,0.0,0.0}),
    .velocity = mfem::Vector({0.0,0.0,0.0}),
    .element = 0,
    .species = default_species,
    .weight = 1.0,
    .is_alive = false,
  });


  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  IntegratedCharge charge_state = particle_operations.assembleCharge(particles);

  for (int dof = 0; dof < discretization.getFeSpace().GetNDofs(); dof++) {
    EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(0), 0.0);
  }
}

TEST(ParticleOperations, AssembleChargeWorksin1D) {
  constexpr int num_elements = 4;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elements,2.0);

  constexpr int order = 1;
  Discretization discretization(&mesh,order);

  //Place one particle in the middle of each element
  ParticleContainer static_particles;
  for (int i = 0; i < num_elements; i++) {
    mfem::ElementTransformation *element_transformation = mesh.GetElementTransformation(i);
    mfem::IntegrationPoint integration_point;
    integration_point.Set1w(0.5,1.0);
    mfem::Vector physical_point(1);
    element_transformation->Transform(integration_point, physical_point);

    static_particles.addParticle(Particle{
      .position = mfem::Vector({physical_point(0),0.0,0.0}),
      .velocity = mfem::Vector({0.0,0.0,0.0}),
      .element = i,
      .species = default_species,
      .weight = 1.0,
    });
  }


  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  IntegratedCharge charge_state = particle_operations.assembleCharge(static_particles);

  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(0), 0.5);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(1), 1.0);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(2), 1.0);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(3), 1.0);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(4), 0.5);
}

TEST(ParticleOperations, AssembleChargeWorksin2D) {
  constexpr int num_elems_per_dim = 2;
  constexpr bool generate_edges = true;
  constexpr mfem::Element::Type element_type = mfem::Element::QUADRILATERAL;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    num_elems_per_dim,
    num_elems_per_dim,
    element_type,
    generate_edges,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );

  // Mesh element ordering
  // *---*---*
  // | 2 | 3 |
  // *---*---*
  // | 0 | 1 |
  // *---*---*

  constexpr int order = 1;
  Discretization discretization(&mesh,order);

  ParticleContainer static_particles;
  //Place one particle in the middle of each element with different charges
  for (int i = 0; i < num_elems_per_dim*num_elems_per_dim; i++) {
    double charge;
    if (i==0) charge = 1.0;
    if (i==1) charge = 2.0;
    if (i==2) charge = 3.0;
    if (i==3) charge = 4.0;

    mfem::ElementTransformation *element_transformation = mesh.GetElementTransformation(i);
    mfem::IntegrationPoint integration_point;
    integration_point.Set2w(0.5,0.5,1.0);
    mfem::Vector physical_point(2);
    element_transformation->Transform(integration_point, physical_point);

    static_particles.addParticle(Particle{
      .position = mfem::Vector({physical_point(0),physical_point(1),0.0}),
      .velocity = mfem::Vector({0.0,0.0,0.0}),
      .element = i,
      .species = {.charge = charge, .mass = 1.0},
      .weight = 1.0,
    });
  }

  //One particle on 0-1 element boundary
  mfem::ElementTransformation *element_transformation = mesh.GetElementTransformation(0);
  mfem::IntegrationPoint integration_point;
  integration_point.Set2w(1.0,0.5,1.0);
  mfem::Vector physical_point(2);
  element_transformation->Transform(integration_point, physical_point);

  static_particles.addParticle(Particle{
    .position = mfem::Vector({physical_point(0),physical_point(1),0.0}),
    .velocity = mfem::Vector({0.0,0.0,0.0}),
    .element = 0,
    .species = {.charge = 1.0, .mass = 1.0},
    .weight = 1.0,
  });


  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  IntegratedCharge charge_state = particle_operations.assembleCharge(static_particles);

  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(0), 0.25);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(1), 1.25);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(2), 0.5);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(3), 1.0);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(4), 3.0);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(5), 1.5);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(6), 0.75);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(7), 1.75);
  EXPECT_DOUBLE_EQ(charge_state.getIntegratedChargeValue(8), 1.0);
}

TEST(ParticleOperations, DeadParticlesDoNotMove) {
  constexpr int num_elems = 1;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.25, 0.0, 0.0},
    .velocity = mfem::Vector{0.5, 0.0, 0.0},
    .element = 0,
    .species = default_species,
    .is_alive = false,
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.25);
    EXPECT_EQ(moved_particle.element, 0);
  }
}

TEST(ParticleOperations, ParticleCanMoveWithinAnElementIn1D) {
  constexpr int num_elems = 1;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.25, 0.0, 0.0},
    .velocity = mfem::Vector{0.5, 0.0, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.75);
    EXPECT_EQ(moved_particle.element, 0);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossOneElementInterfaceIn1D) {
  constexpr int num_elems = 2;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.25, 0.0, 0.0},
    .velocity = mfem::Vector{0.5, 0.0, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.75);
    EXPECT_EQ(moved_particle.element, 1);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossMultipleElementInterfacesIn1D) {
  constexpr int num_elems = 6;
  constexpr double dx = 1.0 / num_elems;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{dx / 2.0, 0.0, 0.0},
    .velocity = mfem::Vector{(num_elems - 1) * dx, 0.0, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 1.0 - dx / 2.0);
    EXPECT_EQ(moved_particle.element, num_elems - 1);
  }
}

TEST(ParticleOperations, InitialElementIsArbitraryWhenParticleStartsOnElementInterfaceIn1D) {
  constexpr int num_elems = 2;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  for (int starting_element = 0; starting_element < num_elems; starting_element++) {
    ParticleContainer particles;
    particles.addParticle(Particle{
      .position = mfem::Vector{0.5, 0.0, 0.0},
      .velocity = mfem::Vector{0.25, 505.0, 87108.0},
      .element = starting_element,
      .species = default_species
    });

    constexpr double dt = 1.0;
    particles = particle_operations.move(dt, particles);

    for (Particle& moved_particle : particles) {
      EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.75);
      EXPECT_EQ(moved_particle.element, 1);
    }
  }
}

TEST(ParticleOperations, ParticleMovesAcrossPeriodicBoundariesIn1D) {
  constexpr int num_elems = 3;
  mfem::Mesh non_periodic_mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  std::vector<int> periodic_vertex_mapping = non_periodic_mesh.CreatePeriodicVertexMapping({mfem::Vector({1.0})});
  mfem::Mesh periodic_mesh = mfem::Mesh::MakePeriodic(non_periodic_mesh, periodic_vertex_mapping);
  constexpr int order = 1;
  Discretization discretization(&periodic_mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.1, 0.0, 0.0},
    .velocity = mfem::Vector{1.2, 505.0, 87108.0},
    .element = 0,
  });
  particles.addParticle(Particle{
    .position = mfem::Vector{0.1, 0.0, 0.0},
    .velocity = mfem::Vector{-0.8, 505.0, 87108.0},
    .element = 0,
  });

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.3);
    EXPECT_EQ(moved_particle.element, 0);
  }
}

TEST(ParticleOperations, ParticleCanMoveWithinAnElementIn2D) {
  constexpr int num_elems = 1;
  constexpr mfem::Element::Type element_type = mfem::Element::QUADRILATERAL;
  constexpr bool generate_edges = true;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    num_elems,
    num_elems,
    element_type,
    generate_edges,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.25, 0.25, 7.0},
    .velocity = mfem::Vector{0.5, 0.5, 1213542342.0},
    .element = 0,
    .species = default_species
  });

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.75);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.75);
    EXPECT_EQ(moved_particle.element, 0);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossOneElementInterfaceIn2D) {
  constexpr int num_elems_per_side = 1;
  constexpr mfem::Element::Type element_type = mfem::Element::TRIANGLE;
  constexpr bool generate_edges = true;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    num_elems_per_side,
    num_elems_per_side,
    element_type,
    generate_edges,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.1, 0.9, 0.0},
    .velocity = mfem::Vector{0.8, -0.8, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.9);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.1);
    EXPECT_EQ(moved_particle.element, 1);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossMultipleElementInterfacesIn2D) {
  constexpr int num_x_elems = 6;
  constexpr int num_y_elems = 1;
  constexpr mfem::Element::Type element_type = mfem::Element::QUADRILATERAL;
  constexpr bool generate_edges = true;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    num_x_elems,
    num_y_elems,
    element_type,
    generate_edges,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  ParticleContainer particles;
  constexpr double dx = domain_side_length / num_x_elems;
  particles.addParticle(Particle{
    .position = mfem::Vector{dx / 2.0, domain_side_length / 2.0, 0.0},
    .velocity = mfem::Vector{(num_x_elems - 1) * dx, 0.0, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], domain_side_length - dx / 2.0);
    EXPECT_EQ(moved_particle.element, num_x_elems - 1);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossCornerInterfaceIn2D) {
  constexpr int num_elems_per_dim = 2;
  constexpr mfem::Element::Type element_type = mfem::Element::QUADRILATERAL;
  constexpr bool generate_edges = true;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    num_elems_per_dim,
    num_elems_per_dim,
    element_type,
    generate_edges,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  ParticleContainer particles;
  constexpr double dx = domain_side_length / num_elems_per_dim;
  particles.addParticle(Particle{
    .position = mfem::Vector{dx / 2.0, dx / 2.0, 0.0},
    .velocity = mfem::Vector{dx, dx, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], domain_side_length - dx / 2.0);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], domain_side_length - dx / 2.0);
    EXPECT_EQ(moved_particle.element, 3);
  }
}

TEST(ParticleOperations, InitialElementIsArbitraryWhenParticleStartsOnElementCornerInterfaceIn2D) {
  constexpr int num_elems_per_dim = 2;
  constexpr mfem::Element::Type element_type = mfem::Element::QUADRILATERAL;
  constexpr bool generate_edges = true;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    num_elems_per_dim,
    num_elems_per_dim,
    element_type,
    generate_edges,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dx = domain_side_length / num_elems_per_dim;
  for (int starting_element = 0; starting_element < num_elems_per_dim*num_elems_per_dim; starting_element++) {
    ParticleContainer particles;
    particles.addParticle(Particle{
      .position = mfem::Vector{dx, dx, 0.0},
      .velocity = mfem::Vector{dx/2.0, -dx/2.0, 505.0},
      .element = starting_element,
      .species = default_species
    });

    constexpr double dt = 1.0;
    particles = particle_operations.move(dt, particles);

    for (Particle& moved_particle : particles) {
      EXPECT_DOUBLE_EQ(moved_particle.position[0], 1.5 * dx);
      EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.5 * dx);
      EXPECT_EQ(moved_particle.element, 1);
    }
  }
}

TEST(ParticleOperations, ParticleMovesAcrossPeriodicBoundariesIn2D) {
  constexpr int num_elems_per_dim = 3;
  constexpr bool generate_edges = true;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  for (const mfem::Element::Type element_type : {mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL}) {
    mfem::Mesh non_periodic_mesh = mfem::Mesh::MakeCartesian2D(
      num_elems_per_dim,
      num_elems_per_dim,
      element_type,
      generate_edges,
      domain_side_length,
      domain_side_length,
      space_filling_curve_ordering
    );
    std::vector<int> periodic_vertex_mapping = non_periodic_mesh.CreatePeriodicVertexMapping({
      mfem::Vector({1.0, 0.0}),
      mfem::Vector({0.0, 1.0})
    });
    mfem::Mesh periodic_mesh = mfem::Mesh::MakePeriodic(non_periodic_mesh, periodic_vertex_mapping);
    constexpr int order = 1;
    Discretization discretization(&periodic_mesh, order);
    ParticleOperations particle_operations(
      discretization,
      empty_particle_boundary_factory_list,
      default_reflecting_particle_boundary_factory,
      one_species
    );

    ParticleContainer particles;
    particles.addParticle(Particle{
      .position = mfem::Vector{0.125, 0.25, 0.0},
      .velocity = mfem::Vector{1.0, 1.0, 87108.0},
      .element = 0,
    });
    particles.addParticle(Particle{
      .position = mfem::Vector{0.125, 0.25, 0.0},
      .velocity = mfem::Vector{-1.0, -1.0, 87108.0},
      .element = 0,
    });

    constexpr double dt = 1.0;
    particles = particle_operations.move(dt, particles);

    for (Particle& moved_particle : particles) {
      EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.125);
      EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.25);
      EXPECT_EQ(moved_particle.element, 0);
    }
  }
}

TEST(ParticleOperations, ParticleCanMoveWithinAnElementIn3D) {
  constexpr int num_elems = 1;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
    num_elems,
    num_elems,
    num_elems,
    element_type
  );
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.25, 0.25, 0.25},
    .velocity = mfem::Vector{0.5, 0.5, 0.5},
    .element = 0,
    .species = default_species
  });

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.75);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.75);
    EXPECT_DOUBLE_EQ(moved_particle.position[2], 0.75);
    EXPECT_EQ(moved_particle.element, 0);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossOneElementInterfaceIn3D) {
  constexpr int num_x_elems = 2;
  constexpr int num_yz_elems = 1;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
    num_x_elems,
    num_yz_elems,
    num_yz_elems,
    element_type
  );
  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.25, 0.5, 0.5},
    .velocity = mfem::Vector{0.5, 0.0, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.75);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.5);
    EXPECT_DOUBLE_EQ(moved_particle.position[2], 0.5);
    EXPECT_EQ(moved_particle.element, 1);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossMultipleElementInterfacesIn3D) {
  constexpr int num_x_elems = 6;
  constexpr int num_yz_elems = 1;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
    num_x_elems,
    num_yz_elems,
    num_yz_elems,
    element_type
  );
  ParticleContainer particles;
  constexpr double dx = 1.0 / num_x_elems;
  particles.addParticle(Particle{
    .position = mfem::Vector{dx / 2.0, 0.5, 0.5},
    .velocity = mfem::Vector{(num_x_elems - 1) * dx, 0.0, 0.0},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 1.0 - dx / 2.0);
    EXPECT_EQ(moved_particle.element, num_x_elems - 1);
  }
}

TEST(ParticleOperations, ParticleCanMoveAcrossCornerInterfaceIn3D) {
  constexpr int num_elems_per_dim = 2;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
    num_elems_per_dim,
    num_elems_per_dim,
    num_elems_per_dim,
    element_type,
    domain_side_length,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  ParticleContainer particles;
  constexpr double dx = domain_side_length / num_elems_per_dim;
  particles.addParticle(Particle{
    .position = mfem::Vector{dx / 2.0, dx / 2.0, dx / 2.0},
    .velocity = mfem::Vector{dx, dx, dx},
    .element = 0,
    .species = default_species
  });
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], domain_side_length - dx / 2.0);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], domain_side_length - dx / 2.0);
    EXPECT_DOUBLE_EQ(moved_particle.position[2], domain_side_length - dx / 2.0);
    EXPECT_EQ(moved_particle.element, 7);
  }
}

TEST(ParticleOperations, InitialElementIsArbitraryWhenParticleStartsOnElementCornerInterfaceIn3D) {
  constexpr int num_elems_per_dim = 2;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
    num_elems_per_dim,
    num_elems_per_dim,
    num_elems_per_dim,
    element_type,
    domain_side_length,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dx = domain_side_length / num_elems_per_dim;
  for (int starting_element = 0; starting_element < num_elems_per_dim*num_elems_per_dim*num_elems_per_dim; starting_element++) {
    ParticleContainer particles;
    particles.addParticle(Particle{
      .position = mfem::Vector{dx, dx, dx},
      .velocity = mfem::Vector{dx/2.0, dx/2.0, dx/2.0},
      .element = starting_element,
      .species = default_species
    });

    constexpr double dt = 1.0;
    particles = particle_operations.move(dt, particles);

    for (Particle& moved_particle : particles) {
      EXPECT_DOUBLE_EQ(moved_particle.position[0], 1.5 * dx);
      EXPECT_DOUBLE_EQ(moved_particle.position[1], 1.5 * dx);
      EXPECT_DOUBLE_EQ(moved_particle.position[2], 1.5 * dx);
      EXPECT_EQ(moved_particle.element, 7);
    }
  }
}

TEST(ParticleOperations, ParticleMovesAcrossPeriodicBoundariesIn3D) {
  constexpr int num_elems_per_dim = 3;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  constexpr double domain_side_length = 1.0;
  constexpr bool space_filling_curve_ordering = false;
  mfem::Mesh non_periodic_mesh = mfem::Mesh::MakeCartesian3D(
    num_elems_per_dim,
    num_elems_per_dim,
    num_elems_per_dim,
    element_type,
    domain_side_length,
    domain_side_length,
    domain_side_length,
    space_filling_curve_ordering
  );
  std::vector<int> periodic_vertex_mapping = non_periodic_mesh.CreatePeriodicVertexMapping({
    mfem::Vector({1.0, 0.0, 0.0}),
    mfem::Vector({0.0, 1.0, 0.0}),
    mfem::Vector({0.0, 0.0, 1.0}),
  });
  mfem::Mesh periodic_mesh = mfem::Mesh::MakePeriodic(non_periodic_mesh, periodic_vertex_mapping);
  constexpr int order = 1;
  Discretization discretization(&periodic_mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  ParticleContainer particles;
  particles.addParticle(Particle{
    .position = mfem::Vector{0.2, 0.2, 0.2},
    .velocity = mfem::Vector{1.1, 1.1, 1.1},
    .element = 0,
  });
  particles.addParticle(Particle{
    .position = mfem::Vector{0.2, 0.2, 0.2},
    .velocity = mfem::Vector{-0.9, -0.9, -0.9},
    .element = 0,
  });

  constexpr double dt = 1.0;
  particles = particle_operations.move(dt, particles);

  for (Particle& moved_particle : particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], 0.3);
    EXPECT_DOUBLE_EQ(moved_particle.position[1], 0.3);
    EXPECT_DOUBLE_EQ(moved_particle.position[2], 0.3);
    EXPECT_EQ(moved_particle.element, 0);
  }
}

TEST(ParticleOperations, PerParticleTimeIntervalsMoveEachParticleByItsOwnInterval) {
  constexpr int num_elems = 6;
  constexpr double dx = 1.0 / num_elems;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  ParticleContainer particles;
  const std::vector<double> per_particle_dt{0.0, 0.5, 2.0};
  for (int i = 0; i < std::ssize(per_particle_dt); i++) {
    particles.addParticle(Particle{
      .position = mfem::Vector{dx / 2.0, 0.0, 0.0},
      .velocity = mfem::Vector{2.0 * dx, 0.0, 0.0},
      .element = 0,
      .species = default_species
    });
  }
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  const ParticleContainer moved_particles = particle_operations.move(per_particle_dt, particles);

  const std::vector<double> expected_positions{dx / 2.0, 3.0 * dx / 2.0, 9.0 * dx / 2.0};
  const std::vector<int> expected_elements{0, 1, 4};
  int i_particle = 0;
  for (const Particle& moved_particle : moved_particles) {
    EXPECT_DOUBLE_EQ(moved_particle.position[0], expected_positions[i_particle]);
    EXPECT_EQ(moved_particle.element, expected_elements[i_particle]);
    i_particle++;
  }
}

TEST(ParticleOperations, PerParticleTimeIntervalsMatchUniformMoveWhenAllEqual) {
  constexpr int num_elems = 6;
  constexpr double dx = 1.0 / num_elems;
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(num_elems);
  ParticleContainer particles;
  const std::vector<double> velocities{3.0 * dx, -4.0 * dx, 7.5 * dx};
  for (const double velocity : velocities) {
    particles.addParticle(Particle{
      .position = mfem::Vector{2.5 * dx, 0.0, 0.0},
      .velocity = mfem::Vector{velocity, 0.0, 0.0},
      .element = 2,
      .species = default_species
    });
  }
  constexpr int order = 1;
  Discretization discretization(&mesh, order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  constexpr double dt = 1.0;
  const ParticleContainer uniformly_moved_particles = particle_operations.move(dt, particles);
  const ParticleContainer individually_moved_particles = particle_operations.move(
    std::vector<double>(velocities.size(), dt),
    particles
  );

  for (const auto& [individually_moved_particle, uniformly_moved_particle] : std::views::zip(individually_moved_particles, uniformly_moved_particles)) {
    EXPECT_DOUBLE_EQ(individually_moved_particle.position[0], uniformly_moved_particle.position[0]);
    EXPECT_DOUBLE_EQ(individually_moved_particle.velocity[0], uniformly_moved_particle.velocity[0]);
    EXPECT_EQ(individually_moved_particle.element, uniformly_moved_particle.element);
  }
}

TEST(ParticleOperations, VarianceReducedChargeIsExactForMaxwellianIn3D) {
  Species species{.charge = -constants::elementary_charge, .mass = constants::electron_mass, .name="one"};
  const std::unordered_map<std::string, Species> species_map {{"one", species}};
  constexpr double number_density = 1e22;
  constexpr double temperature = 300;
  mfem::Vector bulk_velocity({1.0,2.0,3.0});
  constexpr int num_particles = 20000;
  RandomNumberGenerator generator;

  const int num_elems = 5;
  constexpr int dg_order = 0;
  constexpr int num_equations = 5;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
    num_elems,
    num_elems,
    num_elems,
    element_type
  ));

  Discretization dg_discretization(mesh.get(), dg_order, FETypes::DG, num_equations);

  constexpr int charge_order = 1;
  Discretization charge_discretization(mesh.get(), charge_order, FETypes::HGRAD);

  mfem::FiniteElementSpace finite_element_space = dg_discretization.getFeSpace();
  std::shared_ptr<DGEulerAssembly> operator_ptr = std::make_shared<DGEulerAssembly>(finite_element_space, species);
  std::vector<std::shared_ptr<DGEulerAssembly>> dg_operators({operator_ptr});
  DGEulerOperations dg_euler_operations(charge_discretization, dg_operators);

  std::vector<std::unique_ptr<SourceParameters>> list_of_parameters;
  list_of_parameters.push_back(std::make_unique<ConstantSourceParameters>(species, number_density, temperature,bulk_velocity));
  LowFidelityState low_fidelity_state = buildEulerState(dg_discretization, list_of_parameters);
  IntegratedCharge low_fidelity_charge_state = dg_euler_operations.assembleCharge(low_fidelity_state);
  mfem::Vector integrated_charge_vector = low_fidelity_charge_state.getIntegratedCharge();

  const SourceStateParameters source_state_parameters{
    .number_density = number_density,
    .bulk_velocity = bulk_velocity,
    .temperature = temperature,
  };

  ParticleContainer particles = loadParticles(
    ConstantSourceParameters(species, source_state_parameters, num_particles),
    generator,
    mesh,
    3
  );

  ParticleOperations particle_operations(
    charge_discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    species_map
  );

  VarianceReductionParameters variance_reduction_parameters;
  variance_reduction_parameters.strategy = VarianceReductionParameters::Strategy::EulerFluid;
  particle_operations.setVarianceReductionParameters(variance_reduction_parameters);
  IntegratedCharge variance_reduced_charge_state = particle_operations.assembleVarianceReducedCharge(particles,low_fidelity_state,dg_euler_operations);

  for (int dof = 0; dof < charge_discretization.getFeSpace().GetNDofs(); dof++) {
    EXPECT_DOUBLE_EQ(variance_reduced_charge_state.getIntegratedChargeValue(dof),integrated_charge_vector(dof));
  }
}

ParticleContainer takePrefix(const ParticleContainer& all, int num_particles) {
  ParticleContainer out;
  num_particles = std::max(0, std::min(num_particles, all.numParticles()));
  int count = 0;
  for (auto it = all.begin(); it != all.end() && count < num_particles; ++it, ++count) {
    out.addParticle(*it);
  }
  return out;
}

TEST(ParticleOperations, VarianceReducedChargeAndPICChargeConvergeForKappa) {

  Species species{.charge = -constants::elementary_charge, .mass = constants::electron_mass, .name="one"};
  const std::unordered_map<std::string, Species> species_map {{"one", species}};
  constexpr double number_density = 1e22;
  constexpr double temperature = 300;
  mfem::Vector bulk_velocity({1.0, 0.0, 0.0});

  const std::vector<int> num_particles_list = {10,100,1000,10000,100000};

  const int num_elems = 5;
  constexpr int dg_order = 0;
  constexpr int num_equations = 5;
  std::shared_ptr<mfem::Mesh> mesh =
      std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems));
  Discretization dg_discretization(mesh.get(), dg_order, FETypes::DG, num_equations);

  constexpr int charge_order = 1;
  Discretization charge_discretization(mesh.get(), charge_order, FETypes::HGRAD);

  mfem::FiniteElementSpace finite_element_space = dg_discretization.getFeSpace();
  std::shared_ptr<DGEulerAssembly> operator_ptr =
      std::make_shared<DGEulerAssembly>(finite_element_space, species);
  std::vector<std::shared_ptr<DGEulerAssembly>> dg_operators({operator_ptr});
  DGEulerOperations dg_euler_operations(charge_discretization, dg_operators);

  std::vector<std::unique_ptr<SourceParameters>> list_of_parameters;
  list_of_parameters.push_back(std::make_unique<ConstantSourceParameters>(
      species, number_density, temperature, bulk_velocity));

  LowFidelityState low_fidelity_state = buildEulerState(dg_discretization, list_of_parameters);
  IntegratedCharge low_fidelity_charge_state =
      dg_euler_operations.assembleCharge(low_fidelity_state);
  mfem::Vector integrated_charge_vector = low_fidelity_charge_state.getIntegratedCharge();

  ParticleOperations particle_operations(
      charge_discretization,
      empty_particle_boundary_factory_list,
      default_reflecting_particle_boundary_factory,
      species_map
    );

  double prev_max_rel_error = std::numeric_limits<double>::infinity();

  const SourceStateParameters source_state_parameters{
    .number_density = number_density,
    .bulk_velocity = bulk_velocity,
    .temperature = temperature,
    .kappa = 2.0
  };
  RandomNumberGenerator gen_for_n(12345);

  ParticleContainer particles_all = loadParticles(
    ConstantSourceParameters(species, source_state_parameters, num_particles_list[4]),
    gen_for_n,
    mesh,
    3
  );

  for (int num_particles : num_particles_list) {
    ParticleContainer particles = takePrefix(particles_all, num_particles);
    IntegratedCharge variance_reduced_charge_state =
        particle_operations.assembleVarianceReducedCharge(
            particles, low_fidelity_state, dg_euler_operations);
    IntegratedCharge charge_state = particle_operations.assembleCharge(particles);

    double max_rel_error = 0.0;
    for (int dof = 0; dof < charge_discretization.getFeSpace().GetNDofs(); dof++) {
      const double vr = variance_reduced_charge_state.getIntegratedChargeValue(dof);
      const double st = charge_state.getIntegratedChargeValue(dof);

      const double denom = std::max(std::abs(st), 1e-300);
      const double rel_error = std::abs(vr - st) / denom;

      max_rel_error = std::max(max_rel_error, rel_error);
    }

    EXPECT_LE(max_rel_error, prev_max_rel_error)
        << "Expected max relative error to decrease with num_particles. "
        << "prev=" << prev_max_rel_error << ", current=" << max_rel_error
        << ", num_particles=" << num_particles;

    prev_max_rel_error = max_rel_error;
  }
}

TEST(ParticleOperations, TemperatureIsZeroWithZeroOrOneParticles) {
  constexpr int num_elems = 1;
  constexpr double domain_length = 1.0;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems, domain_length));
  constexpr int order = 1;
  Discretization discretization(mesh.get(),order);

  for (int num_particles = 0; num_particles <= 1; num_particles++) {
    ParticleContainer particles;
    for (int iparticle = 0; iparticle < num_particles; iparticle++) {
      particles.addParticle(Particle{.velocity = mfem::Vector({1.0, 2.0, 3.0}), .species = default_species, .weight = 1.0});
    }

    ParticleOperations particle_operations(
      discretization,
      empty_particle_boundary_factory_list,
      default_reflecting_particle_boundary_factory,
      one_species
    );

    ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
    auto temperature_per_species_per_element = particle_moments.temperature;
    const double computed_temperature = temperature_per_species_per_element.at(default_species)(0);

    EXPECT_DOUBLE_EQ(0.0, computed_temperature);
  }
}

TEST(ParticleOperations, TemperatureCalculationIsUnbiasedWithVariableParticleWeights) {
  const int num_elems = 1;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems, .234));
  constexpr int order = 1;
  Discretization discretization(mesh.get(),order);
  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  RandomNumberGenerator generator;
  constexpr double nominal_temperature = 1.0e25;
  constexpr int num_repetitions = 100;
  double average_computed_temperature = 0.0;
  for (int rep = 0; rep < num_repetitions; rep++) {
    ParticleContainer particles;
    const mfem::Vector nominal_bulk_velocity({0.0, 0.0, 0.0});
    constexpr double weight_lower_bound = 0.0;
    constexpr double weight_upper_bound = 2.0;
    std::uniform_real_distribution<double> weight_distribution(weight_lower_bound, weight_upper_bound);
    constexpr int num_particles_per_repetition = 4;
    for (int iparticle = 0; iparticle < num_particles_per_repetition; iparticle++) {
      particles.addParticle(Particle{
        .velocity = generateMaxwellianVelocity(nominal_bulk_velocity, nominal_temperature, default_species.mass, generator),
        .species = default_species,
        .weight = weight_distribution(generator),
      });
    }

    ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
    auto temperature_per_species_per_element = particle_moments.temperature;
    const double computed_temperature = temperature_per_species_per_element.at(default_species)(0);
    average_computed_temperature += computed_temperature / num_repetitions;
  }

  constexpr double relative_tolerance = 0.01;
  EXPECT_NEAR(average_computed_temperature, nominal_temperature, relative_tolerance * nominal_temperature);
}

TEST(ParticleOperations, ParticleMomentsCorrectForMaxwellian) {
  const int num_elems = 1;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems, .234));
  constexpr int order = 1;
  Discretization discretization(mesh.get(),order);

  const mfem::Vector nominal_bulk_velocity({300.0,0.0,0.0});
  constexpr double temperature = 11600.0;
  constexpr double number_density = 1.0e18;
  const SourceStateParameters source_state_parameters{
    .number_density = number_density,
    .bulk_velocity = nominal_bulk_velocity,
    .temperature = temperature,
  };
  constexpr int num_particles = 200000;
  RandomNumberGenerator generator;

  ParticleContainer particles = loadParticles(
    ConstantSourceParameters(default_species, source_state_parameters, num_particles),
    generator,
    mesh,
    3
  );

  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    one_species
  );

  ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
  auto pic_number_density = particle_moments.number_density;
  auto pic_bulk_velocity = particle_moments.bulk_velocity;
  auto pic_temperature = particle_moments.temperature;

  mfem::Vector computed_bulk_velocity;
  pic_bulk_velocity.at(default_species).GetColumn(0, computed_bulk_velocity);
  double computed_number_density = pic_number_density.at(default_species)(0);
  double computed_temperature = pic_temperature.at(default_species)(0);

  EXPECT_NEAR(computed_number_density, number_density, 1e-10);

  for (int i = 0; i < 3; i++) {
    EXPECT_NEAR(computed_bulk_velocity[i], nominal_bulk_velocity[i], 1e-10);
  }

  EXPECT_NEAR(computed_temperature, temperature, 5e-3*temperature);
}

TEST(ParticleOperations, TemperatureCorrectForMaxwellianWithAnyNumberOfVelocityDimensions) {
  const int num_elems = 1;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems, .234));
  constexpr int order = 1;
  Discretization discretization(mesh.get(),order);

  const Species electron{.charge = -constants::elementary_charge, .mass = constants::electron_mass, .name = "electron"};
  const std::unordered_map<std::string, Species> electron_species_map{{"electron", electron}};

  // Bulk velocity is nonzero in every component so components without thermal spread must be excluded.
  const mfem::Vector nominal_bulk_velocity({1.0e5, -2.0e5, 5.0e4});
  constexpr double temperature = 11600.0;
  constexpr double number_density = 1.0e18;
  const SourceStateParameters source_state_parameters{
    .number_density = number_density,
    .bulk_velocity = nominal_bulk_velocity,
    .temperature = temperature,
  };
  constexpr int num_particles = 200000;

  for (int velocity_dims = 1; velocity_dims <= 3; ++velocity_dims) {
    RandomNumberGenerator generator;
    ParticleContainer particles = loadParticles(
      ConstantSourceParameters(electron, source_state_parameters, num_particles),
      generator,
      mesh,
      velocity_dims
    );

    ParticleOperations particle_operations(
      discretization,
      empty_particle_boundary_factory_list,
      default_reflecting_particle_boundary_factory,
      electron_species_map,
      velocity_dims
    );

    ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
    const double computed_temperature = particle_moments.temperature.at(electron)(0);

    EXPECT_NEAR(computed_temperature, temperature, 1e-2 * temperature) << "velocity_dims = " << velocity_dims;
  }
}

TEST(ParticleOperations, ParticleMomentsCorrectForKnownParticles) {

  const int num_elems_in_one_direction = 2;
  const int num_elems = num_elems_in_one_direction * num_elems_in_one_direction * num_elems_in_one_direction;
  const double lx = 1.0, ly = 2.0, lz = 3.0;
  const double dx = lx / num_elems_in_one_direction, dy = ly / num_elems_in_one_direction, dz = lz / num_elems_in_one_direction;
  const int num_particles_in_cell = 4;
  const double bias_correction = num_particles_in_cell / (num_particles_in_cell - 1.);
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(num_elems_in_one_direction, num_elems_in_one_direction, num_elems_in_one_direction, mfem::Element::HEXAHEDRON, lx, ly, lz));
  constexpr int order = 1;
  Discretization discretization(mesh.get(),order);

  Species electron {.mass = constants::electron_mass};
  Species proton {.mass = constants::proton_mass};

  const std::unordered_map<std::string, Species> two_species {{"electron", electron}, {"proton", proton}};

  ParticleContainer particles;
  std::vector<MomentsInCell> exact_moments_electron;
  std::vector<MomentsInCell> exact_moments_proton;
  std::vector<int> elem_ids;
  const double electron_fac = electron.mass / (3. * constants::boltzmann_constant);
  const double proton_fac = proton.mass / (3. * constants::boltzmann_constant);

  for (int i = 0; i < num_elems_in_one_direction; ++i) {
    for (int j = 0; j < num_elems_in_one_direction; ++j) {
      for (int k = 0; k < num_elems_in_one_direction; ++k) {
        double sum_of_weights = 0.;
        double sum_of_inverse = 0.;
        const int i_elem = i + j * num_elems_in_one_direction + k * num_elems_in_one_direction * num_elems_in_one_direction;
        const mfem::Vector center {dx * (i + 1./2.), dy * (j + 1./2.), dz * (k + 1./2.)};
        for (int i_part = 0; i_part < num_particles_in_cell; ++i_part) {
          const double x = dx * i + (i_part + 1) * dx / (num_particles_in_cell + 1);
          const double y = dy * j + (i_part + 1) * dy / (num_particles_in_cell + 1);
          const double z = dz * k + (i_part + 1) * dz / (num_particles_in_cell + 1);
          //const double weight = std::sqrt(x*x + y*y + z*z); // non-constant weight not supported
          constexpr double weight = 12.345;
          const mfem::Vector position {x, y, z};
          mfem::Vector velocity = center;
          mfem::Vector offset(3);
          if (i_part == 0) {
            offset = mfem::Vector {1., -1., 1.};
          } else if (i_part == 1) {
            offset = mfem::Vector {-1., 1., -1.};
          } else if (i_part == 2) {
            offset = mfem::Vector {1., 1., -1.};
          } else if (i_part == 3) {
            offset = mfem::Vector {-1., -1., 1.};
          }
          offset /= weight;

          velocity += offset;

          particles.addParticle({.position = position, .velocity = velocity, .element = i_elem, .species = electron, .weight = weight});
          particles.addParticle({.position = position, .velocity = velocity, .element = i_elem, .species = proton, .weight = weight});

          sum_of_weights += weight;
          sum_of_inverse += 1./weight;

        }

        mfem::Vector bulk = center;
        exact_moments_electron.emplace_back(MomentsInCell{.number_density = sum_of_weights / (dx * dy * dz), .bulk_velocity = bulk, .temperature = bias_correction * 3. * sum_of_inverse / sum_of_weights * electron_fac});
        exact_moments_proton.emplace_back(MomentsInCell{.number_density = sum_of_weights / (dx * dy * dz), .bulk_velocity = bulk, .temperature = bias_correction * 3. * sum_of_inverse / sum_of_weights * proton_fac});
        elem_ids.push_back(i_elem);
      }
    }
  }

  ParticleOperations particle_operations(
    discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    two_species
  );

  auto check_moments = [&] (MomentsInCell exact, const Species & species, int cell_id) {

    ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
    auto pic_number_density = particle_moments.number_density;
    auto pic_bulk_velocity = particle_moments.bulk_velocity;
    auto pic_temperature = particle_moments.temperature;
    MomentsInCell computed {.number_density = pic_number_density.at(species)(cell_id),
                            .bulk_velocity = mfem::Vector(pic_bulk_velocity.at(species).GetColumn(cell_id),3),
                            .temperature = pic_temperature.at(species)(cell_id) };

    EXPECT_NEAR(exact.number_density, computed.number_density, 1e-12);

    for (int i = 0; i < 3; i++) {
      EXPECT_NEAR(exact.bulk_velocity[i], computed.bulk_velocity[i], 1e-12);
    }

    EXPECT_NEAR(exact.temperature, computed.temperature, 1e-12);
  };

  for (int i_elem = 0; i_elem < num_elems; ++i_elem) {
    check_moments(exact_moments_electron[i_elem], electron, elem_ids[i_elem]);
    check_moments(exact_moments_proton[i_elem], proton, elem_ids[i_elem]);
  }

};


TEST(ParticleOperations, VarianceReducedMomentsAreExactForMaxwellianIn3D) {
  Species species{.charge = -constants::elementary_charge, .mass = constants::electron_mass};
  const std::unordered_map<std::string, Species> species_map{{"one", species}};
  constexpr double number_density = 1e22;
  constexpr double temperature = 300;
  mfem::Vector bulk_velocity({293.0,581.0,902.0});
  constexpr int num_particles = 20000;
  RandomNumberGenerator generator;

  const int num_elems = 5;
  constexpr int dg_order = 0;
  constexpr int num_equations = 5;
  constexpr mfem::Element::Type element_type = mfem::Element::HEXAHEDRON;
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
    num_elems,
    num_elems,
    num_elems,
    element_type
  ));

  Discretization dg_discretization(mesh.get(), dg_order, FETypes::DG, num_equations);

  constexpr int charge_order = 1;
  Discretization charge_discretization(mesh.get(), charge_order, FETypes::HGRAD);

  mfem::FiniteElementSpace finite_element_space = dg_discretization.getFeSpace();
  std::shared_ptr<DGEulerAssembly> operator_ptr = std::make_shared<DGEulerAssembly>(finite_element_space, species);
  std::vector<std::shared_ptr<DGEulerAssembly>> dg_operators({operator_ptr});
  DGEulerOperations dg_euler_operations(charge_discretization, dg_operators);

  std::vector<std::unique_ptr<SourceParameters>> list_of_parameters;
  list_of_parameters.push_back(std::make_unique<ConstantSourceParameters>(species, number_density, temperature,bulk_velocity));
  LowFidelityState low_fidelity_state = buildEulerState(dg_discretization, list_of_parameters);

  const SourceStateParameters source_state_parameters{
    .number_density = number_density,
    .bulk_velocity = bulk_velocity,
    .temperature = temperature,
  };

  ParticleContainer particles = loadParticles(
    ConstantSourceParameters(species, source_state_parameters, num_particles),
    generator,
    mesh,
    3
  );

  ParticleOperations particle_operations(
    charge_discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    species_map
  );
  VarianceReductionParameters variance_reduction_parameters;
  variance_reduction_parameters.strategy = VarianceReductionParameters::Strategy::EulerFluid;
  variance_reduction_parameters.cell_limiting = VarianceReductionParameters::CellLimiting::None;
  variance_reduction_parameters.use_variance_reduced_electric_field = false;
  particle_operations.setVarianceReductionParameters(variance_reduction_parameters);

  ParticleMoments variance_reduced_particle_moments = particle_operations.getVarianceReducedParticleMoments(particles,low_fidelity_state,dg_euler_operations,true);
  auto variance_reduced_number_density = variance_reduced_particle_moments.number_density;
  auto variance_reduced_bulk_velocity = variance_reduced_particle_moments.bulk_velocity;
  auto variance_reduced_temperature = variance_reduced_particle_moments.temperature;

  for (int elem_id = 0; elem_id < num_elems; ++elem_id)
  {
    EXPECT_DOUBLE_EQ(variance_reduced_number_density.at(species)(elem_id),number_density);
    EXPECT_DOUBLE_EQ(variance_reduced_bulk_velocity.at(species)(0,elem_id),bulk_velocity(0));
    EXPECT_DOUBLE_EQ(variance_reduced_bulk_velocity.at(species)(1,elem_id),bulk_velocity(1));
    EXPECT_DOUBLE_EQ(variance_reduced_bulk_velocity.at(species)(2,elem_id),bulk_velocity(2));
    EXPECT_DOUBLE_EQ(variance_reduced_temperature.at(species)(elem_id),temperature);
  }
}

TEST(ParticleOperations, VarianceReducedMomentsAndPICMomentsConvergeForKappa) {

  Species species{.charge = -constants::elementary_charge, .mass = constants::electron_mass};
  const std::unordered_map<std::string, Species> species_map{{"one", species}};
  constexpr double number_density = 1e22;
  constexpr double temperature = 300;
  mfem::Vector bulk_velocity({1.0, 0.0, 0.0});

  const std::vector<int> num_particles_list = {10,100,1000,10000,100000};

  const int num_elems = 5;
  constexpr int dg_order = 0;
  constexpr int num_equations = 5;
  std::shared_ptr<mfem::Mesh> mesh =
      std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems));
  Discretization dg_discretization(mesh.get(), dg_order, FETypes::DG, num_equations);

  constexpr int charge_order = 1;
  Discretization charge_discretization(mesh.get(), charge_order, FETypes::HGRAD);

  mfem::FiniteElementSpace finite_element_space = dg_discretization.getFeSpace();
  std::shared_ptr<DGEulerAssembly> operator_ptr =
      std::make_shared<DGEulerAssembly>(finite_element_space, species);
  std::vector<std::shared_ptr<DGEulerAssembly>> dg_operators({operator_ptr});
  DGEulerOperations dg_euler_operations(charge_discretization, dg_operators);

  std::vector<std::unique_ptr<SourceParameters>> list_of_parameters;
  list_of_parameters.push_back(std::make_unique<ConstantSourceParameters>(
      species, number_density, temperature, bulk_velocity));

  LowFidelityState low_fidelity_state = buildEulerState(dg_discretization, list_of_parameters);
  IntegratedCharge low_fidelity_charge_state =
      dg_euler_operations.assembleCharge(low_fidelity_state);
  mfem::Vector integrated_charge_vector = low_fidelity_charge_state.getIntegratedCharge();

  ParticleOperations particle_operations(
      charge_discretization,
      empty_particle_boundary_factory_list,
      default_reflecting_particle_boundary_factory,
      species_map
    );


  const SourceStateParameters source_state_parameters{
    .number_density = number_density,
    .bulk_velocity = bulk_velocity,
    .temperature = temperature,
    .kappa = 2.0
  };
  RandomNumberGenerator gen_for_n(12345);

  ParticleContainer particles_all = loadParticles(
    ConstantSourceParameters(species, source_state_parameters, num_particles_list[4]),
    gen_for_n,
    mesh,
    3
  );

  for (int num_particles : num_particles_list) {
    ParticleContainer particles = takePrefix(particles_all, num_particles);

    ParticleMoments variance_reduced_particle_moments = particle_operations.getVarianceReducedParticleMoments(particles,low_fidelity_state,dg_euler_operations,true);
    auto variance_reduced_number_density = variance_reduced_particle_moments.number_density;
    auto variance_reduced_bulk_velocity = variance_reduced_particle_moments.bulk_velocity;
    auto variance_reduced_temperature = variance_reduced_particle_moments.temperature;

    ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
    auto pic_number_density = particle_moments.number_density;
    auto pic_bulk_velocity = particle_moments.bulk_velocity;
    auto pic_temperature = particle_moments.temperature;

    double max_rel_error_number_density = 0.0;
    double max_rel_error_x_bulk_velocity = 0.0;
    double max_rel_error_y_bulk_velocity = 0.0;
    double max_rel_error_z_bulk_velocity = 0.0;
    double max_rel_error_temperature = 0.0;

    double prev_max_rel_error_number_density = std::numeric_limits<double>::infinity();
    double prev_max_rel_error_x_bulk_velocity = std::numeric_limits<double>::infinity();
    double prev_max_rel_error_y_bulk_velocity = std::numeric_limits<double>::infinity();
    double prev_max_rel_error_z_bulk_velocity = std::numeric_limits<double>::infinity();
    double prev_max_rel_error_temperature = std::numeric_limits<double>::infinity();

    for (int elem_id = 0; elem_id < num_elems; ++elem_id)
    {
      double vr = variance_reduced_number_density.at(species)(elem_id);
      double pic = pic_number_density.at(species)(elem_id);
      double denom = std::max(std::abs(pic), 1e-300);
      double rel_error_number_density = std::abs(vr - pic) / denom;
      max_rel_error_number_density = std::max(max_rel_error_number_density, rel_error_number_density);

      vr = variance_reduced_bulk_velocity.at(species)(0,elem_id);
      pic = pic_bulk_velocity.at(species)(0,elem_id);
      denom = std::max(std::abs(pic), 1e-300);
      double rel_error_x_bulk_velocity = std::abs(vr - pic) / denom;
      max_rel_error_x_bulk_velocity = std::max(max_rel_error_x_bulk_velocity, rel_error_x_bulk_velocity);

      vr = variance_reduced_bulk_velocity.at(species)(1,elem_id);
      pic = pic_bulk_velocity.at(species)(1,elem_id);
      denom = std::max(std::abs(pic), 1e-300);
      double rel_error_y_bulk_velocity = std::abs(vr - pic) / denom;
      max_rel_error_y_bulk_velocity = std::max(max_rel_error_y_bulk_velocity, rel_error_y_bulk_velocity);

      vr = variance_reduced_bulk_velocity.at(species)(2,elem_id);
      pic = pic_bulk_velocity.at(species)(2,elem_id);
      denom = std::max(std::abs(pic), 1e-300);
      double rel_error_z_bulk_velocity = std::abs(vr - pic) / denom;
      max_rel_error_z_bulk_velocity = std::max(max_rel_error_z_bulk_velocity, rel_error_z_bulk_velocity);

      vr = variance_reduced_temperature.at(species)(elem_id);
      pic = pic_temperature.at(species)(elem_id);
      denom = std::max(std::abs(pic), 1e-300);
      double rel_error_temperature = std::abs(vr - pic) / denom;
      max_rel_error_temperature = std::max(max_rel_error_temperature, rel_error_temperature);
    }

    EXPECT_LE(max_rel_error_number_density, prev_max_rel_error_number_density);
    prev_max_rel_error_number_density = max_rel_error_number_density;

    EXPECT_LE(max_rel_error_x_bulk_velocity, prev_max_rel_error_x_bulk_velocity);
    prev_max_rel_error_x_bulk_velocity = max_rel_error_x_bulk_velocity;

    EXPECT_LE(max_rel_error_y_bulk_velocity, prev_max_rel_error_y_bulk_velocity);
    prev_max_rel_error_y_bulk_velocity = max_rel_error_y_bulk_velocity;

    EXPECT_LE(max_rel_error_z_bulk_velocity, prev_max_rel_error_z_bulk_velocity);
    prev_max_rel_error_z_bulk_velocity = max_rel_error_z_bulk_velocity;

    EXPECT_LE(max_rel_error_temperature, prev_max_rel_error_temperature);
    prev_max_rel_error_temperature = max_rel_error_temperature;
  }
}

TEST(ParticleOperations, VarianceReducedMomentsMatchPICForSpeciesMissingLowFidelityState) {
  const int num_elems = 1;
  std::shared_ptr<mfem::Mesh> mesh =
    std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems, .234));
  constexpr int dg_order = 0;
  constexpr int num_equations = 5;
  Discretization dg_discretization(mesh.get(), dg_order, FETypes::DG, num_equations);
  constexpr int charge_order = 1;
  Discretization charge_discretization(mesh.get(), charge_order, FETypes::HGRAD);

  const Species species_a{.charge = 1.0, .mass = 1.0};
  const Species species_b{.charge = 2.0, .mass = 2.0};

  const mfem::Vector nominal_bulk_velocity_a({300.0, 0.0, 0.0});
  const mfem::Vector nominal_bulk_velocity_b({-150.0, 0.0, 0.0});

  constexpr double temperature_a = 11600.0;
  constexpr double temperature_b = 8000.0;

  constexpr double number_density_a = 1.0e18;
  constexpr double number_density_b = 2.5e17;

  constexpr int num_particles_a = 15000;
  constexpr int num_particles_b = 15000;

  mfem::FiniteElementSpace finite_element_space = dg_discretization.getFeSpace();
  std::shared_ptr<DGEulerAssembly> operator_ptr =
      std::make_shared<DGEulerAssembly>(finite_element_space, species_a);
  std::vector<std::shared_ptr<DGEulerAssembly>> dg_operators({operator_ptr});
  DGEulerOperations dg_euler_operations(charge_discretization, dg_operators);

  std::vector<std::unique_ptr<SourceParameters>> list_of_parameters;
  list_of_parameters.push_back(std::make_unique<ConstantSourceParameters>(
      species_a, number_density_a, temperature_a, nominal_bulk_velocity_a));
  LowFidelityState low_fidelity_state = buildEulerState(dg_discretization, list_of_parameters);

  RandomNumberGenerator generator(12345);
  const SourceStateParameters source_state_parameters_a{
    .number_density = number_density_a,
    .bulk_velocity  = nominal_bulk_velocity_a,
    .temperature    = temperature_a,
    .kappa = 2.0
  };
  const SourceStateParameters source_state_parameters_b{
    .number_density = number_density_b,
    .bulk_velocity  = nominal_bulk_velocity_b,
    .temperature    = temperature_b,
    .kappa = 3.0
  };

  ParticleContainer particles_a = loadParticles(
    ConstantSourceParameters(species_a, source_state_parameters_a, num_particles_a),
    generator,
    mesh,3);

  ParticleContainer particles_b = loadParticles(
    ConstantSourceParameters(species_b, source_state_parameters_b, num_particles_b),
    generator,
    mesh,3);

  ParticleContainer particles = particles_a;
  particles.addParticles(particles_b);

  const std::unordered_map<std::string, Species> two_species {{"species_a", species_a}, {"species_b", species_b}};
  ParticleOperations particle_operations(
    charge_discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    two_species);

  ParticleMoments variance_reduced_particle_moments = particle_operations.getVarianceReducedParticleMoments(particles,low_fidelity_state,dg_euler_operations,true);
  auto variance_reduced_number_density = variance_reduced_particle_moments.number_density;
  auto variance_reduced_bulk_velocity = variance_reduced_particle_moments.bulk_velocity;
  auto variance_reduced_temperature = variance_reduced_particle_moments.temperature;

  ParticleMoments particle_moments = particle_operations.getParticleMoments(particles);
  auto pic_number_density = particle_moments.number_density;
  auto pic_bulk_velocity = particle_moments.bulk_velocity;
  auto pic_temperature = particle_moments.temperature;

  const double standard_number_density_b = pic_number_density.at(species_b)(0);
  mfem::Vector standard_bulk_velocity_b;
  pic_bulk_velocity.at(species_b).GetColumn(0, standard_bulk_velocity_b);

  const double standard_temperature_b = pic_temperature.at(species_b)(0);

  const double variance_reduced_number_density_b = variance_reduced_number_density.at(species_b)(0);

  mfem::Vector variance_reduced_bulk_velocity_b;
  variance_reduced_bulk_velocity.at(species_b).GetColumn(0, variance_reduced_bulk_velocity_b);

  const double variance_reduced_temperature_b =
  variance_reduced_temperature.at(species_b)(0);

  EXPECT_NEAR(variance_reduced_number_density_b, standard_number_density_b, 1e-6);

  for (int i = 0; i < 3; ++i) {
    EXPECT_NEAR(variance_reduced_bulk_velocity_b[i], standard_bulk_velocity_b[i], 1e-6);
  }
  EXPECT_NEAR(variance_reduced_temperature_b, standard_temperature_b,1e-6);
}

struct OneDimensionalMaxwellianVarianceReductionSetup {
  static constexpr int num_elems = 8;
  static constexpr int velocity_dims = 1;
  static constexpr double number_density = 1e18;
  static constexpr double temperature = 11604.5;
  const Species species{.charge = -constants::elementary_charge, .mass = constants::electron_mass, .name = "electron"};
  const mfem::Vector bulk_velocity{2.0e5, 0.0, 0.0};
  std::shared_ptr<mfem::Mesh> mesh = std::make_shared<mfem::Mesh>(mfem::Mesh::MakeCartesian1D(num_elems, 1e-3));
  Discretization charge_discretization{mesh.get(), 1, FETypes::HGRAD};
  ParticleContainer particles;
  ParticleOperations particle_operations{
    charge_discretization,
    empty_particle_boundary_factory_list,
    default_reflecting_particle_boundary_factory,
    {{"electron", species}},
    velocity_dims};

  OneDimensionalMaxwellianVarianceReductionSetup() {
    RandomNumberGenerator generator(2468);
    const SourceStateParameters source_state_parameters{
      .number_density = number_density,
      .bulk_velocity = bulk_velocity,
      .temperature = temperature,
    };
    particles = loadParticles(
      ConstantSourceParameters(species, source_state_parameters, 4000),
      generator,
      mesh,
      velocity_dims);
  }

  void useUniformMaxwellian(
    const double reference_number_density,
    const VarianceReductionParameters::CellLimiting cell_limiting = VarianceReductionParameters::CellLimiting::None,
    const double reference_temperature_ratio = 1.0,
    const bool conserve_charge = false
  ) {
    VarianceReductionParameters variance_reduction_parameters;
    variance_reduction_parameters.strategy = VarianceReductionParameters::Strategy::UniformMaxwellian;
    variance_reduction_parameters.reference_number_density = reference_number_density;
    variance_reduction_parameters.reference_bulk_velocity = {bulk_velocity(0), bulk_velocity(1), bulk_velocity(2)};
    variance_reduction_parameters.reference_temperature = reference_temperature_ratio * temperature;
    variance_reduction_parameters.cell_limiting = cell_limiting;
    variance_reduction_parameters.conserve_variance_reduced_charge = conserve_charge;
    particle_operations.setVarianceReductionParameters(variance_reduction_parameters);
  }

  mfem::Vector uniformCharge(const double charge_density) {
    mfem::ConstantCoefficient charge_density_coefficient(charge_density);
    mfem::LinearForm charge(&charge_discretization.getFeSpace());
    charge.AddDomainIntegrator(new mfem::DomainLFIntegrator(charge_density_coefficient));
    charge.Assemble();
    return charge;
  }
};

TEST(ParticleOperations, PlugInTemperatureOmitsTheSmallSampleBiasCorrection) {
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  for (Particle& particle : setup.particles) {
    particle.weight = 1.0;
  }

  const ParticleMoments moments = setup.particle_operations.getParticleMoments(setup.particles);

  std::vector<int> num_particles_per_cell(setup.num_elems, 0);
  for (const Particle& particle : setup.particles) {
    num_particles_per_cell[particle.element] += 1;
  }
  for (int elem_id = 0; elem_id < setup.num_elems; ++elem_id) {
    const int num_particles_in_cell = num_particles_per_cell[elem_id];
    if (num_particles_in_cell == 0) continue;
    const double temperature = moments.temperature.at(setup.species)(elem_id);
    const double expected = temperature * (num_particles_in_cell - 1.0) / num_particles_in_cell;
    EXPECT_NEAR(moments.plug_in_temperature.at(setup.species)(elem_id), expected, 1e-12 * temperature);
  }
}

TEST(ParticleOperations, VarianceReducedChargeWithUniformMaxwellianIsExactWithoutLowFidelityModel) {
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  setup.useUniformMaxwellian(setup.number_density);

  const IntegratedCharge variance_reduced_charge = setup.particle_operations.assembleVarianceReducedCharge(setup.particles);
  const mfem::Vector expected_charge = setup.uniformCharge(setup.species.charge * setup.number_density);

  for (int dof = 0; dof < expected_charge.Size(); ++dof) {
    EXPECT_NEAR(variance_reduced_charge.getIntegratedCharge()(dof), expected_charge(dof), 1e-12 * std::abs(expected_charge(dof)));
  }
}

TEST(ParticleOperations, VarianceReducedMomentsWithUniformMaxwellianIgnoreLowFidelityModel) {
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  setup.useUniformMaxwellian(setup.number_density);

  // A fluid that disagrees with the particles; the uniform Maxwellian must be used instead.
  Discretization dg_discretization(setup.mesh.get(), 0, FETypes::DG, 5);
  std::shared_ptr<DGEulerAssembly> operator_ptr = std::make_shared<DGEulerAssembly>(dg_discretization.getFeSpace(), setup.species);
  std::vector<std::shared_ptr<DGEulerAssembly>> dg_operators({operator_ptr});
  DGEulerOperations dg_euler_operations(setup.charge_discretization, dg_operators);
  std::vector<std::unique_ptr<SourceParameters>> list_of_parameters;
  list_of_parameters.push_back(std::make_unique<ConstantSourceParameters>(
    setup.species, 0.5 * setup.number_density, 2.0 * setup.temperature, mfem::Vector({0.0, 0.0, 0.0})));
  LowFidelityState low_fidelity_state = buildEulerState(dg_discretization, list_of_parameters);

  const ParticleMoments with_fluid = setup.particle_operations.getVarianceReducedParticleMoments(
    setup.particles, low_fidelity_state, dg_euler_operations, true);
  const ParticleMoments without_fluid = setup.particle_operations.getVarianceReducedParticleMoments(setup.particles, true);

  for (const ParticleMoments& moments : {with_fluid, without_fluid}) {
    for (int elem_id = 0; elem_id < setup.num_elems; ++elem_id) {
      EXPECT_NEAR(moments.number_density.at(setup.species)(elem_id), setup.number_density, 1e-12 * setup.number_density);
      EXPECT_NEAR(moments.bulk_velocity.at(setup.species)(0, elem_id), setup.bulk_velocity(0), 1e-9 * setup.bulk_velocity(0));
      EXPECT_NEAR(moments.temperature.at(setup.species)(elem_id), setup.temperature, 1e-9 * setup.temperature);
    }
  }
}

TEST(ParticleOperations, VarianceReducedBulkVelocityWithUniformMaxwellianWeightsReferenceVelocityByDensity) {
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  // f_LF = 2 f at every particle, so each particle's noise reducing factor is exactly -1
  const double reference_number_density = 2.0 * setup.number_density;
  setup.useUniformMaxwellian(reference_number_density);

  const ParticleMoments variance_reduced = setup.particle_operations.getVarianceReducedParticleMoments(setup.particles, true);
  const ParticleMoments pic = setup.particle_operations.getParticleMoments(setup.particles);

  for (int elem_id = 0; elem_id < setup.num_elems; ++elem_id) {
    const double pic_number_density = pic.number_density.at(setup.species)(elem_id);
    const double pic_velocity = pic.bulk_velocity.at(setup.species)(0, elem_id);
    const double expected_number_density = reference_number_density - pic_number_density;
    const double expected_velocity =
      (reference_number_density * setup.bulk_velocity(0) - pic_number_density * pic_velocity) / expected_number_density;

    EXPECT_NEAR(variance_reduced.number_density.at(setup.species)(elem_id), expected_number_density, 1e-10 * setup.number_density);
    EXPECT_NEAR(variance_reduced.bulk_velocity.at(setup.species)(0, elem_id), expected_velocity, 1e-8 * std::abs(expected_velocity));
  }
}

TEST(ParticleOperations, VarianceReducedBulkVelocityFallsBackToPICWhereVarianceReducedDensityIsNotPositive) {
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  // f_LF = 3 f at every particle, so each particle's factor is exactly -2 and
  // n_VR = n_ref - 2 n_PIC. With n_ref = n0, n_VR < 0 wherever n_PIC > n0 / 2, i.e. everywhere.
  setup.useUniformMaxwellian(setup.number_density);
  for (Particle& particle : setup.particles) {
    particle.particle_distribution_function_value /= 3.0;
  }

  const ParticleMoments variance_reduced = setup.particle_operations.getVarianceReducedParticleMoments(setup.particles, true);
  const ParticleMoments pic = setup.particle_operations.getParticleMoments(setup.particles);

  for (int elem_id = 0; elem_id < setup.num_elems; ++elem_id) {
    ASSERT_LT(variance_reduced.number_density.at(setup.species)(elem_id), 0.0);
    for (int vel_dim = 0; vel_dim < 3; ++vel_dim) {
      const double velocity = variance_reduced.bulk_velocity.at(setup.species)(vel_dim, elem_id);
      EXPECT_TRUE(std::isfinite(velocity));
      EXPECT_DOUBLE_EQ(velocity, pic.bulk_velocity.at(setup.species)(vel_dim, elem_id));
    }
  }
}

TEST(ParticleOperations, VarianceReducedChargeRespectsCellLimiting) {
  using CellLimiting = VarianceReductionParameters::CellLimiting;
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  // f_LF = 3 f at every particle, so each particle's noise reducing factor is exactly -2.
  // That fails both cell limiting rules: |-2| >= 1, and sum w^2 (-2)^2 = 4 sum w^2.
  const double reference_number_density = 3.0 * setup.number_density;
  const mfem::Vector pic_charge = setup.particle_operations.assembleCharge(setup.particles).getIntegratedCharge();
  const mfem::Vector control_variate_charge = setup.uniformCharge(setup.species.charge * reference_number_density);

  setup.useUniformMaxwellian(reference_number_density, CellLimiting::None);
  const mfem::Vector unlimited_charge = setup.particle_operations.assembleVarianceReducedCharge(setup.particles).getIntegratedCharge();

  for (const CellLimiting cell_limiting : {CellLimiting::EveryParticle, CellLimiting::Variance}) {
    setup.useUniformMaxwellian(reference_number_density, cell_limiting);
    const mfem::Vector limited_charge = setup.particle_operations.assembleVarianceReducedCharge(setup.particles).getIntegratedCharge();

    for (int dof = 0; dof < pic_charge.Size(); ++dof) {
      const double scale = std::abs(control_variate_charge(dof));
      EXPECT_NEAR(limited_charge(dof), pic_charge(dof), 1e-12 * scale);
    }
  }
  for (int dof = 0; dof < pic_charge.Size(); ++dof) {
    const double scale = std::abs(control_variate_charge(dof));
    EXPECT_NEAR(unlimited_charge(dof), -2.0 * pic_charge(dof) + control_variate_charge(dof), 1e-12 * scale);
  }
}

TEST(ParticleOperations, VarianceReducedMomentsRespectCellLimiting) {
  using CellLimiting = VarianceReductionParameters::CellLimiting;
  OneDimensionalMaxwellianVarianceReductionSetup setup;

  for (const CellLimiting cell_limiting : {CellLimiting::EveryParticle, CellLimiting::Variance}) {
    setup.useUniformMaxwellian(3.0 * setup.number_density, cell_limiting);

    const ParticleMoments variance_reduced = setup.particle_operations.getVarianceReducedParticleMoments(setup.particles, true);
    const ParticleMoments pic = setup.particle_operations.getParticleMoments(setup.particles);

    for (int elem_id = 0; elem_id < setup.num_elems; ++elem_id) {
      EXPECT_DOUBLE_EQ(variance_reduced.number_density.at(setup.species)(elem_id), pic.number_density.at(setup.species)(elem_id));
      EXPECT_DOUBLE_EQ(variance_reduced.bulk_velocity.at(setup.species)(0, elem_id), pic.bulk_velocity.at(setup.species)(0, elem_id));
      EXPECT_DOUBLE_EQ(variance_reduced.temperature.at(setup.species)(elem_id), pic.temperature.at(setup.species)(elem_id));
    }
  }
}

TEST(ParticleOperations, VarianceCellLimitingKeepsVarianceReductionWhereEveryParticleRuleDoesNot) {
  using CellLimiting = VarianceReductionParameters::CellLimiting;
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  // A control variate 20% too hot: the mean of (1 - f_LF / f)^2 is about 0.02, so variance reduction
  // works well on average, but f_LF / f >= 2 beyond about 3.1 thermal speeds (~0.2% of particles).
  // With ~500 particles per element most elements contain such a particle.
  constexpr double reference_temperature_ratio = 1.2;
  const mfem::Vector pic_number_density = setup.particle_operations.getParticleMoments(setup.particles).number_density.at(setup.species);

  auto elements_using_variance_reduction = [&](const CellLimiting cell_limiting) {
    setup.useUniformMaxwellian(setup.number_density, cell_limiting, reference_temperature_ratio);
    const mfem::Vector number_density =
      setup.particle_operations.getVarianceReducedParticleMoments(setup.particles, true).number_density.at(setup.species);
    int count = 0;
    for (int elem_id = 0; elem_id < setup.num_elems; ++elem_id) {
      // A VR element differs from PIC; a fallen-back element equals it exactly
      if (number_density(elem_id) != pic_number_density(elem_id)) ++count;
    }
    return count;
  };

  const int every_particle = elements_using_variance_reduction(CellLimiting::EveryParticle);
  const int variance = elements_using_variance_reduction(CellLimiting::Variance);

  EXPECT_EQ(variance, setup.num_elems);
  EXPECT_LT(every_particle, setup.num_elems);
}

TEST(ParticleOperations, ConservedVarianceReducedChargeRescalesEstimateToMatchPICTotal) {
  using CellLimiting = VarianceReductionParameters::CellLimiting;
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  // A control variate that is too dense and too hot, so f_LF / f varies between particles and the particles'
  // estimate of the control variate charge differs from its integrated charge by sampling noise
  constexpr double reference_density_ratio = 1.3;
  constexpr double reference_temperature_ratio = 1.2;
  const mfem::Vector pic_charge = setup.particle_operations.assembleCharge(setup.particles).getIntegratedCharge();
  const mfem::Vector control_variate_charge =
    setup.uniformCharge(setup.species.charge * reference_density_ratio * setup.number_density);

  setup.useUniformMaxwellian(
    reference_density_ratio * setup.number_density, CellLimiting::None, reference_temperature_ratio, false);
  const mfem::Vector unconserved_charge = setup.particle_operations.assembleVarianceReducedCharge(setup.particles).getIntegratedCharge();
  setup.useUniformMaxwellian(
    reference_density_ratio * setup.number_density, CellLimiting::None, reference_temperature_ratio, true);
  const mfem::Vector conserved_charge = setup.particle_operations.assembleVarianceReducedCharge(setup.particles).getIntegratedCharge();

  // Without cell limiting every DOF is variance reduced, so unconserved = PIC - estimate + control variate
  mfem::Vector estimated_control_variate_charge(pic_charge);
  estimated_control_variate_charge -= unconserved_charge;
  estimated_control_variate_charge += control_variate_charge;
  const double scale = control_variate_charge.Sum() / estimated_control_variate_charge.Sum();

  EXPECT_GT(std::abs(unconserved_charge.Sum() - pic_charge.Sum()), 1e-6 * std::abs(pic_charge.Sum()));
  EXPECT_NEAR(conserved_charge.Sum(), pic_charge.Sum(), 1e-12 * std::abs(pic_charge.Sum()));
  for (int dof = 0; dof < pic_charge.Size(); ++dof) {
    const double expected = unconserved_charge(dof) + (1.0 - scale) * estimated_control_variate_charge(dof);
    EXPECT_NEAR(conserved_charge(dof), expected, 1e-12 * std::abs(control_variate_charge(dof)));
  }
}

TEST(ParticleOperations, UniformMaxwellianOnlyAppliesToListedSpecies) {
  OneDimensionalMaxwellianVarianceReductionSetup setup;
  VarianceReductionParameters variance_reduction_parameters;
  variance_reduction_parameters.strategy = VarianceReductionParameters::Strategy::UniformMaxwellian;
  variance_reduction_parameters.reference_species = {"some_other_species"};
  variance_reduction_parameters.reference_number_density = 3.0 * setup.number_density;
  variance_reduction_parameters.reference_temperature = setup.temperature;
  setup.particle_operations.setVarianceReductionParameters(variance_reduction_parameters);

  const mfem::Vector pic_charge = setup.particle_operations.assembleCharge(setup.particles).getIntegratedCharge();
  const mfem::Vector variance_reduced_charge = setup.particle_operations.assembleVarianceReducedCharge(setup.particles).getIntegratedCharge();

  for (int dof = 0; dof < pic_charge.Size(); ++dof) {
    EXPECT_DOUBLE_EQ(variance_reduced_charge(dof), pic_charge(dof));
  }
}

} // namespace
