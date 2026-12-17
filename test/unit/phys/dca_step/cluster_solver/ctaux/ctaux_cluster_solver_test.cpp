// Copyright (C) 2026 UT-Battelle, LLC
// All rights reserved.
//
// See LICENSE for terms of usage.
// See CITATION.md for citation guidelines, if DCA++ is used for scientific publications.
//
// Author: Rohan Nain (153962959+33ron33@users.noreply.github.com)
//
// This file tests the normalization of the equal-time measurements (additional time
// measurements) collected by CtauxClusterSolver over several MPI ranks.
//
// The equal-time measurements are reduced over all ranks with an ordinary sum and must therefore
// be normalized by the accumulated sign summed over all ranks. This must also hold in the last
// iteration with JACK_KNIFE error computation, where the single-particle measurement is collected
// as a leave-one-out sum.
//
// The input runs two iterations of a 2x2 Hubbard cluster. "dump-every-iteration" enables the
// equal-time accumulation in the first iteration, which therefore uses the ordinary collection;
// the second (last) iteration uses JACK_KNIFE. The number of measurements is not divisible by the
// number of ranks, so the accumulated signs differ between ranks.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "dca/testing/gtest_h_w_warning_blocking.h"

using Scalar = double;

#include "test/mock_mcconfig.hpp"
namespace dca {
namespace config {
using McOptions = MockMcOptions<Scalar>;
}  // namespace config
}  // namespace dca

#include "dca/function/util/difference.hpp"
#include "dca/io/json/json_reader.hpp"
#include "dca/math/random/std_random_wrapper.hpp"
#include "dca/parallel/no_threading/no_threading.hpp"
#include "dca/phys/dca_data/dca_data.hpp"
#include "dca/phys/dca_loop/dca_loop_data.hpp"
#include "dca/phys/dca_step/cluster_solver/ctaux/ctaux_cluster_solver.hpp"
#include "dca/phys/domains/cluster/symmetries/point_groups/2d/holohedries_2d.hpp"
#include "dca/phys/models/analytic_hamiltonians/square_lattice.hpp"
#include "dca/phys/models/tight_binding_model.hpp"
#include "dca/phys/parameters/parameters.hpp"
#include "dca/profiling/null_profiler.hpp"
#include "dca/testing/dca_mpi_test_environment.hpp"
#include "dca/testing/minimalist_printer.hpp"

dca::testing::DcaMpiTestEnvironment* dca_test_env;

namespace {

using Concurrency = dca::testing::DcaMpiTestEnvironment::ConcurrencyType;
using RngType = dca::math::random::StdRandomWrapper<std::mt19937_64>;
using Lattice = dca::phys::models::square_lattice<dca::phys::domains::D4>;
using Model = dca::phys::models::TightBindingModel<Lattice>;
using Parameters =
    dca::phys::params::Parameters<Concurrency, dca::parallel::NoThreading, dca::profiling::NullProfiler,
                                  Model, RngType, dca::ClusterSolverId::CT_AUX,
                                  dca::NumericalTraits<dca::util::RealAlias<Scalar>, Scalar>>;
using Data = dca::phys::DcaData<Parameters>;
using BaseSolver = dca::phys::solver::CtauxClusterSolver<dca::linalg::CPU, Parameters, Data>;

// Gives the test read access to the accumulator of the solver.
class CtauxClusterSolverWrapper : public BaseSolver {
public:
  using BaseSolver::BaseSolver;

  auto& getAccumulator() {
    return accumulator_;
  }
};

using Accumulator =
    std::decay_t<decltype(std::declval<CtauxClusterSolverWrapper&>().getAccumulator())>;

// The equal-time measurements of one rank.
struct EqualTimeMeasurements {
  std::decay_t<decltype(std::declval<Accumulator&>().get_G_r_t())> G_r_t;
  std::decay_t<decltype(std::declval<Accumulator&>().get_G_r_t_stddev())> G_r_t_stddev;
  std::decay_t<decltype(std::declval<Accumulator&>().get_charge_cluster_moment())> charge;
  std::decay_t<decltype(std::declval<Accumulator&>().get_magnetic_cluster_moment())> magnetic;
  std::decay_t<decltype(std::declval<Accumulator&>().get_dwave_pp_correlator())> dwave;

  void copyFrom(Accumulator& accumulator) {
    G_r_t = accumulator.get_G_r_t();
    G_r_t_stddev = accumulator.get_G_r_t_stddev();
    charge = accumulator.get_charge_cluster_moment();
    magnetic = accumulator.get_magnetic_cluster_moment();
    dwave = accumulator.get_dwave_pp_correlator();
  }

  void sum(const Concurrency& concurrency) {
    concurrency.sum(G_r_t);
    concurrency.sum(G_r_t_stddev);
    concurrency.sum(charge);
    concurrency.sum(magnetic);
    concurrency.sum(dwave);
  }
};

struct IterationResult {
  int n_ranks = 0;
  bool jackknife = false;
  bool equal_time_accumulation = false;
  double requested_measurements = 0;  // Total over all ranks, as given in the input.
  double local_measurements = 0;
  double total_measurements = 0;     // Measurements performed, summed over all ranks.
  double local_sign = 0;             // Accumulated sign of this rank, S_i.
  double full_sign = 0;              // Accumulated sign summed over all ranks, S.
  EqualTimeMeasurements summed;      // Unnormalized measurements summed over all ranks.
  EqualTimeMeasurements normalized;  // Measurements after CtauxClusterSolver::finalize.
  std::decay_t<decltype(std::declval<Data&>().G_r_t)> data_G_r_t;
};

template <class F>
double maxAbs(const F& f) {
  double result = 0;
  for (int i = 0; i < f.size(); ++i)
    result = std::max(result, double(std::abs(f(i))));
  return result;
}

template <class F>
F divided(F f, const double denominator) {
  f /= denominator;
  return f;
}

}  // namespace

class CtauxClusterSolverTest : public ::testing::Test {
protected:
  // Runs all iterations once; every rank executes the same sequence of collective calls.
  static void SetUpTestCase() {
    Concurrency& concurrency = dca_test_env->concurrency;

    Parameters parameters("", concurrency);
    parameters.read_input_and_broadcast<dca::io::JSONReader>(dca_test_env->input_file_name);
    parameters.update_model();
    parameters.update_domains();

    Data data(parameters);
    data.initialize();

    CtauxClusterSolverWrapper solver(parameters, data, nullptr);
    dca::phys::DcaLoopData<Parameters> loop_data;

    const int iterations = parameters.get_dca_iterations();
    results_.resize(iterations);

    for (int iteration = 0; iteration < iterations; ++iteration) {
      IterationResult& result = results_[iteration];

      solver.initialize(iteration);
      solver.integrate();

      Accumulator& accumulator = solver.getAccumulator();
      result.n_ranks = concurrency.number_of_processors();
      result.jackknife =
          iteration == iterations - 1 &&
          parameters.get_error_computation_type() == dca::phys::ErrorComputationType::JACK_KNIFE;
      result.equal_time_accumulation = accumulator.perform_equal_time_accumulation();
      result.requested_measurements = parameters.get_measurements()[iteration];
      result.local_measurements = accumulator.get_number_of_measurements();
      result.local_sign = accumulator.get_accumulated_phase();

      if (!result.equal_time_accumulation)
        throw std::logic_error("The input must enable the equal-time accumulation.");

      // Independent reduction of the local, not yet normalized, measurements.
      result.summed.copyFrom(accumulator);
      result.summed.sum(concurrency);
      result.full_sign = result.local_sign;
      concurrency.sum(result.full_sign);
      result.total_measurements = result.local_measurements;
      concurrency.sum(result.total_measurements);

      solver.finalize(loop_data);

      result.normalized.copyFrom(accumulator);
      result.data_G_r_t = data.G_r_t;
    }
  }

  static void TearDownTestCase() {
    results_.clear();
  }

  // Checks that every equal-time measurement is the sum over ranks normalized by the full sign.
  // It performs no collective operation, so an early return on one rank cannot block the others.
  // difference(expected, f).l_inf is max|f - expected| / max|expected|; the measurements are first
  // checked to be nonzero, so the relative differences are well defined.
  static void checkFullSignNormalization(const IterationResult& r) {
    using dca::func::util::difference;
    constexpr double tolerance = 1e-12;

    ASSERT_TRUE(r.equal_time_accumulation);
    ASSERT_TRUE(std::isfinite(r.full_sign));
    ASSERT_NE(0., r.full_sign);
    EXPECT_EQ(r.requested_measurements, r.total_measurements);

    // The measurements were populated.
    ASSERT_GT(maxAbs(r.summed.G_r_t), 0.);
    ASSERT_GT(maxAbs(r.summed.G_r_t_stddev), 0.);
    ASSERT_GT(maxAbs(r.summed.charge), 0.);
    ASSERT_GT(maxAbs(r.summed.magnetic), 0.);
    ASSERT_GT(maxAbs(r.summed.dwave), 0.);

    const double S = r.full_sign;
    // Factor by which a normalization with the leave-one-out sign S - S_i would deviate. On a
    // single rank the leave-one-out sum is not formed (leaveOneOutSum is a no-op).
    const double leave_one_out_factor = r.n_ranks > 1 ? S / (S - r.local_sign) : 1.;

    EXPECT_GE(tolerance, difference(divided(r.summed.G_r_t, S), r.normalized.G_r_t).l_inf);
    EXPECT_GE(tolerance,
              difference(divided(r.summed.G_r_t_stddev, S * std::sqrt(r.requested_measurements)),
                         r.normalized.G_r_t_stddev)
                  .l_inf);
    EXPECT_GE(tolerance, difference(divided(r.summed.charge, S), r.normalized.charge).l_inf)
        << "applied normalization relative to 1/S: "
        << r.normalized.charge(0) / (r.summed.charge(0) / S)
        << ", leave-one-out factor S/(S-S_i): " << leave_one_out_factor;
    EXPECT_GE(tolerance, difference(divided(r.summed.magnetic, S), r.normalized.magnetic).l_inf);
    EXPECT_GE(tolerance, difference(divided(r.summed.dwave, S), r.normalized.dwave).l_inf);

    // The solver stores the normalized G_r_t in the data.
    EXPECT_EQ(0., difference(r.normalized.G_r_t, r.data_G_r_t).l_inf);
  }

  static std::vector<IterationResult> results_;
};

std::vector<IterationResult> CtauxClusterSolverTest::results_;

TEST_F(CtauxClusterSolverTest, NonJackknifeEqualTimeNormalization) {
  ASSERT_LE(2u, results_.size());
  const IterationResult& r = results_.front();
  EXPECT_FALSE(r.jackknife);
  checkFullSignNormalization(r);
}

TEST_F(CtauxClusterSolverTest, JackknifeEqualTimeNormalization) {
  ASSERT_LE(2u, results_.size());
  const IterationResult& r = results_.back();
  ASSERT_TRUE(r.jackknife);
  checkFullSignNormalization(r);
}

// The accumulator adds charge_val = G_up * G_dn and magnetic_val = 1 - 2 * G_up * G_dn, with the
// same sign, for every measurement. Hence 2 * charge + magnetic equals the accumulated sign used
// for the normalization of the full sum, divided by that normalization: exactly 1 if the full
// sum is normalized by the full sign. This is an identity of the estimator, independent of the
// filling and of the statistics; it is not the physical relation <m^2> = n - 2 <n_up n_dn>.
TEST_F(CtauxClusterSolverTest, ChargeMagneticMomentIdentity) {
  constexpr double tolerance = 1e-12;
  ASSERT_LE(2u, results_.size());

  for (std::size_t iteration = 0; iteration < results_.size(); ++iteration) {
    const auto& charge = results_[iteration].normalized.charge;
    const auto& magnetic = results_[iteration].normalized.magnetic;
    ASSERT_EQ(charge.size(), magnetic.size());

    double deviation = 0;
    for (int i = 0; i < charge.size(); ++i)
      deviation = std::max(deviation, std::abs(2. * charge(i) + magnetic(i) - 1.));

    EXPECT_GE(tolerance, deviation) << "iteration " << iteration
                                    << ": 2 * charge + magnetic = " << 2. * charge(0) + magnetic(0);
  }
}

int main(int argc, char** argv) {
  int result = 0;

  ::testing::InitGoogleTest(&argc, argv);

  dca::parallel::MPIConcurrency concurrency(argc, argv);
  dca_test_env = new dca::testing::DcaMpiTestEnvironment(
      concurrency, DCA_SOURCE_DIR
      "/test/unit/phys/dca_step/cluster_solver/ctaux/ctaux_cluster_solver_test_input.json");
  ::testing::AddGlobalTestEnvironment(dca_test_env);

  ::testing::TestEventListeners& listeners = ::testing::UnitTest::GetInstance()->listeners();

  if (dca_test_env->concurrency.id() != 0) {
    delete listeners.Release(listeners.default_result_printer());
    listeners.Append(new dca::testing::MinimalistPrinter);
  }

  result = RUN_ALL_TESTS();

  return result;
}
