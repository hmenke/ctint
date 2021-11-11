#pragma once
#include "../qmc_config.hpp"
#include "../nfft_buf.hpp"
#include "../container_set.hpp"

namespace triqs_ctint::measures {

  /**
  * Measure of $\chi_{ABC}(\tau)$ by operator insertion
  */
  struct chiABC_tau {

    chiABC_tau(params_t const &params_, qmc_config_t &qmc_config_, container_set *results);

    /// Accumulate M_tau using binning
    void accumulate(mc_weight_t sign);

    /// Collect results and normalize
    void collect_results(mpi::communicator const &comm);

    private:
    // Capture the parameters FIXME We cannot choose const, as we call try_insert
    params_t const &params;

    // The Monte-Carlo configuration
    qmc_config_t &qmc_config;

    // Container for the accumulation
    gf_view<imtime> chiABC_tau_;

    // The bosonic operator vectors
    using op_term_t = std::tuple<
        dcomplex, // prefactor
        std::vector<std::pair<int, int>>, // list of (block, index) for c_dag
        std::vector<std::pair<int, int>>  // list of (block, index) for c
        >;
    std::vector<std::vector<op_term_t>> op_vec;

    // The average sign
    mc_weight_t Z = 0.0;

    // The tau-mesh
    mesh::imtime tau_mesh;
  };

} // namespace triqs_ctint::measures
