#pragma once
#include "./types.hpp"
#include "./vertex.hpp"
#include "./params.hpp"
#include "./dets.hpp"
#include <triqs/det_manip.hpp>
#include <triqs/mc_tools.hpp>

#include <unordered_map>

namespace triqs_ctint {

  /// Type of the Monte-Carlo configuration
  class qmc_config_t {
    public:
    qmc_config_t(params_t const &params, g_tau_cv_t G0_tau);

    /// Unordered list of all vertices currently inserted
    std::vector<vertex_t> vertex_lst;

    /// Unordered list of all vertices from double vertex insertion
    std::vector<vertex_t> vertex_lst_dbl;

    /// List containing the determinant for each block
    std::vector<det_t> dets;

    /// Mapping of interaction terms to their Hermitian conjugates
    std::unordered_map<int, int> h_int_conj;
    
    /// List of all non-density-density terms
    std::vector<int> h_int_non_dens;
    
    /// Current perturbation order
    int perturbation_order() const { return vertex_lst.size() + vertex_lst_dbl.size(); }
  };

} // namespace triqs_ctint
