#pragma once
#include "./types.hpp"
#include "./vertex.hpp"
#include "./params.hpp"
#include "./dets.hpp"
#include <triqs/det_manip.hpp>
#include <triqs/mc_tools.hpp>
#include <triqs/utility/itertools.hpp>

namespace triqs_ctint {

  /// Type of the Monte-Carlo configuration
  class qmc_config_t {
    public:
    qmc_config_t(params_t const &params, g_tau_cv_t G0_tau);

    /// Unordered list of all vertices currently inserted
    std::vector<vertex_t> vertex_lst;

    /// List containing the determinant for each block
    std::vector<det_t> dets;

    /// Current perturbation order
    int perturbation_order() const { return vertex_lst.size(); }

    /// DEBUG
    void print() {
      PRINT("CONFIG");
      std::cerr << " --- Vertices ---\n";
      for (auto const &v : vertex_lst)
	std::cerr << v;
      std::cerr << " --- Determinants ---\n"; 
      for( auto [i, d] : enumerate(dets) )
      {
        std::cerr << "    --- Det " << i << " ---\n"; 
	std::cerr << "     Size: " << d.size() << "\n";
	std::cerr << "     c_lst:";
	for(int i : range(d.size())) std::cerr << d.get_x(i);
	std::cerr << "\n";
	std::cerr << "     cdag_lst:";
	for(int i : range(d.size())) std::cerr << d.get_y(i);
	std::cerr << "\n";
      }
      std::cerr << " ================= \n";
    }
  };

} // namespace triqs_ctint
