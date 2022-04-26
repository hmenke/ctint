#include "./qmc_config.hpp"

namespace triqs_ctint {

  qmc_config_t::qmc_config_t(params_t const &params, g_tau_cv_t G0_tau) {

    // Build the determinants. Explicit value '1000' reserves matrix memory (c.f. det doc)
    for(auto & G0_tau_bl : G0_tau) {
      dets.emplace_back(G0hat_t{G0_tau_bl, params.alpha}, params.det_init_size);
      dets.back().set_singular_threshold(params.det_singular_threshold);
      dets.back().set_n_operations_before_check(params.det_n_operations_before_check);
      dets.back().set_precision_warning(params.det_precision_warning);
      dets.back().set_precision_error(params.det_precision_error);
    }

    if (params.use_double_vertex_insertion) {
      // Create mapping of interaction terms to their Hermitian conjugates
      for (auto &&[m, term] : enumerate(params.h_int)) {
        auto &&term_dag = dagger(term);

        auto const it = std::find(params.h_int.begin(), params.h_int.end(), term_dag);
        if (it == params.h_int.end()) {
          TRIQS_RUNTIME_ERROR << "The Hamiltonian h_int is non-Hermitian!";
        }

        int const m_ = std::distance(params.h_int.begin(), it);
        h_int_conj[m] = m_;
      }

      // Create a list of all non-density-density terms
      for (auto &&[m, term] : enumerate(params.h_int)) {
        if (!is_densdens_interact(term.monomial)) {
          h_int_non_dens.push_back(m);
        }
      }
    }
  }

} // namespace triqs_ctint
