#include "./qmc_config.hpp"

namespace triqs_ctint {

  qmc_config_t::qmc_config_t(params_t const &params, triqs::mc_tools::random_generator &rng, g_tau_cv_t G0_tau) {

    // Build the determinants. Explicit value '1000' reserves matrix memory (c.f. det doc)
    for (auto &G0_tau_bl : G0_tau) {
      dets.emplace_back(G0hat_t{G0_tau_bl, params.alpha}, params.det_init_size);
      dets.back().set_singular_threshold(params.det_singular_threshold);
      dets.back().set_n_operations_before_check(params.det_n_operations_before_check);
      dets.back().set_precision_warning(params.det_precision_warning);
      dets.back().set_precision_error(params.det_precision_error);
    }

    if (params.use_double_vertex_insertion) {
      std::vector<std::tuple<vertex_idx_t, vertex_idx_t>> indices;
      std::vector<std::tuple<U_scalar_t, U_scalar_t>> amplitudes;
      std::vector<std::tuple<int, int>> vertex_labels;

      // Create mapping of non-density-density terms to their Hermitian conjugates
      for (auto &&[vertex_label, term] : enumerate(params.h_int)) {
        //if (is_densdens_interact(term.monomial)) { continue; }

        //auto const it = std::find(params.h_int.begin(), params.h_int.end(), dagger(term));
        //if (it == params.h_int.end()) { TRIQS_RUNTIME_ERROR << "The Hamiltonian h_int is non-Hermitian!"; }
        //auto vertex_label_dag = std::distance(params.h_int.begin(), it);
        //auto &&term_dag = *it;
      for (auto &&[vertex_label_dag, term_dag] : enumerate(params.h_int)) {

        auto get_indices = [&params = std::as_const(params)](auto const &op) {
          auto const &m = op.monomial;
          if (m.size() != 4 or !(m[0].dagger and m[1].dagger and !m[2].dagger and !m[3].dagger))
            TRIQS_RUNTIME_ERROR << " Monimial in h_int is not of the form c^+ c^+ c c \n";
          // Careful: h_int monomials automatically ordered as c^+_0 c^+_1 c_2 c_3
          auto [bl_cdag_0, idx_cdag_0] = get_int_indices(m[0], params.gf_struct);
          auto [bl_cdag_1, idx_cdag_1] = get_int_indices(m[1], params.gf_struct);
          auto [bl_c_1, idx_c_1]       = get_int_indices(m[2], params.gf_struct);
          auto [bl_c_0, idx_c_0]       = get_int_indices(m[3], params.gf_struct);
          return vertex_idx_t{bl_cdag_0, idx_cdag_0, bl_c_0, idx_c_0, bl_cdag_1, idx_cdag_1, bl_c_1, idx_c_1};
        };

        indices.emplace_back(get_indices(term), get_indices(term_dag));
        amplitudes.emplace_back(-U_scalar_t(term.coef), -U_scalar_t(term_dag.coef));
        vertex_labels.emplace_back(vertex_label, vertex_label_dag);
      }
      }

      if (indices.empty()) { TRIQS_RUNTIME_ERROR << "use_double_vertex_insertion=true but there are no non-density-density terms\n"; }

      factory_non_dens = [beta = params.beta, n_s = params.n_s, indices = std::move(indices), amplitudes = std::move(amplitudes), vertex_labels = std::move(vertex_labels), &rng] {
        size_t const N = std::sqrt(indices.size());

        (void)rng(1);
        int i             = rng(N);
        tau_t t           = tau_t::get_random(rng);
        int s             = rng(n_s);

        (void)rng(1);
        int j             = rng(N);
        tau_t t_          = tau_t::get_random(rng);
        int s_            = rng(n_s);

        double prop_proba = 1.0 / (beta * std::sqrt(indices.size()) * n_s);
        int n             = N * i + j;
        return std::make_tuple(
           vertex_t{std::get<0>(indices[n]), t, t, t, t, std::get<0>(amplitudes[n]) / n_s, prop_proba, std::get<0>(vertex_labels[n]), s},
           vertex_t{std::get<1>(indices[n]), t_, t_, t_, t_, std::get<1>(amplitudes[n]) / n_s, prop_proba, std::get<1>(vertex_labels[n]), s_});
      };
    }
  }

} // namespace triqs_ctint
