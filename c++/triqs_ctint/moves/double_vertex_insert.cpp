#include "../types.hpp"
#include "./double_vertex_insert.hpp"

namespace triqs_ctint::moves {

  mc_weight_t double_vertex_insert::attempt() {
    TRIQS_ASSERT(n_insertions == 2);

    auto double_vertex_insert = [&] () {
      // Pick up one factory at random
      int n_fact       = vertex_factories.size();
      auto const &fact = vertex_factories[rng(n_fact)];

      // Generate a non-density-density vertex from the factory
      vertex_t v;
      if (!qmc_config->h_int_non_dens.empty()) {
        do {
          v = fact();
        } while (
          std::find(qmc_config->h_int_non_dens.begin(),
                    qmc_config->h_int_non_dens.end(),
                    v.vertex_label)
          == qmc_config->h_int_non_dens.end()
          );
      }
      auto const v_dag_label = qmc_config->h_int_conj[v.vertex_label];

      vertex_t v_dag = [&] {
        int const n = v_dag_label;
        tau_t t = tau_t::get_random(rng);
        //int s = rng(n_s); // FIXME!
        return vertex_t{fact.indices[n], t, t, t, t, v.amplitude, v.proposition_proba, n, v.s};
      } ();

      auto predicate = [v_dag_label] (vertex_t const &w) {
        return w.vertex_label == v_dag_label;
      };
      int n_v_dag = std::count_if(qmc_config->vertex_lst_dbl.begin(),
                                  qmc_config->vertex_lst_dbl.end(),
                                  predicate) + 1;
      TRIQS_ASSERT(n_v_dag > 0);

      // Lazy add the vertex to the det
      lazy_op << v;
      lazy_op << v_dag;

      // Calculate Monte-Carlo weight
      double double_vertex_proba = qmc_config->h_int_conj.size() / qmc_config->h_int_non_dens.size();
      double insert_proposition_proba = v.proposition_proba * double_vertex_proba / n_fact;
      U_scalar_t weight               = v.amplitude / insert_proposition_proba;

      // Move new vertex to its storage
      qmc_config->vertex_lst_dbl.push_back(std::move(v));
      qmc_config->vertex_lst_dbl.push_back(std::move(v_dag));

      return std::pow(weight, n_insertions) / n_v_dag;
    };

    U_scalar_t ratio = double_vertex_insert();

    // Execute the insertion move
    g_tau_scalar_t const det_ratio = lazy_op.execute_try_insert();

    // Calculate the removal proposition probability
    double remove_proposition_proba = 0.0;
    if (max_order == -1 || qmc_config->perturbation_order() < max_order) {
      remove_proposition_proba = 1.0 / std::pow(qmc_config->perturbation_order(), n_insertions / 2);
    }

    // Return the overall weight
    return mc_weight_t{det_ratio} * remove_proposition_proba * ratio / R;
  }

  mc_weight_t double_vertex_insert::accept() {
    for (auto &d : qmc_config->dets) d.complete_operation(); // maybe doing nothing if not try_insert but it is quick
    return 1.0;                                              // no need for a correction of the sign
  }

  void double_vertex_insert::reject() {
    for (int i = 0; i < n_insertions; ++i) qmc_config->vertex_lst_dbl.pop_back(); // remove the last insertions.
    for (auto &d : qmc_config->dets) d.reject_last_try();                                   // reject the last try in all determinants
  }

} // namespace triqs_ctint::moves
