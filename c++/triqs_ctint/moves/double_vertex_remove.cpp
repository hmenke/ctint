#include "../types.hpp"
#include "./double_vertex_remove.hpp"

namespace triqs_ctint::moves {

  mc_weight_t double_vertex_remove::attempt() {
    TRIQS_ASSERT(n_removals == 2);
    vpos.reserve(n_removals);
    vpos.clear();

    // Don't remove if there are not enough vertices
    if (qmc_config->vertex_lst_dbl.size() < n_removals) return 0.0;

    // Prepare remove of single vertex
    auto double_vertex_remove = [&](int p) {
      // Lazy remove the vertex at given position
      auto &v_lst = qmc_config->vertex_lst_dbl;
      auto &v = v_lst[p];
      vpos.push_back(p);
      auto const v_dag_label = qmc_config->h_int_conj[v.vertex_label];

      std::vector<size_t> v_dag_lst;
      for (auto &&[n, w] : enumerate(v_lst)) {
        if (n != p && w.vertex_label == v_dag_label) {
          v_dag_lst.emplace_back(n);
        }
      };
      TRIQS_ASSERT(v_dag_lst.size() > 0);

      auto const v_dag_pos = v_dag_lst[rng(v_dag_lst.size())];
      auto const v_dag = v_lst[v_dag_pos];
      vpos.push_back(v_dag_pos);
      
      lazy_op << v;
      lazy_op << v_dag;

      // Calculate insertion proposition probability
      double double_vertex_proba = qmc_config->h_int_conj.size() / qmc_config->h_int_non_dens.size();
      double insert_proposition_proba = v.proposition_proba * double_vertex_proba / vertex_factories.size();
      U_scalar_t weight               = 1. / (v.amplitude / insert_proposition_proba);

      // Return ratio of insertion proposition probability and vertex amplitude
      return std::pow(weight, n_removals) * v_dag_lst.size();
    };

    // Choose one of the vertices for removal
    U_scalar_t ratio = double_vertex_remove(rng(qmc_config->vertex_lst_dbl.size()));

    // Execute the removal move
    g_tau_scalar_t det_ratio = lazy_op.execute_try_remove();


    double remove_proposition_proba = 0.0;
    if(max_order == -1 || qmc_config->perturbation_order() < max_order) {
      remove_proposition_proba = 1.0 / std::pow(qmc_config->perturbation_order(), n_removals / 2);
    }

    // Return the overall weight
    return mc_weight_t{det_ratio} * ratio / remove_proposition_proba * R;
  }

  mc_weight_t double_vertex_remove::accept() {

    // Finish the removal from the determinants
    for (auto &d : qmc_config->dets) d.complete_operation(); // maybe doing nothing if not try_insert but it is quick

    // sort the vertices in reverse order
    std::sort(vpos.begin(), vpos.end(), std::greater<>());

    // Remove the vertices from vertex_lst
    for (auto &&this_vpos : vpos) {
      qmc_config->vertex_lst_dbl.erase(begin(qmc_config->vertex_lst_dbl) + this_vpos);
    }

    return 1.0; // no need for a correction of the sign
  }

  void double_vertex_remove::reject() {
    for (auto &d : qmc_config->dets) d.reject_last_try(); // reject the last try in all determinants
  }

} // namespace triqs_ctint::moves
