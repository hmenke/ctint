#include "../types.hpp"
#include "./double_vertex_remove.hpp"

namespace triqs_ctint::moves {

  mc_weight_t double_vertex_remove::attempt() {
    std::cout << __PRETTY_FUNCTION__ << std::endl;
    TRIQS_ASSERT(n_removals == 2);
    vpos.reserve(n_removals);
    vpos.clear();

    // Don't remove if there are not enough vertices
    std::cout << "perturbation_order = " << qmc_config->perturbation_order() << std::endl;
    if (qmc_config->vertex_lst_dbl.empty()) return 0.0;

    // Prepare remove of single vertex
    auto double_vertex_remove = [&](int p) {
      // Lazy remove the vertex at given position
      vertex_t v, v_dag;
      std::tie(v, v_dag) = qmc_config->vertex_lst_dbl[p];
      vpos.push_back(p);
      
      lazy_op << v;
      lazy_op << v_dag;

      // Calculate insertion proposition probability
      double insert_proposition_proba = v.proposition_proba * v_dag.proposition_proba;
      U_scalar_t weight               = 1. / (v.amplitude * v_dag.amplitude / insert_proposition_proba);

      // Return ratio of insertion proposition probability and vertex amplitude
      return weight;
    };

    // Choose one of the vertices for removal
    U_scalar_t ratio = double_vertex_remove(rng(qmc_config->vertex_lst_dbl.size()));
    std::cout << "ratio = " << ratio << std::endl;

    // Execute the removal move
    g_tau_scalar_t det_ratio = lazy_op.execute_try_remove();
    std::cout << "det_ratio = " << det_ratio << std::endl;

    double remove_proposition_proba = 0.0;
    if(max_order == -1 || qmc_config->perturbation_order() < max_order) {
      remove_proposition_proba = 1.0 / qmc_config->vertex_lst_dbl.size();
    }
    std::cout << "remove_proposition_proba = " << remove_proposition_proba << std::endl;

    // Return the overall weight
    return mc_weight_t{det_ratio} * ratio / remove_proposition_proba;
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
