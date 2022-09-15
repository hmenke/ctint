#include "../types.hpp"
#include "./double_vertex_insert.hpp"

namespace triqs_ctint::moves {

  mc_weight_t double_vertex_insert::attempt() {
    std::cout << __PRETTY_FUNCTION__ << std::endl;
    TRIQS_ASSERT(n_insertions == 2);

    std::cout << "perturbation_order = " << qmc_config->perturbation_order() << std::endl;

    auto double_vertex_insert = [&]() {
      // Generate a non-density-density vertex
      vertex_t v, v_dag;
      std::tie(v, v_dag) = qmc_config->factory_non_dens();

      // Lazy add the vertex to the det
      lazy_op << v;
      lazy_op << v_dag;

      // Calculate Monte-Carlo weight
      double insert_proposition_proba = v.proposition_proba * v_dag.proposition_proba;
      U_scalar_t weight               = v.amplitude * v_dag.amplitude / insert_proposition_proba;

      // Move new vertex to its storage
      qmc_config->vertex_lst_dbl.emplace_back(std::move(v), std::move(v_dag));

      return weight;
    };

    U_scalar_t ratio = double_vertex_insert();
    std::cout << "ratio = " << ratio << std::endl;

    // Execute the insertion move
    g_tau_scalar_t const det_ratio = lazy_op.execute_try_insert();
    std::cout << "det_ratio = " << det_ratio << std::endl;

    // Calculate the removal proposition probability
    double remove_proposition_proba = 0.0;
    if (max_order == -1 || qmc_config->perturbation_order() < max_order) {
      remove_proposition_proba = 1.0 / qmc_config->vertex_lst_dbl.size();
    }
    std::cout << "remove_proposition_proba = " << remove_proposition_proba << std::endl;

    // Return the overall weight
    return mc_weight_t{det_ratio} * remove_proposition_proba * ratio;
  }

  mc_weight_t double_vertex_insert::accept() {
    for (auto &d : qmc_config->dets) d.complete_operation(); // maybe doing nothing if not try_insert but it is quick
    return 1.0;                                              // no need for a correction of the sign
  }

  void double_vertex_insert::reject() {
    qmc_config->vertex_lst_dbl.pop_back();                // remove the last insertions.
    for (auto &d : qmc_config->dets) d.reject_last_try(); // reject the last try in all determinants
  }

} // namespace triqs_ctint::moves
