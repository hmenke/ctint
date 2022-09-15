#include "../types.hpp"
#include "./insert.hpp"

namespace triqs_ctint::moves {

  mc_weight_t insert::attempt() {
    std::cout << __PRETTY_FUNCTION__ << std::endl;
    TRIQS_ASSERT(n_insertions > 0);

    std::cout << "perturbation_order = " << qmc_config->perturbation_order() << std::endl;

    auto single_insert = [&]() {

      // Pick up one factory at random
      int n_fact       = vertex_factories.size();
      auto const &fact = vertex_factories[rng(n_fact)];

      // Generate a density-density vertex from the factory
      vertex_t v = fact();

      // Lazy add the vertex to the det
      lazy_op << v;

      // Calculate Monte-Carlo weight
      double insert_proposition_proba = v.proposition_proba / n_fact;
      U_scalar_t weight               = v.amplitude / insert_proposition_proba;

      // Move new vertex to its storage
      qmc_config->vertex_lst.push_back(std::move(v));

      return weight;
    };

    // Lazy insert and capture the weight for the vertices
    U_scalar_t ratio = 1;
    for (int i = 0; i < n_insertions; ++i) {
      ratio *= single_insert();
    }
    std::cout << "ratio = " << ratio << std::endl;

    // Execute the insertion move
    g_tau_scalar_t const det_ratio = lazy_op.execute_try_insert();
    std::cout << "det_ratio = " << det_ratio << std::endl;

    // Calculate the removal proposition probability
    double remove_proposition_proba = 0.0;
    if (max_order == -1 || qmc_config->perturbation_order() < max_order) {
      remove_proposition_proba = 1.0 / std::pow(qmc_config->perturbation_order(), n_insertions);
    }
    std::cout << "remove_proposition_proba = " << remove_proposition_proba << std::endl;

    // Return the overall weight
    return mc_weight_t{det_ratio} * remove_proposition_proba * ratio;
  }

  mc_weight_t insert::accept() {
    for (auto &d : qmc_config->dets) d.complete_operation(); // maybe doing nothing if not try_insert but it is quick
    return 1.0;                                              // no need for a correction of the sign
  }

  void insert::reject() {
    for (int i = 0; i < n_insertions; ++i) qmc_config->vertex_lst.pop_back(); // remove the last insertions.
    for (auto &d : qmc_config->dets) d.reject_last_try();                                   // reject the last try in all determinants
  }

} // namespace triqs_ctint::moves
