#include "./insert.hpp"

namespace triqs_ctint::moves {

  mc_weight_t insert::attempt() {

    qmc_config->print(); // DEBUG
    if (double_insertion)
      PRINT("Attempt Double Insertion");
    else
      PRINT("Attempt Single Insertion");

    auto single_insert = [&]() {
      // Pick up one factory at random
      int n_fact       = vertex_factories.size();
      auto const &fact = vertex_factories[rng(n_fact)];

      // Generate a vertex from the factory
      vertex_t v = fact();
      std::cerr << v;

      // Lazy add the vertex to the det
      lazy_op << v;

      // Calculate Monte-Carlo weight
      double insert_proposition_proba = v.proposition_proba / n_fact;
      U_scalar_t weight               = v.amplitude / insert_proposition_proba;

      // Move new vertex to its storage
      qmc_config->vertex_lst.push_back(std::move(v));

      return weight;
    };

    // Lazy insert and capture the weight for one vertex
    U_scalar_t ratio = single_insert();

    // Perform previous step again in case of double insertion
    if (double_insertion) ratio *= single_insert();

    // Execute the insertion move
    g_tau_scalar_t det_ratio = lazy_op.execute_try_insert();

    // Calculate the removal proposition probability
    double remove_proposition_proba = 1.0 / (qmc_config->perturbation_order() * (double_insertion ? qmc_config->perturbation_order() : 1));

    // Return the overall weight
    mc_weight_t Met_ratio = mc_weight_t{det_ratio} * remove_proposition_proba * ratio;
    std::cerr << "RemovProb: " << remove_proposition_proba << std::endl;
    std::cerr << "Ratio: " << ratio << std::endl;
    std::cerr << "DetRatio: " << det_ratio << std::endl;
    std::cerr << "Metropolis: " << Met_ratio << std::endl;
    return Met_ratio;
  }

  mc_weight_t insert::accept() {
    PRINT("Accept");
    for (auto &d : qmc_config->dets) d.complete_operation(); // maybe doing nothing if not try_insert but it is quick

    for (auto const &det : qmc_config->dets) {
      auto m_bl = det.matrix();
      DEBUG(m_bl);
      DEBUG(det.determinant());
      DEBUG(det.size());
    }
    DEBUG(qmc_config->perturbation_order());

    auto prod_dets = std::accumulate(qmc_config->dets.begin(), qmc_config->dets.end(), 1.0, [](double val, auto const &det) {
      return val * det.determinant(); });
    auto prod_coeffs = std::accumulate(qmc_config->vertex_lst.begin(), qmc_config->vertex_lst.end(), 1.0, [](double val, auto const &vertex) {
      return val * vertex.amplitude; });
    auto sign = prod_dets * prod_coeffs < 0 ? -1 : 1;
    DEBUG(sign);
    getchar();

    return 1.0; // no need for a correction of the sign
  }

  void insert::reject() {
    PRINT("Reject");
    for (int i = 0; i < (double_insertion ? 2 : 1); ++i) qmc_config->vertex_lst.pop_back(); // remove the last insertions.
    for (auto &d : qmc_config->dets) d.reject_last_try();                                   // reject the last try in all determinants
    getchar();
  }

} // namespace triqs_ctint::moves
