#include "./remove.hpp"

namespace triqs_ctint::moves {

  mc_weight_t remove::attempt() {

    qmc_config->print(); // DEBUG
    if(double_removal)
      PRINT("Attempt Double Removal");
    else
      PRINT("Attempt Single Removal");

    // Don't remove if config is empty
    if (qmc_config->perturbation_order() == 0) return 0.0;

    // Prepare remove of single vertex
    auto single_remove = [&](int vpos) {

      // Lazy remove the vertex at given position
      auto &v = qmc_config->vertex_lst[vpos];
      std::cerr << " -- Register vertex " << vpos << " for removal -- \n";
      lazy_op << v;
      std::cerr << v << "\n";

      // Calculate insertion proposition probability
      double insert_proposition_proba = v.proposition_proba / vertex_factories.size();

      // Return ratio of insertion proposition probability and vertex amplitude
      return insert_proposition_proba / v.amplitude;
    };

    // Choose one of the vertices for removal
    vpos = rng(qmc_config->perturbation_order());

    // Lazy insert and capture the weight for the first vertex
    U_scalar_t ratio = single_remove(vpos);

    // In case of double remove we pick up another vertex
    if (double_removal) {
      vpos2 = rng(qmc_config->perturbation_order());
      if (vpos == vpos2) {
        lazy_op.reset();
        return 0;
      }
      ratio *= single_remove(vpos2);
    }

    // Execute the removal move
    g_tau_scalar_t det_ratio = lazy_op.execute_try_remove();

    // Calculate the removal proposition probability
    double remove_proposition_proba = 1.0 / (qmc_config->perturbation_order() * (double_removal ? qmc_config->perturbation_order() : 1));

    // Return the overall weight
    mc_weight_t Met_ratio = mc_weight_t{det_ratio} * ratio / remove_proposition_proba;
    std::cerr << "InsProb: " << qmc_config->vertex_lst[vpos].proposition_proba / vertex_factories.size() << std::endl;
    std::cerr << "RemovProb: " << 1.0 / (qmc_config->perturbation_order()) << std::endl;
    std::cerr << "Ratio: " << ratio << std::endl;
    std::cerr << "DetRatio: " << det_ratio << std::endl;
    std::cerr << "Metropolis: " << Met_ratio << std::endl;
    return Met_ratio;
  }

  mc_weight_t remove::accept() {
    PRINT("Accept");

    // Finish the removal from the determinants
    for (auto &d : qmc_config->dets) d.complete_operation(); // maybe doing nothing if not try_insert but it is quick
    // Remove the vertices from vertex_lst
    if (double_removal) {
      if (vpos > vpos2) std::swap(vpos, vpos2); // ensure vpos < vpos2
      qmc_config->vertex_lst.erase(begin(qmc_config->vertex_lst) + vpos2);
    }
    qmc_config->vertex_lst.erase(begin(qmc_config->vertex_lst) + vpos);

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

  void remove::reject() {
    PRINT("Reject");
    for (auto &d : qmc_config->dets) d.reject_last_try(); // reject the last try in all determinants
    getchar();
  }

} // namespace triqs_ctint::moves
