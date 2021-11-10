#include "./chiABC_tau.hpp"
#include "./../types.hpp"

using namespace triqs::utility;

namespace triqs_ctint::measures {

  chiABC_tau::chiABC_tau(params_t const &params_, qmc_config_t &qmc_config_, container_set *results)
     : params(params_), qmc_config(qmc_config_), tau_mesh{params_.beta, Boson, params_.n_tau_chi2} {

    if (params.chi_ABC_vec.size() == 0)
      TRIQS_RUNTIME_ERROR << " Empty operator vector detected in chiABC measurement \n";

    for (auto&& op : params.chi_ABC_vec) {
      TRIQS_ASSERT(op.size() == 3);
      op_vec.emplace_back(get_terms(op[0], params.gf_struct),
                          get_terms(op[1], params.gf_struct),
                          get_terms(op[2], params.gf_struct));
    }

    // Init measurement container and capture view
    results->chiABC_tau = gf<imtime>{tau_mesh, make_shape(op_vec.size(), 1)};
    chiABC_tau_.rebind(results->chiABC_tau.value());
    chiABC_tau_() = 0;
  }

  void chiABC_tau::accumulate(mc_weight_t sign) {
    // Accumulate sign
    Z += sign;

    // [(n("up", 0), n("down", 0) + n("up", 1), n("up", 0)), (n("up", 0), n("down", 0), n("up", 0))]
    for (auto [i, op] : enumerate(op_vec)) {
      auto const & [A, B, C] = op;

      for (auto &[coef_C, bl_pair_C, idx_pair_C] : C) {

        auto [idx_cdag_C, idx_c_C] = idx_pair_C;
        auto cdag_C                = cdag_t{tau_t{5}, idx_cdag_C};
        auto c_C                   = c_t{tau_t{4}, idx_c_C};
        auto [bl_cdag_C, bl_c_C]   = bl_pair_C;

        for (auto &[coef_B, bl_pair_B, idx_pair_B] : B) {

          auto [idx_cdag_B, idx_c_B] = idx_pair_B;
          auto cdag_B                = cdag_t{tau_t{3}, idx_cdag_B};
          auto c_B                   = c_t{tau_t{2}, idx_c_B};
          auto [bl_cdag_B, bl_c_B]   = bl_pair_B;

          for (auto &[coef_A, bl_pair_A, idx_pair_A] : A) {

            auto [idx_cdag_A, idx_c_A] = idx_pair_A;
            auto cdag_A                = cdag_t{tau_t{1}, idx_cdag_A};
            auto c_A                   = c_t{tau_t{0}, idx_c_A};
            auto [bl_cdag_A, bl_c_A]   = bl_pair_A;

            // Determine the block order in the quartet of operators
            bool is_dens = (bl_cdag_A == bl_c_A && bl_cdag_B == bl_c_B && bl_cdag_C == bl_c_C);
            TRIQS_ASSERT(is_dens);
            bool is_AB = (bl_cdag_A == bl_c_B && bl_cdag_B == bl_c_A);
            bool is_BC = (bl_cdag_B == bl_c_C && bl_cdag_C == bl_c_B);
            bool is_AC = (bl_cdag_A == bl_c_C && bl_cdag_C == bl_c_A);
            bool is_ABC = is_AB && is_BC && is_AC;

            auto &det_1 = qmc_config.dets[bl_cdag_A];

            if (is_ABC) {
              chiABC_tau_[0](i, 0) += coef_A * coef_B * coef_C * sign * det_1.try_insert_k({0, 1, 2}, {0, 1, 2}, {c_A, c_B, c_C}, {cdag_A, cdag_B, cdag_C});
            } else if (is_AB) {
              auto &det_2 = qmc_config.dets[bl_cdag_C];
              chiABC_tau_[0](i, 0) += coef_A * coef_B * coef_C * sign * det_1.try_insert2(0, 1, 0, 1, c_A, c_B, cdag_A, cdag_B) * det_2.try_insert(0, 0, c_C, cdag_C);
              det_2.reject_last_try();
            } else if (is_BC) {
              auto &det_2 = qmc_config.dets[bl_cdag_B];
              chiABC_tau_[0](i, 0) += coef_A * coef_B * coef_C * sign * det_1.try_insert(0, 0, c_A, cdag_A) * det_2.try_insert2(0, 1, 0, 1, c_B, c_C, cdag_B, cdag_C);
              det_2.reject_last_try();
            } else if (is_AC) {
              auto &det_2 = qmc_config.dets[bl_cdag_B];
              chiABC_tau_[0](i, 0) += coef_A * coef_B * coef_C * sign * det_1.try_insert2(0, 1, 0, 1, c_A, c_C, cdag_A, cdag_C) * det_2.try_insert(0, 0, c_B, cdag_B);
              det_2.reject_last_try();
            }
            // Note: All other block combinations vanish

            det_1.reject_last_try();
          }
        }
      }
    }
  }

  void chiABC_tau::collect_results(mpi::communicator const &comm) {
    // Collect results and normalize
    Z           = mpi::all_reduce(Z, comm);
    chiABC_tau_ = mpi::all_reduce(chiABC_tau_, comm);
    chiABC_tau_ = chiABC_tau_ / Z;
  }

} // namespace triqs_ctint::measures
