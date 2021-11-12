#include "./chiABC_tau.hpp"
#include "./../types.hpp"

using namespace triqs::utility;

namespace triqs_ctint::measures {

  chiABC_tau::chiABC_tau(params_t const &params_, qmc_config_t &qmc_config_, container_set *results)
     : params(params_), qmc_config(qmc_config_), tau_mesh{params_.beta, Boson, params_.n_tau_chi2} {

    if (params.chi_ABC_vec.size() == 0)
      TRIQS_RUNTIME_ERROR << " Empty operator vector detected in chiABC measurement \n";

    auto get_terms = [] (many_body_operator const &A, triqs::hilbert_space::gf_struct_t const &gf_struct) {
      std::vector<op_term_t> terms;
      for (auto const &term : A) {
        auto const &m = term.monomial;
        if (m.size() % 2 != 0)
          TRIQS_RUNTIME_ERROR << " Cannot measure odd number of operators\n";
        std::vector<std::pair<int, int>> cdag, c;
        for (auto &&entry : m) {
          auto [bl, i] = get_int_indices(entry, gf_struct);
          if (entry.dagger) {
            cdag.emplace_back(bl, i);
          } else {
            c.emplace_back(bl, i);
          }
        }
        terms.emplace_back(term.coef, cdag, c);
      }
      return terms;
    };

    op_vec.reserve(params.chi_ABC_vec.size());
    for (auto&& op : params.chi_ABC_vec) {
      op_vec.emplace_back(get_terms(op, params.gf_struct));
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

      for (auto &&[coef, cdag_list, c_list] : op) {
        std::array<std::vector<std::tuple<size_t, c_t>>, 2> cs{};
        std::array<std::vector<std::tuple<size_t, cdag_t>>, 2> cdags{};

        TRIQS_ASSERT(cdag_list.size() == c_list.size());
        uint32_t const N_op = cdag_list.size();
        for (auto &&[cdag_list_entry, c_list_entry] : zip(cdag_list, c_list)) {
          auto &&[bl_cdag, idx_cdag] = cdag_list_entry;
          auto &&[bl_c, idx_c]       = c_list_entry;
          uint32_t const cdag_tau    = N_op + cdags[bl_cdag].size();
          uint32_t const c_tau       = cs[bl_c].size();
          auto cdag                  = cdag_t{tau_t{cdag_tau}, idx_cdag};
          auto c                     = c_t{tau_t{c_tau}, idx_c};
          cs[bl_c].emplace_back(cs[bl_c].size(), c);
          cdags[bl_cdag].emplace_back(cdags[bl_cdag].size(), cdag);
        }

        if (cs[0].size() > 0 && cs[1].size() > 0) {
          auto &det_0 = qmc_config.dets[0];
          auto &det_1 = qmc_config.dets[1];
          chiABC_tau_[0](i, 0) += coef * sign * det_0.try_insert_k(cs[0], cdags[0]) * det_1.try_insert_k(cs[1], cdags[1]);
          det_0.reject_last_try();
          det_1.reject_last_try();
        } else if (cs[0].size() > 0 && cs[1].size() == 0) {
          auto &det_0 = qmc_config.dets[0];
          chiABC_tau_[0](i, 0) += coef * sign * det_0.try_insert_k(cs[0], cdags[0]);
          det_0.reject_last_try();
        } else if (cs[0].size() == 0 && cs[1].size() > 0) {
          auto &det_1 = qmc_config.dets[1];
          chiABC_tau_[0](i, 0) += coef * sign * det_1.try_insert_k(cs[1], cdags[1]);
          det_1.reject_last_try();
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
