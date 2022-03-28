#include "./average_sign.hpp"

template <typename T>
inline constexpr T sgn(T x) {
    return (T{0} < x) - (x < T{0});
}

namespace triqs_ctint::measures {

  average_sign::average_sign(params_t const &, qmc_config_t const &qmc_config_, container_set *results)
     : average_sign_(results->average_sign), qmc_config(qmc_config_) {
    average_sign_ = 0.0;
    average_static_sign = 0.0;
    average_dynamic_sign = 0.0;
  }

  void average_sign::accumulate(mc_weight_t sign) {
    average_sign_ += sign;

    // mc_sign_t det_static  = 0.0;
    //mc_sign_t det_dynamic = 0.0;

      //if (params.sign_analysis) {
      // - Get matrix for each block (qmc_config.dets[bl].matrix();)
      // - Set elements for equal / non-equal times to zero in the matrix
      // - Calculate det
      // - Multiply dets and take the sign
      //}

    mpi::communicator comm;

    auto const k = qmc_config.vertex_lst.size();

    mc_weight_t det_static = 1.0;
    mc_weight_t det_dynamic = 1.0;

    std::vector<std::string> block_names = {"up", "dn"};
    for (auto &&[bl, det] : enumerate(qmc_config.dets)) {
      auto const mat = det.matrix();
      auto const N = det.size();

      det_t::matrix_type mat_static(N, N);
      det_t::matrix_type mat_dynamic(N, N);

      auto const x_values = det.get_x();
      auto const y_values = det.get_y();
      for (auto &&[i, x] : enumerate(x_values)) {
        for (auto &&[j, y] : enumerate(y_values)) {
          if (x.tau == y.tau) {
            mat_static(i, j) = mat(i, j);
            mat_dynamic(i, j) = 0.0;
          } else {
            mat_dynamic(i, j) = mat(i, j);
            mat_static(i, j) = 0.0;
          }
        }
      }
      det_static *= determinant(mat_static);
      det_dynamic *= determinant(mat_dynamic);

      if (comm.rank() == 0) {
        std::cout << "Current perturbation order: " << k << std::endl;
        std::cout << "Current matrix size: " << N << std::endl;
        std::cout << "Block: " << block_names.at(bl) << std::endl;
        for (auto &&c : x_values) {
          std::cout << "c" << (c.dagger ? "^+" : "")
                    << "(tau=" << static_cast<double>(c.tau)
                    << ",u=" << c.u
                    << ",l=" << c.vertex_label
                    << ",p=" << c.pos
                    << ",s=" << c.s
                    << "), ";
        }
        std::cout << std::endl;
        for (auto &&c : y_values) {
          std::cout << "c" << (c.dagger ? "^+" : "")
                    << "(tau=" << static_cast<double>(c.tau)
                    << ",u=" << c.u
                    << ",l=" << c.vertex_label
                    << ",p=" << c.pos
                    << ",s=" << c.s
                    << "), ";
        }
        std::cout << std::endl;
        std::cout << "Full: " << std::setprecision(3) << mat << std::endl;
        std::cout << "Static: " << std::setprecision(3) << mat_static << std::endl;
      }
    }

    average_static_sign += (k % 2 == 0 ? 1 : -1) * sgn(det_static);
    average_dynamic_sign += (k % 2 == 0 ? 1 : -1) * sgn(det_dynamic);

    auto const static_sign = (k % 2 == 0 ? 1 : -1) * sgn(det_static);
    if (comm.rank() == 0 && static_sign < 0) {
      std::cout << "Sign: " << sign << std::endl;
      std::cout << "Static sign: " << static_sign << std::endl;
      std::cout << "Determinant: " << det_static << std::endl;
      std::cout << "Press enter to continue" << std::endl;
      getchar();
    }

    ++count;
  }

  /**
* add sign_analysis to params -> add only sign measure
* initialize additional dets in config for static/dynamic sign
* Update insert / remove to update also other dets
*/

  void average_sign::collect_results(mpi::communicator const &comm) {
    average_sign_ = mpi::all_reduce(average_sign_, comm);
    average_static_sign = mpi::all_reduce(average_static_sign, comm);
    average_dynamic_sign = mpi::all_reduce(average_dynamic_sign, comm);
    count         = mpi::all_reduce(count, comm);
    average_sign_ = average_sign_ / count;
    average_static_sign = average_static_sign / count;
    average_dynamic_sign = average_dynamic_sign / count;
    if (comm.rank() == 0) {
      std::cout << "[Rank " << comm.rank() << "] Average static sign: " << average_static_sign << "\n"
                << "[Rank " << comm.rank() << "] Average dynamic sign: " << average_dynamic_sign << "\n"
                << std::flush;
    }
  }

} // namespace triqs_ctint::measures
