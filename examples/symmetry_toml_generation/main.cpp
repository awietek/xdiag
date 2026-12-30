#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <xdiag/all.hpp>

using namespace xdiag;

namespace {

constexpr double kPi = 3.14159265358979323846;

using Vec2i = std::array<int, 2>;
using Vec2d = std::array<double, 2>;
using Mat2i = std::array<std::array<int, 2>, 2>;

struct BondTerm {
  std::string coupling;
  std::string op_type;
  int64_t site_i;
  int64_t site_j;
};

struct IrrepSpec {
  std::string name;
  std::vector<double> momentum;
  int star_size = 1;
  std::vector<int64_t> allowed_symmetries;
  std::vector<std::complex<double>> characters;
};

struct GeneratedModel {
  int n_sites = 0;
  int n_symmetries = 0;
  int point_group_order = 1;
  std::vector<Vec2d> coordinates;
  std::vector<BondTerm> interactions;
  std::vector<std::vector<int64_t>> symmetries;
  std::vector<IrrepSpec> irreps;
};

int mod_pos(int a, int m) {
  int r = a % m;
  return r < 0 ? r + m : r;
}

double clean_zero(double x) { return std::abs(x) < 1e-15 ? 0.0 : x; }

Mat2i mat_mul(Mat2i const &A, Mat2i const &B) {
  return {{{A[0][0] * B[0][0] + A[0][1] * B[1][0],
            A[0][0] * B[0][1] + A[0][1] * B[1][1]},
           {A[1][0] * B[0][0] + A[1][1] * B[1][0],
            A[1][0] * B[0][1] + A[1][1] * B[1][1]}}};
}

Vec2i mat_vec(Mat2i const &M, Vec2i v) {
  return {M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1]};
}

// Inverse-transpose of a unimodular integer matrix (det = +/- 1).
Mat2i mat_inv_transpose(Mat2i const &M) {
  int det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
  if (det != 1 && det != -1) {
    throw std::runtime_error("Point-group matrix must be unimodular.");
  }
  return {{{det * M[1][1], -det * M[1][0]}, {-det * M[0][1], det * M[0][0]}}};
}

// Standard Schoenflies-style 1D irrep labels and cyclic character indices
// for cyclic little point groups C_d (d in {1, 2, 3, 4, 6}).
std::vector<std::pair<std::string, int>> cyclic_irrep_labels(int d) {
  switch (d) {
  case 1:
    return {{"A", 0}};
  case 2:
    return {{"A", 0}, {"B", 1}};
  case 3:
    return {{"A", 0}, {"Ea", 1}, {"Eb", 2}};
  case 4:
    return {{"A", 0}, {"B", 2}, {"Ea", 1}, {"Eb", 3}};
  case 6:
    return {{"A", 0},   {"B", 3},   {"E1a", 1},
            {"E1b", 5}, {"E2a", 2}, {"E2b", 4}};
  default: {
    std::vector<std::pair<std::string, int>> out;
    for (int ell = 0; ell < d; ++ell) {
      out.push_back({"R" + std::to_string(ell), ell});
    }
    return out;
  }
  }
}

void write_symmetry_toml(std::string const &filename,
                         std::string const &header_comment,
                         GeneratedModel const &model) {
  std::ofstream out(filename);
  if (!out) {
    throw std::runtime_error("Failed to open TOML file for writing: " +
                             filename);
  }
  out << std::fixed << std::setprecision(16);
  out << "# " << header_comment << "\n\n";

  if (!model.coordinates.empty()) {
    out << "Coordinates = [\n";
    for (std::size_t i = 0; i < model.coordinates.size(); ++i) {
      out << "  [" << clean_zero(model.coordinates[i][0]) << ", "
          << clean_zero(model.coordinates[i][1]) << "]"
          << (i + 1 < model.coordinates.size() ? "," : "") << "\n";
    }
    out << "]\n\n";
  }

  out << "Interactions = [\n";
  for (std::size_t i = 0; i < model.interactions.size(); ++i) {
    auto const &b = model.interactions[i];
    out << "  ['" << b.coupling << "', '" << b.op_type << "', " << b.site_i
        << ", " << b.site_j << "]"
        << (i + 1 < model.interactions.size() ? "," : "") << "\n";
  }
  out << "]\n\n";

  out << "Symmetries = [\n";
  for (std::size_t g = 0; g < model.symmetries.size(); ++g) {
    out << "  [";
    for (std::size_t s = 0; s < model.symmetries[g].size(); ++s) {
      out << model.symmetries[g][s]
          << (s + 1 < model.symmetries[g].size() ? ", " : "");
    }
    out << "]" << (g + 1 < model.symmetries.size() ? "," : "") << "\n";
  }
  out << "]\n\n";

  out << "# Irreducible representations\n";
  for (auto const &irrep : model.irreps) {
    out << "[" << irrep.name << "]\n";
    out << "characters = [\n";
    for (std::size_t c = 0; c < irrep.characters.size(); ++c) {
      out << "  [" << clean_zero(irrep.characters[c].real()) << ", "
          << clean_zero(irrep.characters[c].imag()) << "]"
          << (c + 1 < irrep.characters.size() ? "," : "") << "\n";
    }
    out << "]\n";
    out << "allowed_symmetries = [";
    for (std::size_t k = 0; k < irrep.allowed_symmetries.size(); ++k) {
      out << irrep.allowed_symmetries[k]
          << (k + 1 < irrep.allowed_symmetries.size() ? ", " : "");
    }
    out << "]\n";
    out << "momentum = [";
    for (std::size_t m = 0; m < irrep.momentum.size(); ++m) {
      out << clean_zero(irrep.momentum[m])
          << (m + 1 < irrep.momentum.size() ? ", " : "");
    }
    out << "]\n\n";
  }
}

struct EdVerification {
  double e0_full = 0.0;
  double e0_sym = 0.0;
  double max_eval_diff = 0.0;
  int64_t full_dim = 0;
  int64_t max_block_dim = 0;
  std::string gs_irrep_name;
};

// Reads back a generated TOML file with FileToml and verifies that the
// star-weighted direct sum of all symmetry blocks reproduces every single
// eigenvalue of the unsymmetrized Spinhalf(N, n_up) Hilbert space.
EdVerification
verify_toml_against_full_ed(std::string const &filename,
                            GeneratedModel const &model, int64_t n_up,
                            std::map<std::string, double> const &couplings) {
  auto fl = FileToml(filename);
  OpSum H = read_opsum(fl, "Interactions");
  for (auto const &[name, value] : couplings) {
    H[name] = value;
  }

  PermutationGroup group = read_permutation_group(fl, "Symmetries");
  if (group.size() != model.n_symmetries || group.nsites() != model.n_sites) {
    throw std::runtime_error("PermutationGroup mismatch when reading " +
                             filename);
  }

  auto full_block = Spinhalf(model.n_sites, n_up);
  arma::vec evals_full = arma::eig_sym(matrix(H, full_block));

  std::vector<double> evals_sym;
  evals_sym.reserve(static_cast<std::size_t>(full_block.size()));
  int64_t summed_dim = 0;
  int64_t max_block_dim = 0;
  double e0_sym = 1e30;
  std::string gs_irrep_name;

  for (auto const &spec : model.irreps) {
    Representation rep = read_representation(fl, spec.name, "Symmetries");
    auto block = Spinhalf(model.n_sites, n_up, rep);
    int64_t dim = block.size();
    summed_dim += static_cast<int64_t>(spec.star_size) * dim;
    max_block_dim = std::max(max_block_dim, dim);
    if (dim == 0) {
      continue;
    }

    arma::vec ev = block.isreal() ? arma::eig_sym(matrix(H, block))
                                  : arma::eig_sym(matrixC(H, block));
    if (ev(0) < e0_sym) {
      e0_sym = ev(0);
      gs_irrep_name = spec.name;
    }
    for (arma::uword i = 0; i < ev.n_elem; ++i) {
      for (int mult = 0; mult < spec.star_size; ++mult) {
        evals_sym.push_back(ev(i));
      }
    }
  }

  if (summed_dim != full_block.size()) {
    throw std::runtime_error("Hilbert-space dimension sum mismatch in " +
                             filename);
  }
  std::sort(evals_sym.begin(), evals_sym.end());

  double max_diff = 0.0;
  for (arma::uword i = 0; i < evals_full.n_elem; ++i) {
    max_diff = std::max(max_diff, std::abs(evals_sym[i] - evals_full(i)));
  }
  if (max_diff > 1e-11) {
    throw std::runtime_error("Spectrum mismatch (" + std::to_string(max_diff) +
                             ") in " + filename);
  }

  return {evals_full(0), e0_sym, max_diff, full_block.size(), max_block_dim,
          gs_irrep_name};
}

// Part 1: 1D periodic chain with full dihedral space group D_N = C_N x| C_2
// (translations + spatial inversion i -> (-i) mod N).
GeneratedModel generate_chain_d_n_model(int N) {
  GeneratedModel model;
  model.n_sites = N;
  model.point_group_order = 2;
  model.n_symmetries = 2 * N;

  for (int i = 0; i < N; ++i) {
    model.coordinates.push_back({static_cast<double>(i), 0.0});
    model.interactions.push_back({"J", "SdotS", i, (i + 1) % N});
  }

  // Order pure translations first (indices 0..N-1), then inverted shifts
  // (indices N..2N-1): p_{t, s}[i] = ((-1)^s * i + t) mod N.
  std::vector<Permutation> perms;
  perms.reserve(static_cast<std::size_t>(2 * N));
  for (int s = 0; s < 2; ++s) {
    int sign = (s == 0) ? 1 : -1;
    for (int t = 0; t < N; ++t) {
      std::vector<int64_t> p(static_cast<std::size_t>(N));
      for (int i = 0; i < N; ++i) {
        p[static_cast<std::size_t>(i)] = mod_pos(sign * i + t, N);
      }
      model.symmetries.push_back(p);
      perms.emplace_back(p);
    }
  }
  // Validate group axioms before writing.
  PermutationGroup group(perms);

  // Irreducible momentum stars k in {0, 1, ..., N/2}.
  // k = 0 and k = N/2 (for even N) are inversion-invariant (little group C_2,
  // all 2N symmetries allowed). Interior momenta pair up as {k, N - k}
  // (star size 2, little group C_1, only the N pure translations allowed).
  for (int k = 0; k <= N / 2; ++k) {
    double k_val = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(N);
    bool inv_invariant = (k == 0) || (2 * k == N);
    std::string k_label = (k == 0)
                              ? "k0"
                              : (2 * k == N ? "kpi" : "k" + std::to_string(k));

    if (inv_invariant) {
      for (auto const &[rep_label, ell] : cyclic_irrep_labels(2)) {
        IrrepSpec spec;
        spec.name = k_label + ".C2." + rep_label;
        spec.momentum = {k_val};
        spec.star_size = 1;
        double inv_char = (ell == 0) ? 1.0 : -1.0;
        for (int s = 0; s < 2; ++s) {
          double p_char = (s == 0) ? 1.0 : inv_char;
          for (int t = 0; t < N; ++t) {
            spec.allowed_symmetries.push_back(static_cast<int64_t>(s * N + t));
            double phase = 2.0 * kPi * static_cast<double>((k * t) % N) /
                           static_cast<double>(N);
            spec.characters.push_back(
                p_char * std::complex<double>(std::cos(phase), std::sin(phase)));
          }
        }
        // Cross-check homomorphism directly with XDiag.
        Representation rep(group, arma::cx_vec(spec.characters));
        (void)rep;
        model.irreps.push_back(std::move(spec));
      }
    } else {
      IrrepSpec spec;
      spec.name = k_label + ".C1.A";
      spec.momentum = {k_val};
      spec.star_size = 2;
      for (int t = 0; t < N; ++t) {
        spec.allowed_symmetries.push_back(static_cast<int64_t>(t));
        double phase = 2.0 * kPi * static_cast<double>((k * t) % N) /
                       static_cast<double>(N);
        spec.characters.emplace_back(std::cos(phase), std::sin(phase));
      }
      Representation rep(subgroup(group, spec.allowed_symmetries),
                         arma::cx_vec(spec.characters));
      (void)rep;
      model.irreps.push_back(std::move(spec));
    }
  }
  return model;
}

// Part 2 & 3: General 2D Bravais lattice space-group generator on a finite
// periodic cluster (simulation torus T) using exact integer lattice arithmetic.
//
// Convention matching XDiag's shipped TOML files:
//   - Rows of T are the torus vectors t1, t2 in Bravais coordinates (a1, a2).
//   - Space-group permutation g = (d, R) acts as r_{p[i]} = R r_i + d (mod T).
//   - Characters of little-group 1D irreps are chi(d, R) = exp(+i k.d) chi_l(R).
//
// Using the cyclic rotational subgroup C_m (e.g. C_4 on square, C_6 on
// triangular) guarantees that every little point group P_k <= C_m is abelian
// (cyclic C_d), so 1D characters exhaust 100% of the Hilbert space—including
// 2D E-type irreps of dihedral groups, which split into complex-conjugate
// 1D pairs (Ea, Eb).
GeneratedModel generate_bravais_2d_model(
    std::string const &lattice_kind, Vec2d a1, Vec2d a2, Mat2i T,
    Mat2i rot_generator,
    std::vector<std::pair<std::string, std::vector<Vec2i>>> const &bond_shells) {
  int det_T = T[0][0] * T[1][1] - T[0][1] * T[1][0];
  if (det_T == 0) {
    throw std::runtime_error("Simulation torus matrix T must be nonsingular.");
  }
  int N = std::abs(det_T);
  int sgn = det_T > 0 ? 1 : -1;

  // Scaled adjugate T_tilde satisfies T * T_tilde = N * I.
  Mat2i T_tilde = {
      {{sgn * T[1][1], -sgn * T[0][1]}, {-sgn * T[1][0], sgn * T[0][0]}}};

  // Canonical torus key u(n) = (n^T * T_tilde) mod N in {0, ..., N-1}^2.
  auto site_key = [&](Vec2i n) -> Vec2i {
    return {mod_pos(n[0] * T_tilde[0][0] + n[1] * T_tilde[1][0], N),
            mod_pos(n[0] * T_tilde[0][1] + n[1] * T_tilde[1][1], N)};
  };

  // 1. Enumerate all N distinct sites on the torus via BFS from (0, 0).
  std::vector<Vec2i> site_bravais;
  std::map<Vec2i, int> key_to_site;
  std::queue<Vec2i> bfs;
  key_to_site[site_key({0, 0})] = 0;
  site_bravais.push_back({0, 0});
  bfs.push({0, 0});
  constexpr std::array<Vec2i, 4> kSteps = {{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
  while (!bfs.empty()) {
    Vec2i cur = bfs.front();
    bfs.pop();
    for (Vec2i step : kSteps) {
      Vec2i nxt = {cur[0] + step[0], cur[1] + step[1]};
      Vec2i key = site_key(nxt);
      if (key_to_site.find(key) == key_to_site.end()) {
        int id = static_cast<int>(site_bravais.size());
        key_to_site[key] = id;
        site_bravais.push_back(nxt);
        bfs.push(nxt);
      }
    }
  }
  if (static_cast<int>(site_bravais.size()) != N) {
    throw std::runtime_error("Torus BFS site count mismatch.");
  }

  GeneratedModel model;
  model.n_sites = N;
  for (Vec2i n : site_bravais) {
    model.coordinates.push_back({n[0] * a1[0] + n[1] * a2[0],
                                 n[0] * a1[1] + n[1] * a2[1]});
  }

  // 2. Build interaction bonds for each coupling shell.
  // Each bond shell specifies a half-shell of positive displacements d
  // (one from each {+d, -d} pair). Iterating over all sites i and half-shell
  // displacements d preserves uniform coordination even when 2*d == 0 (mod T),
  // where both +d and -d wrap across the torus between the same pair (i, j)
  // (as occurs for J2 along t2 = (4, -2) = 2*(2, -1) on the N = 18 cluster).
  for (auto const &[coupling, displacements] : bond_shells) {
    for (Vec2i d : displacements) {
      for (int i = 0; i < N; ++i) {
        Vec2i target = {site_bravais[i][0] + d[0], site_bravais[i][1] + d[1]};
        int j = key_to_site.at(site_key(target));
        if (i == j) {
          throw std::runtime_error("Self-bond encountered on torus.");
        }
        model.interactions.push_back({coupling, "SdotS", i, j});
      }
    }
  }

  // 3. Determine the maximal cyclic rotational subgroup preserved by T.
  Mat2i I = {{{1, 0}, {0, 1}}};
  std::vector<Mat2i> pg_infinite = {I};
  Mat2i cur = rot_generator;
  while (cur != I) {
    pg_infinite.push_back(cur);
    cur = mat_mul(rot_generator, cur);
  }

  Vec2i T1 = {T[0][0], T[0][1]};
  Vec2i T2 = {T[1][0], T[1][1]};
  std::vector<Mat2i> pg_torus;
  for (Mat2i const &R : pg_infinite) {
    if (site_key(mat_vec(R, T1)) == Vec2i{0, 0} &&
        site_key(mat_vec(R, T2)) == Vec2i{0, 0}) {
      pg_torus.push_back(R);
    }
  }
  int m = static_cast<int>(pg_torus.size());
  model.point_group_order = m;
  model.n_symmetries = N * m;

  // Because pg_torus is a subgroup of the cyclic group <rot_generator>,
  // pg_torus is already ordered as powers {I, r, r^2, ..., r^{m-1}}.

  // 4. Construct all N * m space-group permutations (pure translations first).
  std::vector<Permutation> perms;
  perms.reserve(static_cast<std::size_t>(N * m));
  for (int p = 0; p < m; ++p) {
    Mat2i R = pg_torus[static_cast<std::size_t>(p)];
    for (int t = 0; t < N; ++t) {
      Vec2i d = site_bravais[static_cast<std::size_t>(t)];
      std::vector<int64_t> perm(static_cast<std::size_t>(N));
      for (int i = 0; i < N; ++i) {
        Vec2i r_img = mat_vec(R, site_bravais[static_cast<std::size_t>(i)]);
        perm[static_cast<std::size_t>(i)] =
            key_to_site.at(site_key({r_img[0] + d[0], r_img[1] + d[1]}));
      }
      model.symmetries.push_back(perm);
      perms.emplace_back(perm);
    }
  }
  PermutationGroup group(perms);

  // 5. Enumerate all N reciprocal-lattice momenta q = (T_tilde * m) mod N,
  // representing k = (q[0]/N) b1 + (q[1]/N) b2.
  double det_A = a1[0] * a2[1] - a1[1] * a2[0];
  Vec2d b1 = {2.0 * kPi * a2[1] / det_A, -2.0 * kPi * a2[0] / det_A};
  Vec2d b2 = {-2.0 * kPi * a1[1] / det_A, 2.0 * kPi * a1[0] / det_A};

  auto fold_to_first_bz = [&](Vec2i q) -> Vec2d {
    double f1 = static_cast<double>(q[0]) / static_cast<double>(N);
    double f2 = static_cast<double>(q[1]) / static_cast<double>(N);
    Vec2d best = {0.0, 0.0};
    double best_norm2 = 1e30;
    for (int s1 = -2; s1 <= 2; ++s1) {
      for (int s2 = -2; s2 <= 2; ++s2) {
        double kx = (f1 + s1) * b1[0] + (f2 + s2) * b2[0];
        double ky = (f1 + s1) * b1[1] + (f2 + s2) * b2[1];
        double n2 = kx * kx + ky * ky;
        if (n2 < best_norm2 - 1e-12 ||
            (std::abs(n2 - best_norm2) <= 1e-12 &&
             (kx > best[0] + 1e-12 ||
              (std::abs(kx - best[0]) <= 1e-12 && ky > best[1])))) {
          best_norm2 = n2;
          best = {kx, ky};
        }
      }
    }
    return best;
  };

  std::set<Vec2i> q_set;
  std::queue<Vec2i> q_bfs;
  q_set.insert({0, 0});
  q_bfs.push({0, 0});
  while (!q_bfs.empty()) {
    Vec2i m_vec = q_bfs.front();
    q_bfs.pop();
    for (Vec2i step : kSteps) {
      Vec2i nm = {m_vec[0] + step[0], m_vec[1] + step[1]};
      Vec2i q = {mod_pos(T_tilde[0][0] * nm[0] + T_tilde[0][1] * nm[1], N),
                 mod_pos(T_tilde[1][0] * nm[0] + T_tilde[1][1] * nm[1], N)};
      if (q_set.insert(q).second) {
        q_bfs.push(nm);
      }
    }
  }
  if (static_cast<int>(q_set.size()) != N) {
    throw std::runtime_error("Reciprocal-lattice k-point count mismatch.");
  }

  // Action of point-group operation R on reciprocal integer vector q:
  // q' = (R^{-T} q) mod N.
  std::vector<Mat2i> pg_inv_T;
  pg_inv_T.reserve(pg_torus.size());
  for (Mat2i const &R : pg_torus) {
    pg_inv_T.push_back(mat_inv_transpose(R));
  }
  auto act_q = [&](int p, Vec2i q) -> Vec2i {
    Vec2i v = mat_vec(pg_inv_T[static_cast<std::size_t>(p)], q);
    return {mod_pos(v[0], N), mod_pos(v[1], N)};
  };

  // 6. Partition momenta into irreducible stars under pg_torus and build
  // all 1D irreps of each star's cyclic little group G_k = T x| C_d.
  std::set<Vec2i> visited;
  std::map<std::string, int> label_counts;
  int generic_idx = 0;

  auto name_k_point = [&](Vec2i q) -> std::string {
    std::string base;
    if (q == Vec2i{0, 0}) {
      base = "Gamma";
    } else if (lattice_kind == "square" && (2 * q[0]) % N == 0 &&
               (2 * q[1]) % N == 0) {
      base = (q[0] != 0 && q[1] != 0) ? "M" : "X";
    } else if (lattice_kind == "square" && q[0] == q[1]) {
      base = "Sigma";
    } else if (lattice_kind == "triangular" && (2 * q[0]) % N == 0 &&
               (2 * q[1]) % N == 0) {
      base = "M";
    } else if (lattice_kind == "triangular" && (3 * q[0]) % N == 0 &&
               (3 * q[1]) % N == 0 && (q[0] + q[1]) % N == 0) {
      base = "K";
    } else {
      return "k" + std::to_string(generic_idx++);
    }
    int count = label_counts[base]++;
    return count == 0 ? base : base + std::to_string(count);
  };

  for (Vec2i q : q_set) {
    if (visited.count(q)) {
      continue;
    }
    std::set<Vec2i> orbit;
    std::vector<int> little_pg;
    for (int p = 0; p < m; ++p) {
      Vec2i qp = act_q(p, q);
      orbit.insert(qp);
      if (qp == q) {
        little_pg.push_back(p);
      }
    }
    for (Vec2i qp : orbit) {
      visited.insert(qp);
    }

    int d = static_cast<int>(little_pg.size());
    std::string k_name = name_k_point(q);
    Vec2d k_cart = fold_to_first_bz(q);

    // Elements of little_pg are {0, s, 2s, ..., (d-1)s} where s = m / d.
    for (auto const &[rep_label, ell] : cyclic_irrep_labels(d)) {
      IrrepSpec spec;
      spec.name = k_name + ".C" + std::to_string(d) + "." + rep_label;
      spec.momentum = {k_cart[0], k_cart[1]};
      spec.star_size = static_cast<int>(orbit.size());

      for (int j = 0; j < d; ++j) {
        int p = little_pg[static_cast<std::size_t>(j)];
        for (int t = 0; t < N; ++t) {
          spec.allowed_symmetries.push_back(static_cast<int64_t>(p * N + t));
          Vec2i dn = site_bravais[static_cast<std::size_t>(t)];
          int q_dot_d = mod_pos(q[0] * dn[0] + q[1] * dn[1], N);
          double phase =
              2.0 * kPi *
              (static_cast<double>(q_dot_d) / static_cast<double>(N) +
               static_cast<double>((ell * j) % d) / static_cast<double>(d));
          spec.characters.emplace_back(std::cos(phase), std::sin(phase));
        }
      }

      // Cross-check homomorphism directly with XDiag before serializing.
      Representation rep(subgroup(group, spec.allowed_symmetries),
                         arma::cx_vec(spec.characters));
      (void)rep;
      model.irreps.push_back(std::move(spec));
    }
  }

  return model;
}

} // namespace

int main() try {
  // -------------------------------------------------------------------------
  // Part 1: 1D periodic Heisenberg chain (N = 10, space group D_10 = C_10 x| C_2)
  // Generates a TOML file, reads it back, verifies programmatic == TOML irreps,
  // verifies full-spectrum exact diagonalization, and measures a symmetrized
  // ground-state spin-spin correlator.
  // -------------------------------------------------------------------------
  {
    constexpr int N = 10;
    std::string const toml_file = "chain_10_symmetries.toml";
    GeneratedModel model = generate_chain_d_n_model(N);
    write_symmetry_toml(toml_file,
                        "1D periodic Heisenberg chain (N = 10, space group D_10)",
                        model);

    // Verify TOML round-trip against programmatically constructed irreps.
    auto fl = FileToml(toml_file);
    std::vector<Permutation> perms;
    for (auto const &p : model.symmetries) {
      perms.emplace_back(p);
    }
    PermutationGroup group_prog(perms);
    for (auto const &spec : model.irreps) {
      Representation rep_prog(subgroup(group_prog, spec.allowed_symmetries),
                              arma::cx_vec(spec.characters));
      Representation rep_toml = read_representation(fl, spec.name, "Symmetries");
      if (!isapprox(rep_prog, rep_toml, 1e-12)) {
        throw std::runtime_error("TOML round-trip mismatch for " + spec.name);
      }
    }

    auto res = verify_toml_against_full_ed(toml_file, model, N / 2, {{"J", 1.0}});

    // Compute ground-state correlator using symmetrized operator on the TOML block.
    OpSum H = read_opsum(fl, "Interactions");
    H["J"] = 1.0;
    Representation gs_irrep =
        read_representation(fl, res.gs_irrep_name, "Symmetries");
    auto gs_block = Spinhalf(N, N / 2, gs_irrep);
    auto [e0_gs, psi0_sym] = eig0(H, gs_block, 1e-14);

    auto corr_op = Op("SdotS", {0, N / 2 - 1});
    double corr_sym = inner(symmetrize(corr_op, gs_irrep.group()), psi0_sym);

    auto full_block = Spinhalf(N, N / 2);
    auto [e0_ref, psi0_full] = eig0(H, full_block, 1e-14);
    double corr_full = inner(corr_op, psi0_full);
    if (std::abs(corr_sym - corr_full) > 1e-7 ||
        std::abs(e0_gs - e0_ref) > 1e-11) {
      throw std::runtime_error("Ground-state correlator mismatch on 1D chain.");
    }

    Log("Part 1 - 1D chain (N={}, |G|={}, irreps={}):", model.n_sites,
        model.n_symmetries, model.irreps.size());
    Log("  TOML file        : {}", toml_file);
    Log("  Full dim / max   : {} -> {}", res.full_dim, res.max_block_dim);
    Log("  Ground state     : {:.12f} (irrep {})", res.e0_sym,
        res.gs_irrep_name);
    Log("  GS correlator    : {:.12f} (|diff| = {:.2e})", corr_sym,
        std::abs(corr_sym - corr_full));
    Log("  Max spectrum diff: {:.2e}", res.max_eval_diff);
  }

  // -------------------------------------------------------------------------
  // Part 2: 2D tilted square lattice (N = 8, T = ((2, 2), (2, -2)), C_4)
  // Demonstrates C_4, C_2, and C_1 little groups in a single cluster.
  // -------------------------------------------------------------------------
  {
    std::string const toml_file = "square_8_symmetries.toml";
    Vec2d a1 = {1.0, 0.0};
    Vec2d a2 = {0.0, 1.0};
    Mat2i T = {{{2, 2}, {2, -2}}};
    Mat2i R90 = {{{0, -1}, {1, 0}}};
    GeneratedModel model = generate_bravais_2d_model(
        "square", a1, a2, T, R90, {{"J1", {{1, 0}, {0, 1}}}});
    write_symmetry_toml(
        toml_file,
        "2D tilted square lattice (N = 8, T = ((2,2),(2,-2)), point group C_4)",
        model);

    auto res = verify_toml_against_full_ed(toml_file, model, 4, {{"J1", 1.0}});
    Log("Part 2 - 2D square (N={}, |P|={}, |G|={}, irreps={}):", model.n_sites,
        model.point_group_order, model.n_symmetries, model.irreps.size());
    Log("  TOML file        : {}", toml_file);
    Log("  Full dim / max   : {} -> {}", res.full_dim, res.max_block_dim);
    Log("  Ground state     : {:.12f} (irrep {})", res.e0_sym,
        res.gs_irrep_name);
    Log("  Max spectrum diff: {:.2e}", res.max_eval_diff);
  }

  // -------------------------------------------------------------------------
  // Part 3a: 2D triangular lattice (N = 12, T = ((4, -2), (2, 2)), C_6)
  // Exercises all four cyclic little groups: C_6 (Gamma), C_3 (K), C_2 (M), C_1.
  // -------------------------------------------------------------------------
  {
    std::string const toml_file = "triangular_12_symmetries.toml";
    Vec2d a1 = {1.0, 0.0};
    Vec2d a2 = {0.5, std::sqrt(3.0) / 2.0};
    Mat2i T = {{{4, -2}, {2, 2}}};
    Mat2i R60 = {{{0, -1}, {1, 1}}};
    GeneratedModel model = generate_bravais_2d_model(
        "triangular", a1, a2, T, R60, {{"J1", {{1, 0}, {0, 1}, {-1, 1}}}});
    write_symmetry_toml(
        toml_file,
        "2D triangular lattice (N = 12, T = ((4,-2),(2,2)), point group C_6)",
        model);

    auto res = verify_toml_against_full_ed(toml_file, model, 6, {{"J1", 1.0}});
    Log("Part 3a - 2D triangular (N={}, |P|={}, |G|={}, irreps={}):",
        model.n_sites, model.point_group_order, model.n_symmetries,
        model.irreps.size());
    Log("  TOML file        : {}", toml_file);
    Log("  Full dim / max   : {} -> {}", res.full_dim, res.max_block_dim);
    Log("  Ground state     : {:.12f} (irrep {})", res.e0_sym,
        res.gs_irrep_name);
    Log("  Max spectrum diff: {:.2e}", res.max_eval_diff);
  }

  // -------------------------------------------------------------------------
  // Part 3b: 2D tilted J1-J2 triangular cluster (N = 18, T = ((1, 4), (4, -2)))
  // Same simulation torus as examples/tos_triangular; the torus automatically
  // reduces the infinite-lattice C_6 symmetry to C_2 (|G| = 36).
  // -------------------------------------------------------------------------
  {
    std::string const toml_file = "triangular_18_J1J2_symmetries.toml";
    Vec2d a1 = {1.0, 0.0};
    Vec2d a2 = {0.5, std::sqrt(3.0) / 2.0};
    Mat2i T = {{{1, 4}, {4, -2}}};
    Mat2i R60 = {{{0, -1}, {1, 1}}};
    GeneratedModel model = generate_bravais_2d_model(
        "triangular", a1, a2, T, R60,
        {{"J1", {{1, 0}, {0, 1}, {-1, 1}}},
         {"J2", {{1, 1}, {-1, 2}, {2, -1}}}});
    write_symmetry_toml(
        toml_file,
        "2D tilted J1-J2 triangular cluster (N = 18, T = ((1,4),(4,-2)), "
        "torus point group C_2)",
        model);

    // Verify full-spectrum ED in the N_up = 2 sector (dim = 153).
    auto res = verify_toml_against_full_ed(toml_file, model, 2,
                                           {{"J1", 1.0}, {"J2", 0.1}});
    Log("Part 3b - 2D tilted J1-J2 triangular (N={}, |P|={}, |G|={}, irreps={}):",
        model.n_sites, model.point_group_order, model.n_symmetries,
        model.irreps.size());
    Log("  TOML file        : {}", toml_file);
    Log("  Full dim / max   : {} -> {} (N_up = 2)", res.full_dim,
        res.max_block_dim);
    Log("  Lowest energy    : {:.12f} (irrep {})", res.e0_sym,
        res.gs_irrep_name);
    Log("  Max spectrum diff: {:.2e}", res.max_eval_diff);
  }

  return EXIT_SUCCESS;
} catch (Error const &e) {
  error_trace(e);
  return EXIT_FAILURE;
} catch (std::exception const &e) {
  std::cerr << "Error: " << e.what() << "\n";
  return EXIT_FAILURE;
}

/*
Expected output: ------------

Part 1 - 1D chain (N=10, |G|=20, irreps=8):
  TOML file        : chain_10_symmetries.toml
  Full dim / max   : 252 -> 25
  Ground state     : -4.515446354492 (irrep kpi.C2.A)
  GS correlator    : 0.129800008759 (|diff| = 1.84e-09)
  Max spectrum diff: 1.73e-14
Part 2 - 2D square (N=8, |P|=4, |G|=32, irreps=11):
  TOML file        : square_8_symmetries.toml
  Full dim / max   : 70 -> 8
  Ground state     : -6.000000000000 (irrep Gamma.C4.A)
  Max spectrum diff: 7.99e-15
Part 3a - 2D triangular (N=12, |P|=6, |G|=72, irreps=12):
  TOML file        : triangular_12_symmetries.toml
  Full dim / max   : 924 -> 75
  Ground state     : -7.323961625255 (irrep Gamma.C6.A)
  Max spectrum diff: 4.13e-14
Part 3b - 2D tilted J1-J2 triangular (N=18, |P|=2, |G|=36, irreps=12):
  TOML file        : triangular_18_J1J2_symmetries.toml
  Full dim / max   : 153 -> 9 (N_up = 2)
  Lowest energy    : 6.009499575091 (irrep Gamma.C2.A)
  Max spectrum diff: 3.02e-14
*/
