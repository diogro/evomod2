#include "evomod.h"

namespace evomod {

arma::vec rnorm_vec(arma::uword n) {
  arma::vec out(n);
  for (arma::uword i = 0; i < n; ++i) out[i] = R::norm_rand();
  return out;
}

arma::mat locus_effects(const arma::mat& alleles) {
  arma::uword loci = alleles.n_cols / 2;
  arma::mat Y(alleles.n_rows, loci);
  for (arma::uword l = 0; l < loci; ++l)
    Y.col(l) = alleles.col(2 * l) + alleles.col(2 * l + 1);
  return Y;
}

// ---- Additive ---------------------------------------------------------------

arma::vec Additive::genotypic_value(const arma::mat& alleles) const {
  return arma::sum(alleles, 1);
}

arma::mat Additive::local_effects(const arma::mat& alleles) const {
  return locus_effects(alleles);
}

// ---- Multilinear ------------------------------------------------------------

arma::vec Multilinear::bilinear(const arma::vec& a, const arma::vec& b) const {
  arma::vec out(epsilon_.n_slices);
  for (arma::uword k = 0; k < epsilon_.n_slices; ++k)
    out[k] = arma::as_scalar(a.t() * epsilon_.slice(k) * b);
  return out;
}

arma::vec Multilinear::genotypic_value(const arma::mat& alleles) const {
  arma::mat Y = locus_effects(alleles);
  arma::vec S = arma::sum(Y, 1);
  arma::mat YY = Y * Y.t();
  arma::vec x = S;
  for (arma::uword k = 0; k < epsilon_.n_slices; ++k) {
    const arma::mat& E = epsilon_.slice(k);
    x[k] += 0.5 * (arma::as_scalar(S.t() * E * S) - arma::accu(E % YY));
  }
  return x;
}

arma::mat Multilinear::local_effects(const arma::mat& alleles) const {
  arma::mat Y = locus_effects(alleles);
  arma::vec S = arma::sum(Y, 1);
  arma::mat L(Y.n_rows, Y.n_cols);
  for (arma::uword i = 0; i < Y.n_cols; ++i)
    L.col(i) = Y.col(i) + bilinear(Y.col(i), S - Y.col(i));
  return L;
}

// ---- MultilinearPairwise ----------------------------------------------------------

arma::vec MultilinearPairwise::pair_term(arma::uword pair, const arma::vec& a,
                                         const arma::vec& b) const {
  arma::uword p = a.n_elem;
  arma::vec out(p);
  for (arma::uword k = 0; k < p; ++k)
    out[k] = arma::as_scalar(a.t() * slices_.slice(pair * p + k) * b);
  return out;
}

arma::vec MultilinearPairwise::genotypic_value(const arma::mat& alleles) const {
  arma::mat Y = locus_effects(alleles);
  arma::uword L = Y.n_cols, p = Y.n_rows;
  arma::vec x = arma::sum(Y, 1);
  // plain loops: sum_k x[k] += sum_{a,b} E_ijk(a, b) Y_i[a] Y_j[b]
  arma::uword pair = 0;
  for (arma::uword i = 0; i < L; ++i) {
    const double* yi = Y.colptr(i);
    for (arma::uword j = i + 1; j < L; ++j, ++pair) {
      const double* yj = Y.colptr(j);
      for (arma::uword k = 0; k < p; ++k) {
        const double* E = slices_.slice_memptr(pair * p + k);   // column-major p x p
        double t = 0;
        for (arma::uword b = 0; b < p; ++b) {
          double row = 0;
          for (arma::uword a = 0; a < p; ++a) row += E[b * p + a] * yi[a];
          t += row * yj[b];
        }
        x[k] += t;
      }
    }
  }
  return x;
}

arma::mat MultilinearPairwise::local_effects(const arma::mat& alleles) const {
  arma::mat Y = locus_effects(alleles);
  arma::uword L = Y.n_cols;
  arma::mat out = Y;
  arma::uword pair = 0;
  for (arma::uword i = 0; i < L; ++i)
    for (arma::uword j = i + 1; j < L; ++j, ++pair) {
      arma::vec t = pair_term(pair, Y.col(i), Y.col(j));
      out.col(i) += t;   // the pair term vanishes when either locus is at 0
      out.col(j) += t;
    }
  return out;
}

// ---- BinaryB -----------------------------------------------------------------

arma::vec BinaryB::genotypic_value(const arma::mat& alleles) const {
  arma::uword p = alleles.n_rows - 1;
  return alleles.rows(1, p) * alleles.row(0).t();
}

arma::mat BinaryB::allele_effects(const arma::mat& alleles) const {
  arma::uword p = alleles.n_rows - 1;
  arma::mat E = alleles.rows(1, p);
  E.each_row() %= alleles.row(0);
  return E;
}

arma::mat BinaryB::local_effects(const arma::mat& alleles) const {
  arma::uword p = alleles.n_rows - 1, loci = alleles.n_cols / 2;
  arma::mat L(p, loci);
  for (arma::uword l = 0; l < loci; ++l)
    L.col(l) = alleles(arma::span(1, p), 2 * l) * alleles(0, 2 * l) +
               alleles(arma::span(1, p), 2 * l + 1) * alleles(0, 2 * l + 1);
  return L;
}

// ---- ContributionMatrix ---------------------------------------------------------

void ContributionMatrix::unpack(const arma::mat& alleles, arma::vec& a, arma::mat& C) const {
  a.set_size(k_);
  C.set_size(p_, k_);
  for (arma::uword j = 0; j < k_; ++j) a[j] = alleles(0, 2 * j) + alleles(0, 2 * j + 1);
  for (arma::uword j = 0; j < k_; ++j)
    for (arma::uword i = 0; i < p_; ++i) {
      arma::uword l = k_ + j * p_ + i;
      C(i, j) = alleles(0, 2 * l) + alleles(0, 2 * l + 1);
    }
}

arma::vec ContributionMatrix::genotypic_value(const arma::mat& alleles) const {
  arma::vec a;
  arma::mat C;
  unpack(alleles, a, C);
  return C * a;
}

arma::mat ContributionMatrix::local_effects(const arma::mat& alleles) const {
  arma::vec a;
  arma::mat C;
  unpack(alleles, a, C);
  arma::mat L(p_, k_ + p_ * k_, arma::fill::zeros);
  for (arma::uword j = 0; j < k_; ++j) {
    L.col(j) = C.col(j) * a[j];                       // weight gene j set to 0
    for (arma::uword i = 0; i < p_; ++i)
      L(i, k_ + j * p_ + i) = C(i, j) * a[j];         // contribution c_ij set to 0
  }
  return L;
}

// ---- Mutation ---------------------------------------------------------------

GaussianMutation::GaussianMutation(double rate, const arma::mat& cov, double persistence)
  : rate_(rate), persistence_(persistence) {
  if (!arma::chol(chol_lower_, cov, "lower"))
    Rcpp::stop("mutation covariance matrix is not positive definite");
}

void GaussianMutation::mutate(arma::mat& alleles) const {
  arma::uword n_alleles = alleles.n_cols;
  int n_mut = static_cast<int>(R::rbinom(static_cast<double>(n_alleles), rate_));
  for (int i = 0; i < n_mut; ++i) {
    arma::uword a = static_cast<arma::uword>(R::unif_rand() * n_alleles);
    if (a == n_alleles) a = n_alleles - 1;
    if (persistence_ == 1.0) alleles.col(a) += chol_lower_ * rnorm_vec(alleles.n_rows);
    else alleles.col(a) = persistence_ * alleles.col(a) + chol_lower_ * rnorm_vec(alleles.n_rows);
  }
}

void GaussianMutation::mutate_one(arma::mat& alleles) const {
  arma::uword n_alleles = alleles.n_cols;
  arma::uword a = std::min(static_cast<arma::uword>(R::unif_rand() * n_alleles), n_alleles - 1);
  if (persistence_ == 1.0) alleles.col(a) += chol_lower_ * rnorm_vec(alleles.n_rows);
  else alleles.col(a) = persistence_ * alleles.col(a) + chol_lower_ * rnorm_vec(alleles.n_rows);
}

static arma::uword random_allele(arma::uword n_alleles) {
  return std::min(static_cast<arma::uword>(R::unif_rand() * n_alleles), n_alleles - 1);
}

void PleiotropicVectorMutation::size_event(arma::mat& alleles, arma::uword a) const {
  double r = arma::norm(alleles.col(a));
  arma::vec u;
  if (r > 0) u = alleles.col(a) / r;
  else {
    u = rnorm_vec(alleles.n_rows);
    u /= arma::norm(u);
  }
  alleles.col(a) = u * (r + sd_s_ * R::norm_rand());
}

void PleiotropicVectorMutation::direction_event(arma::mat& alleles, arma::uword a) const {
  double r = arma::norm(alleles.col(a));
  if (r == 0) return;
  arma::vec v = alleles.col(a) / r + sd_d_ * rnorm_vec(alleles.n_rows);
  double nv = arma::norm(v);
  if (nv == 0) return;
  alleles.col(a) = v * (r / nv);
}

void PleiotropicVectorMutation::mutate(arma::mat& alleles) const {
  arma::uword n_alleles = alleles.n_cols;
  int n_size = static_cast<int>(R::rbinom(static_cast<double>(n_alleles), rate_s_));
  for (int i = 0; i < n_size; ++i) size_event(alleles, random_allele(n_alleles));
  int n_dir = static_cast<int>(R::rbinom(static_cast<double>(n_alleles), rate_d_));
  for (int i = 0; i < n_dir; ++i) direction_event(alleles, random_allele(n_alleles));
}

void PleiotropicVectorMutation::mutate_one(arma::mat& alleles) const {
  arma::uword a = random_allele(alleles.n_cols);
  if (R::unif_rand() * (rate_s_ + rate_d_) < rate_s_) size_event(alleles, a);
  else direction_event(alleles, a);
}

void BinaryBMutation::mutate_one(arma::mat& alleles) const {
  arma::uword n_alleles = alleles.n_cols, p = alleles.n_rows - 1;
  double y_events = rate_y_ * n_alleles, b_events = rate_b_ * n_alleles * p;
  if (R::unif_rand() * (y_events + b_events) < y_events) {
    arma::uword a = std::min(static_cast<arma::uword>(R::unif_rand() * n_alleles), n_alleles - 1);
    double old = persistence_ == 1.0 ? alleles(0, a) : persistence_ * alleles(0, a);
    alleles(0, a) = old + sd_y_ * R::norm_rand();
  } else {
    arma::uword n_entries = n_alleles * p;
    arma::uword pos = std::min(static_cast<arma::uword>(R::unif_rand() * n_entries), n_entries - 1);
    arma::uword a = pos / p, k = 1 + pos % p;
    if (!random_state_ || R::unif_rand() < 0.5) alleles(k, a) = 1.0 - alleles(k, a);
  }
}

void BinaryBMutation::mutate(arma::mat& alleles) const {
  arma::uword n_alleles = alleles.n_cols, p = alleles.n_rows - 1;
  int n_y = static_cast<int>(R::rbinom(static_cast<double>(n_alleles), rate_y_));
  for (int i = 0; i < n_y; ++i) {
    arma::uword a = std::min(static_cast<arma::uword>(R::unif_rand() * n_alleles), n_alleles - 1);
    double old = persistence_ == 1.0 ? alleles(0, a) : persistence_ * alleles(0, a);
    alleles(0, a) = old + sd_y_ * R::norm_rand();
  }
  arma::uword n_entries = n_alleles * p;
  int n_b = static_cast<int>(R::rbinom(static_cast<double>(n_entries), rate_b_));
  for (int i = 0; i < n_b; ++i) {
    arma::uword pos = std::min(static_cast<arma::uword>(R::unif_rand() * n_entries), n_entries - 1);
    arma::uword a = pos / p, k = 1 + pos % p;
    if (!random_state_ || R::unif_rand() < 0.5) alleles(k, a) = 1.0 - alleles(k, a);
  }
}

void ContributionMutation::mutate(arma::mat& alleles) const {
  arma::uword w = 2 * weight_loci_, c = alleles.n_cols - w;
  int n_w = static_cast<int>(R::rbinom(static_cast<double>(w), rate_w_));
  for (int i = 0; i < n_w; ++i) {
    arma::uword a = std::min(static_cast<arma::uword>(R::unif_rand() * w), w - 1);
    double old = persistence_ == 1.0 ? alleles(0, a) : persistence_ * alleles(0, a);
    alleles(0, a) = old + sd_ * R::norm_rand();
  }
  int n_c = static_cast<int>(R::rbinom(static_cast<double>(c), rate_c_));
  for (int i = 0; i < n_c; ++i) {
    arma::uword a = w + std::min(static_cast<arma::uword>(R::unif_rand() * c), c - 1);
    double old = persistence_ == 1.0 ? alleles(0, a) : persistence_ * alleles(0, a);
    alleles(0, a) = old + sd_ * R::norm_rand();
  }
}

void ContributionMutation::mutate_one(arma::mat& alleles) const {
  arma::uword w = 2 * weight_loci_, c = alleles.n_cols - w;
  double w_events = rate_w_ * w, c_events = rate_c_ * c;
  arma::uword a;
  if (R::unif_rand() * (w_events + c_events) < w_events)
    a = std::min(static_cast<arma::uword>(R::unif_rand() * w), w - 1);
  else
    a = w + std::min(static_cast<arma::uword>(R::unif_rand() * c), c - 1);
  double old = persistence_ == 1.0 ? alleles(0, a) : persistence_ * alleles(0, a);
  alleles(0, a) = old + sd_ * R::norm_rand();
}

// ---- Fitness ----------------------------------------------------------------

GaussianFitness::GaussianFitness(const arma::vec& theta, const arma::mat& omega)
  : theta_(theta) {
  if (!arma::inv_sympd(omega_inv_, omega))
    Rcpp::stop("omega is not positive definite");
}

arma::vec GaussianFitness::log_fitness(const arma::mat& z) const {
  arma::mat d = z.each_col() - theta_;
  return -0.5 * arma::sum(d % (omega_inv_ * d), 0).t();
}

// ---- Recombination ------------------------------------------------------------

void FreeRecombination::offspring(const arma::mat& sire, const arma::mat& dame,
                                  arma::mat& kid) const {
  arma::uword loci = kid.n_cols / 2;
  for (arma::uword l = 0; l < loci; ++l) {
    kid.col(2 * l)     = sire.col(2 * l + (R::unif_rand() < 0.5 ? 0 : 1));
    kid.col(2 * l + 1) = dame.col(2 * l + (R::unif_rand() < 0.5 ? 0 : 1));
  }
}

void LinkageMap::gamete(const arma::mat& parent, arma::mat& kid, arma::uword slot) const {
  arma::uword loci = kid.n_cols / 2;
  arma::uword h = R::unif_rand() < 0.5 ? 0 : 1;
  for (arma::uword l = 0; l < loci; ++l) {
    if (l > 0 && R::unif_rand() < rates_[l - 1]) h = 1 - h;
    kid.col(2 * l + slot) = parent.col(2 * l + h);
  }
}

void LinkageMap::offspring(const arma::mat& sire, const arma::mat& dame, arma::mat& kid) const {
  gamete(sire, kid, 0);
  gamete(dame, kid, 1);
}

// ---- VarianceControl ----------------------------------------------------------

arma::vec VarianceControl::value(const arma::mat& env_alleles) const {
  arma::vec m(k_, arma::fill::zeros);
  arma::uword loci = env_alleles.n_cols / 2;
  for (arma::uword l = 0; l < loci; ++l) {
    const double* a1 = env_alleles.colptr(2 * l);
    const double* a2 = env_alleles.colptr(2 * l + 1);
    for (arma::uword r = 0; r < k_; ++r) {
      if (h_ == 0.5) m[r] += a1[r] + a2[r];
      else m[r] += 2.0 * ((1.0 - h_) * std::min(a1[r], a2[r]) + h_ * std::max(a1[r], a2[r]));
    }
  }
  return m;
}

arma::vec VarianceControl::scale(const arma::mat& env_alleles, arma::uword traits) const {
  arma::vec m = value(env_alleles);
  arma::vec s;
  if (scale_ == Scale::exponential) {
    s = arma::exp(m / 2.0);
  } else {
    s = arma::clamp(1.0 + m, 0.0, arma::datum::inf);       // quadratic: the variance is s^2
    if (scale_ == Scale::linear) s = arma::sqrt(s);        // linear: the variance is 1 + m
  }
  if (k_ == traits) return s;
  return arma::vec(traits, arma::fill::value(s[0]));
}

void VarianceControl::mutate(arma::mat& env_alleles) const {
  arma::uword n_alleles = env_alleles.n_cols;
  int n_mut = static_cast<int>(R::rbinom(static_cast<double>(n_alleles), rate_));
  for (int i = 0; i < n_mut; ++i) {
    arma::uword a = random_allele(n_alleles);
    double* e = env_alleles.colptr(a);
    for (arma::uword r = 0; r < k_; ++r) {
      double d = sd_ * R::norm_rand();
      e[r] = persistence_ == 1.0 ? e[r] + d : persistence_ * e[r] + d;
    }
  }
}

// ---- Factories ----------------------------------------------------------------

std::unique_ptr<Architecture> make_architecture(const Rcpp::List& spec) {
  std::string type = Rcpp::as<std::string>(spec["type"]);
  if (type == "additive") return std::unique_ptr<Architecture>(new Additive());
  if (type == "binary_b") return std::unique_ptr<Architecture>(new BinaryB());
  if (type == "contribution_matrix")
    return std::unique_ptr<Architecture>(new ContributionMatrix(
      Rcpp::as<arma::uword>(spec["traits"]), Rcpp::as<arma::uword>(spec["genes"])));
  if (type == "multilinear_pairwise")
    return std::unique_ptr<Architecture>(new MultilinearPairwise(
      Rcpp::as<arma::cube>(spec["pair_slices"])));
  if (type == "multilinear") {
    arma::cube epsilon = Rcpp::as<arma::cube>(spec["epsilon_slices"]);
    return std::unique_ptr<Architecture>(new Multilinear(epsilon));
  }
  Rcpp::stop("unknown architecture type: " + type);
}

std::unique_ptr<Mutation> make_mutation(const Rcpp::List& spec) {
  std::string type = Rcpp::as<std::string>(spec["type"]);
  // models saved before persistence existed are random walks
  double persistence = spec.containsElementNamed("persistence") ?
    Rcpp::as<double>(spec["persistence"]) : 1.0;
  if (type == "gaussian")
    return std::unique_ptr<Mutation>(new GaussianMutation(
      Rcpp::as<double>(spec["rate"]), Rcpp::as<arma::mat>(spec["cov"]), persistence));
  if (type == "pleiotropic_vector")
    return std::unique_ptr<Mutation>(new PleiotropicVectorMutation(
      Rcpp::as<double>(spec["rate_size"]), Rcpp::as<double>(spec["sd_size"]),
      Rcpp::as<double>(spec["rate_direction"]), Rcpp::as<double>(spec["sd_direction"])));
  if (type == "binary_b")
    return std::unique_ptr<Mutation>(new BinaryBMutation(
      Rcpp::as<double>(spec["rate"]), Rcpp::as<double>(spec["sd"]),
      Rcpp::as<double>(spec["rate_b"]), Rcpp::as<bool>(spec["random_state"]), persistence));
  if (type == "contribution")
    return std::unique_ptr<Mutation>(new ContributionMutation(
      Rcpp::as<double>(spec["rate_weight"]), Rcpp::as<double>(spec["rate_contribution"]),
      Rcpp::as<double>(spec["sd"]), Rcpp::as<arma::uword>(spec["weight_loci"]), persistence));
  Rcpp::stop("unknown mutation type: " + type);
}

std::unique_ptr<Environment> make_environment(const Rcpp::List& spec) {
  std::string type = Rcpp::as<std::string>(spec["type"]);
  if (type == "none") return nullptr;
  if (type == "variance_control") {
    std::string scale_name = Rcpp::as<std::string>(spec["scale"]);
    VarianceControl::Scale scale;
    if (scale_name == "exponential") scale = VarianceControl::Scale::exponential;
    else if (scale_name == "linear") scale = VarianceControl::Scale::linear;
    else if (scale_name == "quadratic") scale = VarianceControl::Scale::quadratic;
    else Rcpp::stop("unknown variance-control scale: " + scale_name);
    return std::unique_ptr<Environment>(new VarianceControl(
      Rcpp::as<arma::uword>(spec["k"]), scale,
      Rcpp::as<double>(spec["dominance"]), Rcpp::as<double>(spec["rate"]),
      Rcpp::as<double>(spec["sd"]), Rcpp::as<double>(spec["persistence"])));
  }
  Rcpp::stop("unknown environment type: " + type);
}

std::unique_ptr<Recombination> make_recombination(const Rcpp::List& spec) {
  std::string type = Rcpp::as<std::string>(spec["type"]);
  if (type == "free") return std::unique_ptr<Recombination>(new FreeRecombination());
  if (type == "map")
    return std::unique_ptr<Recombination>(new LinkageMap(Rcpp::as<arma::vec>(spec["rates"])));
  Rcpp::stop("unknown recombination type: " + type);
}

}  // namespace evomod
