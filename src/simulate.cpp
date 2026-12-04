// Generation loop and the C++ functions called from R.
#include "evomod.h"

using namespace evomod;

namespace {

// Indices drawn with replacement, probability proportional to `w`.
arma::uvec sample_weighted(const arma::vec& w, arma::uword n) {
  arma::vec cum = arma::cumsum(w);
  double total = cum[cum.n_elem - 1];
  arma::uvec out(n);
  for (arma::uword i = 0; i < n; ++i) {
    double u = R::unif_rand() * total;
    const double* pos = std::upper_bound(cum.begin(), cum.end(), u);
    arma::uword idx = static_cast<arma::uword>(pos - cum.begin());
    out[i] = std::min(idx, cum.n_elem - 1);
  }
  return out;
}

// Genic part of G: 2 x the sum over loci of the covariance of allele effects
// (pooling both alleles of every individual), the G matrix expected without
// linkage disequilibrium or departures from Hardy-Weinberg. Population moments,
// scaled by n / (n - 1) like arma::cov. Empty if the architecture is not a
// sum of allele effects.
// Only the first `trait_cols` columns of each genome (the architecture's
// alleles) are used.
arma::mat genic_covariance(const Architecture& arch, const arma::cube& alleles,
                           arma::uword trait_cols) {
  arma::uword n = alleles.n_slices, n_alleles = trait_cols, loci = n_alleles / 2;
  auto trait_part = [&](arma::uword i) {
    return arma::mat(const_cast<double*>(alleles.slice_memptr(i)), alleles.n_rows, trait_cols,
                     false, true);
  };
  arma::mat E = arch.allele_effects(trait_part(0));
  if (E.n_elem == 0) return arma::mat();
  arma::uword p = E.n_rows;
  // per locus: sums and cross-products of allele effects, pooled over both
  // allele copies of every individual (plain loops: p is small)
  arma::mat sums(p, loci, arma::fill::zeros);
  arma::cube cross(p, p, loci, arma::fill::zeros);
  for (arma::uword i = 0; i < n; ++i) {
    if (i > 0) E = arch.allele_effects(trait_part(i));
    for (arma::uword a = 0; a < n_alleles; ++a) {
      arma::uword l = a / 2;
      const double* e = E.colptr(a);
      double* s = sums.colptr(l);
      double* c = cross.slice_memptr(l);
      for (arma::uword r = 0; r < p; ++r) {
        s[r] += e[r];
        for (arma::uword q = 0; q <= r; ++q) c[q * p + r] += e[r] * e[q];
      }
    }
  }
  arma::mat genic(p, p, arma::fill::zeros);
  double m = 2.0 * n;
  for (arma::uword l = 0; l < loci; ++l) {
    arma::mat c = arma::symmatl(cross.slice(l));
    arma::vec mu = sums.col(l) / m;
    genic += 2.0 * (c / m - mu * mu.t());
  }
  return genic * (static_cast<double>(n) / (n - 1));
}

// Each block of traits draws a direction (+1 or -1) and its optimum moves by
// step in that direction, unless that would take one of its traits outside
// [lower, upper]; at a bound the optimum then stays or moves inward with
// probability 1/2 each (do O & Whitlock 2023).
void fluctuate(arma::vec& theta, const arma::vec& step, const arma::uvec& block,
               const arma::vec& lower, const arma::vec& upper) {
  arma::uword n_blocks = block.max() + 1;
  for (arma::uword b = 0; b < n_blocks; ++b) {
    arma::uvec traits = arma::find(block == b);
    if (traits.n_elem == 0) continue;
    double d = R::unif_rand() < 0.5 ? -1.0 : 1.0;
    arma::vec moved = theta.elem(traits) + d * step.elem(traits);
    const double tol = 1e-9;
    if (arma::all(moved >= lower.elem(traits) - tol) && arma::all(moved <= upper.elem(traits) + tol))
      theta.elem(traits) = moved;
  }
}

// Weights with O(log n) updates and weighted sampling (Fenwick tree), for the
// Moran life cycle, where one individual's fitness changes at every event.
struct Fenwick {
  arma::vec tree;   // 1-based partial sums
  arma::uword n = 0, top = 1;
  double total = 0;

  void build(const arma::vec& w) {
    n = w.n_elem;
    tree.zeros(n + 1);
    for (arma::uword i = 1; i <= n; ++i) tree[i] = w[i - 1];
    for (arma::uword i = 1; i <= n; ++i) {
      arma::uword j = i + (i & (~i + 1));
      if (j <= n) tree[j] += tree[i];
    }
    total = arma::accu(w);
    top = 1;
    while (top * 2 <= n) top *= 2;
  }

  void add(arma::uword i, double delta) {
    total += delta;
    for (++i; i <= n; i += i & (~i + 1)) tree[i] += delta;
  }

  // index (0-based) drawn with probability proportional to its weight
  arma::uword sample() const {
    double u = R::unif_rand() * total;
    arma::uword pos = 0;
    for (arma::uword step = top; step > 0; step >>= 1) {
      if (pos + step <= n && tree[pos + step] <= u) {
        pos += step;
        u -= tree[pos];
      }
    }
    return std::min(pos, n - 1);
  }
};

// The model's components acting on whole genomes. Genome columns
// 0 .. trait_cols - 1 are the architecture's alleles; with an environment
// component, the columns after them are the variance-control alleles. The
// architecture and the mutation model only see their own columns (an alias,
// not a copy, of the genome's memory), so they work as without variance
// control. Without an environment component every call is exactly as before.
struct Engine {
  const Architecture& arch;
  const Mutation& mut;
  const Environment* env;
  arma::uword p, trait_cols;
  double env_sd;

  static arma::mat columns(const arma::mat& g, arma::uword first, arma::uword count) {
    return arma::mat(const_cast<double*>(g.colptr(first)), g.n_rows, count, false, true);
  }

  void mutate(arma::mat& g) const {
    if (!env) { mut.mutate(g); return; }
    arma::mat traits(g.colptr(0), g.n_rows, trait_cols, false, true);
    mut.mutate(traits);
    arma::mat vc(g.colptr(trait_cols), g.n_rows, g.n_cols - trait_cols, false, true);
    env->mutate(vc);
  }

  arma::vec genotypic_value(const arma::mat& g) const {
    if (!env) return arch.genotypic_value(g);
    return arch.genotypic_value(columns(g, 0, trait_cols));
  }

  // per-trait scale of the environmental effect (ones without variance control)
  arma::vec env_scale(const arma::mat& g) const {
    if (!env) return arma::ones<arma::vec>(p);
    return env->scale(columns(g, trait_cols, g.n_cols - trait_cols), p);
  }

  arma::vec env_value(const arma::mat& g) const {
    return env->value(columns(g, trait_cols, g.n_cols - trait_cols));
  }

  // phenotype of a genome with genotypic value x: x + env_sd * s * Normal(0, I)
  arma::vec phenotype(const arma::vec& x, const arma::mat& g) const {
    if (!env) return x + env_sd * rnorm_vec(p);
    arma::vec s = env_scale(g);
    return x + env_sd * (s % rnorm_vec(p));
  }
};

// Fraction of loci, in columns [first, first + count), whose two alleles are
// identical, over all individuals; NA if there are no such loci.
double fraction_homozygous(const arma::cube& alleles, arma::uword first, arma::uword count) {
  arma::uword loci = count / 2;
  if (loci == 0) return NA_REAL;
  arma::uword rows = alleles.n_rows, same = 0;
  for (arma::uword i = 0; i < alleles.n_slices; ++i) {
    const arma::mat& g = alleles.slice(i);
    for (arma::uword l = 0; l < loci; ++l) {
      const double* a1 = g.colptr(first + 2 * l);
      const double* a2 = g.colptr(first + 2 * l + 1);
      bool equal = true;
      for (arma::uword r = 0; r < rows && equal; ++r) equal = a1[r] == a2[r];
      same += equal;
    }
  }
  return static_cast<double>(same) / (static_cast<double>(loci) * alleles.n_slices);
}

struct Records {
  std::vector<int> generation;
  std::vector<arma::vec> theta, mean_x, mean_z, mean_ve, homozygosity, mean_m, var_m;
  std::vector<double> mean_fitness;
  std::vector<arma::mat> G, P, G_genic;

  void add(int gen, const arma::vec& th, const arma::mat& X, const arma::mat& Z,
           const Engine& eng, const arma::cube& alleles, double w) {
    generation.push_back(gen);
    mean_fitness.push_back(w);
    theta.push_back(th);
    mean_x.push_back(arma::mean(X, 1));
    mean_z.push_back(arma::mean(Z, 1));
    G.push_back(arma::cov(X.t()));
    P.push_back(arma::cov(Z.t()));
    G_genic.push_back(genic_covariance(eng.arch, alleles, eng.trait_cols));
    arma::uword n = alleles.n_slices, cols = alleles.n_cols;
    // mean environmental variance per trait: env_sd^2 times the mean of s^2
    arma::vec ve(eng.p, arma::fill::zeros);
    for (arma::uword i = 0; i < n; ++i) ve += arma::square(eng.env_scale(alleles.slice(i)));
    mean_ve.push_back(eng.env_sd * eng.env_sd * ve / static_cast<double>(n));
    homozygosity.push_back(arma::vec{fraction_homozygous(alleles, 0, eng.trait_cols),
                                     fraction_homozygous(alleles, eng.trait_cols,
                                                         cols - eng.trait_cols)});
    if (eng.env) {
      arma::mat M(eng.env_value(alleles.slice(0)).n_elem, n);
      for (arma::uword i = 0; i < n; ++i) M.col(i) = eng.env_value(alleles.slice(i));
      mean_m.push_back(arma::mean(M, 1));
      var_m.push_back(n > 1 ? arma::vec(arma::var(M, 0, 1)) : arma::vec(M.n_rows, arma::fill::zeros));
    }
  }

  Rcpp::List to_list(arma::uword p) const {
    arma::uword r = generation.size();
    arma::mat th(p, r), mx(p, r), mz(p, r), ve(p, r), hom(2, r);
    arma::cube g(p, p, r), pp(p, p, r);
    bool has_genic = r > 0 && G_genic[0].n_elem > 0;
    arma::cube gg(has_genic ? p : 0, has_genic ? p : 0, has_genic ? r : 0);
    bool has_m = !mean_m.empty();
    arma::uword k = has_m ? mean_m[0].n_elem : 0;
    arma::mat mm(k, has_m ? r : 0), vm(k, has_m ? r : 0);
    for (arma::uword i = 0; i < r; ++i) {
      th.col(i) = theta[i]; mx.col(i) = mean_x[i]; mz.col(i) = mean_z[i];
      g.slice(i) = G[i]; pp.slice(i) = P[i];
      ve.col(i) = mean_ve[i]; hom.col(i) = homozygosity[i];
      if (has_genic) gg.slice(i) = G_genic[i];
      if (has_m) { mm.col(i) = mean_m[i]; vm.col(i) = var_m[i]; }
    }
    Rcpp::List out = Rcpp::List::create(
      Rcpp::Named("generation") = generation, Rcpp::Named("theta") = th,
      Rcpp::Named("mean_x") = mx, Rcpp::Named("mean_z") = mz,
      Rcpp::Named("G") = g, Rcpp::Named("P") = pp,
      Rcpp::Named("mean_fitness") = mean_fitness);
    if (has_genic) out["G_genic"] = gg;
    out["mean_ve"] = ve;
    out["homozygosity"] = hom;
    if (has_m) {
      out["mean_m"] = mm;
      out["var_m"] = vm;
    }
    return out;
  }
};

void phenotypes(const Engine& eng, const arma::cube& alleles, arma::mat& X, arma::mat& Z) {
  for (arma::uword i = 0; i < alleles.n_slices; ++i) {
    X.col(i) = eng.genotypic_value(alleles.slice(i));
    Z.col(i) = eng.phenotype(X.col(i), alleles.slice(i));
  }
}

// An index drawn with probability proportional to `w`, other than `exclude`
// (uniformly among the others if they all have weight zero).
arma::uword sample_other(const arma::vec& w, arma::uword exclude) {
  arma::vec v = w;
  v[exclude] = 0;
  if (arma::accu(v) <= 0) {
    v.ones();
    v[exclude] = 0;
  }
  return sample_weighted(v, 1)[0];
}

}  // namespace

// Run a population through a sequence of regimes.
//
// alleles: genome rows x alleles x individuals. traits: number of traits.
// z: current phenotypes (traits x individuals), or a 0 x 0 matrix to draw them. Each regime is a list with
// generations, selective (bool), reset_theta (bool) and theta (if reset_theta,
// the optimum at the start of the regime; otherwise the optimum carries over
// from the previous regime), delta_theta (added to theta before selection in
// every generation), omega, and for fluctuating optima: every (jump interval),
// step (jump size per trait), block (0-based block of each trait; traits of a
// block jump together) and lower, upper (bounds; a jump that would leave
// them is not taken).
// environment: list(type = "none"), or the variance-control loci, whose
// alleles are the last 2 * environment$loci columns of each genome.
// Moments are recorded after every generation that is a multiple of
// record_every, and for the starting state if record_start is true.
// [[Rcpp::export]]
Rcpp::List evolve_cpp(arma::cube alleles, int traits, arma::mat z, Rcpp::List architecture,
                      Rcpp::List mutation, Rcpp::List recombination, double env_sd,
                      Rcpp::List environment, Rcpp::List regimes, Rcpp::List life_cycle,
                      int generation, int record_every, bool record_start) {
  std::unique_ptr<Architecture> arch = make_architecture(architecture);
  std::unique_ptr<Mutation> mut = make_mutation(mutation);
  std::unique_ptr<Recombination> recomb = make_recombination(recombination);
  std::unique_ptr<Environment> env = make_environment(environment);

  arma::uword p = traits, n_alleles = alleles.n_cols, n = alleles.n_slices;
  arma::uword env_cols = env ? 2 * Rcpp::as<arma::uword>(environment["loci"]) : 0;
  if (env_cols >= n_alleles) Rcpp::stop("genomes have no columns for the architecture");
  Engine eng{*arch, *mut, env.get(), p, n_alleles - env_cols, env_sd};

  arma::mat X(p, n), Z(p, n);
  for (arma::uword i = 0; i < n; ++i) X.col(i) = eng.genotypic_value(alleles.slice(i));
  if (z.n_elem == 0) {
    for (arma::uword i = 0; i < n; ++i) Z.col(i) = eng.phenotype(X.col(i), alleles.slice(i));
  } else {
    Z = z;
  }

  Records rec;
  arma::vec theta = Rcpp::as<arma::vec>(Rcpp::as<Rcpp::List>(regimes[0])["theta"]);
  // mean fitness on the current surface (NA without selection)
  auto mean_fitness = [&](bool selective, const arma::mat& omega) {
    if (!selective) return NA_REAL;
    return arma::mean(arma::exp(GaussianFitness(theta, omega).log_fitness(Z)));
  };
  if (record_start) {
    Rcpp::List r0 = regimes[0];
    rec.add(generation, theta, X, Z, eng, alleles,
            mean_fitness(Rcpp::as<bool>(r0["selective"]), Rcpp::as<arma::mat>(r0["omega"])));
  }

  std::string cycle = Rcpp::as<std::string>(life_cycle["type"]);
  bool moran = cycle == "moran", viability = cycle == "viability_selection",
       sibs = cycle == "sib_mating", selfing = cycle == "selfing";
  if (!moran && !viability && !sibs && !selfing && cycle != "wright_fisher")
    Rcpp::stop("unknown life cycle: " + cycle);
  // wright_fisher(selfing = FALSE): a dam is never her own sire
  bool no_selfing = cycle == "wright_fisher" && life_cycle.containsElementNamed("selfing") &&
    !Rcpp::as<bool>(life_cycle["selfing"]);
  arma::uword pairs = sibs ? Rcpp::as<arma::uword>(life_cycle["pairs"]) : 0;
  arma::uword parents = selfing ? Rcpp::as<arma::uword>(life_cycle["parents"]) : 0;
  if ((sibs || no_selfing) && n < 2) Rcpp::stop("this life cycle needs at least 2 individuals");
  arma::cube offspring(moran ? 0 : alleles.n_rows, moran ? 0 : n_alleles, moran ? 0 : n);
  // viability selection: n / 2 females (the first half of the population) each
  // mate with `mates` random males and have `per_mate` offspring with each
  arma::uword mates = 0, per_mate = 0, females = n / 2, zygotes = 0;
  arma::cube zyg;
  arma::mat zyg_x, zyg_z;
  if (viability) {
    mates = Rcpp::as<arma::uword>(life_cycle["mates"]);
    per_mate = Rcpp::as<arma::uword>(life_cycle["offspring_per_mate"]);
    zygotes = females * mates * per_mate;
    zyg.set_size(alleles.n_rows, n_alleles, zygotes);
    zyg_x.set_size(p, zygotes);
    zyg_z.set_size(p, zygotes);
  }
  arma::mat kid(alleles.n_rows, n_alleles);
  arma::vec w(n);
  Fenwick weights;

  for (R_xlen_t r = 0; r < regimes.size(); ++r) {
    Rcpp::List regime = regimes[r];
    int n_gen = Rcpp::as<int>(regime["generations"]);
    bool selective = Rcpp::as<bool>(regime["selective"]);
    if (Rcpp::as<bool>(regime["reset_theta"])) theta = Rcpp::as<arma::vec>(regime["theta"]);
    arma::vec delta = Rcpp::as<arma::vec>(regime["delta_theta"]);
    int every = Rcpp::as<int>(regime["every"]);
    arma::vec step, lower, upper;
    arma::uvec block;
    if (every > 0) {
      step = Rcpp::as<arma::vec>(regime["step"]);
      block = Rcpp::as<arma::uvec>(regime["block"]);
      lower = Rcpp::as<arma::vec>(regime["lower"]);
      upper = Rcpp::as<arma::vec>(regime["upper"]);
    }
    arma::mat omega = Rcpp::as<arma::mat>(regime["omega"]);

    for (int g = 0; g < n_gen; ++g) {
      Rcpp::checkUserInterrupt();
      theta += delta;
      if (every > 0 && g > 0 && g % every == 0) fluctuate(theta, step, block, lower, upper);
      GaussianFitness fitness(theta, omega);
      double shift = 0;
      if (selective) {
        arma::vec logw = fitness.log_fitness(Z);
        shift = logw.max();
        w = arma::exp(logw - shift);
      } else {
        w.ones();
      }
      if (viability) {
        // mating, mutation in the zygotes, viability selection with
        // probability W(z), then regulation: n adults drawn at random from
        // the survivors (resampling survivors if fewer than n survive)
        std::vector<arma::uword> survivors;
        survivors.reserve(zygotes);
        arma::uword k = 0;
        for (arma::uword f = 0; f < females; ++f)
          for (arma::uword m = 0; m < mates; ++m) {
            arma::uword male = females + std::min(
              static_cast<arma::uword>(R::unif_rand() * (n - females)), n - females - 1);
            for (arma::uword o = 0; o < per_mate; ++o, ++k) {
              recomb->offspring(alleles.slice(male), alleles.slice(f), zyg.slice(k));
              eng.mutate(zyg.slice(k));
              zyg_x.col(k) = eng.genotypic_value(zyg.slice(k));
              zyg_z.col(k) = eng.phenotype(zyg_x.col(k), zyg.slice(k));
              double w = selective ?
                std::exp(fitness.log_fitness(arma::mat(zyg_z.col(k)))[0]) : 1.0;
              if (R::unif_rand() < w) survivors.push_back(k);
            }
          }
        arma::uword s = survivors.size();
        if (s == 0) Rcpp::stop("no zygote survived viability selection");
        for (arma::uword i = 0; i < n; ++i) {
          arma::uword pick;
          if (i < s) {            // partial Fisher-Yates: n distinct survivors when s >= n
            arma::uword j = i + std::min(static_cast<arma::uword>(R::unif_rand() * (s - i)), s - i - 1);
            std::swap(survivors[i], survivors[j]);
            pick = survivors[i];
          } else {
            pick = survivors[std::min(static_cast<arma::uword>(R::unif_rand() * s), s - 1)];
          }
          alleles.slice(i) = zyg.slice(pick);
          X.col(i) = zyg_x.col(pick);
          Z.col(i) = zyg_z.col(pick);
        }
      } else if (moran) {
        // n birth-death events: a random individual dies and is replaced by
        // the offspring of two parents drawn in proportion to fitness; the
        // offspring mutates at the per-generation rates
        weights.build(w);
        for (arma::uword e = 0; e < n; ++e) {
          arma::uword dead = std::min(static_cast<arma::uword>(R::unif_rand() * n), n - 1);
          arma::uword sire = weights.sample(), dame = weights.sample();
          recomb->offspring(alleles.slice(sire), alleles.slice(dame), kid);
          eng.mutate(kid);
          alleles.slice(dead) = kid;
          X.col(dead) = eng.genotypic_value(kid);
          Z.col(dead) = eng.phenotype(X.col(dead), kid);
          double w_new = selective ?
            std::exp(fitness.log_fitness(arma::mat(Z.col(dead)))[0] - shift) : 1.0;
          weights.add(dead, w_new - w[dead]);
          w[dead] = w_new;
        }
      } else {
        // discrete generations: every individual mutates, then the parents
        // of the n offspring are drawn in proportion to fitness
        for (arma::uword i = 0; i < n; ++i) eng.mutate(alleles.slice(i));
        if (sibs) {
          // `pairs` sire-dam pairs of distinct individuals; offspring i comes
          // from pair i mod pairs, so with one pair all offspring are full sibs
          arma::uvec sires = sample_weighted(w, pairs), dames(pairs);
          for (arma::uword k = 0; k < pairs; ++k) dames[k] = sample_other(w, sires[k]);
          for (arma::uword i = 0; i < n; ++i)
            recomb->offspring(alleles.slice(sires[i % pairs]), alleles.slice(dames[i % pairs]),
                              offspring.slice(i));
        } else if (selfing) {
          // `parents` individuals, each selfed; offspring i comes from parent
          // i mod parents
          arma::uvec selfers = sample_weighted(w, parents);
          for (arma::uword i = 0; i < n; ++i) {
            const arma::mat& parent = alleles.slice(selfers[i % parents]);
            recomb->offspring(parent, parent, offspring.slice(i));
          }
        } else {
          arma::uvec sires = sample_weighted(w, n), dames = sample_weighted(w, n);
          if (no_selfing)
            for (arma::uword i = 0; i < n; ++i)
              if (dames[i] == sires[i]) dames[i] = sample_other(w, sires[i]);
          for (arma::uword i = 0; i < n; ++i)
            recomb->offspring(alleles.slice(sires[i]), alleles.slice(dames[i]), offspring.slice(i));
        }
        alleles.swap(offspring);
        phenotypes(eng, alleles, X, Z);
      }
      ++generation;
      if (generation % record_every == 0)
        rec.add(generation, theta, X, Z, eng, alleles, mean_fitness(selective, omega));
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("alleles") = alleles, Rcpp::Named("x") = X, Rcpp::Named("z") = Z,
    Rcpp::Named("theta") = theta, Rcpp::Named("generation") = generation,
    Rcpp::Named("records") = rec.to_list(p));
}

// Value m and scale s of the variance-control loci of every genome: a list
// with value (k x n) and scale (traits x n). The variance-control alleles are
// the last 2 * environment$loci columns.
// [[Rcpp::export]]
Rcpp::List variance_control_cpp(arma::cube alleles, int traits, Rcpp::List environment) {
  std::unique_ptr<Environment> env = make_environment(environment);
  if (!env) Rcpp::stop("the model has no variance-control loci");
  arma::uword env_cols = 2 * Rcpp::as<arma::uword>(environment["loci"]);
  arma::uword first = alleles.n_cols - env_cols, n = alleles.n_slices;
  arma::mat value, scale(traits, n);
  for (arma::uword i = 0; i < n; ++i) {
    arma::mat vc(alleles.slice_colptr(i, first), alleles.n_rows, env_cols, false, true);
    arma::vec m = env->value(vc);
    if (i == 0) value.set_size(m.n_elem, n);
    value.col(i) = m;
    scale.col(i) = env->scale(vc, traits);
  }
  return Rcpp::List::create(Rcpp::Named("value") = value, Rcpp::Named("scale") = scale);
}

// [[Rcpp::export]]
arma::mat genotypic_values_cpp(arma::cube alleles, int traits, Rcpp::List architecture) {
  std::unique_ptr<Architecture> arch = make_architecture(architecture);
  arma::mat X(traits, alleles.n_slices);
  for (arma::uword i = 0; i < alleles.n_slices; ++i)
    X.col(i) = arch->genotypic_value(alleles.slice(i));
  return X;
}

// [[Rcpp::export]]
arma::mat genic_covariance_cpp(arma::cube alleles, Rcpp::List architecture) {
  return genic_covariance(*make_architecture(architecture), alleles, alleles.n_cols);
}

// Effects of single mutations: for each of n_samples genomes (indices into
// alleles, 0-based), apply one mutation event and return the change in
// genotypic value (traits x n_samples).
// [[Rcpp::export]]
arma::mat single_mutation_effects_cpp(arma::cube alleles, int traits, Rcpp::List architecture,
                                      Rcpp::List mutation, arma::uvec individuals) {
  std::unique_ptr<Architecture> arch = make_architecture(architecture);
  std::unique_ptr<Mutation> mut = make_mutation(mutation);
  arma::mat dx(traits, individuals.n_elem);
  for (arma::uword s = 0; s < individuals.n_elem; ++s) {
    arma::mat g = alleles.slice(individuals[s]);
    arma::vec before = arch->genotypic_value(g);
    mut->mutate_one(g);
    dx.col(s) = arch->genotypic_value(g) - before;
  }
  return dx;
}

// [[Rcpp::export]]
double expected_mutations_cpp(arma::mat alleles, Rcpp::List mutation) {
  return make_mutation(mutation)->expected_mutations(alleles);
}

// [[Rcpp::export]]
arma::mat local_effects_cpp(arma::mat alleles, Rcpp::List architecture) {
  return make_architecture(architecture)->local_effects(alleles);
}

// [[Rcpp::export]]
arma::mat mutate_cpp(arma::mat alleles, Rcpp::List mutation) {
  make_mutation(mutation)->mutate(alleles);
  return alleles;
}

// [[Rcpp::export]]
arma::vec log_fitness_cpp(arma::mat z, arma::vec theta, arma::mat omega) {
  return GaussianFitness(theta, omega).log_fitness(z);
}

// Testing helper: draws from the Fenwick tree of weights w, after setting
// weight `update_index` (0-based) to `update_value` if update_index >= 0.
// [[Rcpp::export]]
arma::uvec fenwick_sample_cpp(arma::vec w, int draws, int update_index, double update_value) {
  Fenwick f;
  f.build(w);
  if (update_index >= 0) {
    f.add(update_index, update_value - w[update_index]);
  }
  arma::uvec out(draws);
  for (int i = 0; i < draws; ++i) out[i] = f.sample();
  return out;
}
