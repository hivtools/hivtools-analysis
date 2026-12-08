// SHIPP SAE Model 2 (src/sae_fit/sae_fit.R formula2) in TMB.
//
// Multinomial likelihood on the Kish effective counts of each observation,
// written directly: INLA's Poisson trick (a near-flat obs_idx effect) is the
// same model, so no obs_idx effect is needed here. Fitted on observed rows
// only; predictions are rebuilt from the effects in R (rebuild.R).
//
// Effects, each with a PC prior on its precision (u = 2.5, alpha = 0.01):
//   u_cat  (3)                IID, sum to zero
//   u_age  (7 x n_iso3*3)     IID within each country x category, sum to zero per column
//   u_iso3 (n_iso3 x 3)       IID within each category, sum to zero per column
//   u_area (n_area x 3)       scaled ICAR (Besag) per category, sum to zero per
//                             connected component; singletons N(0, 1/tau)
//   u_year (n_year x 3)       IID within each category, sum to zero per column
// Sum-to-zero is a soft constraint, as in naomi.

#include <TMB.hpp>

// Log density of a log precision under INLA's pc.prec(u, alpha), with Jacobian
template<class Type>
Type pc_prec_log(Type log_tau, Type u, Type alpha) {
  Type lambda = -log(alpha) / u;
  return log(lambda / Type(2)) - log_tau / Type(2) - lambda * exp(-log_tau / Type(2));
}

// IID N(0, 1/tau) for every column of u, each column summing to zero
template<class Type>
Type iid_columns(matrix<Type> u, Type log_tau, Type constr_sd) {
  Type sd = exp(-log_tau / Type(2));
  Type ll = 0;
  for (int j = 0; j < u.cols(); j++) {
    vector<Type> x = u.col(j);
    ll += dnorm(x, Type(0), sd, true).sum();
    ll += dnorm(x.sum(), Type(0), constr_sd * Type(x.size()), true);
  }
  return ll;
}

template<class Type>
Type objective_function<Type>::operator() ()
{
  DATA_VECTOR(y);              // x_eff, observed rows only
  DATA_IVECTOR(obs);           // observation of each row, 0-based
  DATA_VECTOR(ytot);           // sum of y in each observation
  DATA_IVECTOR(cat);           // all indices 0-based
  DATA_IVECTOR(age);
  DATA_IVECTOR(iso3cat);
  DATA_IVECTOR(iso3);
  DATA_IVECTOR(area);
  DATA_IVECTOR(year);
  DATA_SPARSE_MATRIX(Q_area);  // scaled ICAR structure; singletons have diagonal 1
  DATA_IVECTOR(area_comp);     // component of each area, 0-based; -1 = singleton
  DATA_INTEGER(n_comp);        // components with more than one area
  DATA_SCALAR(area_rank);      // n_area - n_comp
  DATA_SCALAR(pc_u);
  DATA_SCALAR(pc_alpha);
  DATA_SCALAR(constr_sd);

  PARAMETER_VECTOR(log_tau);   // cat, age, iso3, area, year (INLA's theta order)
  PARAMETER_VECTOR(u_cat);
  PARAMETER_MATRIX(u_age);
  PARAMETER_MATRIX(u_iso3);
  PARAMETER_MATRIX(u_area);
  PARAMETER_MATRIX(u_year);

  Type nll = 0;

  for (int k = 0; k < log_tau.size(); k++) nll -= pc_prec_log(log_tau(k), pc_u, pc_alpha);

  Type sd_cat = exp(-log_tau(0) / Type(2));
  nll -= dnorm(u_cat, Type(0), sd_cat, true).sum();
  nll -= dnorm(u_cat.sum(), Type(0), constr_sd * Type(u_cat.size()), true);

  nll -= iid_columns(u_age, log_tau(1), constr_sd);
  nll -= iid_columns(u_iso3, log_tau(2), constr_sd);
  nll -= iid_columns(u_year, log_tau(4), constr_sd);

  Type tau_area = exp(log_tau(3));
  for (int j = 0; j < u_area.cols(); j++) {
    vector<Type> x = u_area.col(j);
    vector<Type> Qx = Q_area * x;
    nll -= Type(0.5) * area_rank * log_tau(3) - Type(0.5) * tau_area * (x * Qx).sum();
    vector<Type> csum(n_comp);
    vector<Type> csize(n_comp);
    csum.setZero();
    csize.setZero();
    for (int i = 0; i < x.size(); i++) {
      if (area_comp(i) >= 0) {
        csum(area_comp(i)) += x(i);
        csize(area_comp(i)) += Type(1);
      }
    }
    for (int c = 0; c < n_comp; c++) nll -= dnorm(csum(c), Type(0), constr_sd * csize(c), true);
  }

  int n = y.size();
  vector<Type> eta(n);
  for (int i = 0; i < n; i++) {
    eta(i) = u_cat(cat(i)) + u_age(age(i), iso3cat(i)) + u_iso3(iso3(i), cat(i)) +
      u_area(area(i), cat(i)) + u_year(year(i), cat(i));
  }
  vector<Type> sumexp(ytot.size());
  sumexp.setZero();
  for (int i = 0; i < n; i++) sumexp(obs(i)) += exp(eta(i));

  // Multinomial kernel: sum y log softmax(eta) within each observation
  nll -= (y * eta).sum();
  nll += (ytot * log(sumexp)).sum();

  return nll;
}
