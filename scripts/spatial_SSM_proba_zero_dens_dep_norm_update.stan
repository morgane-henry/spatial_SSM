data {
  int<lower=1> n_times;        // Number of time steps
  int<lower=1> n_cells;        // Number of grid cells (e.g., 15*12 = 180)
  array[n_times, n_cells] int<lower=0> Obs;      // Observed counts
  array[n_times, n_cells] real<lower=0> D_inter; // Interpolated layer (for now the true simulated latent space)

  int<lower=1> total_neigh;             // Number of neighbours considered for dispersal
  array[n_cells, total_neigh] int m_nghbr; // neighbouring matrix with index of neighbours (and -99 for NAs)
  vector<lower=0>[total_neigh] dist_vec;   // distance vector with only the relevant distances

  vector<lower=0>[n_cells] T1_vec; // first time step when cell becomes invaded (>0)
  int<lower=1> tot_nn_zero; // total number of values for each round of sims, removing LEADING ZEROS (not all zeros)
  real bound1; // upper bound to constrain the latent space

  int<lower=1> nb_init_cell; // number of starting cells (initialized as non-zero)
  //vector<lower=0>[nb_init_cell] init_cell; // vector that contains the starting cell index REAL NOT OK FOR INDEXING
  array[nb_init_cell] int<lower=0> init_cell; // vector that contains the starting cell index
  array[n_times, n_cells] int<lower=0> idx; //martix of indices for k

 // real<lower=0> p_shape;
 // real<lower=0> p_scale;

}

parameters {
  real<upper=1> r;       // Intrinsic growth rate (upper bound to avoid numerical overflow)
  real<lower=0> sigma;            // Process error (SD of log-normal noise)
  real<lower=0, upper=1> alpha;   // Dispersal distance decay parameter
  real<lower=0, upper=1> beta;    // Immigration/emigration scaling factor
  real<lower=0> lmda;
  real<lower=0> p_shape;         
  real<lower=0> p_scale;
  // --- Latent State ---
  // Unobserved "true" population sizes, estimated for all cells/times that are non-zero.
  vector<lower=0, upper=bound1>[tot_nn_zero] N_true;
}

model {
  // Weakly informative priors
  r ~ normal(0.5, 0.5);
  sigma ~ exponential(1);
  alpha ~ beta(2, 4);
  beta ~ beta(5, 15);  // centered on low emigration
  p_scale ~ lognormal(log(50), 0.4); // median 20, ~95% CI roughly (5, 80)
  p_shape ~ lognormal(0, 0.45);  // median 1, ~95% CI roughly (0.45, 2.2)
  lmda ~ exponential(1);

  // Normalization term for the dispersal kernel (unchanged)
  vector[n_cells] norm;
  for (s in 1:n_cells) {
    real norm_s = 0;
    for (j in 1:total_neigh) {
      int pos = m_nghbr[s, j];
      if (pos > 0) {
        norm_s += exp(-alpha * dist_vec[j]);
      }
    }
    norm[s] = norm_s;
  }

  // t = 1 initialization (unchanged; uses idx instead of running k)
  for (s in init_cell) {
    Obs[1, s] ~ poisson(N_true[idx[1, s]]);
  }

  for (t in 2:n_times) {
    vector[n_cells] imm_sum = rep_vector(0, n_cells); // reset every t

    // --- Pass 1: every source cell p_src sends immigrants to its j neighbours ---
    for (p_src in 1:n_cells) {
      for (j in 1:total_neigh) {
        int pos = m_nghbr[p_src, j];  // receiving cell in neighbour-slot j of source p_src

        if (pos > 0) {
          real beta_eff_nb = beta * (1 - exp(-(D_inter[t-1, p_src] / p_scale)^p_shape));
          imm_sum[pos] += D_inter[t-1, p_src] * beta_eff_nb * exp(-alpha * dist_vec[j]) / norm[p_src];
        }
      }
    }

    // --- Pass 2: each receiving cell p uses its now-complete imm_sum ---
    for (p in 1:n_cells) {
      real T1 = T1_vec[p];
      real expected_N;

      if (t < T1) {
        // pre-invasion: probability-zero chain
        target += -lmda * imm_sum[p];
      }

      if (t >= T1) {
        int k = idx[t, p];

        if (t == T1) {
          target += log1m_exp(-lmda * imm_sum[p]); // numerically stable log(1 - exp(x))
          expected_N = imm_sum[p];
        } else {
          // --- Mass-conserving local dynamics ---
          real N_t = N_true[idx[t-1, p]];
          real beta_eff_p = beta * (1 - exp(-(D_inter[t-1, p] / p_scale)^p_shape));
          real emig_p = fmin(D_inter[t-1, p] * beta_eff_p, D_inter[t-1, p]); // can't lose more than is present
          real N_stay = N_t - emig_p;

          expected_N = (N_stay + imm_sum[p]) * exp(r);
        }

        // Process model
        log(N_true[k]) ~ normal(log(expected_N), sigma);
        // Observation Model
        Obs[t, p] ~ poisson(N_true[k]);
      }
    }
  }
}
