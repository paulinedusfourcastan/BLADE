// =============================================================================
// Bayesian Latent Factor Model
// Control group model with a regularized horseshoe prior on factor loadings
// and a Normal-Inverse-Gamma prior on the mean vector.
// =============================================================================


data {
  // Dimensions
  int<lower=2> N;                  // Number of observations
  int<lower=3> D;                  // Number of observed variables
  int<lower=2, upper=D-1> q;                  // Maximum number of latent factors
  int<lower=0> noff;               // Number of free off-diagonal loading parameters

  // Data
  matrix[N, D] X;                  // Standardized control data matrix
  matrix[D, D] R;                  // Fixed orthogonal rotation matrix

  // Hyperparameters for the residual variance prior
  real<lower=0> a_sigma;           // Shape parameter
  real<lower=0> b_sigma;           // Scale parameter

  // Regularized horseshoe prior for factor loadings
  real<lower=0> a_c;               // Shape parameter for slab variance c^2
  real<lower=0> b_c;               // Scale parameter for slab variance c^2
  real<lower=0> tau0_global;       // Scale of the global shrinkage parameter
  vector<lower=0>[q] tau0_local;   // Factor specific shrinkage scales

  // Normal-Inverse-Gamma prior for the mean vector
  vector[D] mu_U0;                 // Prior mean of U
  real<lower=0> kappa_U0;          // Prior precision scaling parameter
  real<lower=0> a_U0;              // Shape parameter for s2_U0
  real<lower=0> b_U0;              // Scale parameter for s2_U0
}


parameters {
  // Latent scores
  array[q] sum_to_zero_vector[N] Z_col;

  // Free parameters of the lower-triangular loading matrix
  vector[q] diag_raw;
  vector[noff] offdiag_raw;

  // Residual variance
  real<lower=0> sigma2;

  // Regularized horseshoe parameters
  real log_tau_global;
  vector[q] log_tau_local;
  vector<lower=0>[noff + q] lambda;
  real<lower=0> c2;

  // Mean-vector parameters
  real<lower=0> s2_U0;
  vector[D] U;
}

transformed parameters {
  // Factor loading matrix
  matrix[D, q] W;                       
  matrix[D, q] tL = rep_matrix(0, D, q);    
  
  // Global and factor specific shrinkage parameters
  real<lower=0> tau_global = exp(log_tau_global);
  vector<lower=0>[q] tau;
  
  // Latent score matrix 
  matrix[N, q] Z;
  
  // Residual standard deviation
  real<lower=0> sigma = sqrt(sigma2);                   

  // Construct factor specific shrinkage parameters
  for (j in 1:q) {
    tau[j] = tau_global * exp(log_tau_local[j]);
  } 
  
  // Convert the array of vectors into an N x q matrix 
  for (j in 1:q) { 
    for (i in 1:N) {
      Z[i, j] = Z_col[j][i];
    }
  }
  
  // Diagonal elements of the lower triangular loading matrix
  for (j in 1:q) {
    real lambda_tilde_diag =
      sqrt(c2 * square(lambda[j]) /
            (c2 + square(tau[j]) * square(lambda[j])));
      
      // Positive diagonal constraint for factor orientation
      tL[j,j] = abs(tau[j] * lambda_tilde_diag * diag_raw[j]);
  }
  
  // Off-diagonal elements of the lower triangular loading matrix 
  {
    int idx = 0;              // index in 1..noff 
    
    for (j in 1:q) {
      for (i in (j+1):D) {
        
        idx += 1;
        int k = q + idx;     // corresponding index in lambda (and lambda_tilde)
        
        {
          real lambda_tilde_off =
          sqrt(c2 * square(lambda[k]) /
                (c2 + square(tau[j]) * square(lambda[k])));
                
          tL[i,j] = tau[j] * lambda_tilde_off * offdiag_raw[idx];
        }
      }
    }
  }
  
  W = R*tL;
}



model {
  // ---------------------------------------------------------------------------
  // Priors
  // ---------------------------------------------------------------------------
  
  // Residual variance
  sigma2 ~ inv_gamma(a_sigma, b_sigma);
  
  // Regularized horseshoe 
  c2 ~ inv_gamma(a_c, b_c);
  lambda ~ cauchy(0, 1);
  
  // Half-Cauchy prior on the global shrinkage parameter
  // implemented on the log-scale 
  target += 
          cauchy_lpdf(tau_global | 0, tau0_global) 
          + log_tau_global;
  
  // Half-Cauchy priors on factor specific shrinkage parameters
  // implemented on the log-scale 
  for (j in 1:q){
    target += 
            cauchy_lpdf(exp(log_tau_local[j]) | 0, tau0_local[j]) 
            + log_tau_local[j];
  }

  // Normal priors on the non-centered loading parameters
  diag_raw ~ normal(0, 1);
  offdiag_raw ~ normal(0, 1);
  
  
  // Normal Inverse Gamma prior for the mean vector 
  s2_U0 ~ inv_gamma(a_U0, b_U0);
  U ~ normal(mu_U0, sqrt(s2_U0 / kappa_U0));
  
  // Normal prior on latent score  
  for (j in 1:q) {
    Z_col[j] ~ normal(0, 1);
  }
  
  // ---------------------------------------------------------------------------
  // Likelihood
  // ---------------------------------------------------------------------------

  for (i in 1:N) {
    row_vector[D] mu_i = 
        to_row_vector(U) + (to_row_vector(Z[i]) * W'); 
        
    X[i] ~ normal(mu_i, sigma);
  }
}
