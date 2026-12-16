// =============================================================================
// Bayesian Latent Factor Model
// Treated group model with a regularized horseshoe prior on structural differences
// and a Spike and Slab prior on mean differences
// =============================================================================

data {
  // Dimensions
  int<lower=2> N;                  // Number of observations
  int<lower=3> D;                  // Number of observed variables
  int<lower=2, upper=D-1> q;                  // Number of latent factors
  int<lower=0> noff;               // Number of free off-diagonal loadings
  
  // Data
  matrix[N, D] X;                  // Standardized treated data matrix
  matrix[D, D] R;                  // Fixed orthogonal rotation matrix
  
  // Hyperparamenters for the residual variance prior
  real<lower=0> a_sigma;           // Shape parameter
  real<lower=0> b_sigma;           // Scale parameter
  
  // Hyperparameters for the regularized horseshoe prior on DeltaW 
  real<lower=0> a_c;               // Shape parameter for slab variance c^2
  real<lower=0> b_c;               // Scale parameter for slab variance c^2
  real<lower=0> tau0_global;       // Global shrinkage scale
  vector<lower=0>[q] tau0_local;   // Factor specific shrinkage scales
  
  // Reference loading structure
  vector[noff] L0_offdiag;         // Off-diagonal elements of L0
  vector[q] L0_diag;               // Diagonal elements of L0
  
  // Reference mean and spike-and-slab hyperparameters for DeltaU
  vector[D] U0;                    // Reference mean vector
  real<lower=0, upper=1> pi_dU;    // Prior probability of the slab component
  real<lower=0> sigma_spike;       // Standard deviation of the spike component
  real<lower=0> sigma_slab;        // Standard deviation of the slab component
}

parameters {
  // Latent scores
  array[q] sum_to_zero_vector[N] Z_col; 
  
  // Parameters for changes in the loading structure 
  vector[q] delta_diag_raw;
  vector[noff] delta_offdiag_raw;
  
  // Mean differences
  vector[D] DeltaU;
  
  // Residual variance
  real<lower=0> sigma2;                   
  
  // Regularized horseshoe parameters
  real log_tau_global;
  vector[q] log_tau_local; 
  
  vector<lower=0>[noff + q] lambda; 
  
  real<lower=0> c2;                    
}

transformed parameters {
  // Loading matrix
  matrix[D, q] L2 = rep_matrix(0, D, q);
  matrix[D, q] DeltaL = rep_matrix(0, D, q);
  
  matrix[D, q] W2;      
  matrix[D, q] DeltaW;
  
  // Mean vector 
  vector[D] U2 = U0 + DeltaU;
  
  // Shrinkage parameters
  real<lower=0> tau_global = exp(log_tau_global);
  vector<lower=0>[q] tau_local;
  vector<lower=0>[q] tau;
  
  // Latent score matrix 
  matrix[N,q] Z;
  
  // Residual standard deviation
  real<lower=0> sigma = sqrt(sigma2);
  
  // Construct factor specific shrinkage parameters
    for (j in 1:q) {
    tau_local[j] = exp(log_tau_local[j]);
    tau[j] = tau_global * tau_local[j];
  }
  
  // Convert the array of vectors into an N x q matrix 
  for (j in 1:q) { 
    for (i in 1:N) {
      Z[i, j] = Z_col[j][i];
    }
  }

  
  // Diagonal elements of the lower triangular delta loading matrix
  for (j in 1:q){
    
    real lambda_tilde_diag =
        sqrt(c2 * square(lambda[j]) /
            (c2 + square(tau[j]) * square(lambda[j])));
            
    L2[j, j] =
      abs(L0_diag[j]
        + tau[j] * lambda_tilde_diag * delta_diag_raw[j]);

    DeltaL[j, j] =
      L2[j, j] - L0_diag[j];
  }
  
   // Off-diagonal elements of the lower triangular delta loading matrix 
   {
    int idx = 0;     // index in 1..noff 
    
    for (j in 1:q) {
      for (i in (j + 1):D) {
        
        idx += 1;
        int k = q + idx;
        
        {
          real lambda_tilde_off =
          sqrt(c2 * square(lambda[k]) /
                (c2 + square(tau[j]) * square(lambda[k])));
                
         DeltaL[i, j] = (tau[j] * lambda_tilde_off) * delta_offdiag_raw[idx];
         
         L2[i, j] = L0_offdiag[idx] + DeltaL[i,j];
        }
      }
    }
  }

  W2 = R * L2;
  DeltaW = R * DeltaL;
  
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
  target += 
          cauchy_lpdf(exp(log_tau_global) | 0, tau0_global) 
          + log_tau_global;
          
  // Half-Cauchy priors on factor specific shrinkage parameters
  // implemented on the log-scale 
  for (j in 1:q){
    target += 
            cauchy_lpdf(exp(log_tau_local[j]) | 0, tau0_local[j]) 
            + log_tau_local[j];
  }

  // Loading change parameters
  delta_diag_raw ~ normal(0, 1);
  delta_offdiag_raw ~ normal(0, 1);
  
  // Spike and Slab prior on mean differences
  for (d in 1:D) {
    target += log_mix(
      pi_dU,
      normal_lpdf(DeltaU[d] | 0, sigma_slab),
      normal_lpdf(DeltaU[d] | 0, sigma_spike));
  }
  
  // Normal prior on latent score  
  for (j in 1:q) {
    Z_col[j] ~ normal(0, 1);
  }

  // ---------------------------------------------------------------------------
  // Likelihood
  // ---------------------------------------------------------------------------

  for (i in 1:N) {
    row_vector[D] mu_i = 
        to_row_vector(U2) + (to_row_vector(Z[i]) * W2'); 
        
    X[i] ~ normal(mu_i, sigma);
  }
  
}
