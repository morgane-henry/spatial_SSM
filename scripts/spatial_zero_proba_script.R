## this script is designed to be run on the supercomputer
## I created a parameter dataframe as well as generated all the data using the R script "save_data_list_exp.R"


if(exists("super_comp") == F){
  path.n <- "./supercomp_zero_proba/"
  nm= "sims_zero_spatial"
} else {
  path.n <- "./supercomp_zero_proba/"
}

# Load function script

source(paste0(path.n, "fun_SSM_zero_proba.R"))

# Load all the data -------------------------------------------------------


if(data_list == T){
  
  # list_all <- readRDS(paste0(path.n, "Data_list_sims_exp_noalpha_n_init_20_rpois.rds"))
  
  # if(inc_alpha == T){
  #   list_all <- readRDS(paste0(path.n, "Data_list_sims_exp_yesalpha_n_init_10_rpois.rds"))
  # } 
  
  if(use_lambda == T){
    #list_all <- readRDS(paste0(path.n, "Data_list_sims_exp_yesalpha_n_init_20_rpois_imm_dens_dep_update_lmbda.rds"))
   # list_all <- readRDS(paste0(path.n, "Data_list_final_sims_exp_yesalpha_n_init_20_rpois_beta_lmbda_rep_200_update.rds"))
    list_all <- readRDS(paste0(path.n, "Data_list_final_sims_exp_yesalpha_n_init_20_rpois_beta_lmbda_rep_200_update_dens_dep.rds"))
    
    if(dens_dep_disp == F){
      list_all <- readRDS(paste0(path.n, "Data_list_sims_exp_yesalpha_n_init_20_rpois_beta_lmbda.rds"))
    }
  }
  
  ll_data1 <- list_all[[rep]]
  
  
  ## Prepare data 
  t_zero <- apply(ll_data1$D_inter, 2, first_inv_fun) #this gives the first non-zero data point (if 1 only non-zeros, if 26 only zeros)

  len_cell <- 25 - (t_zero-1) #we need t_zero - 1 to obtain the number of non-zero in that pop

  ll_data1$T1_vec <- t_zero
  ll_data1$tot_nn_zero <- sum(len_cell) #we need to keep intermediate zeros
  ll_data1$bound1 <- 3 * max(ll_data1$D_inter)

  ll_data1$nb_init_cell <- length(which(ll_data1$D_inter[1,] > 0))
  ll_data1$init_cell <- which(ll_data1$D_inter[1,] > 0)
  
  ## Construct k indexing matrix
  n_times <- nrow(ll_data1$D_inter)
  n_cells <- ncol(ll_data1$D_inter)
  
  idx <- matrix(0L, nrow = n_times, ncol = n_cells)
  k <- 0
  for (p in 1:n_cells) {
    if (t_zero[p] <= n_times) {           # skip cells that never invade (T1_vec == n_times + 1)
      for (t in t_zero[p]:n_times) {
        k <- k + 1
        idx[t, p] <- k
      }
    }
  }
  
  ll_data1$idx <- idx
  
  # if(dens_dep_disp == T){
  #   
  #   ll_data1$p_shape = 1.5
  #   ll_data1$p_scale = 30
  # }
  
  
  #df_param <- readRDS(paste0(path.n, "df_param_exp_sims_50.rds"))
  #ll_data1$r <- df_param[rep,"true_r"]
  #ll_data1$beta <- df_param[rep,"true_beta"]
  #ll_data1$sigma <- df_param[rep,"true_sproc"]
  #ll_data1$alpha <- df_param[rep,"true_alpha"]
  
  if(t_zero_obs == T){
    t_zero <- apply(ll_data1$Obs, 2, first_inv_fun) #this gives the first non-zero data point (if 1 only non-zeros, if 26 only zeros)

    len_cell <- 25 - (t_zero-1) #we need t_zero - 1 to obtain the number of non-zero in that pop

    ll_data1$T1_vec <- t_zero
    ll_data1$tot_nn_zero <- sum(len_cell) #we need to keep intermediate zeros
    ll_data1$bound1 <- 3 * max(ll_data1$Obs)

    ll_data1$nb_init_cell <- length(which(ll_data1$Obs[1,] > 0))
    ll_data1$init_cell <- which(ll_data1$Obs[1,] > 0)
  
  }

}


# Create initialization function for Stan ---------------------------------

if(t_zero_obs == T){
  init_ntrue <- init_lat_vec(ll_data1$Obs)
} else {
  init_ntrue <- init_lat_vec(ll_data1$D_inter)
}


#ll_data1$N_true <- init_ntrue

init_stan <- function(){
  list(
    r = runif(1, 0.05, 0.2),
   # c = runif(1, 1, 12),
    sigma = runif(1, 0.01, 0.2),
    alpha = runif(1, 0.01, 0.2),
    beta = runif(1, 0.01, 0.3),
    lmda = runif(1, 0.1, 1),
    # Initialize latent N_true close to observed counts
    # We add 0.1 so there are no absolute zeros which can break logs
    N_true = init_ntrue + 0.5 #need an offset so that initizialization works
  )
}

if(test_allee_model == T){
  
  init_stan <- function(){
    list(
      r = runif(1, 0.05, 0.2),
      C_branch = runif(1, 1, 12),
      sigma = runif(1, 0.01, 0.2),
      alpha = runif(1, 0.01, 0.2),
      beta = runif(1, 0.01, 0.3),
      lmda = runif(1, 0.1, 1),
      # Initialize latent N_true close to observed counts
      # We add 0.1 so there are no absolute zeros which can break logs
      N_true = init_ntrue + 0.5 #need an offset so that initizialization works
    )
  }
  
}

if(test_inv_r == T){
  
  init_stan <- function(){
    list(
      r_inv = runif(1, 1, 40),
      C_branch = runif(1, 1, 12),
      sigma = runif(1, 0.01, 0.2),
      alpha = runif(1, 0.01, 0.2),
      beta = runif(1, 0.01, 0.3),
      lmda = runif(1, 0.1, 1),
      # Initialize latent N_true close to observed counts
      # We add 0.1 so there are no absolute zeros which can break logs
      N_true = init_ntrue + 0.5 #need an offset so that initizialization works
    )
  }
  
}


# Run Stan program --------------------------------------------------------


#model_name <- "spatial_SSM_proba_zero_update.stan"

# if(normal == T){
#   model_name <- "spatial_SSM_proba_zero_dens_dep_test_normal.stan"
# }

if(use_lambda == T){
  model_name <- "spatial_SSM_proba_zero_dens_dep_norm_update.stan"
  
  if(dens_dep_disp == F){
    model_name <- "spatial_SSM_proba_zero_NO_dens_dep_norm_update.stan"
  }
}

if(test_allee_model == T){
  model_name <- "spatial_SSM_proba_zero_dens_dep_norm_update_Allee.stan"
}

if(test_inv_r == T){
  model_name <- "spatial_SSM_proba_zero_dens_dep_norm_update_inv_r.stan"
}


sim.stan <- stan(file= paste0(path.n, model_name), data= ll_data1,
                 iter=iter, warmup=warmup, chains=chains, cores=1, init= init_stan,
                 control=list(max_treedepth=15, adapt_delta=0.95)) #thin=10 (period for saving samples)

samp <- get_sampler_params(sim.stan, inc_warmup = F)
div <- sum(sapply(samp, function(x) sum(x[, "divergent__"])))
bfmi <- get_bfmi(sim.stan)


df_stan <- as.data.frame(summary(sim.stan)[1])


r_est <- df_stan["r", c(1,4,8,10)]
r_inv_est <- df_stan["r_inv", c(1,4,8,10)]
#r_est <- rep(NA, 4)
#c_est <- df_stan["C_branch", c(1,4,8,10)]
c_est <- rep(NA, 4)
sigma_est <- df_stan["sigma", c(1,4,8,10)]
#sigma_est <- rep(NA, 4)
alpha_est <- df_stan["alpha", c(1,4,8,10)]
#alpha_est <- rep(NA, 4)
beta_est <- df_stan["beta", c(1,4,8,10)]
#beta_est <- rep(NA, 4)
lmda_est <- df_stan["lmda", c(1,4,8,10)]
#lmda_est <- rep(NA, 4)
shape_est <- df_stan["p_shape", c(1,4,8,10)]

scale_est <- df_stan["p_scale", c(1,4,8,10)]


min_max_rhat <- c(min(df_stan$summary.Rhat), max(df_stan$summary.Rhat))

#print(paste0("Stan_rep_", rep))


