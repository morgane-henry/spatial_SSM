##This script simulate an outbreak growth in time and space.
##Importantly, the invasion process match the one fitted in the Stan program 
##So using proba of invasion in the chain of zeros and proba of invasion at first invasion.



library(doParallel)
library(foreach)
library(terra)

registerDoParallel()
options(cores=10) #number of cores you want to use

madere = T
inc_alpha = "yes" # include alpha? "no" or "yes"
n_cell_init = 20 #number of starting cells #20
dens_dep_disp = T #include density-dependence in the dispersal



if(madere == T){
  path.n <- "/home/mhenry/Documents/CH3_spatial_sims/" 
} else {
  path.n <- "/Users/morganehenry/Documents/GitHub/Chapter_3/scripts/" 
}

## Load file with parameter values
df_param <- readRDS(paste0(path.n, "df_param_exp_final_sims_200.rds"))

nm= "final_sims_exp_" #output file name


iter <- 1:nrow(df_param) #useful if I need to redo only some iterations

rep1 <- nrow(df_param)


# I. Calculate distance matrix -----------------------------------------------

# 1. Define Grid Parameters
n_cols <- 15      # Number of columns in the grid
n_rows <- 12      # Number of rows in the grid
cell_size <- 10   # Size of each cell in km


### Build the neighborhood matrix 

n_dist = 4 #this is how many neighbouring cell we want to consider
total_neigh <- (2*n_dist+1)^2

tot_cell <- n_cols*n_rows


grid_ind <- matrix(data= 1:tot_cell, nrow=n_rows, ncol= n_cols, byrow= T, dimnames = list(1:n_rows, 1:n_cols))


m_nghbr <- matrix(data=NA, nrow= tot_cell, ncol= total_neigh)

offsets <- -n_dist:n_dist   # e.g. -2,-1,0,1,2 for n_dist=2

for (i in 1:tot_cell) {
  
  fr <- which(grid_ind == i, arr.ind = TRUE)[1]
  fc <- which(grid_ind == i, arr.ind = TRUE)[2]
  
  # Build every (row, col) offset pair.
  # expand.grid iterates col_off fastest, matching the row-by-row order
  # that grid_ind uses (byrow = TRUE).
  coord_l <- apply(
    expand.grid(row_off = offsets, col_off = offsets), 1, 
    function(off) {
      nr <- fr + off["row_off"]
      nc <- fc + off["col_off"]
      c(ifelse(nr >= 1 & nr <= n_rows, nr, NA),
        ifelse(nc >= 1 & nc <= n_cols, nc, NA))
    },
    simplify = FALSE
  )
  
  
  for (j in 1:total_neigh) {
    index_pair <- coord_l[[j]]
    if (any(is.na(index_pair))) {
      m_nghbr[i, j] <- NA
    } else {
      m_nghbr[i, j] <- grid_ind[index_pair[1], index_pair[2]]
    }
  }
}

##Set focal cell to NA
m_nghbr[, (ceiling(total_neigh / 2))] <- NA

### Build the neighbour raster
side_m <- (2*n_dist + 1) * cell_size * 1000   # in metres
neigh_rast <- rast(nrows = 2*n_dist + 1, ncols = 2*n_dist + 1,
                   xmin = 0, xmax = side_m, ymin = 0, ymax = side_m,
                   crs = "local")
values(neigh_rast) <- 1:total_neigh #assign sequential values

# Get the xy coordinates of the center of our focal cell
focal_cell <- ceiling(total_neigh / 2)
focal_xy   <- xyFromCell(neigh_rast, focal_cell)
focal_vect <- vect(focal_xy, crs = "local") #Need to make it spatial for Terra


# Distances in the same units as the raster's extent (meters).
dist_raster <- distance(neigh_rast, focal_vect)
dist_vec    <- as.vector(dist_raster) / 1000   # so it's in km


# II. Generate simulated data ---------------------------------------------


tmp <- foreach(rep = iter) %dopar% { #iter = nrow(df_param)
  
  ## 1. SETUP: DEFINE SIMULATION & MODEL PARAMETERS
  
  # Grid & Time Dimensions
  n_times <- 25 # Number of years to simulate
  n_cells <- n_cols * n_rows
  
  ## True parameters
  true_r <- df_param[rep, "true_r"]            # growth rate
  true_sigma <- df_param[rep, "true_sproc"]    # Process error
  true_alpha <- df_param[rep, "true_alpha"]    # Dispersal distance decay (the smaller alpha, the higher the effect of further away cells)
  true_beta <- df_param[rep, "true_beta"]      # Immigration rate
  true_lambda <- df_param[rep, "true_lambda"]    # Invasion parameter
  
  if(dens_dep_disp == T){
    #define a new "true_beta" that is high enough
    v_beta_max <- seq(0.2, 0.4, length.out= nrow(df_param))
    
    beta_max <- v_beta_max[rep]
    
   p_shape = df_param[rep, "true_p_shape"]
   p_scale = df_param[rep, "true_p_scale"]
  }
  
  ## 2. INITIALIZE POPULATION & STORAGE
  
  # Create empty matrices to store the results
  N_true <- matrix(0, nrow = n_times, ncol = n_cells)
  O_obs <- matrix(0, nrow = n_times, ncol = n_cells)
  D_obs <- matrix(0, nrow = n_times, ncol = n_cells)
  
  # Set initial population (t = 1)
  # Start with "n_cell_init" random patches occupied by 1 to 15 individuals.
  
  init_patches <- sample(1:n_cells, n_cell_init)
  N_true[1, init_patches] <- round(runif(n_cell_init, 1, 5)) #start with a value between 1 and 5 L2 per branch

  
  ## Normalization function for dispersal
  
  norm <- rep(NA, n_cells)
  
  for(s in 1:n_cells){ #
    
    pos <- m_nghbr[s,]
    norm[s] <- sum(exp(-true_alpha * dist_vec[!is.na(pos)])) #negative exponential kernel
  }
  
  for (t in 1:(n_times - 1)) {
  
    # Density-dependent emigration
    if(dens_dep_disp == T){
      beta_eff <- beta_max * pweibull(N_true[t, ], shape = p_shape, scale = p_scale)
    } else{
      beta_eff <- true_beta
    }
  
    # Expected number of emigrants leaving each cell.
    D_obs[t, ] <- pmin(N_true[t, ] * beta_eff, N_true[t, ])
  
    # Individuals that remain resident in cell i once emigrants have left.
    N_stay <- N_true[t, ] - D_obs[t, ] #these are the POTENTIAL emigrants
    N_stay[N_stay < 0] <- 0  # numerical safety net
  
    # Immigration
    
    immigration_sum <- numeric(n_cells)  # accumulator: expected immigrants *received* by each cell
    
    for (i in 1:n_cells) { #i is the cell sending immigrants to neighbours j cells
      
      neighbours <- m_nghbr[i, ]
      valid <- !is.na(neighbours)
      
      if (any(valid)) {
        receiving_cells <- neighbours[valid]                     # cells j that receive from i
        contributions <- D_obs[t, i] * exp(-true_alpha * dist_vec[valid]) / norm[i] 

        # accumulate into the receiving cells' running total
        immigration_sum[receiving_cells] <- immigration_sum[receiving_cells] + contributions
      }
    }

    proba_imm <- 1 - exp(-true_lambda * immigration_sum)
    success <- rbinom(n_cells, 1, proba_imm)
    
    I_next <- immigration_sum * success #this assumes that if they succeeds in dispersing they will all arrive at destination
    #I_next <- rpois(n_cells, immigration_sum)
  
    # Local population growth 
    # Growth is applied AFTER dispersal, to whoever actually occupies the cell
    # at the end of the interval (residents + immigrants). This is the ONLY
    # step in the model that creates new individuals.
    N_after_dispersal <- N_stay + I_next
    N_after_growth     <- N_after_dispersal * exp(true_r)
  
    N_after_growth[!is.finite(N_after_growth)] <- 0  # guard against -Inf/NaN
  
    # Process error & state update 
    sr <- rnorm(n_cells, 0, true_sigma)
    N_true[t + 1, ] <- N_after_growth * exp(sr)
  
    # Remove negative values (can arise from large process error)
    N_true[t + 1, N_true[t + 1, ] < 0] <- 0
  }
  
  # Observation Step 
  for (t in 1:n_times) {
    for (i in 1:n_cells) {
      O_obs[t, i] <- rpois(n = 1, lambda = N_true[t, i])
    }
  }
  
  ##Stan does not allow NAs so convert NAs to -99
  m_nghbr[which(is.na(m_nghbr))] <- -99
  
  data_list <- list(
    n_times = n_times,
    n_cells = n_cells,
    Obs = O_obs,
    D_inter = N_true,
    total_neigh = total_neigh,
    m_nghbr = m_nghbr,
    dist_vec = dist_vec)
  
  
  saveRDS(data_list, file=paste(path.n, "output/Data_list_", nm, inc_alpha, "alpha", "_n_init_", n_cell_init, "_rep_", rep, ".rds", sep="")) #so it saves at each iteration
  return(NULL)

}


# Process data output so that it is saved in a single list file -------------------------


library(stringr)

path_type <- paste0(path.n, "output")

if(final_sims == T){
  pattern_n <- "Data_list_final_sims_"  
} else{
  pattern_n <- "Data_list_sims_" 
}


files = list.files(
  path = path_type,
  pattern = pattern_n,
  ignore.case = T,
  full.names = F)

files <- str_sort(files, numeric = TRUE)

dat = lapply(paste(path_type, "/", files, sep=""), readRDS)

name_file <- paste0("Data_list_", nm)

files2 <- gsub(name_file, "", files)
names(dat) <- files2

saveRDS(dat, file=paste(path.n, "Data_list_", nm, inc_alpha, "alpha", "_n_init_", n_cell_init, "_rpois_beta_lmbda_rep_", rep1, "_update_dens_dep", ".rds", sep=""))
