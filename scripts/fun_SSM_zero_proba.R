### This script contains the functions useful for "spatial_SSM_proba_zero[..].Stan" 
### and the pre-processing steps in R


## This function returns the first time step when a cell becomes invaded
## If the cell remains empty for the entire length of the time series, it returns length + 1

first_inv_fun <- function(x){
  if(sum(x) == 0){ #doesn't work to look just at the last position because it can go back to zero
    return(length(x)+1) #might need to return something else to differentiate pop that stays zeros
  } else{
    m <- which.max(x > 0)
    return(m)
  }
}


## The goal of this function is to create an initialization vector that can be input in Stan 
## for the latent parameter vectors.
## The function takes a matrix of time series as data, remove the leading zeros, and place the 
## remaining elements in a vector

init_lat_vec <- function(mat_inter){ #mat_inter = ll_data1$D_inter
	ll <- list()
	mpop <- mat_inter

	for(i in 1:length(t_zero)){
	  
	  if(t_zero[i] == 26){
	    ll[[i]] <- NA
	    
	  } else {
	    ll[[i]] <- mpop[t_zero[i]:25, i]
	  }
	}


	init_ntrue <- unlist(ll)
	init_ntrue <- init_ntrue[!is.na(init_ntrue)]
 return(init_ntrue)
}
