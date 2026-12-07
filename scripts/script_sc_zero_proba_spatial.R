args <- commandArgs(trailingOnly = TRUE)
nm<-args[1]

#surround your sims like this
super_comp= T
inc_alpha = T #are we fitting the alpha (distance) parameter
output_all = F # This output the entire df_stan dataframe
dens_dep_disp = T #the dispersal is density-dependent
use_lambda = T #model that use specifically the lambda formulation in the sims

do_rep <- 1:200

library(rstan)

iter= 5000 #6000
warmup= 3000 #3000
chains=3



n_rep <- length(do_rep)


if(super_comp==F)
{
  nm="sims_zero_alpha"
  
  if(dens_dep_disp == T){
    nm="sims_zero_imm_dens_dep"
  }
	thread=1

	df_est <- data.frame(N_rep=NA, est_r=NA, r_CIlow=NA, r_CIup=NA, r_rhat=NA,
	                     est_al=NA, al_CIlow=NA, al_CIup=NA, al_rhat=NA,
	                     est_sigma=NA, sigma_CIlow=NA, sigma_CIup=NA, sigma_rhat=NA,
	                     est_alpha=NA, alpha_CIlow=NA, alpha_CIup=NA, alpha_rhat=NA,
	                     est_beta=NA, beta_CIlow=NA, beta_CIup=NA, beta_rhat=NA,
	                     est_lmda=NA, lmda_CIlow=NA, lmda_CIup=NA, lmda_rhat=NA,
	                     div_trans=NA, BFMI_CH1=NA, BFMI_CH2=NA, BFMI_CH3=NA,
	                     min_rhat=NA, max_rhat=NA)

	
		for(rep in 1:n_rep)
	{
		#call your script
	  source("./supercomp_zero_proba/spatial_zero_proba_script.R")
		#print(rep)
	  if(output_all == T){
	    saveRDS(df_stan, file= paste0("supercomp_zero_proba/output_sims/", nm, "_df_param_est_", rep, ".rds"))  
	  
	  } else{
	    df_est[rep,]=c(rep, r_est, c_est, sigma_est, alpha_est, beta_est, lmda_est, div, bfmi, min_max_rhat) 
	 
	  }
	  
		}
	
	#### USING SUPERCOMPUTER ####
	
}else{
	thread<-args[2]
	control_path=system("cat sc_full_path",intern=TRUE)
	rep1<-as.numeric(system(paste("echo `ssh snowi '~/get_rep 1",nm,thread,control_path,"'`",sep=" "), intern=TRUE))
	#rep<-as.numeric(system(paste('echo `~/get_rep 1',nm,thread,'`',sep=' '), intern=TRUE))
	j=0
	
  if(output_all == T){
    list_all <- list()
  } else {
	df_est <- data.frame(N_rep=NA, est_r=NA, r_CIlow=NA, r_CIup=NA, r_rhat=NA,
	                     est_al=NA, al_CIlow=NA, al_CIup=NA, al_rhat=NA,
	                     est_sigma=NA, sigma_CIlow=NA, sigma_CIup=NA, sigma_rhat=NA,
	                     est_alpha=NA, alpha_CIlow=NA, alpha_CIup=NA, alpha_rhat=NA,
	                     est_beta=NA, beta_CIlow=NA, beta_CIup=NA, beta_rhat=NA,
	                     est_lmda=NA, lmda_CIlow=NA, lmda_CIup=NA, lmda_rhat=NA,
	                     est_shape=NA, shape_CIlow=NA, shape_CIup=NA, shape_rhat=NA,
	                     est_scale=NA, scale_CIlow=NA, scale_CIup=NA, scale_rhat=NA,
	                     div_trans=NA, BFMI_CH1=NA, BFMI_CH2=NA, BFMI_CH3=NA,
	                     min_rhat=NA, max_rhat=NA)
	
	while(rep1<=n_rep && rep1 !=-99) #rep1
	{
		j=j+1
	  rep=do_rep[rep1]
	  #input parameter list, associated with rep (e.g., for latin hypercube)
		source("./supercomp_zero_proba/spatial_zero_proba_script.R")
		#output stuff
		#write.table(rep,paste(nm,thread,sep=''),append=T)	
		
	  if(output_all == T){
	    list_all[[j]] <- df_stan
	    
	    saveRDS(list_all, file= paste0(nm, "_list_df_est_", rep, ".rds")) #here thread should be rep
	    
	  } else {
	    df_est[j,]=c(rep, r_est, r_inv_est, c_est, sigma_est, alpha_est, beta_est, lmda_est, shape_est, scale_est, div, bfmi, min_max_rhat)

	    saveRDS(df_est, file= paste0(nm, "_df_param_est_", thread, ".rds"))     
	  }

		
		Sys.sleep(10)
		print(paste0("processed_rep_", rep))
		#end loop
		rep1<-as.numeric(system(paste("echo `ssh snowi '~/get_rep 0",nm,thread,control_path,"'`",sep=" "), intern=TRUE))
	}

}
}

