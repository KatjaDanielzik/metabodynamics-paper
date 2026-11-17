data{
    int<lower=1> n_cells; //total number of cells = N
	int<lower=1> n_times;
	int<lower=1> n_repl;
	int<lower=0> first_cell[n_times, n_repl]; // index of first cell of experiment in arrays n_foci and area
	int<lower=0> last_cell[n_times, n_repl];
	int<lower=0> n_foci[n_cells]; 
	int<lower=0> area[n_cells];  
	real time[n_times];
	real n; //Precision factor. There are n possible DBS per area unit
}
parameters{
	real<lower=0, upper=1> mu[n_times, n_repl];
	real<lower=0> dist[n_times, n_repl];
	
	real<lower=0, upper=1> mu_rep[n_times];
	real<lower=0> dist_rep[n_times];
	
	real<lower=0> alpha_b[n_times];
	real<lower=0> beta_b[n_times];
	real<lower=0> chi_rep[n_times];
	real<lower=0> chi_n[n_times, n_repl];
	
	real<lower=0,upper=1> intercept_beta;
	real<lower=0, upper=1> theta;

}
transformed parameters {

	real<lower=0> rep_alpha[n_times];
	real<lower=0> rep_beta[n_times];
	
	for ( i in 1:n_times ) {

		rep_alpha[i] = mu_rep[i] * dist_rep[i];
		rep_beta[i] = (1 - mu_rep[i]) * dist_rep[i];
	
	}
}
model{

	intercept_beta ~ beta(5,5);
	theta ~ beta(5, 5);
	
	//loop für time
	for (i in 1:n_times) {
	
		alpha_b[i] ~ chi_square(2); 
		beta_b[i] ~ chi_square(2); 
		chi_rep[i] ~ chi_square(2); 
	
		mu_rep[i] ~ beta(alpha_b[i],beta_b[i]);
		dist_rep[i] ~ chi_square(chi_rep[i]);
		
		for( j in 1:n_repl){
			chi_n[i,j] ~ normal(30,10); // del
			mu[i,j] ~ beta(rep_alpha[i], rep_beta[i]);
			dist[i,j] ~ chi_square(chi_n[i,j]);
			
			for (k in first_cell[i,j]:last_cell[i,j]) {

				//n_foci[k] ~ binomial(area[k], mu[i,j]); 
				target += log_mix(theta,
				 binomial_lpmf(n_foci[k] | area[k], mu[i,j]),
				 binomial_lpmf(n_foci[k] | area[k], intercept_beta));
					 
			}
		}
	}

}
generated quantities{
	vector[n_cells] log_lik;
	real ppc_foci[n_cells,2];
	  
	for (i in 1:n_times) {
		for( j in 1:n_repl){
			for (k in first_cell[i,j]:last_cell[i,j]) {
				log_lik[k] = log_mix(theta, binomial_lpmf(n_foci[k] | area[k], mu[i,j]), binomial_lpmf(n_foci[k] | area[k], intercept_beta));
				ppc_foci[k,1] = binomial_rng(area[k], mu[i,j]*theta + intercept_beta*(1-theta));
				ppc_foci[k,2] = i;
			}
		}
	}

}
