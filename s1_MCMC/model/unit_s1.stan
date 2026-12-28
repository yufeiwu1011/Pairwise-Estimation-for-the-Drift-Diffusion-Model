 
// Stan Model for basic DDM

data {
  int<lower=0> N;                     // No trials
  int<lower=0,upper=4>   Ncnds; 
  array[N] real rt;                   // response times (seconds)
  array[N] int<lower=1, upper=Ncnds> cnd;   // stimulus type/condition
  array[N] int<lower=0, upper=1> resp;      // responses (0,1)

}


parameters {
 
  real<lower=0> a;        // threshold separation
  real<lower=0, upper=1-1e-9> w;   // bias towards response 1
  array[Ncnds] real v;  
  real<lower=0, upper=min(rt)-1e-9> t0;     // min non-decision-time
}

model {
 a ~ gamma(2.7,1/0.8);
  w ~ beta(2,2);
  for (i in 1:Ncnds) 
    v[i]  ~ normal(0, 4);
  t0 ~ gamma(3.9, 1/0.15); 
 
  for (i in 1:N){
    if (resp[i] == 1) {
        // upper threshold
       rt[i] ~ wiener(a, t0, w,  v[cnd[i]]);
      } else {
        // lower threshold (mirror drift and starting point!)
       rt[i] ~ wiener(a, t0, 1 - w, -v[cnd[i]]);
      }
    }
}
