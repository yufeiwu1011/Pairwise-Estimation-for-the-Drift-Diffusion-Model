// Stan Model for basic DDM: Setting 2 Benchmark

data {
  int<lower=0> N;                     // No trials
  int<lower=1>Ncnds_a;                   //number of conditions:2
  int<lower=1>Ncnds_v;                   //number of conditions:3
  array[N] real rt;                   // response times (seconds)
  array[N] int<lower=1, upper=Ncnds_a> cnd_a;   //  
  array[N] int<lower=1, upper=Ncnds_v> cnd_v;   //  
  array[N] int<lower=0, upper=1> resp;      // responses (0,1)
  real<lower=0> min_rt;               // Minimum response time

}


parameters {

  array[Ncnds_a] real<lower=0> a;  // boundary separation (a>0)
  real<lower=0, upper=1>       w;  // bias towards response 1
  array[Ncnds_v] real          v;  // mean drift for each condition type
  real<lower=0, upper=min_rt - 1e-9> t0;     // min non-decision-time
}


model {
  a ~ gamma(2.7,1/0.8);
  w ~ beta(2,2);
  v ~ normal(0, 4);
  t0 ~ gamma(3.9, 1/0.15);

 for (i in 1:N){
    if (resp[i] == 1) {
        // upper threshold
       rt[i] ~ wiener(a[cnd_a[i]], t0, w,  v[cnd_v[i]]);
      } else {
        // lower threshold (mirror drift and starting point!)
       rt[i] ~ wiener(a[cnd_a[i]], t0, 1 - w, -v[cnd_v[i]]);
      }
    }

}
