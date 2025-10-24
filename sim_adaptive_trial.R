############################################################
# Adaptive Clinical Trial Simulation (Binary Outcome)
############################################################

library(tidyverse)
set.seed(2025)

# Parameters
nsims <- 2000
max_N_per_arm <- 200
interim_looks <- c(0.25, 0.5, 0.75, 1.0)
p0 <- 0.20
delta <- 0.10
p1 <- p0 + delta
alpha <- 0.05
post_prob_eff <- 0.99
post_prob_futility <- 0.10

# Function for posterior probability
posterior_prob_treat_better <- function(x_treat, n_treat, x_ctrl, n_ctrl,
                                        prior_a=1, prior_b=1){
  sims <- 5000
  p_t <- rbeta(sims, prior_a + x_treat, prior_b + n_treat - x_treat)
  p_c <- rbeta(sims, prior_a + x_ctrl, prior_b + n_ctrl - x_ctrl)
  mean(p_t > p_c)
}

# Function to simulate one adaptive trial
simulate_one <- function(p0, p1, max_N_per_arm, interim_looks){
  n_total_per_arm <- 0
  x_total_t <- 0
  x_total_c <- 0
  stopped <- FALSE
  stop_reason <- NA
  stop_look <- NA
  
  for(frac in interim_looks){
    target_n <- ceiling(max_N_per_arm * frac)
    add_n <- target_n - n_total_per_arm
    
    if(add_n > 0){
      new_t <- rbinom(add_n, 1, p1)
      new_c <- rbinom(add_n, 1, p0)
      x_total_t <- x_total_t + sum(new_t)
      x_total_c <- x_total_c + sum(new_c)
      n_total_per_arm <- target_n
    }
    
    post_prob <- posterior_prob_treat_better(x_total_t, n_total_per_arm,
                                             x_total_c, n_total_per_arm)
    
    if(post_prob >= post_prob_eff){
      stopped <- TRUE
      stop_reason <- 'efficacy'
      stop_look <- frac
      break
    }
    
    if(post_prob <= post_prob_futility && frac < 1.0){
      stopped <- TRUE
      stop_reason <- 'futility'
      stop_look <- frac
      break
    }
  }
  
  if(!stopped){
    post_prob <- posterior_prob_treat_better(x_total_t, n_total_per_arm,
                                             x_total_c, n_total_per_arm)
    stop_reason <- ifelse(post_prob >= 0.5, 'positive', 'negative')
    stop_look <- 1.0
  }
  
  tibble(stopped=stopped, reason=stop_reason, look=stop_look,
         n_per_arm=n_total_per_arm, x_t=x_total_t, x_c=x_total_c,
         post_prob=post_prob)
}

# Run simulations
results <- map_dfr(1:nsims, ~simulate_one(p0, p1, max_N_per_arm, interim_looks))

# Summarize
summary_table <- results %>%
  summarize(power_est = mean(reason %in% c('efficacy', 'positive')),
            prop_futility = mean(reason == 'futility'),
            avg_n_per_arm = mean(n_per_arm))

print("===== Summary of Simulation Results =====")
print(summary_table)

# Save plot
if(!dir.exists('figures')) dir.create('figures')
if(!dir.exists('data')) dir.create('data')

ggplot(results, aes(factor(look))) +
  geom_bar(fill="#4C72B0") +
  labs(title='Stopping Look Distribution',
       x='Interim Look (fraction of max enrollment)',
       y='Count') +
  theme_minimal()

ggsave('figures/stopping_look.png', width=6, height=4, dpi=300)

# Save results
write_csv(results, 'data/adaptive_sim_results.csv')

cat("\n✅ Simulation complete! Results saved in 'data/' and 'figures/' folders.\n")
