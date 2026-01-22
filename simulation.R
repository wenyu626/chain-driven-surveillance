## ==========================================
##  Scale-free network
## ==========================================

rm(list = ls())
set.seed(77)

library(igraph)
library(data.table)

## -------------------------
## I. Network construction
## -------------------------

# 1) Generate a scale-free (Barabasi–Albert) network
generate_sf_network <- function(N, m0 = 3, m_attach = 3, power = 0.8) {
  g <- sample_pa(n = N, power = power, m = m_attach, directed = FALSE)
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
  g
}

N_nodes_sf   <- 10000
g_sf      <- generate_sf_network(N_nodes_sf, m0 = 3, m_attach = 3, power = 0.8)
N_sf         <- vcount(g_sf)
cat("Scale-free node =", N_sf, "，edge =", ecount(g_sf), "\n")

# 2) SEIR: From R0 to 「daily infection probability beta」
#    R0 ≈ beta * infectious_d * (k2 - k1) / k1
compute_beta_daily_from_R0 <- function(g, R0, infectious_d) {
  deg <- degree(g)
  k1  <- mean(deg)
  k2  <- mean(deg^2)
  beta_daily <- R0 * k1 / ((k2 - k1) * infectious_d)
  beta_daily
}

# 3) SEIAR: from (R0, gamma_C, p_sym, omega) to beta_C
#    R0 = beta_C * (1/gamma_C) * (p_sym + omega * (1-p_sym)) * (k2 - k1)/k1
compute_betaC_from_R0_du <- function(
    g,
    R0,
    gamma_C,    
    p_sym,
    omega       
) {
  deg <- degree(g)
  k1  <- mean(deg)
  k2  <- mean(deg^2)
  d_eff <- (1 / gamma_C) * (p_sym + omega * (1 - p_sym))
  beta_C <- R0 * k1 / ((k2 - k1) * d_eff)
  beta_C
}

# 4) surveilliance strategy select（MC / Random / RA）
select_most_connected <- function(g, M) {
  deg <- degree(g)
  idx <- order(deg, decreasing = TRUE)[1:M]
  as.integer(idx)
}

select_random <- function(g, M) {
  sample(vcount(g), M, replace = FALSE)
}

select_random_acquaintance <- function(g, M, max_iter = 100000) {
  N <- vcount(g)
  sensors <- integer(0)
  iter <- 0L
  while (length(sensors) < M && iter < max_iter) {
    iter <- iter + 1L
    u <- sample(N, 1L)
    neigh <- neighbors(g, u)
    if (length(neigh) == 0L) next
    v <- sample(neigh, 1L)
    sensors <- unique(c(sensors, as.integer(v)))
  }
  if (length(sensors) > M) {
    sensors <- sensors[1:M]
  }
  if (length(sensors) < M) {
    rest <- setdiff(1:N, sensors)
    sensors <- c(sensors, sample(rest, M - length(sensors)))
  }
  sensors
}

## -------------------------
## II. SEIAR simulation
## -------------------------

# status coding：1=S, 2=E, 3=A, 4=Y, 5=R
simulate_SEIAR_chain_du <- function(
    g,
    beta_C,            
    sigma_C = 1/5,     
    gamma_C = 1/2.5,   
    p_sym   = 0.75,    
    omega   = 0.5,     
    max_days = 300
) {
  N <- vcount(g)
  nbr_list <- adjacent_vertices(g, V(g))
  
  S_state        <- rep(1L, N)         
  infection_time <- rep(NA_real_, N)
  infector       <- rep(NA_integer_, N)
  
  p_EI <- sigma_C
  p_IR <- gamma_C
  
  
  seed <- sample.int(N, 1L)
  S_state[seed]        <- 4L
  infection_time[seed] <- 0
  infector[seed]       <- NA_integer_
  
  t <- 0L
  repeat {
    t <- t + 1L
    
    E_idx <- which(S_state == 2L)
    A_idx <- which(S_state == 3L)
    Y_idx <- which(S_state == 4L)
    
    
    if (length(E_idx) + length(A_idx) + length(Y_idx) == 0L) break
    if (t > max_days) break
    
    newly_E <- integer(0)
    
   
    if (length(A_idx) > 0L) {
      p_inf_A <- 1 - exp(-omega * beta_C)
      for (i in A_idx) {
        neigh <- nbr_list[[i]]
        if (length(neigh) == 0L) next
        sus_neigh <- neigh[ S_state[as.integer(neigh)] == 1L ]
        if (length(sus_neigh) == 0L) next
        
        inf_now <- sus_neigh[ runif(length(sus_neigh)) < p_inf_A ]
        if (length(inf_now) > 0L) {
          newly_E <- c(newly_E, as.integer(inf_now))
          for (v in inf_now) {
            v <- as.integer(v)
            if (is.na(infection_time[v])) {
              infection_time[v] <- t
              infector[v]       <- i
            }
          }
        }
      }
    }
    
    
    if (length(Y_idx) > 0L) {
      p_inf_Y <- 1 - exp(-beta_C)
      for (i in Y_idx) {
        neigh <- nbr_list[[i]]
        if (length(neigh) == 0L) next
        sus_neigh <- neigh[ S_state[as.integer(neigh)] == 1L ]
        if (length(sus_neigh) == 0L) next
        
        inf_now <- sus_neigh[ runif(length(sus_neigh)) < p_inf_Y ]
        if (length(inf_now) > 0L) {
          newly_E <- c(newly_E, as.integer(inf_now))
          for (v in inf_now) {
            v <- as.integer(v)
            if (is.na(infection_time[v])) {
              infection_time[v] <- t
              infector[v]       <- i
            }
          }
        }
      }
    }
    
    # S -> E
    if (length(newly_E) > 0L) {
      newly_E <- unique(newly_E)
      S_state[newly_E] <- 2L
    }
    
    # E -> A or I
    E_idx <- which(S_state == 2L)
    if (length(E_idx) > 0L) {
      to_I <- E_idx[ runif(length(E_idx)) < p_EI ]
      if (length(to_I) > 0L) {
        is_sym <- runif(length(to_I)) < p_sym
        A_inds <- to_I[ !is_sym ]
        Y_inds <- to_I[  is_sym ]
        if (length(A_inds) > 0L) S_state[A_inds] <- 3L
        if (length(Y_inds) > 0L) S_state[Y_inds] <- 4L
      }
    }
    
    # A/I -> R
    A_idx <- which(S_state == 3L)
    Y_idx <- which(S_state == 4L)
    I_idx <- c(A_idx, Y_idx)
    if (length(I_idx) > 0L) {
      to_R <- I_idx[ runif(length(I_idx)) < p_IR ]
      if (length(to_R) > 0L) {
        S_state[to_R] <- 5L
      }
    }
  }
  
  list(
    infection_time = infection_time,
    infector       = infector
  )
}

## -------------------------
## III. S_j Calculation and Sentinel Selection
## -------------------------


find_root <- function(j, infector) {
  while (!is.na(infector[j])) {
    j <- infector[j]
  }
  j
}

compute_Sj_and_sentinels <- function(
    infection_time,
    infector,
    sentinel_frac = 0.01,
    eps           = 1e-6,
    w_fun         = function(size_k) sqrt(size_k)
) {
  N <- length(infection_time)
  
  
  infected_idx <- which(!is.na(infection_time))
  if (length(infected_idx) == 0L) {
    stop("There are no infected nodes and the S_j cannot be calculated")
  }
  
  
  roots <- integer(length(infected_idx))
  for (ii in seq_along(infected_idx)) {
    j <- infected_idx[ii]
    roots[ii] <- find_root(j, infector)
  }
  root_factor  <- factor(roots)
  chain_id_vec <- as.integer(root_factor)
  
  
  dt_chain <- data.table(
    node        = infected_idx,
    chain_id    = chain_id_vec,
    infection_t = infection_time[infected_idx],
    infector    = infector[infected_idx]
  )
  
  
  dt_chain[, size_k := .N, by = chain_id]
  
 
  offspring_dt <- dt_chain[!is.na(infector),
                           .N,
                           by = .(chain_id, infector)]
  setnames(offspring_dt, "N", "offspring")
  setnames(offspring_dt, "infector", "node")
  
  dt_chain <- merge(
    dt_chain,
    offspring_dt,
    by = c("chain_id", "node"),
    all.x = TRUE,
    sort = FALSE
  )
  dt_chain[is.na(offspring), offspring := 0L]
  
  
  dt_chain[, delta_t := NA_real_]
  idx_has_inf <- which(!is.na(dt_chain$infector))
  if (length(idx_has_inf) > 0L) {
    parent_nodes <- dt_chain$infector[idx_has_inf]
    delta_vals   <- dt_chain$infection_t[idx_has_inf] - infection_time[parent_nodes]
    dt_chain$delta_t[idx_has_inf] <- delta_vals
  }
  
  
  dt_chain[, w_size := w_fun(size_k)]
  dt_chain[, Sj := NA_real_]
  valid_idx <- which(!is.na(dt_chain$delta_t))
  if (length(valid_idx) > 0L) {
    dt_chain$Sj[valid_idx] <-
      dt_chain$w_size[valid_idx] *
      (dt_chain$delta_t[valid_idx] /
         log(1 + dt_chain$offspring[valid_idx] + eps))
  }
  
  
  Sj_all <- rep(Inf, N)
  Sj_all[dt_chain$node] <- dt_chain$Sj
  
  finite_idx <- which(is.finite(Sj_all))
  if (length(finite_idx) == 0L) {
    stop("All S_j are Inf/NA and cannot be selected, please check the popular scale or parameter settings")
  }
  
  M_target <- max(1L, round(sentinel_frac * N))
  K_finite <- length(finite_idx)
  
  if (K_finite >= M_target) {
    ord <- order(Sj_all[finite_idx], na.last = NA)
    sel_idx <- finite_idx[ord[1:M_target]]
  } else {
    ord <- order(Sj_all[finite_idx], na.last = NA)
    base_sel   <- finite_idx[ord]
    need_extra <- M_target - K_finite
    candidates <- setdiff(seq_len(N), base_sel)
    extra_sel  <- sample(candidates, need_extra)
    sel_idx    <- c(base_sel, extra_sel)
  }
  
  list(
    Sj_vec         = Sj_all,
    sentinel_index = sel_idx,
    chain_table    = dt_chain
  )
}

# On a given network, find a "big enough" trend through multiple SEIAR simulations to train S_j
train_Sj_on_network <- function(
    g_train,
    R0_cov          = 2.5,
    sigma_C         = 1/5,
    gamma_C         = 1/2.5,
    p_sym           = 0.75,
    omega           = 0.5,
    min_infected_frac = 0.05,  
    max_tries       = 50,
    sentinel_frac   = 0.01
) {
  N <- vcount(g_train)
  
  beta_C_cov <- compute_betaC_from_R0_du(
    g       = g_train,
    R0      = R0_cov,
    gamma_C = gamma_C,
    p_sym   = p_sym,
    omega   = omega
  )
  cat("from SEIAR to beta_C =", beta_C_cov, "\n")
  
  best_sim <- NULL
  
  for (try_id in 1:max_tries) {
    cat("try SEIAR simulation #", try_id, "...\n")
    sim_try <- simulate_SEIAR_chain_du(
      g        = g_train,
      beta_C   = beta_C_cov,
      sigma_C  = sigma_C,
      gamma_C  = gamma_C,
      p_sym    = p_sym,
      omega    = omega,
      max_days = 300
    )
    infected_count <- sum(!is.na(sim_try$infection_time))
    cat("  The number of infections this time =", infected_count,
        "（Proportion of", infected_count / N, "）\n")
    
    if (infected_count >= min_infected_frac * N) {
      cat("  The conditions have been met, and this one has been selected as the training chain\n")
      best_sim <- sim_try
      break
    }
  }
  
  if (is.null(best_sim)) {
    stop("You didn't simulate a large enough pop within the limited number of times, please adjust R0 or relax the threshold appropriately.")
  }
  
  Sj_res <- compute_Sj_and_sentinels(
    infection_time = best_sim$infection_time,
    infector       = best_sim$infector,
    sentinel_frac  = sentinel_frac,
    eps            = 1e-6,
    w_fun          = function(size_k) sqrt(size_k)
  )
  
  list(
    Sj_sentinels = Sj_res$sentinel_index,
    Sj_detail    = Sj_res,
    sim_used     = best_sim,
    beta_C_cov   = beta_C_cov
  )
}

## -------------------------
## VI. SEIR model and four evaluation metrics
## -------------------------

simulate_SEIR <- function(
    g,
    beta,           
    latent_l,
    infectious_d,
    sensors
) {
  N <- vcount(g)
  M <- length(sensors)
  
  S <- rep(1L, N)   # 1=S, 2=E, 3=I, 4=R
  
  
  seed <- sample(N, 1L)
  S[seed] <- 3L
  
  nbr_list <- adjacent_vertices(g, V(g))
  
  p_EI <- 1 / latent_l
  p_IR <- 1 / infectious_d
  
  I_overall     <- numeric()
  I_sensors     <- numeric()
  new_I_overall <- numeric()
  new_I_sensors <- numeric()
  
  t <- 0L
  repeat {
    t <- t + 1L
    
    I_idx <- which(S == 3L)
    E_idx <- which(S == 2L)
    
    I_overall[t] <- length(I_idx) / N
    I_sensors[t] <- sum(S[sensors] == 3L) / M
    
    if (length(I_idx) + length(E_idx) == 0L) break
    
    S_idx   <- which(S == 1L)
    newly_E <- integer(0)
    
    if (length(I_idx) > 0L && length(S_idx) > 0L) {
      for (i in I_idx) {
        neigh <- nbr_list[[i]]
        if (length(neigh) == 0L) next
        s_neigh <- neigh[ S[as.integer(neigh)] == 1L ]
        if (length(s_neigh) == 0L) next
        
        inf_now <- s_neigh[ runif(length(s_neigh)) < beta ]
        if (length(inf_now) > 0L) {
          newly_E <- c(newly_E, as.integer(inf_now))
        }
      }
      if (length(newly_E) > 0L) {
        newly_E <- unique(newly_E)
        S[newly_E] <- 2L
      }
    }
    
    # E -> I
    E_idx <- which(S == 2L)
    if (length(E_idx) > 0L) {
      newly_I <- E_idx[ runif(length(E_idx)) < p_EI ]
      if (length(newly_I) > 0L) {
        S[newly_I] <- 3L
      }
    } else {
      newly_I <- integer(0)
    }
    
    new_I_overall[t] <- length(newly_I) / N
    if (length(newly_I) > 0L) {
      new_I_sensors[t] <- sum(newly_I %in% sensors) / M
    } else {
      new_I_sensors[t] <- 0
    }
    
    # I -> R
    I_idx <- which(S == 3L)
    if (length(I_idx) > 0L) {
      newly_R <- I_idx[ runif(length(I_idx)) < p_IR ]
      if (length(newly_R) > 0L) {
        S[newly_R] <- 4L
      }
    }
  }
  
  list(
    I_overall     = I_overall,
    I_sensors     = I_sensors,
    new_I_overall = new_I_overall,
    new_I_sensors = new_I_sensors
  )
}


first_cross_time <- function(series, thresh) {
  idx <- which(series >= thresh)[1]
  if (is.na(idx)) NA_integer_ else idx
}

compute_metrics <- function(new_I_overall, new_I_sensors,
                            I_overall, I_sensors,
                            onset_thresh = 0.01, max_lag = 60) {
  Tlen <- length(I_overall)
  
  t_overall_onset <- first_cross_time(I_overall, onset_thresh)
  t_sensors_onset <- first_cross_time(I_sensors, onset_thresh)
  
  early_warning <- NA_real_
  if (!is.na(t_overall_onset) && !is.na(t_sensors_onset)) {
    early_warning <- t_overall_onset - t_sensors_onset
  }
  
  t_overall_peak <- which.max(I_overall)
  t_sensors_peak <- which.max(I_sensors)
  peak_timing <- t_overall_peak - t_sensors_peak
  peak_ratio  <- max(I_sensors) / max(I_overall)
  
  lags <- -max_lag:max_lag
  mae_vals <- numeric(length(lags))
  
  for (k in seq_along(lags)) {
    lag <- lags[k]
    y_shift <- numeric(Tlen)
    
    if (lag >= 0) {
      if (lag < Tlen) {
        idx_src <- 1:(Tlen - lag)
        idx_dst <- (lag + 1):Tlen
        y_shift[idx_dst] <- I_overall[idx_src]
      }
    } else {
      lag2 <- -lag
      if (lag2 < Tlen) {
        idx_src <- (lag2 + 1):Tlen
        idx_dst <- 1:(Tlen - lag2)
        y_shift[idx_dst] <- I_overall[idx_src]
      }
    }
    
    num <- sum(abs(I_sensors - y_shift))
    den <- sum(I_sensors + y_shift)
    if (den == 0) {
      mae_vals[k] <- 1
    } else {
      mae_vals[k] <- num / den
    }
  }
  mae_min <- min(mae_vals)
  situational_awareness <- 1 - mae_min
  
  c(
    early_warning        = early_warning,
    peak_timing          = peak_timing,
    peak_ratio           = peak_ratio,
    situational_awareness = situational_awareness
  )
}

## -------------------------
## V. Train S_j and evaluate four strategies on the SEIR
## -------------------------

#Scale-free
set.seed(123)

Sj_train <- train_Sj_on_network(
  g_train          = g_sf,
  R0_cov           = 2.5,
  sigma_C          = 1/5,
  gamma_C          = 1/2.5,
  p_sym            = 0.75,
  omega            = 0.5,
  min_infected_frac = 0.05,
  max_tries        = 100,
  sentinel_frac    = 0.01
)

Sj_sentinels <- Sj_train$Sj_sentinels
length(Sj_sentinels)



g_seir       <- g_sf
latent_l     <- 4
infectious_d <- 7
R0_target    <- 3
onset_thresh <- 0.01

beta_seir <- compute_beta_daily_from_R0(g_seir, R0_target, infectious_d)
cat("from SEIR to beta =", beta_seir, "\n")

N          <- vcount(g_seir)
sensor_frac <- 0.01
sensor_size <- max(1, round(sensor_frac * N))


if (length(Sj_sentinels) > sensor_size) {
  Sj_sentinels <- Sj_sentinels[1:sensor_size]
} else if (length(Sj_sentinels) < sensor_size) {
  extra <- setdiff(seq_len(N), Sj_sentinels)
  Sj_sentinels <- c(Sj_sentinels,
                    sample(extra, sensor_size - length(Sj_sentinels)))
}

n_sims    <- 100
strategies <- c("most_connected", "random", "random_acquaintance", "Sj")

res_list <- list()

set.seed(456)

for (sim_id in 1:n_sims) {
  cat("[SEIR] Simulation", sim_id, "of", n_sims, "\n")
  
  sensor_sets <- list(
    most_connected      = select_most_connected(g_seir, sensor_size),
    random              = select_random(g_seir, sensor_size),
    random_acquaintance = select_random_acquaintance(g_seir, sensor_size),
    Sj                  = Sj_sentinels
  )
  
  for (st in strategies) {
    sensors <- sensor_sets[[st]]
    
    sim <- simulate_SEIR(
      g            = g_seir,
      beta         = beta_seir,
      latent_l     = latent_l,
      infectious_d = infectious_d,
      sensors      = sensors
    )
    
    mets <- compute_metrics(
      new_I_overall = sim$new_I_overall,
      new_I_sensors = sim$new_I_sensors,
      I_overall     = sim$I_overall,
      I_sensors     = sim$I_sensors,
      onset_thresh  = onset_thresh,
      max_lag       = 60
    )
    
    res_list[[length(res_list) + 1L]] <- data.frame(
      sim      = sim_id,
      strategy = st,
      R0       = R0_target,
      t(mets),
      row.names = NULL
    )
  }
}

results_seir <- do.call(rbind, res_list)
head(results_seir)


agg_mean <- aggregate(
  cbind(early_warning, peak_timing, peak_ratio, situational_awareness) ~
    strategy,
  data = results_seir,
  FUN  = function(x) mean(x, na.rm = TRUE)
)

agg_sd <- aggregate(
  cbind(early_warning, peak_timing, peak_ratio, situational_awareness) ~
    strategy,
  data = results_seir,
  FUN  = function(x) sd(x, na.rm = TRUE)
)

names(agg_sd)[2:5] <- paste0(names(agg_sd)[2:5], "_sd")

summary_seir <- merge(agg_mean, agg_sd, by = "strategy")
print(summary_seir)




## ======================================
## Student network
## ======================================

## Student network setting

library(igraph)



N_student    <- 4634
mean_k_std   <- 117.871    
latent_l     <- 4
infectious_d <- 7
R0_target    <- 3.0
sensor_frac  <- 0.01
n_sims       <- 100        
onset_thresh <- 0.01




generate_student_block_course_network <- function(
    N_students          = 4634,
    base_class_size_range = c(20, 35),   
    n_elective          = 400,           
    elective_size_range = c(15, 35),     
    mix_prob            = 0.25           
) {
  
  ids <- sample.int(N_students)
  classes <- list()
  idx <- 1
  while (idx <= N_students) {
    size <- sample(base_class_size_range[1]:base_class_size_range[2], 1)
    end  <- min(idx + size - 1, N_students)
    classes[[length(classes) + 1]] <- ids[idx:end]
    idx <- end + 1
  }
  
  edge_list <- list()
  
  
  for (cl in classes) {
    if (length(cl) >= 2) {
      el <- t(combn(cl, 2))
      edge_list[[length(edge_list) + 1]] <- el
    }
  }
  
  
  for (e in seq_len(n_elective)) {
    
    k <- if (runif(1) < mix_prob) sample(2:3, 1) else 1
    k <- min(k, length(classes))  
    
    chosen_classes <- sample(seq_along(classes), k, replace = FALSE)
    pool <- unique(unlist(classes[chosen_classes]))
    
    
    size_e <- sample(elective_size_range[1]:elective_size_range[2], 1)
    if (length(pool) <= size_e) {
      stu <- pool
    } else {
      stu <- sample(pool, size_e, replace = FALSE)
    }
    
    if (length(stu) >= 2) {
      el <- t(combn(stu, 2))
      edge_list[[length(edge_list) + 1]] <- el
    }
  }
  
  edge_mat <- do.call(rbind, edge_list)
  g <- graph_from_edgelist(edge_mat, directed = FALSE)
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
  return(g)
}

g_student <- generate_student_block_course_network(
  N_students            = 4634,
  base_class_size_range = c(20, 30),   
  n_elective            = 1300,        
  elective_size_range   = c(20, 35),   
  mix_prob              = 0.4          
)


cat("Student network: node =", vcount(g_student),
    "，edge =", ecount(g_student), "\n")


set.seed(1001)   

Sj_train_student <- train_Sj_on_network(
  g_train           = g_student,
  R0_cov            = 2.5,    
  sigma_C           = 1/5,
  gamma_C           = 1/2.5,
  p_sym             = 0.75,
  omega             = 0.5,
  min_infected_frac = 0.05,    
  max_tries         = 100,
  sentinel_frac     = 0.01     
)

Sj_sentinels_student <- Sj_train_student$Sj_sentinels
length(Sj_sentinels_student)



g_seir_student <- g_student

latent_l_student     <- 4     
infectious_d_student <- 7
R0_target_student    <- 3.0
onset_thresh_student <- 0.01   

beta_seir_student <- compute_beta_daily_from_R0(
  g_seir_student, R0_target_student, infectious_d_student
)
cat("Solve beta in student-SEIR scenario =",
    beta_seir_student, "\n")

N_student     <- vcount(g_seir_student)
sensor_frac   <- 0.01
sensor_size_student <- max(1, round(sensor_frac * N_student))


if (length(Sj_sentinels_student) > sensor_size_student) {
  Sj_sentinels_student <- Sj_sentinels_student[1:sensor_size_student]
} else if (length(Sj_sentinels_student) < sensor_size_student) {
  extra <- setdiff(seq_len(N_student), Sj_sentinels_student)
  Sj_sentinels_student <- c(
    Sj_sentinels_student,
    sample(extra, sensor_size_student - length(Sj_sentinels_student))
  )
}

n_sims_student <- 100         
strategies     <- c(
  "most_connected",
  "random",
  "random_acquaintance",
  "Sj"
)

res_list_student <- list()

set.seed(2001)   

for (sim_id in 1:n_sims_student) {
  cat("[Student-SEIR] Simulation", sim_id,
      "of", n_sims_student, "\n")
  
  sensor_sets_student <- list(
    most_connected      =
      select_most_connected(g_seir_student, sensor_size_student),
    random              =
      select_random(g_seir_student, sensor_size_student),
    random_acquaintance =
      select_random_acquaintance(g_seir_student, sensor_size_student),
    Sj                  = Sj_sentinels_student
  )
  
  for (st in strategies) {
    sensors <- sensor_sets_student[[st]]
    
    sim <- simulate_SEIR(
      g            = g_seir_student,
      beta         = beta_seir_student,
      latent_l     = latent_l_student,
      infectious_d = infectious_d_student,
      sensors      = sensors
    )
    
    mets <- compute_metrics(
      new_I_overall = sim$new_I_overall,
      new_I_sensors = sim$new_I_sensors,
      I_overall     = sim$I_overall,
      I_sensors     = sim$I_sensors,
      onset_thresh  = onset_thresh_student,
      max_lag       = 60
    )
    
    res_list_student[[length(res_list_student) + 1L]] <- data.frame(
      sim      = sim_id,
      strategy = st,
      R0       = R0_target_student,
      t(mets),
      row.names = NULL
    )
  }
}

results_seir_student <- do.call(rbind, res_list_student)
head(results_seir_student)



agg_mean_student <- aggregate(
  cbind(
    early_warning,
    peak_timing,
    peak_ratio,
    situational_awareness
  ) ~ strategy,
  data = results_seir_student,
  FUN  = function(x) mean(x, na.rm = TRUE)
)

agg_sd_student <- aggregate(
  cbind(
    early_warning,
    peak_timing,
    peak_ratio,
    situational_awareness
  ) ~ strategy,
  data = results_seir_student,
  FUN  = function(x) sd(x, na.rm = TRUE)
)

names(agg_sd_student)[2:5] <- paste0(
  names(agg_sd_student)[2:5], "_sd"
)

summary_student <- merge(
  agg_mean_student,
  agg_sd_student,
  by = "strategy"
)

print(summary_student)










## ======================================
##  Urban network
## ======================================

## urban network setting
install.packages("RSQLite")
library(DBI)
library(RSQLite)
library(data.table)
library(igraph)


con <- dbConnect(RSQLite::SQLite(), "wifi.db")
query <- "
SELECT
  user_id,
  node_id      AS ap_id,
  timestamp_in  AS t_on,
  timestamp_out AS t_off
FROM connections_anonymised
WHERE timestamp_in IS NOT NULL
  AND timestamp_out IS NOT NULL
"

dt <- as.data.table(dbGetQuery(con, query))
dbDisconnect(con)

cat("Number of original records =", nrow(dt), "\n")
print(head(dt))




dt[, `:=`(
  start = as.numeric(as.POSIXct(t_on, tz = "UTC")),
  end   = as.numeric(as.POSIXct(t_off, tz = "UTC"))
)]


dt <- dt[end > start]


dt[, dur := end - start]


dt <- dt[dur >= 60]


dt[, user_id := as.character(user_id)]
dt[, ap_id   := as.character(ap_id)]

cat("Number of records after cleaning =", nrow(dt), "\n")




min_overlap <- 5 * 60


setkey(dt, ap_id, start, end)

build_edges_for_ap <- function(x, min_overlap = 5 * 60) {
 
  if (nrow(x) < 2L) return(NULL)
  
  y <- copy(x)
  setkey(y, start, end)
  
  ov <- foverlaps(x, y, by.x = c("start", "end"),
                  type = "any", nomatch = 0L)

  ov <- ov[user_id != i.user_id]
  

  ov[, overlap_start := pmax(start, i.start)]
  ov[, overlap_end   := pmin(end,   i.end)]
  ov[, overlap_sec   := overlap_end - overlap_start]
  
  ov <- ov[overlap_sec >= min_overlap]
  if (nrow(ov) == 0L) return(NULL)
  

  ov[, `:=`(
    u = pmin(user_id, i.user_id),
    v = pmax(user_id, i.user_id)
  )]
  unique(ov[, .(u, v)])
}


edges_list <- dt[, build_edges_for_ap(.SD, min_overlap = min_overlap),
                 by = ap_id]

edges_uv <- unique(edges_list[, .(u, v)])
cat("original co-located edge count =", nrow(edges_uv), "\n")


all_users <- sort(unique(c(edges_uv$u, edges_uv$v)))
user_map <- data.table(
  user_id = all_users,
  id      = seq_along(all_users)
)

edges_mapped <- merge(edges_uv, user_map,
                      by.x = "u", by.y = "user_id")
setnames(edges_mapped, "id", "uid")
edges_mapped <- merge(edges_mapped, user_map,
                      by.x = "v", by.y = "user_id")
setnames(edges_mapped, "id", "vid")

edges_final <- unique(edges_mapped[, .(uid, vid)])

g_urban <- graph_from_data_frame(
  d = data.frame(from = edges_final$uid,
                 to   = edges_final$vid),
  directed = FALSE
)
g_urban <- simplify(g_urban, remove.multiple = TRUE, remove.loops = TRUE)

cat("Urban network：node =", vcount(g_urban),
    "，edge =", ecount(g_urban), "\n")


comp <- components(g_urban)
giant_id <- which.max(comp$csize)
g_urban_gcc <- induced_subgraph(g_urban,
                                which(comp$membership == giant_id))

cat("Giant component：node =", vcount(g_urban_gcc),
    "，edge =", ecount(g_urban_gcc), "\n")



deg <- degree(g_urban_gcc)



set.seed(3001)   

Sj_train_urban <- train_Sj_on_network(
  g_train           = g_urban_gcc,
  R0_cov            = 2.5,
  sigma_C           = 1/5,
  gamma_C           = 1/2.5,
  p_sym             = 0.75,
  omega             = 0.5,
  min_infected_frac = 0.05,   
  max_tries         = 100,
  sentinel_frac     = 0.01
)

Sj_sentinels_urban <- Sj_train_urban$Sj_sentinels
length(Sj_sentinels_urban)



g_seir_urban <- g_urban_gcc

latent_l_urban     <- 4
infectious_d_urban <- 7
R0_target_urban    <- 3.0
onset_thresh_urban <- 0.01

beta_seir_urban <- compute_beta_daily_from_R0(
  g_seir_urban, R0_target_urban, infectious_d_urban
)
cat("Solve beta in urban-SEIR scenario =",
    beta_seir_urban, "\n")

N_urban         <- vcount(g_seir_urban)
sensor_frac     <- 0.01
sensor_size_urban <- max(1, round(sensor_frac * N_urban))


if (length(Sj_sentinels_urban) > sensor_size_urban) {
  Sj_sentinels_urban <- Sj_sentinels_urban[1:sensor_size_urban]
} else if (length(Sj_sentinels_urban) < sensor_size_urban) {
  extra <- setdiff(seq_len(N_urban), Sj_sentinels_urban)
  Sj_sentinels_urban <- c(
    Sj_sentinels_urban,
    sample(extra, sensor_size_urban - length(Sj_sentinels_urban))
  )
}

n_sims_urban <- 100      
strategies   <- c(
  "most_connected",
  "random",
  "random_acquaintance",
  "Sj"
)

res_list_urban <- list()

set.seed(4001)   

for (sim_id in 1:n_sims_urban) {
  cat("[Urban-SEIR] Simulation", sim_id,
      "of", n_sims_urban, "\n")
  
  sensor_sets_urban <- list(
    most_connected      =
      select_most_connected(g_seir_urban, sensor_size_urban),
    random              =
      select_random(g_seir_urban, sensor_size_urban),
    random_acquaintance =
      select_random_acquaintance(g_seir_urban, sensor_size_urban),
    Sj                  = Sj_sentinels_urban
  )
  
  for (st in strategies) {
    sensors <- sensor_sets_urban[[st]]
    
    sim <- simulate_SEIR(
      g            = g_seir_urban,
      beta         = beta_seir_urban,
      latent_l     = latent_l_urban,
      infectious_d = infectious_d_urban,
      sensors      = sensors
    )
    
    mets <- compute_metrics(
      new_I_overall = sim$new_I_overall,
      new_I_sensors = sim$new_I_sensors,
      I_overall     = sim$I_overall,
      I_sensors     = sim$I_sensors,
      onset_thresh  = onset_thresh_urban,
      max_lag       = 60
    )
    
    res_list_urban[[length(res_list_urban) + 1L]] <- data.frame(
      sim      = sim_id,
      strategy = st,
      R0       = R0_target_urban,
      t(mets),
      row.names = NULL
    )
  }
}

results_seir_urban <- do.call(rbind, res_list_urban)
head(results_seir_urban)



agg_mean_urban <- aggregate(
  cbind(
    early_warning,
    peak_timing,
    peak_ratio,
    situational_awareness
  ) ~ strategy,
  data = results_seir_urban,
  FUN  = function(x) mean(x, na.rm = TRUE)
)

agg_sd_urban <- aggregate(
  cbind(
    early_warning,
    peak_timing,
    peak_ratio,
    situational_awareness
  ) ~ strategy,
  data = results_seir_urban,
  FUN  = function(x) sd(x, na.rm = TRUE)
)

names(agg_sd_urban)[2:5] <- paste0(
  names(agg_sd_urban)[2:5], "_sd"
)

summary_urban <- merge(
  agg_mean_urban,
  agg_sd_urban,
  by = "strategy"
)

print(summary_urban)


