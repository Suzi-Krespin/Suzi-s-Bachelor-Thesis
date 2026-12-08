# NETWORK CLUSTERING ANALYSIS FOR PTSD SYMPTOMS
# W/ PRIOR SENSITIVITY
## 17 variables/ nodes
## 291 participants
### THIS IS THE FIRST SCRIPT WITH THE LAMBDA CALCULATIONS AS WELL;
### THE FOLLOWING ANALYSIS ARE DUPLICATES OF THIS SCRIPT WITH 
### CHANGES IN THE HYPERPARAMETERS
# ----------------------------------------------------------

### Packages to be used ----
library(bgms)
library(easybgm)
library(pheatmap)
library(ggplot2)

### The Data
data <- readRDS("data_file_name")

# Lambda Calibration ----
#   As I will be using the T instead of B, I will need to input different
#   lambda values that correspond to specified prior expected numbers of 
#   occupied clusters. As the lambda input for a specific cluster-count changes 
#   under different Dirichlet alphas,
#   I used an equation to calculate it.

p <- 17
alpha_values <- c(0.5, 1, 2)
T_values <- c(1.5, 3, 4)

find_lambda <- function(alpha, T, p) {
  
  B <- 1:200

  ET <- B * (1 - exp(
    lbeta(alpha, (B - 1) * alpha + p) -
      lbeta(alpha, (B - 1) * alpha)
  ))
  
  uniroot(
    function(lambda) sum(ET * dpois(B - 1, lambda)) - T,
    interval = c(0.0001, 100),
    tol = 1e-10
  )$root
}

results <- expand.grid(
  alpha = alpha_values,
  T = T_values
)

results$lambda <- mapply(
  find_lambda,
  alpha = results$alpha,
  T = results$T,
  MoreArgs = list(p = p)
)

results$lambda <- round(results$lambda, 4)

lambda_matrix <- matrix(
  results$lambda,
  nrow = length(alpha_values),
  ncol = length(T_values),
  dimnames = list(
    paste("Epsilon =", alpha_values),
    paste("T =", T_values)
  )
)

lambda_matrix

# FIRST ANALYSIS ---- 
### epsilon = 1
### lambda = 2.55 | T = 3
### betas = Beta_within(8, 2); Beta_between(2, 8)

first_fit <- easybgm(
  data = data,
  type = "ordinal",
  package = "bgms",
  
  #### SBM Prior
  edge_prior = sbm_prior(
    alpha = 8,
    beta = 2,
    alpha_between = 2,
    beta_between = 8,
    dirichlet_alpha = 1,
    lambda = 2.5543
  ),
  
  #### Prior on others
  interaction_prior = normal_prior(scale = 1),
  threshold_prior = beta_prime_prior(alpha = 0.5, beta = 0.5),
  
  #### MCMC Settings
  chains = 4,
  warmup = 5000,
  iter = 25000,
  seed = 777,
  update_method = "adaptive-metropolis",
  save = TRUE
)

### Save model to directory
saveRDS(first_fit, "Fitted_Models/1_fit_82_1_2.55_T3.RDS")

## Convergence
#### Should be Rhat < 1.01

### Threshold parameters
rhat_main <- first_fit$packagefit$posterior_summary_main$Rhat
rhat_main >= 1.01

### Edge weights
rhat_edgeweight <- first_fit$convergence_parameter
rhat_edgeweight >= 1.01

### Edge inclusion indicators
rhat_indicators <- first_fit$packagefit$posterior_summary_indicator$Rhat
rhat_indicators >= 1.01

### Number of occupied clusters
allocations <- first_fit$packagefit$raw_samples$allocations

T_by_chain <- sapply(
  allocations,
  function(chain) {
    apply(chain, 1, function(z) length(unique(z)))
  }
)

rhat_T <- posterior::rhat(T_by_chain)

### Pairwise co-clustering: symptom cluster composition
rhat_clustering <- first_fit$packagefit$posterior_summary_pairwise_allocations
rhat_clustering$Rhat >= 1.01

## Edge Selection & Parameter Estimation
summary(first_fit)
summary(first_fit)$parameters # inclusion Bayes factors + probabilities

### Edge Evidence Plots
par(mfrow = c(1, 2))

plot_edgeevidence(
  first_fit,
  split = TRUE,
  evidence_thresh_strong = 10,
  evidence_thresh_weak = 3,
  legend = FALSE
)

par(mfrow = c(1, 1))

## Network Plot
plot_network(
  first_fit,
  exc_prob = 0.5,
  evidence_thresh_strong = 10,
  legend = FALSE,
  dashed = TRUE
)

## CLUSTERING ANALYSIS (T) ----
source("T_functions (1).R")

cluster_results <- occupied_cluster_summary(first_fit)

cluster_results$table # prior & posterior probs of T

### Evidence for clustering/ BF for T > 1 vs T = 1
BF_for_clustering <- cluster_results$bf_clustering

### 3-clusters vs 4-clusters
BF_3T_4T <- bf_num_clusters(cluster_results, 3, 4)

### Prior & Posterior probabilities of T
T_probabilities <- cluster_results$table[
  , c("clusters", "prior", "posterior")
]

### Posterior modal number of occupied clusters

modal_T <- T_probabilities$clusters[
  which.max(T_probabilities$posterior)
]

modal_T_prob <- max(T_probabilities$posterior)

modal_T
modal_T_prob

#### The plot
T_plot_data <- rbind(
  data.frame(
    T = T_probabilities$clusters,
    Probability = T_probabilities$prior,
    Distribution = "Prior"
  ),
  data.frame(
    T = T_probabilities$clusters,
    Probability = T_probabilities$posterior,
    Distribution = "Posterior"
  )
)

ggplot(T_plot_data,
       aes(x = T,
           y = Probability,
           fill = Distribution)) +
  geom_col(position = "dodge", colour = "grey40", linewidth = 0.2) +
  scale_fill_manual(
    values = c(
      "Prior" = "#F6E27F",
      "Posterior" = "#B8860B"
    )
  ) +
  scale_x_continuous(breaks = 1:17) +
  labs(
    x = "Number of Occupied Clusters (T)",
    y = "Probability",
    fill = NULL
  ) +
  theme_bw()


### Node Allocations ----
#### Combine allocations across all four MCMC chains
all_allocations <- do.call(rbind, allocations)

#### Standardise cluster labels
canonical_allocations <- t(
  apply(all_allocations, 1, function(z) {
    match(z, unique(z))
  })
)
canonical_allocations

#### Convert each partition into a character string
partition_labels <- apply(
  canonical_allocations,
  1,
  paste,
  collapse = ","
)
partition_labels

#### Count and sort the sampled partitions
partition_frequencies <- sort(
  table(partition_labels),
  decreasing = TRUE
)
partition_frequencies

#### Extract the joint posterior modal partition
modal_partition <- names(partition_frequencies)[1]

modal_partition

#### Create a table of symptom allocations
node_allocations <- data.frame(
  Symptom = colnames(decoy_data),
  Cluster = as.integer(
    strsplit(modal_partition, ",")[[1]]
  )
)

node_allocations

#### Posterior probability of the modal partition
modal_partition_prob <- max(partition_frequencies) /
  sum(partition_frequencies)

modal_partition_prob

### Conditional modal partition

T_all <- apply(
  canonical_allocations,
  1,
  function(z) length(unique(z))
)

conditional_frequencies <- sort(
  table(partition_labels[T_all == modal_T]),
  decreasing = TRUE
)

conditional_modal_partition <- names(
  conditional_frequencies
)[1]

#### Conditional node allocations

conditional_node_allocations <- data.frame(
  Symptom = colnames(decoy_data),
  Cluster = as.integer(
    strsplit(conditional_modal_partition, ",")[[1]]
  )
)

conditional_node_allocations

#### Conditional posterior probability

conditional_modal_prob <-
  max(conditional_frequencies) /
  sum(conditional_frequencies)

conditional_modal_prob

### Posterior Co-clustering Matrix
pheatmap(
  first_fit$sbm$posterior_mean_coclustering_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = colorRampPalette(
    c("#9175B5", "#F6E7A1")
  )(100),
  breaks = seq(0, 1, length.out = 101),
  border_color = NA,
  main = "Posterior Co-clustering Probabilities"
)

## Relationship Between B & T ----

### B Probabilities
B_probabilities <- data.frame(
  B = seq_along(cluster_results$prior_k),
  Prior = cluster_results$prior_k,
  Posterior = cluster_results$post_k
)

head(round(B_probabilities, 3), 17)

### Clustering BF: B vs T

BF_comparison <- data.frame(
  Measure = c("Occupied Clusters (T)", "Blocks (B)"),
  Bayes_factor = c(cluster_results$bf_clustering, 
                   cluster_results$bf_clustering_old)
)

BF_comparison

### Number of Unoccupied Blocks

#### Expected posterior number of blocks

expected_B_posterior <- sum(
  B_probabilities$B *
    B_probabilities$Posterior
)

#### Expected posterior number of clusters

expected_T_posterior <- sum(
  T_probabilities$clusters *
    T_probabilities$posterior
)

#### Posterior expected number of empty blocks

expected_empty_blocks <-
  expected_B_posterior -
  expected_T_posterior

#### Prior expected number of blocks
expected_B_prior <- sum(
  B_probabilities$B *
    B_probabilities$Prior
)

#### Prior expected number of clusters
expected_T_prior <- sum(
  T_probabilities$clusters *
    T_probabilities$prior
)


#### Prior expected number of empty blocks

expected_empty_prior <- sum(
  expected_B_prior - expected_T_prior
)

##### Plot ----
plot_data <- data.frame(
  Group = c("Prior", "Prior", "Posterior", "Posterior"),
  Category = c("Occupied", "Empty", "Occupied", "Empty"),
  Value = c(
    expected_T_prior,
    expected_empty_prior,
    expected_T_posterior,
    expected_empty_blocks
  )
)

ggplot(plot_data, aes(x = Group, y = Value, fill = Category)) +
  
  geom_col(width = 0.55, colour = "grey30") +
  
  geom_text(
    aes(label = sprintf("%.2f", Value),
        colour = Category),
    position = position_stack(vjust = 0.5),
    size = 4
  ) +
  annotate(
    "text",
    x = c("Prior", "Posterior"),
    y = c(expected_B_prior, expected_B_posterior),
    label = paste0(
      "B = ",
      sprintf("%.2f", c(expected_B_prior, expected_B_posterior))
    ),
    hjust = -0.15,
    size = 4
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.25))
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Occupied" = "#F6E27F",
      "Empty" = "#542788"
    )
  ) +
  scale_colour_manual(
    values = c(
      "Occupied" = "black",
      "Empty" = "white"
    ),
    guide = "none"
  ) +
  
  labs(
    x = NULL,
    y = "Expected Number",
    fill = NULL,
    title = "Expected Number of Blocks and Occupied Clusters"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

### Comparing B and T Plot ----
BT_plot_data <- rbind(
  
  # Prior distribution of T
  data.frame(
    Count = T_probabilities$clusters,
    Probability = T_probabilities$prior,
    Measure = "T",
    Distribution = "Prior"
  ),
  
  # Prior distribution of B
  data.frame(
    Count = B_probabilities$B,
    Probability = B_probabilities$Prior,
    Measure = "B",
    Distribution = "Prior"
  ),
  
  # Posterior distribution of T
  data.frame(
    Count = T_probabilities$clusters,
    Probability = T_probabilities$posterior,
    Measure = "T",
    Distribution = "Posterior"
  ),
  
  # Posterior distribution of B
  data.frame(
    Count = B_probabilities$B,
    Probability = B_probabilities$Posterior,
    Measure = "B",
    Distribution = "Posterior"
  )
)

BT_plot_data$Distribution <- factor(
  BT_plot_data$Distribution,
  levels = c("Prior", "Posterior")
)

BT_plot_data$Measure <- factor(
  BT_plot_data$Measure,
  levels = c("T", "B")
)

ggplot(BT_plot_data,
       aes(x = Count,
           y = Probability,
           fill = Measure)) +
  
  geom_col(
    position = "dodge",
    colour = "grey30",
    linewidth = 0.2
  ) +
  
  facet_wrap(~ Distribution, nrow = 1) +
  
  scale_fill_manual(
    values = c(
      "T" = "#06402B",
      "B" = "#800020"
    ),
    labels = c(
      "T" = "Occupied clusters (T)",
      "B" = "Blocks (B)"
    )
  ) +
  
  scale_x_continuous(breaks = 1:17) +
  
  coord_cartesian(
    xlim = c(0.5, 17.5),
    ylim = c(0, 1)
  ) +
  
  labs(
    x = "Number of blocks or occupied clusters",
    y = "Probability",
    fill = NULL
  ) +
  
  theme_bw() +
  theme(legend.position = "bottom")

## ANALYSIS SUMMARY ----
analysis_summary <- data.frame(
  Analysis = 1,
  
  Alpha_within = 8,
  Beta_within = 2,
  Alpha_between = 2,
  Beta_between = 8,
  Epsilon = 1,
  Lambda = 2.5543,
  
  Rhat_T = rhat_T,
  
  Modal_T = modal_T,
  Modal_T_Probability = modal_T_prob,
  
  Expected_T_Prior = expected_T_prior,
  Expected_T_Posterior = expected_T_posterior,
  
  Expected_B_Prior = expected_B_prior,
  Expected_B_Posterior = expected_B_posterior,
  
  Expected_Empty_Prior = expected_empty_prior,
  Expected_Empty_Posterior = expected_empty_blocks,
  
  BF_Clustering_T = cluster_results$bf_clustering,
  BF_Clustering_B = cluster_results$bf_clustering_old,
  BF_3T_4T = BF_3T_4T,
  
  Modal_Partition = modal_partition,
  Modal_Partition_Probability = modal_partition_prob,
  
  Conditional_Partition = conditional_modal_partition,
  Conditional_Probability = conditional_modal_prob
)

analysis_summary

saveRDS(analysis_summary, "Results/1_analysis_summary.RDS")
