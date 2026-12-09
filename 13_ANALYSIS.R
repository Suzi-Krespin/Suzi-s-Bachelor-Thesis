### Packages to be used ----
library(bgms)
library(easybgm)
library(pheatmap)
library(ggplot2)

### The Data
data <- readRDS("decoy_data_4.RDS")

# THIRTEENTH ANALYSIS ---- 
### epsilon = 0.5
### lambda = 0.7156 | T = 1.5
### betas = Beta_within(1, 1); Beta_between(1, 1)

fit13 <- easybgm(
  data = data,
  type = "ordinal",
  package = "bgms",
  
  #### SBM Prior
  edge_prior = sbm_prior(
    alpha = 1,
    beta = 1,
    alpha_between = 1,
    beta_between = 1,
    dirichlet_alpha = 0.5,
    lambda = 0.7156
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
saveRDS(fit13, "Fitted_Models/13_fit.RDS")

## Convergence
#### Should be Rhat < 1.01

### Threshold parameters
rhat_main <- fit13$packagefit$posterior_summary_main$Rhat
rhat_main >= 1.01

### Edge weights
rhat_edgeweight <- fit13$convergence_parameter
rhat_edgeweight >= 1.01

### Edge inclusion indicators
rhat_indicators <- fit13$packagefit$posterior_summary_indicator$Rhat
rhat_indicators >= 1.01

### Number of occupied clusters
allocations <- fit13$packagefit$raw_samples$allocations

T_by_chain <- sapply(
  allocations,
  function(chain) {
    apply(chain, 1, function(z) length(unique(z)))
  }
)

rhat_T <- posterior::rhat(T_by_chain)

### Pairwise co-clustering: symptom cluster composition
rhat_clustering <- fit13$packagefit$posterior_summary_pairwise_allocations
rhat_clustering$Rhat >= 1.01

## Edge Selection & Parameter Estimation
summary(fit13)
summary(fit13)$parameters # inclusion Bayes factors + probabilities

### Edge Evidence Plots
par(mfrow = c(1, 2))

plot_edgeevidence(
  fit13,
  split = TRUE,
  evidence_thresh_strong = 10,
  evidence_thresh_weak = 3,
  legend = FALSE
)

par(mfrow = c(1, 1))

## Network Plot
plot_network(
  fit13,
  exc_prob = 0.5,
  evidence_thresh_strong = 10,
  legend = FALSE,
  dashed = TRUE
)

## CLUSTERING ANALYSIS (T) ----
source("T_functions (1).R")

cluster_results <- occupied_cluster_summary(fit13)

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
  Symptom = colnames(data),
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
  Symptom = colnames(data),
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
  fit13$sbm$posterior_mean_coclustering_matrix,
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
  Analysis = 13,
  
  Alpha_within = 1,
  Beta_within = 1,
  Alpha_between = 1,
  Beta_between = 1,
  Epsilon = 0.5,
  Lambda = 0.7156,
  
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

saveRDS(analysis_summary, "Results/13_analysis_summary.RDS")

