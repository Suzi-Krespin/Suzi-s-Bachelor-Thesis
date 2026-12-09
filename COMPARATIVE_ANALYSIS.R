# COMPARATIVE ANALYSIS ----

library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(bgms)

options(scipen = 999)

# Create a directory for comparative results
dir.create("Comparative_Results", showWarnings = FALSE)

## Import all analysis summaries ----
summary_files <- file.path(
  "Results",
  c(
    "first_analysis_summary.RDS",
    paste0(2:18, "_analysis_summary.RDS")
  )
)

all_results <- do.call(
  rbind,
  lapply(summary_files, readRDS)
)

### Order the analyses
all_results <- all_results[order(all_results$Analysis), ]

rownames(all_results) <- NULL

stopifnot(all_results$Analysis == 1:18)



## Classify prior specifications ----

all_results <- all_results %>%
  mutate(
    Beta_Prior = case_when(
      Alpha_within == 8 & Beta_within == 2 &
        Alpha_between == 2 & Beta_between == 8 ~ "Informative",
      
      Alpha_within == 1 & Beta_within == 1 &
        Alpha_between == 1 & Beta_between == 1 ~ "Uniform",
      
      TRUE ~ "Other"
    ),
    
    Target_T = c(1.5, 3, 4)[
      vapply(
        Expected_T_Prior,
        function(x) which.min(abs(c(1.5, 3, 4) - x)),
        integer(1)
      )
    ],
    
    Change_T = Expected_T_Posterior - Expected_T_Prior
  )



## Extract additional model results ----
source("T_functions (1).R")

fit_files <- file.path(
  "Fitted_Models",
  c(
    "first_fit_82_1_2.55.RDS",
    "2_fit.RDS",
    "3_fit_82_1_4.1122_T4.RDS",
    paste0(4:18, "_fit.RDS")
  )
)

stopifnot(all(file.exists(fit_files)))

# Extract the relevant information from each model
model_results <- lapply(fit_files, function(file) {
  
  fit <- readRDS(file)
  
  list(
    Clustering = occupied_cluster_summary(fit),
    
    Coclustering =
      fit$sbm$posterior_mean_coclustering_matrix,
    
    Rhat_Thresholds =
      fit$packagefit$posterior_summary_main$Rhat,
    
    Rhat_Edgeweights =
      fit$convergence_parameter,
    
    Rhat_Indicators =
      fit$packagefit$posterior_summary_indicator$Rhat,
    
    Rhat_Coclustering =
      fit$packagefit$posterior_summary_pairwise_allocations$Rhat
  )
})

names(model_results) <- paste0("Analysis_", 1:18)

saveRDS(
  model_results,
  "Comparative_Results/model_results.RDS"
)


## SENSITIVITY OF T ----

### Comparative Convergence Assessment----
#### Number of occupied clusters (T)
convergence_T <- all_results %>%
  select(
    Analysis,
    Beta_Prior,
    Epsilon,
    Lambda,
    Rhat_T
  ) %>%
  mutate(
    Convergence = case_when(
      !is.finite(Rhat_T) ~ "Undefined",
      Rhat_T >= 1.01 ~ "Above threshold",
      TRUE ~ "Below threshold"
    )
  )

#### Number of analyses in each category

table(convergence_T$Convergence)

#### Remaining convergence diagnostics

count_rhat <- function(x) {
  
  data.frame(
    Total = length(x),
    
    Below_Threshold =
      sum(is.finite(x) & x < 1.01),
    
    Above_Threshold =
      sum(is.finite(x) & x >= 1.01),
    
    Undefined =
      sum(!is.finite(x)),
    
    Missing_Diagnostic =
      length(x) == 0
  )
}

diagnostic_names <- c(
  "Rhat_Thresholds",
  "Rhat_Edgeweights",
  "Rhat_Indicators",
  "Rhat_Coclustering"
)

full_convergence <- bind_rows(
  lapply(1:18, function(i) {
    
    bind_rows(
      lapply(diagnostic_names, function(parameter) {
        
        data.frame(
          Analysis = i,
          Parameter = parameter,
          count_rhat(model_results[[i]][[parameter]])
        )
        
      })
    )
    
  })
)


### Posterior distributions of T ----
T_distributions <- bind_rows(
  lapply(1:18, function(i) {
    
    data.frame(
      Analysis = i,
      model_results[[i]]$Clustering$table
    )
    
  })
)

T_distributions <- T_distributions %>%
  left_join(
    all_results[, c(
      "Analysis", "Beta_Prior",
      "Epsilon", "Lambda", "Target_T"
    )],
    by = "Analysis"
  )

### Visualisation
ggplot(T_distributions, aes(
  x = clusters,
  y = factor(Analysis, levels = 18:1),
  fill = posterior
)) +
  geom_tile(colour = "white") +
  scale_fill_gradient(
    low = "#F4F0E0",
    high = "#06402B",
    limits = c(0, 1)
  ) +
  scale_x_continuous(breaks = 1:17) +
  labs(
    x = "Number of occupied clusters (T)",
    y = "Analysis",
    fill = "Posterior\nprobability"
  ) +
  theme_bw() +
  theme(panel.grid = element_blank())



### Prior vs Posterior of T ----
ggplot(all_results, aes(
  y = factor(Analysis, levels = 18:1)
)) +
  geom_segment(
    aes(
      x = Expected_T_Prior,
      xend = Expected_T_Posterior,
      yend = factor(Analysis, levels = 18:1)
    ),
    colour = "grey60"
  ) +
  geom_point(
    aes(x = Expected_T_Prior, colour = "Prior"),
    size = 3
  ) +
  geom_point(
    aes(x = Expected_T_Posterior, colour = "Posterior"),
    size = 3
  ) +
  scale_colour_manual(values = c(
    "Prior" = "#D3AB58",
    "Posterior" = "#06402B"
  )) +
  labs(
    x = "Expected number of occupied clusters (T)",
    y = "Analysis",
    colour = NULL
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

#### Prior and posterior distributions of T heatmaps ----

T_heatmap_data <- T_distributions %>%
  pivot_longer(
    cols = c(prior, posterior),
    names_to = "Distribution",
    values_to = "Probability"
  )

T_heatmap_data$Distribution <- factor(
  T_heatmap_data$Distribution,
  levels = c("prior", "posterior"),
  labels = c("Prior", "Posterior")
)

ggplot(T_heatmap_data, aes(
  x = clusters,
  y = factor(Analysis, levels = 18:1),
  fill = Probability
)) +
  geom_tile(colour = "white") +
  facet_wrap(~ Distribution) +
  scale_fill_gradient(
    low = "#F4F0E0",
    high = "#06402B",
    limits = c(0, 1)
  ) +
  scale_x_continuous(breaks = 1:17) +
  labs(
    x = "Number of occupied clusters (T)",
    y = "Analysis",
    fill = "Probability"
  ) +
  theme_bw() +
  theme(panel.grid = element_blank())



### Isolation of the Influence of the Hyperparameters ----
ggplot(all_results, aes(
  x = factor(Target_T),
  y = Expected_T_Posterior,
  colour = factor(Epsilon),
  group = factor(Epsilon)
)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~ Beta_Prior) +
  scale_colour_manual(values = c(
    "0.5" = "#06402B",
    "1" = "#800020",
    "2" = "#B58C3A"
  )) +
  labs(
    x = "Prior target E(T)",
    y = "Posterior E(T)",
    colour = expression(epsilon)
  ) +
  theme_bw() +
  theme(legend.position = "bottom")



### Posterior uncertainty of T ----
T_uncertainty <- T_distributions %>%
  group_by(Analysis) %>%
  arrange(clusters, .by_group = TRUE) %>%
  summarise(
    
    Lower_95 = clusters[
      which(cumsum(posterior) >= 0.025)[1]
    ],
    
    Upper_95 = clusters[
      which(cumsum(posterior) >= 0.975)[1]
    ],
    
    SD_T = sqrt(
      sum(
        posterior *
          (clusters - sum(clusters * posterior))^2
      )
    ),
    
    P_T1 = sum(posterior[clusters == 1]),
    
    P_T3 = sum(posterior[clusters == 3]),
    
    P_T4 = sum(posterior[clusters == 4]),
    
    .groups = "drop"
  )

all_results <- left_join(
  all_results,
  T_uncertainty,
  by = "Analysis"
)

#### Visualisation
ggplot(all_results, aes(
  x = Expected_T_Posterior,
  y = factor(Analysis, levels = 18:1)
)) +
  geom_vline(
    xintercept = 3,
    linetype = "dashed",
    colour = "#B58C3A"
  ) +
  geom_vline(
    xintercept = 4,
    linetype = "dashed",
    colour = "#800020"
  ) +
  geom_segment(
    aes(
      x = Lower_95,
      xend = Upper_95,
      yend = factor(Analysis, levels = 18:1)
    ),
    colour = "#06402B"
  ) +
  geom_point(
    size = 3,
    colour = "#06402B"
  ) +
  scale_x_continuous(breaks = 1:17) +
  labs(
    x = "Occupied clusters (T)",
    y = "Analysis"
  ) +
  theme_bw()


### Bayes factor Comparison ----
#### For Bf 3T vs 4T
BF_plot_data <- all_results %>%
  filter(is.finite(BF_3T_4T), BF_3T_4T > 0)

ggplot(BF_plot_data, aes(
  x = log10(BF_3T_4T),
  y = factor(Analysis, levels = 18:1)
)) +
  geom_vline(xintercept = 0) +
  geom_vline(
    xintercept = log10(c(0.1, 1/3, 3, 10)),
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_point(size = 3, colour = "#06402B") +
  scale_x_continuous(
    breaks = -2:2,
    labels = c("0.01", "0.1", "1", "10", "100")
  ) +
  scale_y_discrete(drop = FALSE) +
  labs(
    x = "Bayes factor: T = 3 versus T = 4 (log scale)",
    y = "Analysis"
  ) +
  theme_bw()

#### T = 1 VS T > 1
BF_clustering_plot_data <- all_results %>%
  filter(is.finite(BF_Clustering_T), BF_Clustering_T > 0)

ggplot(BF_clustering_plot_data, aes(
  x = log10(BF_Clustering_T),
  y = factor(Analysis, levels = 18:1)
)) +
  geom_vline(
    xintercept = 0,
    colour = "black"
  ) +
  geom_vline(
    xintercept = log10(c(0.1, 1/3, 3, 10)),
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_point(
    size = 3,
    colour = "#064"
  ) +
  scale_x_continuous(
    breaks = -2:2,
    labels = c("0.01", "0.1", "1", "10", "100")
  ) +
  scale_y_discrete(drop = FALSE) +
  labs(
    x = "Bayes factor: T > 1 versus T = 1 (log scale)",
    y = "Analysis"
  ) +
  theme_bw()



## Symptom Cluster Composition ----
### Modal partition comparison ----

partition_comparison <- all_results[, c(
  "Analysis",
  "Beta_Prior",
  "Epsilon",
  "Lambda",
  "Modal_T",
  "Modal_Partition",
  "Modal_Partition_Probability",
  "Conditional_Partition",
  "Conditional_Probability"
)]

#### plot
allocation_data <- bind_rows(
  lapply(1:18, function(i) {
    
    data.frame(
      Analysis = all_results$Analysis[i],
      Symptom = 1:17,
      
      Cluster = as.integer(
        strsplit(
          as.character(
            all_results$Conditional_Partition[i]
          ),
          ","
        )[[1]]
      )
    )
    
  })
)

ggplot(allocation_data, aes(
  x = factor(Symptom),
  y = factor(Analysis, levels = 18:1),
  fill = factor(Cluster)
)) +
  geom_tile(colour = "white") +
  scale_fill_viridis_d(option = "D") +
  labs(
    x = "Symptom",
    y = "Analysis",
    fill = "Cluster"
  ) +
  theme_bw() +
  theme(panel.grid = element_blank())


### Co-cluster Matrices ----
coclustering_data <- bind_rows(
  lapply(1:18, function(i) {
    
    mat <- as.matrix(
      model_results[[i]]$Coclustering
    )
    
    data.frame(
      Analysis = i,
      Symptom_1 = rep(1:17, times = 17),
      Symptom_2 = rep(1:17, each = 17),
      Probability = as.vector(mat)
    )
    
  })
)

coclustering_data$Analysis <- factor(
  coclustering_data$Analysis,
  levels = 1:18
)

ggplot(coclustering_data, aes(
  x = Symptom_1,
  y = Symptom_2,
  fill = Probability
)) +
  geom_tile() +
  facet_wrap(~ Analysis, ncol = 6) +
  scale_fill_gradient(
    low = "#9175B5",
    high = "#F6E7A1",
    limits = c(0, 1)
  ) +
  scale_y_reverse() +
  coord_equal() +
  labs(
    x = NULL,
    y = NULL,
    fill = "Probability"
  ) +
  theme_bw() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )



## Relationship between B & T ----
### Occupied vs Empty Blocks
BT_comparison <- all_results %>%
  select(
    Analysis,
    Expected_T_Posterior,
    Expected_Empty_Posterior
  ) %>%
  pivot_longer(
    cols = -Analysis,
    names_to = "Category",
    values_to = "Expected_Number"
  )

BT_comparison$Category <- factor(
  BT_comparison$Category,
  levels = c(
    "Expected_T_Posterior",
    "Expected_Empty_Posterior"
  ),
  labels = c(
    "Occupied clusters",
    "Empty blocks"
  )
)

ggplot(BT_comparison, aes(
  x = Expected_Number,
  y = factor(Analysis, levels = 18:1),
  fill = Category
)) +
  geom_col(position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c(
    "Occupied clusters" = "#06402B",
    "Empty blocks" = "#800020"
  )) +
  labs(
    x = "Posterior expected number of blocks",
    y = "Analysis",
    fill = NULL
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

#### Diff. prior specifications
ggplot(all_results, aes(
  x = factor(Target_T),
  y = Expected_Empty_Posterior,
  colour = factor(Epsilon),
  group = factor(Epsilon)
)) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~ Beta_Prior) +
  scale_colour_manual(values = c(
    "0.5" = "#06402B",
    "1" = "#800020",
    "2" = "#B58C3A"
  )) +
  labs(
    x = "Prior target E(T)",
    y = "Posterior expected number of empty blocks",
    colour = expression(epsilon)
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

### Clustering Bayes factors: B vs T ----

BF_BT_comparison <- all_results %>%
  select(
    Analysis,
    BF_Clustering_T,
    BF_Clustering_B
  )

View(BF_BT_comparison)

BF_BT_plot_data <- BF_BT_comparison %>%
  pivot_longer(
    cols = -Analysis,
    names_to = "Measure",
    values_to = "Bayes_Factor"
  ) %>%
  filter(
    is.finite(Bayes_Factor),
    Bayes_Factor > 0
  )

ggplot(BF_BT_plot_data, aes(
  x = Bayes_Factor,
  y = factor(Analysis, levels = 18:1),
  colour = Measure
)) +
  geom_point(
    size = 3,
    position = position_dodge(width = 0.5)
  ) +
  geom_vline(
    xintercept = 1,
    colour = "black"
  ) +
  geom_vline(
    xintercept = c(0.1, 1/3, 3, 10),
    linetype = "dashed",
    colour = "grey60"
  ) +
  scale_x_log10() +
  scale_y_discrete(drop = FALSE) +
  scale_colour_manual(
    values = c(
      "BF_Clustering_T" = "#06402B",
      "BF_Clustering_B" = "#800020"
    ),
    labels = c(
      "BF_Clustering_T" = "Occupied clusters (T)",
      "BF_Clustering_B" = "Blocks (B)"
    )
  ) +
  labs(
    x = "Clustering Bayes factor (log scale)",
    y = "Analysis",
    colour = NULL
  ) +
  theme_bw() +
  theme(legend.position = "bottom")





### Prior vs Posterior Relationship between B & T ----
BT_prior_posterior <- bind_rows(
  
  data.frame(
    Analysis = all_results$Analysis,
    Distribution = "Prior",
    Occupied = all_results$Expected_T_Prior,
    Empty = all_results$Expected_Empty_Prior
  ),
  
  data.frame(
    Analysis = all_results$Analysis,
    Distribution = "Posterior",
    Occupied = all_results$Expected_T_Posterior,
    Empty = all_results$Expected_Empty_Posterior
  )
  
) %>%
  pivot_longer(
    cols = c(Occupied, Empty),
    names_to = "Category",
    values_to = "Expected_Number"
  )

BT_prior_posterior$Distribution <- factor(
  BT_prior_posterior$Distribution,
  levels = c("Prior", "Posterior")
)

BT_prior_posterior$Category <- factor(
  BT_prior_posterior$Category,
  levels = c("Occupied", "Empty")
)

ggplot(BT_prior_posterior, aes(
  x = Expected_Number,
  y = factor(Analysis, levels = 18:1),
  fill = Category
)) +
  geom_col(
    position = position_stack(reverse = TRUE)
  ) +
  facet_wrap(~ Distribution) +
  scale_fill_manual(
    values = c(
      "Occupied" = "#06402B",
      "Empty" = "#800020"
    )
  ) +
  labs(
    x = "Expected number of blocks",
    y = "Analysis",
    fill = NULL
  ) +
  theme_bw() +
  theme(legend.position = "bottom")


## FINAL SUMMARY TABLE ----
final_table <- all_results %>%
  select(
    
    # Prior specifications
    Analysis,
    Beta_Prior,
    Epsilon,
    Lambda,
    Target_T,
    
    # Convergence
    Rhat_T,
    
    # Occupied clusters
    Modal_T,
    Modal_T_Probability,
    Expected_T_Prior,
    Expected_T_Posterior,
    Change_T,
    
    # Posterior uncertainty
    SD_T,
    Lower_95,
    Upper_95,
    P_T1,
    P_T3,
    P_T4,
    
    # Clustering evidence
    BF_Clustering_T,
    BF_3T_4T,
    BF_Clustering_B,
    
    # Relationship between B and T
    Expected_B_Prior,
    Expected_B_Posterior,
    Expected_Empty_Prior,
    Expected_Empty_Posterior
    
  )

# Save all comparative results

saveRDS(
  all_results,
  "Comparative_Results/all_results.RDS"
)

write.csv(
  final_table,
  "Comparative_Results/final_table.csv",
  row.names = FALSE
)

write.csv(
  full_convergence,
  "Comparative_Results/convergence_table.csv",
  row.names = FALSE
)

write.csv(
  partition_comparison,
  "Comparative_Results/partition_comparison.csv",
  row.names = FALSE
)

saveRDS(
  T_distributions,
  "Comparative_Results/T_distributions.RDS"
)
