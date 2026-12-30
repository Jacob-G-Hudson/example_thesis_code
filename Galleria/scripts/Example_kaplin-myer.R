# Script to make kaplin-Meier survival curves 
# Dependencies -----------------------------------------------------------------
library(tidyverse)  # Data wrangling
library(survival)   # KM plotting functions

## Load data 
raw_data <- read.csv(file = "./Galleria/raw_data/spore_optimisation_survival.csv") %>%
  mutate(time = as.numeric(time))

## K-M plot
worm_surv <- with(raw_data,
                  Surv(time, status))

worm_trt_fit <- survfit(Surv(time, status) ~ Treatment,
                        data = raw_data)

km_plot <- ggsurvplot(fit = worm_trt_fit,
           data = raw_data,
           pval = FALSE,
           legend.title = "Number of\nSpores",
           legend.labs = c(expression(10^3),
                           expression(10^4),
                           expression(10^5),
                           expression(10^6),
                           "No Stab",
                           "PBS")) 

km_plot <- ggsurvplot(fit = worm_trt_fit,
                      data = raw_data,
                      pval = FALSE,
                      legend.title = "Number of\nSpores")
# customise scale
KM_2 <- km_plot$plot +
  scale_x_continuous(expand = c(0, 0.1),
                     breaks = seq(1, 7, 1),
                     name   = NULL) +
  scale_y_continuous(expand = c(0, 0.01),
                     name   = NULL) +
  scale_color_discrete(labels = c(expression(10^3),
                                expression(10^4),
                                expression(10^5),
                                expression(10^6),
                                "No Stab",
                                "PBS")) +
  theme(axis.title.y = element_text(angle = 0,
                                    vjust = 0.5),
        legend.position = "none")

ggsave(filename = "./Galleria/data/graphs/spore_conc_km.svg",
       plot     = KM_2,
       device   = "svg",
       width    = 10,
       height   = 10,
       units    = "cm")

## pairwise comparisons
comparisons <- pairwise_survdiff(Surv(time, status) ~ Treatment,
                  data = raw_data)


class(comparisons$p.value)

p_stars <- ifelse(comparisons$p.value <= 0.05,
                  "*",
                  "NS")

