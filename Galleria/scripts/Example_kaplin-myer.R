# Script to make kaplen myer survival curves 
# https://rfortherestofus.com/2021/02/how-to-use-git-github-with-r great guide
# for using github and R!

# Dependencies -----------------------------------------------------------------
library(tidyverse)
library(usethis)  # github shit

#  github ------------------------------------------------------------
# Creat github repo
# use_github()

# Following tutorial from https://www.datacamp.com/tutorial/survival-analysis-R? ----
# also one here https://rviews.rstudio.com/2017/09/25/survival-analysis-with-r/
library(survival)
library(survminer)

## Load data 
## process 
ovarian <- ovarian %>%
  mutate(rx = factor(rx,
                     levels = c("1", "2"),
                     labels = c("A", "B")),
         resid.ds = factor(resid.ds, 
                           levels = c("1", "2"), 
                           labels = c("no", "yes")),
         ecog.ps = factor(ecog.ps, 
                          levels = c("1", "2"), 
                          labels = c("good", "bad")))

hist(ovarian$age)

## cutoff ages less than 50 based on histogram
ovarian <- ovarian %>%
  mutate(age_group = case_when(age >= 50 ~ "old",
                               age <  50 ~ "young"),
         age_group = factor(age_group)) 

## Turn into survival object
ovarian_surv <- Surv(time = ovarian$futime,
                     event = ovarian$fustat)

## fit km curves
ovarian_fit1 <- survfit(ovarian_surv ~ rx, data = ovarian)
summary(ovarian_fit1)

## plot curves 
ggsurvplot(fit = ovarian_fit1,
           data = ovarian,
           pval = TRUE)

# Try my way 
raw_10_2 <- read.csv(file = "./raw_data/spore_optimisation_survival/10^2.csv")

## I want to make a table of:
## Treatment | Survival time | Censoring status |
raw_data <- read.csv(file = "./raw_data/spore_optimisation_survival.csv") %>%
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

ggsave(filename = "./data/graphs/thesis_spore_conc_km.svg",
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

## Can also plot directly with ggplot using geom_step but would need to make a new df

