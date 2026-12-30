# re-analysis for thesis
library(drc)         # DRC curve fit functions
library(tidyverse)
#library(usethis)    #github
library(cowplot)     # multiplots
library(rstatix)     # Statistical helper functions
library(ggpubr)      # external p-values
library(patchwork)   # multiplots


# Setup ----
# only needs running first time to make github repo
#use_github()

## ggplot
my_theme <- theme_bw() +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_text(angle = 0,
                                    vjust = 0.5))
# Functions --------------------------------------------------------------------
csv_read <- function(file, skip = 0, ...){
  
  # Extract information from the file name based on provided names in "..."
  extracted_info   <- list(...)
  extracted_values <- lapply(extracted_info, function(pattern){
    
    if(!is.null(pattern)){
      
      gsub(pattern, replacement = "\\1", x = file)
      
    }else{
      
      NULL
      
    }
  })
  
  # Read the CSV file
  temp_file <- read.csv(file = file,
                        skip = skip)
  
  # Add extracted values as new columns
  for(i in seq_along(extracted_info)){
    
    if(!is.null(extracted_values[[i]])){
      
      col_name              <- names(extracted_info)[i]
      temp_file[, col_name] <- extracted_values[[i]]
      
    }
  }
  
  return(temp_file)
}

# Data  ------------------------------------------------------------------------
well_key_v1 <- read.csv(file = "./raw_data/well_key.csv")

raw_data <- lapply(X = as.list(list.files(path    = "./data/",
                                          pattern = ".*\\.csv$",
                                          full.names = TRUE,
                                          ignore.case = TRUE)),
                   FUN = csv_read,
                   Repeat         = "^.*_rep(\\d+).*")

all_raw <- do.call(rbind, raw_data) %>%
  mutate(time_s = round(time_s, digits = 0)) %>%
#  filter(time_s == 48*60*60 |
#           time_s == 0) %>%
  pivot_longer(cols = -c(time_s, Repeat)) %>%
  rename(well  = name,
         OD600 = value) %>%
  right_join(well_key_v1,
             by = "well") %>%
  mutate(bacteria = ifelse(bacteria == "PA14",
                           "PA14_N WT",
                           bacteria),
         bacteria = ifelse(bacteria == "PA14_KO",
                           "PA14_N ∆pvdA, ∆pchE, ∆phZ1/2",
                           bacteria),
         bacteria = ifelse(bacteria == "DH5a",
                           "DH5α",
                           bacteria),
         time_h   = time_s/(60*60),
         iron     = ifelse(iron_uM == 0,
                           "No Iron",
                           "Iron"))

## Calculate blank values
blanks <- all_raw %>%
  filter(time_h == 0) %>%
  group_by(well, Repeat, iron) %>%
  summarise(blank_OD600 = mean(OD600))

plot_data <- all_raw %>%
  left_join(blanks,
            by = c("well" = "well",
                   "Repeat" = "Repeat",
                   "iron"  = "iron")) %>%
  mutate(blank_corrected_OD600 = OD600 - blank_OD600,
         Repeat                = factor(Repeat),
         bacteria              = factor(bacteria),
         iron                  = factor(iron))

# Calculate summary statistics--------------------------------------------------
## Get controls
control_OD600 <- plot_data %>%
  filter(notes == "fungi only control" ) %>%             #NB this is not how I've done it in othe scripts, but its to compensate for not adding 
  group_by(Repeat, iron, time_h) %>%                     # iron to my "fungi control" wells
  summarise(raw_control_OD600       = mean(OD600),
            corrected_control_OD600 = mean(blank_corrected_OD600))

## Calculate % inhibition
per_inhibition <- plot_data %>%
  filter(notes  == "" |
         notes  == "fungi only control") %>%
  left_join(control_OD600,
            by = c("Repeat" = "Repeat",
                   "iron"   = "iron",
                   "time_h" = "time_h")) %>%
  mutate(raw_per_growth = (OD600/raw_control_OD600) * 100,
         corrected_per_growth = (blank_corrected_OD600/corrected_control_OD600) * 100,
         bacteria = factor(bacteria, levels = rev(c("PA14_N ∆pvdA, ∆pchE, ∆phZ1/2",
                                                    "PA14_N WT"))),
         iron     = factor(iron, levels = c("No Iron",
                                            "Iron"))) %>%
  filter(bacteria == "PA14_N WT" |
         bacteria == "PA14_N ∆pvdA, ∆pchE, ∆phZ1/2")

# How many measurements does each timepoint have
summary <- per_inhibition %>%
  group_by(bacteria, iron, supernatant_percentage, time_s) %>%
  summarise(n = n())


# Plot growth curve ----
growth_curve <- ggplot(data = per_inhibition %>%
                        # filter(bacteria == "PA14_N WT") %>%
                        # filter(iron == "No Iron") %>%
                        # filter(supernatant_percentage == 4.5) %>%
                         filter(time_h %in% seq(0, 48, 0.5)),
                       aes(x = time_h,
                           y = blank_corrected_OD600,
                           color = factor(supernatant_percentage))) +
#  geom_point() +
  stat_summary(geom        = "errorbar",
               width       = 0.001,
               fun.data    = "mean_se",
               show.legend = TRUE) +
  stat_summary(geom        = "point",
               size        = 0.1,
               fun         = "mean",
               show.legend = FALSE) +
  scale_x_continuous(name = "Time (h)",
                     expand = c(0, 0),
                     breaks = seq(0, 48, 12)) +
  scale_y_continuous(name = "Growth (OD600)",
                     expand = c(0, 0),
                     breaks = seq(0, 2.5, 0.5)) +
  facet_grid(cols = vars(bacteria),
             rows = vars(iron),
             switch = "y") +
  coord_cartesian(ylim = c(0, 2.5)) +
  theme_bw() +
  theme(text = element_text(size = 8),
        legend.background = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.1, 0.7))

growth_curve





# Dose response curves too
for(time_h in c(24, 48)){
  
  time_h_data <- per_inhibition %>%
    filter(time_h == UQ(time_h)) %>%
    mutate(group = paste0(bacteria, "^", iron))
  
  # Make models
  # Full model where slope and ED50 can vary
  full_model <- drm(formula = corrected_per_growth ~ supernatant_percentage,
                    curveid = group,
                    data    = time_h_data,
                    fct     = LL.4(names = c("Slope", "Lower Limit", "Upper Limit", "IC50"),
                                   fixed = c(NA, NA, NA, NA)),
                    pmodels = list(~group-1, # Slope
                                   ~1,         # Lower asymptope
                                   ~1,         # Upper asymptope
                                   ~group-1))# ED50)
  
  # reduced model, where all parameters fixed
  reduced_model <- drm(formula = corrected_per_growth ~ supernatant_percentage,
                       data    = time_h_data,
                       fct     = LL.4(names = c("Slope", "Lower Limit", "Upper Limit", "IC50"),
                                      fixed = c(NA, NA, NA, NA)))
  # F-test
  invisible(capture.output(anova_results <- anova(reduced_model, full_model)))
  
  tmp_p_value <- data.frame(p_value = anova_results$`p value`[2],
                            x       = 45,
                            y       = 112.5) %>%
    mutate(p.code = case_when(p_value <  0.0001 ~ "****",
                              p_value <= 0.001 ~ "***",
                              p_value <= 0.01  ~ "**",
                              p_value <= 0.05  ~ "*",
                              .default = "ns"),
           p.label = paste0("f-test = ", p.code))
  
  
  model_new_data <- expand.grid(concentration = seq(0, 50, length.out = 200),
                                group          = unique(time_h_data$group))
  
  model_prediction <- predict(object  = full_model, 
                              newdata = model_new_data,
                              interval = "confidence")
  
  model_new_data$fit_lower <- model_prediction[, "Lower"]
  model_new_data$fit       <- model_prediction[, "Prediction"]
  model_new_data$fit_upper <- model_prediction[, "Upper"]
  
  
  # Plot dose response data
  tmp_dose_response <- ggplot(data    = time_h_data,
                              mapping = aes(x = supernatant_percentage,
                                            y = corrected_per_growth,
                                            color = bacteria,
                                            linetype = iron)) +
    geom_text(data = tmp_p_value,
              mapping = aes(x     = x,
                            y     = y,
                            label = p.label),
              inherit.aes = FALSE,
              size        = 8/.pt) +
    geom_line(data    = model_new_data %>%
                separate(col  = group,
                         into = c("bacteria", "iron"),
                         sep  = "\\^")                ,
              mapping = aes(x     = concentration,
                            y     = fit),
              linewidth = 0.6,
              show.legend    = time_h == 48) +
    stat_summary(geom        = "errorbar",
                 width       = 1,
                 fun.data    = "mean_se",
                 show.legend = FALSE) +
    stat_summary(geom        = "point",
                 size        = 1.5,
                 fun         = "mean",
                 show.legend = FALSE) +
    geom_point(show.legend = FALSE,
               size = 0.5) +
    labs(title = "") +
    scale_x_continuous(name = "Concentration (%)",
                       breaks = seq(0, 50,  10),
                       expand = c(0, 0)) +
    scale_y_continuous(name   = "Percent of Control OD600",
                       breaks = seq(0, 250, 25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim  = c(0, 250),
                    xlim  = c(0, 51)) +
    facet_wrap(vars(time_h)) +
    theme_bw() +
    theme(text = element_text(size = 8),
          legend.position = "inside",
          legend.position.inside = c(0.8, 0.8),
          legend.background = element_blank())
  
  # Plot IC50 values
  tmp_IC50s <- summary(full_model)$coefficients %>%
    as.data.frame() %>%
    rownames_to_column(var = "group") %>%
    filter(grepl("IC50", group)) %>%
    mutate(group = sub("IC50:group", "", group)) %>%
    separate_wider_delim(cols  = group,
                         names = c("bacteria", "iron"),
                         delim  = "^") %>%
    mutate(bacteria = sub("bacteria", "", bacteria),
           bacteria = factor(bacteria, levels = levels(time_h_data$bacteria)),
           group = paste0(bacteria, "^", iron))
  
  
  # Compare with compParm
  IC50_stats <- compParm(full_model,
                         strVal = "IC50",
                         operator = "-") %>%
    as.data.frame() %>%
    rownames_to_column(var = "comparison") %>%
    separate_wider_delim(cols  = comparison,
                         names = c("group1", "group2"),
                         delim  = "-") %>%
    mutate(group1 = sub("group", "", group1),
           group2 = sub("group", "", group2),
           p.adj = p.adjust(`p-value`, method = "BH"),
           p.code = case_when(p.adj <  0.0001 ~ "****",
                              p.adj <= 0.001 ~ "***",
                              p.adj <= 0.01  ~ "**",
                              p.adj <= 0.05  ~ "*",
                              .default = "ns"),
           y.position = c(40, 42.5, 45, 47.5, 37.5, 35))
  
  
  # Plot
  tmp_IC50_plot <- ggplot(data      = tmp_IC50s %>%
                            mutate(iron = factor(iron, levels = c("No Iron", "Iron"))),
                            mapping = aes(x = group,
                                          ymin = Estimate - `Std. Error`,
                                          y = Estimate,
                                          ymax = Estimate + `Std. Error`,
                                          color = bacteria,
                                          linetype = iron)) +
    geom_point(show.legend = FALSE) +
    geom_errorbar(show.legend = FALSE) +
    stat_pvalue_manual(data = IC50_stats,
                       label = "p.code",      # or "p adj" for actual p-values
                       xmin = "group1",
                       xmax = "group2",
                       tip.length = 0.01) +
    scale_x_discrete(name   = "Supernatant") +
    scale_y_continuous(name   = "IC50 (%)",
                       breaks = seq(0, 50, 10),
                       expand = c(0, 0)) +
    coord_flip(ylim  = c(0, 50)) +
    theme_bw() +
    theme(text = element_text(size = 8),
          axis.text.y = element_blank(),
          legend.position = "inside",
          legend.position.inside = c(0.8, 0.8))
  
  
  tmp_plot <- tmp_dose_response / tmp_IC50_plot
  
  assign(paste0("dose_response_", time_h), tmp_plot)
  
}

dose_response <- dose_response_24 | dose_response_48

dose_response

final_plot <- growth_curve / dose_response

ggsave(filename = "./data/thesis_reanalysis.svg",
       plot     = final_plot,
       width    = 21 - 2.54 - 2.54,
       height   = 29.7 - 2.54 - 2.54 - 2,
       units    = "cm",
       dpi      = 300)
