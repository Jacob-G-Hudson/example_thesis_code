# Dependencies ----
library(tidyverse)     # Data wrangling
library(drc)           # Dose-response functions
library(scales)        # Log axis
library(synergyfinder) # Synergy functions
library(plotly)        # Multiplotting


# Functions ----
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

# Setup --------
in_dir <- "./Drug_synergy/raw_data/"
ic_threshold <- 50

# Load data ----
full_names <- data.frame(shorthand = c("amb", "casp", "pos"),
                         drug      = c("Amphoteracin B", "Caspofungin", "Posaconazole"))

rows <- c("A", "B", "C", "D", "E", "F", "G", "H")
cols <- seq(1:8)

row_key <- data.frame(col            = cols,
                      rl_concentration = c(250/2^(0:6), 0))

amb_key <- data.frame(drug          = c(rep("amb", 8)),
                      row           = rows,
                      concentration = c(25/2^(0:6), 0))

pos_key <- data.frame(drug          = c(rep("pos", 8)),
                      row           = rows,
                      concentration = c(25/2^(0:6), 0))

casp_key <- data.frame(drug          = c(rep("casp", 8)),
                       row           = rows,
                       concentration = c(250/2^(0:6), 0))

col_key <- do.call(rbind, list(amb_key, pos_key, casp_key))


raw_OD600 <- lapply(X = as.list(list.files(path        = in_dir,
                                           pattern     = ".CSV$",
                                           full.names  = TRUE,
                                           ignore.case = FALSE,
                                           recursive   = TRUE)),
                    FUN            = csv_read,
                    skip           = 5,
                    file_timestamp = "^.*/(\\d{8}).*",
                    Repeat         = "^.*_r(\\d+)_.*",
                    timepoint      = "^.*_t(\\d+).*",
                    drug           = "^.*y_(.*)_r.*$") %>%
  bind_rows() %>%
  dplyr::select(-c(X, Content)) %>%
  right_join(row_key,
             by = c("Well.Col" = "col")) %>%
  right_join(col_key,
             by = c("Well.Row" = "row",
                    "drug"  = "drug")) %>%
  left_join(full_names,
            by = c("drug" = "shorthand")) %>%
  mutate(well   = ifelse(nchar(Well.Col) == 1,
                         paste0(Well.Row, 0, Well.Col),
                         paste0(Well.Row, Well.Col)),
         time_h = factor(timepoint),
         drug   = drug.y) %>%
  dplyr::select(-drug.y) %>%
  rename(OD600  = Raw.Data..Average...600.,
         row    = Well.Row,
         col    = Well.Col)

blanks <- raw_OD600 %>%
  filter(time_h == 0) %>%
  group_by(well, Repeat) %>%
  summarise(blank_OD600 = mean(OD600))

control_OD600 <- raw_OD600 %>%
  filter(rl_concentration == 0,
         concentration    == 0) %>%
  transmute(Repeat        = Repeat,
            drug          = drug,
            timepoint     = timepoint,
            control_OD600 = OD600)

OD600_plot_data <- raw_OD600 %>%
  left_join(blanks,
            by = c("well" = "well",
                   "Repeat" = "Repeat")) %>%
  left_join(control_OD600,
            by = c("Repeat" = "Repeat",
                   "timepoint" = "timepoint",
                   "drug" = "drug")) %>%
  mutate(blank_corrected_OD600 = ifelse(OD600 - blank_OD600 < 0,
                                        0,
                                        OD600 - blank_OD600),
         blank_corrected_control_OD600 = ifelse(control_OD600 - blank_OD600 < 0,
                                                0,
                                                control_OD600 - blank_OD600),
         relative_growth = blank_corrected_OD600/blank_corrected_control_OD600 * 100,
         Repeat               = factor(Repeat),
         drug                 = factor(drug))

# Calculate IC50s ----
calculate_IC <- function(data, IC = 50){
  
  tryCatch({
    
    # Fit model
    drug_model <- drm(relative_growth ~ concentration,
                      data = data,
                      fct = LL.4(names = c("Slope", "Lower Limit", "Upper Limit", "IC50"),
                                 fixed = c(NA, 0, NA, NA)),
                      upperl = c(+Inf, NULL, 125, +Inf))
    
    # Get IC50
    capture.output(ed <- ED(drug_model, IC))
    
    data.frame(IC50    = ed[1],
               IC50_SE = ed[2]
    )
    
  }, error = function(e){
    
    data.frame(IC50    = NA,
               IC50_SE = NA)
  })
}

drug_IC50s <- lapply(X = split(OD600_plot_data %>%
                                 mutate(grouping = paste(Repeat, drug, timepoint, sep = "_")) %>%
                                 filter(time_h != 0) %>%
                                 filter(rl_concentration == 0),
                               ~ grouping),
                     FUN = calculate_IC,
                     IC  = 50) %>%
  imap_dfr(~ mutate(.x, name = .y)) %>%
  separate_wider_delim(col  = name,
                       names = c("Repeat", "drug", "time_h"),
                       delim = "_")

rl_IC50s <- lapply(X = split(OD600_plot_data %>%
                               mutate(grouping = paste(Repeat, drug, timepoint, sep = "_")) %>%
                               filter(time_h != 0) %>%
                               filter(concentration == 0) %>%
                               mutate(concentration = rl_concentration),
                             ~ grouping),
                   FUN = calculate_IC,
                   IC  = 50) %>%
  imap_dfr(~ mutate(.x, name = .y)) %>%
  separate_wider_delim(col  = name,
                       names = c("Repeat", "drug", "time_h"),
                       delim = "_")

all_IC50s <- drug_IC50s %>%
  left_join(rl_IC50s %>%
              rename(rl_IC50    = IC50,
                     rl_IC50_SE = IC50_SE),
            by = c("Repeat" = "Repeat",
                   "drug" = "drug",
                   "time_h" = "time_h"))

# Calcualte FICI for all wells
FICI_scores <- OD600_plot_data %>%
  #filter(time_h == 24) %>%
  filter(rl_concentration != 0) %>%
  filter(concentration != 0) %>%
  left_join(all_IC50s,
            by = c("Repeat" = "Repeat",
                   "drug" =  "drug",
                   "time_h" = "time_h")) %>%
#  left_join(mic_data,
#            by = c("Repeat" = "Repeat",
#                   "drug" =  "drug",
#                   "time_h" = "time_h")) %>%
  mutate(IC50_FICI = concentration/IC50 + rl_concentration/rl_IC50) 

## Get minimum possible FICI score. This is the maximum possible synergy
FICI_scores <- FICI_scores %>%
  filter(relative_growth < 50) %>%
  group_by(Repeat, drug, time_h) %>%
  filter(IC50_FICI == min(IC50_FICI))

for(drug in unique(OD600_plot_data$drug)){
  
  tmp_data <- OD600_plot_data %>%
    filter(drug == UQ(drug)) %>%
    filter(time_h == 24)
  
  tmp_synergy_plot <- ggplot(data = tmp_data,
                             mapping = aes(x = factor(round(rl_concentration)),
                                           y = factor(round(concentration, 2)),
                                           fill = relative_growth)) +
    geom_tile(width  = 1,
              height = 1,
              show.legend = TRUE) +
    geom_text(data    = FICI_scores %>%
                filter(drug == UQ(drug)),
              mapping = aes(x = 8,
                            y = 8,
                            label = round(IC50_FICI, 2)),
              size    = 8/.pt,
              inherit.aes = FALSE,
              show.legend = FALSE,
              color       = "white") +
    geom_point(data    = FICI_scores %>%
                 filter(drug == UQ(drug)),
               mapping = aes(x = factor(round(rl_concentration)),
                             y = factor(round(concentration, 2))),
               inherit.aes = FALSE,
               position = position_dodge(width = 1),
               show.legend = FALSE,
               color       = "white") +
    scale_fill_gradient(low = "black",
                        high = "green",
                        limits = c(0, 130),
                        breaks = seq(0, 125, 25),
                        name  = "Relative Growth") +
    scale_x_discrete(name   = "Rhamnolipid (μg/ml)\n",
                     position = "bottom",
                     expand   = c(0, 0)) +
    scale_y_discrete(name   = paste0(drug, " (μg/ml)\n"),
                     expand = c(0, 0)) + 
    facet_wrap(vars(Repeat),
               strip.position = "top") +
    coord_fixed() +
    theme_bw() +
    theme(text = element_text(size = 8),
          axis.text.x = element_text(angle = 30,
                                     vjust = 1,
                                     hjust = 1),
          axis.title = element_blank())
  
  assign(x = paste0("synergy_plot_", substr(drug, 0, 3)),
         value = tmp_synergy_plot)
  
}

synergy_plot_by_rep <- cowplot::plot_grid(synergy_plot_Amp, synergy_plot_Pos, synergy_plot_Cas,
                                          nrow = 3)
synergy_plot_by_rep

ggsave(filename = "thesis_synergy_legend.svg",
       plot     = synergy_plot_by_rep,
       width    = 10,
       height   = 19,
       path     = "./data/graphs/thesis_pots/",
       units    = "cm")

# Also do BLISS model ----------------------------------------------------------
drug_blocks <- OD600_plot_data %>%
  transmute(drug1    = drug,
            drug2    = "Rhamnolipid") %>%
  distinct()

synergyfinder_data <- OD600_plot_data %>%
  filter(time_h == 48) %>%
  transmute(block_id = case_when(drug == "Amphoteracin B" ~ 1,
                                 drug == "Caspofungin" ~ 2,
                                 drug == "Posaconazole" ~ 3),
            drug1    = drug,
            drug2    = "Rhamnolipid",
            conc1    = concentration,
            conc2    = rl_concentration,
            response = relative_growth,
            conc_unit = "ug/ml")

synergyfinder_data_2 <- ReshapeData(data = synergyfinder_data,
                                    data_type = "viability",
                                    impute = FALSE,
                                    noise = TRUE,
                                    seed  = 1)

synergy <- CalculateSynergy(data = synergyfinder_data_2,
                            method = "Bliss",
                            correct_baseline = "non")



Plot2DrugSurface(data = synergyfinder_data_2,
                 plot_block = 1,
                 drugs = c(1, 2),
                 plot_value = "response_origin")

synergy_scores <- synergy$synergy_scores %>%
  left_join(drug_blocks %>%
              rownames_to_column(var = "block_id") %>%
              mutate(block_id = as.numeric(block_id)),
            by = c("block_id" = "block_id")) %>%
  dplyr::select(-block_id)

synergy_heatmap_data <-  OD600_plot_data %>%
  filter(time_h == 48) %>%
  left_join(synergy_scores,
            by = c("drug" = "drug1",
                   "rl_concentration" = "conc2",
                   "concentration" = "conc1"))

# Plot surfaces
bliss_colorscale <- list(c(0.0, "blue"),
                        c(0.5, "yellow"),
                        c(1, "red"))

colors = list(c(0.0, "#005f73"),
              c(0.25, "#94d2bd"),
              c(0.5, "#e9d8a6"),
              c(0.75, "#ee9b00"),
              c(1, "#ae2012"))

for(drug in unique(synergy_heatmap_data$drug)){
  
  writeLines(drug)
  
  tmp_data <- synergy_heatmap_data %>%
    filter(drug == UQ(drug)) %>%
    filter(time_h == 48)
  
  rl_values <- unique(tmp_data$rl_concentration)
  min_rl    <- sort(rl_values)[2]
  
  drug_values <- unique(tmp_data$concentration)
  min_drug    <- sort(drug_values)[2]
  
  tmp_data <- tmp_data %>%
    group_by(concentration, rl_concentration) %>%
    summarise(Bliss_synergy = mean(Bliss_synergy),
              relative_growth = mean(relative_growth)) %>%
    mutate(log2_rl   = case_when(rl_concentration == 0 ~ log2(min_rl/2),
                                 .default = log2(rl_concentration)),
           log2_drug = case_when(concentration == 0 ~ log2(min_drug/2),
                                 .default = log2(concentration)))
  
  bliss_matrix <- tmp_data %>%
    group_by(log2_rl, log2_drug) %>%
    summarise(Bliss_synergy = mean(Bliss_synergy)) %>%
    select(log2_drug, log2_rl, Bliss_synergy) %>%
    pivot_wider(names_from = log2_rl,
                values_from = Bliss_synergy) %>%
    column_to_rownames(var = "log2_drug") %>%
    as.matrix()
  
  growth_matrix <- tmp_data %>%
    group_by(log2_drug, log2_rl) %>%
    summarise(relative_growth = mean(relative_growth)) %>%
    select(log2_drug, log2_rl, relative_growth) %>%
    pivot_wider(names_from = log2_rl,
                values_from = relative_growth) %>%
    column_to_rownames(var = "log2_drug") %>%
    as.matrix()
  
  tmp_synergy_surface <- plot_ly(x = ~colnames(growth_matrix),
                              y = ~rownames(growth_matrix),
                              z = ~growth_matrix,
                              surfacecolor = ~bliss_matrix,
                              type = "surface",
                              colorscale = colors,
                              contours = list(z = list(show = FALSE),
                                              x = list(show = TRUE),
                                              y = list(show = TRUE)),
                              cmin = -20,
                              cmid = 0,
                              cmax = 20,
                              colorbar = list(title = "Bliss score")) %>%
  layout(scene = list(xaxis = list(title = "Rhamnolipid  (µg/ml)",
                                   tickvals = unique(tmp_data$log2_rl),
                                   ticktext = round(unique(tmp_data$rl_concentration), 2)),
                      yaxis = list(title    = paste0(drug, " (µg/ml)"),
                                   tickvals = unique(tmp_data$log2_drug),
                                   ticktext = round(unique(tmp_data$concentration), 2)),
                      zaxis = list(title    = "Relative Growth (%)"),
                      camera = list(eye = list(x = 1.6,
                                               y = 1.6,
                                               z = 1.2))))
  
  if(FALSE){
  #tmp_synergy_plot <- plot_ly(data = tmp_data,
  #                            x = ~log2_rl,
  #                            y = ~log2_drug,
  #                            z = ~relative_growth,
  #                           # color = ~Bliss_synergy,
  #                            type = "scatter3d",
  #                            mode = "markers",
  #                            marker = list(color = ~Bliss_synergy,
  #                                          colorscale = colors,
  #                                          cmin = -20,
  #                                          cmid = 0,
  #                                          cmax = 20,
  #                                          colorbar = list(title = "Bliss score"))) %>%
  #  layout(scene = list(xaxis = list(title = "Rhamnolipid  (µg/ml)",
  #                                   tickvals = unique(tmp_data$log2_rl),
  #                                   ticktext = round(unique(tmp_data$rl_concentration), 2)),
  #                      yaxis = list(title    = paste0(drug, " (µg/ml)"),
  #                                   tickvals = unique(tmp_data$log2_drug),
  #                                   ticktext = round(unique(tmp_data$concentration), 2)),
  #                      zaxis = list(title    = "Relative Growth (%)")))
  
  #tmp_synergy_plot


  }
    
  assign(x = paste0("synergy_plot_", substr(drug, 0, 3)),
         value = tmp_synergy_surface)
  
  writeLines(paste0(drug, " saved as ", paste0("synergy_plot_", substr(drug, 0, 3))))
  

}

synergy_plot_by_rep <- cowplot::plot_grid(synergy_plot_Amp, synergy_plot_Pos, synergy_plot_Cas,
                                          nrow = 3)
synergy_plot_by_rep

save_image(synergy_plot_Amp, )

# Calculate summary statistics
bliss_summary <- synergy[["synergy_scores"]] %>%
  group_by(block_id) %>%
  summarise(min_score  = min(Bliss_synergy),
            mean_score = mean(Bliss_synergy),
            max_score  = max(Bliss_synergy)) %>%
  left_join(synergyfinder_data %>%
              select(block_id, drug1) %>%
              distinct(),
            by = c("block_id" = "block_id"))




# Average plot with both 24 and 48h
for(drug in unique(OD600_plot_data$drug)){
  
  tmp_data <- OD600_plot_data %>%
    filter(drug == UQ(drug)) %>%
    filter(time_h != 0)
  
  average_FICI <- FICI_scores %>%
    filter(drug == UQ(drug))  %>%
    filter(time_h != 0) %>%
    group_by(time_h) %>%
    summarise(FICI = paste(sprintf("%.2f",
                                   round(sort(IC50_FICI),
                                         2)),
                           collapse = "\n"))
    
  tmp_synergy_plot <- ggplot(data = tmp_data,
                             mapping = aes(x = factor(round(rl_concentration)),
                                           y = factor(round(concentration, 2)),
                                           fill = relative_growth)) +
    geom_tile(width  = 1,
              height = 1,
              show.legend = TRUE) +
    geom_text(data    = average_FICI,
              mapping = aes(x = 8,
                            y = 8,
                            label = FICI),
              size    = 8/.pt,
              inherit.aes = FALSE,
              show.legend = FALSE,
              color       = "white") +
    geom_point(data    = FICI_scores %>%
                 filter(drug == UQ(drug)),
               mapping = aes(x = factor(round(rl_concentration)),
                             y = factor(round(concentration, 2)),
                             group = Repeat),
               inherit.aes = FALSE,
               position = position_dodge(width = 1),
               show.legend = FALSE,
               color       = "white") +
    scale_fill_gradient(low = "black",
                        high = "green",
                        limits = c(0, 130),
                        breaks = seq(0, 125, 25),
                        name  = "Relative Growth") +
    scale_x_discrete(name   = "Rhamnolipid (μg/ml)\n",
                     position = "bottom",
                     expand   = c(0, 0)) +
    scale_y_discrete(name   = paste0(drug, " (μg/ml)\n"),
                     expand = c(0, 0)) + 
    facet_wrap(vars(time_h),
               strip.position = "top") +
    coord_fixed() +
    theme_bw() +
    theme(text        = element_text(size = 8),
          axis.text.x = element_text(angle = 30,
                                     vjust = 1,
                                     hjust = 1),
          axis.title = element_blank())
  
  assign(x = paste0("synergy_plot_", substr(drug, 0, 3)),
         value = tmp_synergy_plot)
  
}
synergy_plot_by_time <- cowplot::plot_grid(synergy_plot_Amp, synergy_plot_Pos, synergy_plot_Cas,
                                          nrow = 3)
synergy_plot_by_time

ggsave(filename = "thesis_synergy_24_48.svg",
       plot     = synergy_plot_by_time,
       width    = 20,
       height   = 20,
       path     = "./data/graphs/thesis_pots/",
       units    = "cm")
