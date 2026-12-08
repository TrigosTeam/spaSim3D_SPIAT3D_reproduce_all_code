library(ggplot2)
library(tidyr)
library(dplyr)
# Functions ----
convert_spe_to_df <- function(spe, feature_colname) {
  
  df <- data.frame(spatialCoords(spe), Cell.Type = spe[[feature_colname]])
  
  return(df)
}

plot_cells3D <- function(df,
                         plot_cell_types = NULL,
                         plot_colours = NULL,
                         feature_colname = "Cell.Type") {
  
  # Check input parameters
  if (!is.null(plot_cell_types) && !is.character(plot_cell_types)) {
    stop("`plot_cell_types` is not a character vector or NULL.")
  }
  if (!is.null(plot_colours) && !is.character(plot_colours)) {
    stop("`plot_colours` is not a character vector or NULL.")
  }
  if (is.character(plot_colours)) {
    non_colours <- plot_colours[which(!(sapply(plot_colours, function(X) {
      tryCatch(is.matrix(col2rgb(X)),
               error = function(e) FALSE)
    })))]
    if (length(non_colours) > 0) {
      stop(paste("The following plot_colours are not colours:\n   ",
                 paste(non_colours, collapse = ", ")))
    }
  }
  if (!is.character(feature_colname)) {
    stop("`feature_colname` is not a character.")
  }
  if (is.null(df[[feature_colname]])) {
    stop(paste(feature_colname, "is not a valid column in your spe object."))
  }
  
  ## If no cell types chosen, use all cell types found in data frame
  if (is.null(plot_cell_types)) {
    warning("plot_cell_types not specified, all cell types found in the spe object will be used.")
    plot_cell_types <- unique(df[["Cell.Type"]])
  }
  ## If no colours inputted, use viridis (D) palette
  if (is.null(plot_colours)) {
    warning("plot_colours not specified, viridis (D) palette will be used.")
    plot_colours <- viridis::viridis(n = length(plot_cell_types), option = "D")
  }
  ## User inputs mismatching cell types and colours
  if (length(plot_cell_types) != length(plot_colours)) {
    stop("Length of plot_cell_types is not equal to length of plot_colours")
  }
  
  ## If cell types have been chosen, check they are found in the spe object
  spe_cell_types <- unique(df[[feature_colname]])
  unknown_cell_types <- setdiff(plot_cell_types, spe_cell_types)
  
  if (length(unknown_cell_types) == length(plot_cell_types)) {
    stop("None of the plot_cell_types are found in the spe object")
  }
  
  if (length(unknown_cell_types) != 0) {
    warning(paste("The following plot_cell_types are not found in the spe object:\n   ",
                  paste(unknown_cell_types, collapse = ", ")))
    plot_colours <- plot_colours[which(plot_cell_types %in% spe_cell_types)]
    plot_cell_types <- intersect(plot_cell_types, spe_cell_types)
  }
  
  ## Factor for feature column
  df[, "Cell.Type"] <- factor(df[, "Cell.Type"],
                              levels = plot_cell_types)
  
  ## Plot
  fig <- plotly::plot_ly(df,
                         type = "scatter3d",
                         mode = 'markers',
                         x = ~Cell.X.Position,
                         y = ~Cell.Y.Position,
                         z = ~Cell.Z.Position,
                         color = ~Cell.Type,
                         colors = plot_colours,
                         marker = list(size = 2))
  
  fig <- plotly::layout(fig, scene = list(xaxis = list(title = 'x', showgrid = T, showaxeslabels = F, showticklabels = T, gridwidth = 5,
                                                       titlefont = list(size = 20), tickfont = list(size = 15)),
                                          yaxis = list(title = 'y', showgrid = T, showaxeslabels = F, showticklabels = T, gridwidth = 5,
                                                       titlefont = list(size = 20), tickfont = list(size = 15)),
                                          zaxis = list(title = 'z', showgrid = T, showaxeslabels = F, showticklabels = T, gridwidth = 5,
                                                       titlefont = list(size = 20), tickfont = list(size = 15))))
  
  return(fig)
}


analyse_3D_data_real_and_sim <- function(
    data3D_real_df,
    data3D_sim_df,
    cell_types,
    radii = seq(20, 100, 10),
    n_splits = 10,
    thresholds = seq(0.01, 1, 0.01)
) {
  
  n_cell_type_combinations <- length(cell_types)^2
  radii_colnames <- paste("r", radii, sep = "")
  thresholds_colnames <- paste("t", thresholds, sep = "")
  
  create_empty_metric_df_list <- function(
    cell_types,
    radii_colnames,
    thresholds_colnames
  ) {
    n_cell_type_combinations <- length(cell_types)^2
    
    # Define AMD data frames as well as constants
    AMD_df_colnames <- c("reference", "target", "AMD", "data_type")
    AMD_df <- data.frame(matrix(nrow = 2 * n_cell_type_combinations, ncol = length(AMD_df_colnames)))
    colnames(AMD_df) <- AMD_df_colnames
    
    # Define MS, NMS, ANC, ACIN, CK, CL, CG, FCO, ANE data frames as well as constants
    radii_colnames <- paste("r", radii, sep = "")
    
    MS_df_colnames <- c("reference", "target", radii_colnames, "data_type")
    MS_df <- data.frame(matrix(nrow = 2 * n_cell_type_combinations, ncol = length(MS_df_colnames)))
    colnames(MS_df) <- MS_df_colnames
    
    NMS_df <- ANC_df <- ANE_df <- ACIN_df <- CL_df <- FCO_df <- CK_df <- CG_df <- MS_df
    
    # Define SAC and prevalence data frames as well as constants
    thresholds_colnames <- paste("t", thresholds, sep = "")
    
    PBSAC_df_colnames <- c("reference", "target", "PBSAC", "data_type")
    PBSAC_df <- data.frame(matrix(nrow = 2 * n_cell_type_combinations, ncol = length(PBSAC_df_colnames)))
    colnames(PBSAC_df) <- PBSAC_df_colnames
    
    PBP_df_colnames <- c("reference", "target", thresholds_colnames, "data_type")
    PBP_df <- data.frame(matrix(nrow = 2 * n_cell_type_combinations, ncol = length(PBP_df_colnames)))
    colnames(PBP_df) <- PBP_df_colnames
    
    EBSAC_df_colnames <- c("cell_types", "EBSAC", "data_type")
    EBSAC_df <- data.frame(matrix(nrow = 2 * n_cell_type_combinations, ncol = length(EBSAC_df_colnames)))
    colnames(EBSAC_df) <- EBSAC_df_colnames
    
    EBP_df_colnames <- c("cell_types", thresholds_colnames, "data_type")
    EBP_df <- data.frame(matrix(nrow = 2 * n_cell_type_combinations, ncol = length(EBP_df_colnames)))
    colnames(EBP_df) <- EBP_df_colnames
    
    
    # Add all to list:
    metric_df_list <- list(AMD = AMD_df,
                           MS = MS_df,
                           NMS = NMS_df,
                           ACIN = ACIN_df,
                           ANE = ANE_df,
                           ANC = ANC_df,
                           CK = CK_df,
                           CL = CL_df,
                           CG = CG_df,
                           FCO = FCO_df,
                           PBSAC = PBSAC_df,
                           PBP = PBP_df,
                           EBSAC = EBSAC_df,
                           EBP = EBP_df)
    
    return(metric_df_list)
  }
  
  metric_df_list <- create_empty_metric_df_list(
    cell_types,
    radii_colnames,
    thresholds_colnames
  )
  
  
  for (i in c(1, 2)) {
    print(i)
    
    if (i == 1) {
      df <- data3D_real_df
      data_type <- "real"
    }
    else if (i == 2) {
      df <- data3D_sim_df
      data_type <- "sim"
    }
    
    ### 3D analysis -----------------------------
    index <- n_cell_type_combinations * (i - 1) + 1 
    
    minimum_distance_data <- calculate_minimum_distances_between_cell_types3D(df,
                                                                              cell_types,
                                                                              feature_colname = "Cell.Type",
                                                                              show_summary = F,
                                                                              plot_image = F)
    
    minimum_distance_data_summary <- summarise_distances_between_cell_types3D(minimum_distance_data)
    
    metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "reference"] <- minimum_distance_data_summary$reference
    metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "target"] <- minimum_distance_data_summary$target
    metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "AMD"] <- minimum_distance_data_summary$mean
    metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "data_type"] <- data_type
    
    # Need a new index for gradient-based data which increments after each target cell type
    pair_index <- n_cell_type_combinations * (i - 1) + 1 
    
    for (reference_cell_type in cell_types) {
      gradient_data <- calculate_all_gradient_cc_metrics3D(df,
                                                           reference_cell_type,
                                                           cell_types,
                                                           radii,
                                                           feature_colname = "Cell.Type")
      
      for (target_cell_type in cell_types) {
        print(paste(reference_cell_type, target_cell_type, sep = "/"))
        metric_df_list[["ANC"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["ACIN"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["CK"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["CL"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["FCO"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["CG"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["MS"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["NMS"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["ANE"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, 
                                                                                        paste(reference_cell_type, target_cell_type, sep = ","), data_type)
        
        
        if (is.null(gradient_data)) {
          metric_df_list[["ANC"]][pair_index, radii_colnames] <- NA
          metric_df_list[["CK"]][pair_index, radii_colnames] <- NA
          metric_df_list[["CL"]][pair_index, radii_colnames] <- NA
          metric_df_list[["FCO"]][pair_index, radii_colnames] <- NA
          metric_df_list[["CG"]][pair_index, radii_colnames] <- NA
          metric_df_list[["ACIN"]][pair_index, radii_colnames] <- NA
          metric_df_list[["MS"]][pair_index, radii_colnames] <- NA
          metric_df_list[["NMS"]][pair_index, radii_colnames] <- NA
          metric_df_list[["ANE"]][pair_index, radii_colnames] <- NA
        }
        else {
          metric_df_list[["ANC"]][pair_index, radii_colnames] <- gradient_data[["neighbourhood_counts"]][[target_cell_type]]
          metric_df_list[["FCO"]][pair_index, radii_colnames] <- gradient_data[["fast_co_occurrence"]][[target_cell_type]]
          metric_df_list[["CK"]][pair_index, radii_colnames] <- gradient_data[["cross_K"]][[target_cell_type]] - gradient_data[["cross_K"]][["expected"]]
          metric_df_list[["CL"]][pair_index, radii_colnames] <- gradient_data[["cross_L"]][[target_cell_type]] - gradient_data[["cross_L"]][["expected"]]
          metric_df_list[["CG"]][pair_index, radii_colnames] <- gradient_data[["cross_G"]][[target_cell_type]][["observed_cross_G"]] - gradient_data[["cross_G"]][[target_cell_type]][["expected_cross_G"]]
          
          if (reference_cell_type != target_cell_type) {
            metric_df_list[["ACIN"]][pair_index, radii_colnames] <- gradient_data[["cells_in_neighbourhood"]][[target_cell_type]]
            metric_df_list[["MS"]][pair_index, radii_colnames] <- gradient_data[["mixing_score"]][[target_cell_type]]$mixing_score
            metric_df_list[["NMS"]][pair_index, radii_colnames] <- gradient_data[["mixing_score"]][[target_cell_type]]$normalised_mixing_score
            metric_df_list[["ANE"]][pair_index, radii_colnames] <- gradient_data[["neighbourhood_entropy"]][[target_cell_type]]
          }
        }
        if (reference_cell_type == target_cell_type) {
          metric_df_list[["ACIN"]][pair_index, radii_colnames] <- Inf
          metric_df_list[["MS"]][pair_index, radii_colnames] <- Inf
          metric_df_list[["NMS"]][pair_index, radii_colnames] <- Inf
          metric_df_list[["ANE"]][pair_index, radii_colnames] <- Inf
        }
        
        # Spatial heterogeneity metrics
        metric_df_list[["PBSAC"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        metric_df_list[["PBP"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
        
        metric_df_list[["EBSAC"]][pair_index, c("cell_types", "data_type")] <- c(paste(reference_cell_type, target_cell_type, sep = ","), data_type)
        metric_df_list[["EBP"]][pair_index, c("cell_types", "data_type")] <- c(paste(reference_cell_type, target_cell_type, sep = ","), data_type)
        
        if (reference_cell_type != target_cell_type) {
          proportion_grid_metrics <- calculate_cell_proportion_grid_metrics3D(df, 
                                                                              n_splits,
                                                                              reference_cell_type, 
                                                                              target_cell_type,
                                                                              feature_colname = "Cell.Type",
                                                                              plot_image = F)
          
          if (is.null(proportion_grid_metrics)) {
            metric_df_list[["PBSAC"]][pair_index, "PBSAC"] <- NA
            metric_df_list[["PBP"]][pair_index, thresholds_colnames] <- NA
          }
          else {
            PBSAC <- calculate_spatial_autocorrelation3D(proportion_grid_metrics, 
                                                         "proportion",
                                                         weight_method = "queen")
            
            PBP_df <- calculate_prevalence_gradient3D(proportion_grid_metrics,
                                                      "proportion",
                                                      show_AUC = F,
                                                      plot_image = F)
            
            
            metric_df_list[["PBSAC"]][pair_index, "PBSAC"] <- PBSAC
            metric_df_list[["PBP"]][pair_index, thresholds_colnames] <- PBP_df$prevalence
          } 
          
          entropy_grid_metrics <- calculate_entropy_grid_metrics3D(df, 
                                                                   n_splits,
                                                                   c(reference_cell_type, target_cell_type), 
                                                                   feature_colname = "Cell.Type",
                                                                   plot_image = F)
          
          if (is.null(entropy_grid_metrics)) {
            metric_df_list[["EBSAC"]][pair_index, "EBSAC"] <- NA
            metric_df_list[["EBP"]][pair_index, thresholds_colnames] <- NA
          }
          else {
            EBSAC <- calculate_spatial_autocorrelation3D(entropy_grid_metrics, 
                                                         "entropy",
                                                         weight_method = "queen")
            
            EBP_df <- calculate_prevalence_gradient3D(entropy_grid_metrics,
                                                      "entropy",
                                                      show_AUC = F,
                                                      plot_image = F)
            
            metric_df_list[["EBSAC"]][pair_index, "EBSAC"] <- EBSAC
            metric_df_list[["EBP"]][pair_index, thresholds_colnames] <- EBP_df$prevalence
          }    
        }
        else {
          metric_df_list[["PBSAC"]][pair_index, "PBSAC"] <- Inf
          metric_df_list[["PBP"]][pair_index, thresholds_colnames] <- Inf
          metric_df_list[["EBSAC"]][pair_index, "EBSAC"] <- Inf
          metric_df_list[["EBP"]][pair_index, thresholds_colnames] <- Inf
        }
        pair_index <- pair_index + 1
      }
    }
  }
  
  ## Turn gradient metrics into AUC and add to metric_df list
  get_AUC_for_radii_gradient_metrics <- function(y) {
    x <- radii
    h <- diff(x)[1]
    n <- length(x)
    
    AUC <- (h / 2) * (y[1] + 2 * sum(y[2:(n - 1)]) + y[n])
    
    return(AUC)
  }
  add_AUC_for_radii_gradient_metrics_to_metric_df_list3D <- function(metric_df_list) {
    gradient_radii_metrics <- c("MS", "NMS", "ACIN", "ANE", "ANC", "FCO", "CK", "CL", "CG")
    
    for (metric in gradient_radii_metrics) {
      metric_AUC_name <- paste(metric, "AUC", sep = "_")
      
      if (metric %in% c("MS", "NMS", "ANC", "ACIN", "ANE", "FCO", "CK", "CL", "CG")) {
        subset_colnames <- c("data_type", "reference", "target", metric_AUC_name)
      }
      else {
        stop("Unknown metric?")
      }
      
      df <- metric_df_list[[metric]]
      df[[metric_AUC_name]] <- apply(df[ , radii_colnames], 1, get_AUC_for_radii_gradient_metrics)
      df <- df[ , subset_colnames]
      metric_df_list[[metric_AUC_name]] <- df
    }
    
    # PBP_AUC 3D
    PBP_df <- metric_df_list[["PBP"]]
    PBP_df$PBP_AUC <- apply(PBP_df[ , thresholds_colnames], 1, function(y) {
      sum(diff(thresholds) * (head(y, -1) + tail(y, -1)) / 2)
    })
    PBP_AUC_df <- PBP_df[ , c("data_type", "reference", "target", "PBP_AUC")]
    metric_df_list[["PBP_AUC"]] <- PBP_AUC_df
    
    
    # EBP_AUC 3D
    EBP_df <- metric_df_list[["EBP"]]
    EBP_df$EBP_AUC <- apply(EBP_df[ , thresholds_colnames], 1, function(y) {
      sum(diff(thresholds) * (head(y, -1) + tail(y, -1)) / 2)
    })
    EBP_AUC_df <- EBP_df[ , c("data_type", "cell_types", "EBP_AUC")]
    metric_df_list[["EBP_AUC"]] <- EBP_AUC_df
    
    return(metric_df_list)
  }
  
  metric_df_list <- add_AUC_for_radii_gradient_metrics_to_metric_df_list3D(metric_df_list)
  
  return(metric_df_list)
}

analyse_3D_data <- function(
    data3D_df,
    cell_types,
    radii = seq(20, 100, 10),
    n_splits = 10,
    thresholds = seq(0.01, 1, 0.01),
    data_type
) {
  
  n_cell_type_combinations <- length(cell_types)^2
  radii_colnames <- paste("r", radii, sep = "")
  thresholds_colnames <- paste("t", thresholds, sep = "")
  
  create_empty_metric_df_list <- function(
    cell_types,
    radii_colnames,
    thresholds_colnames
  ) {
    n_cell_type_combinations <- length(cell_types)^2
    
    # Define AMD data frames as well as constants
    AMD_df_colnames <- c("reference", "target", "AMD", "data_type")
    AMD_df <- data.frame(matrix(nrow = n_cell_type_combinations, ncol = length(AMD_df_colnames)))
    colnames(AMD_df) <- AMD_df_colnames
    
    # Define MS, NMS, ANC, ACIN, CK, CL, CG, FCO, ANE data frames as well as constants
    radii_colnames <- paste("r", radii, sep = "")
    
    MS_df_colnames <- c("reference", "target", radii_colnames, "data_type")
    MS_df <- data.frame(matrix(nrow = n_cell_type_combinations, ncol = length(MS_df_colnames)))
    colnames(MS_df) <- MS_df_colnames
    
    NMS_df <- ANC_df <- ANE_df <- ACIN_df <- CL_df <- FCO_df <- CK_df <- CG_df <- MS_df
    
    # Define SAC and prevalence data frames as well as constants
    thresholds_colnames <- paste("t", thresholds, sep = "")
    
    PBSAC_df_colnames <- c("reference", "target", "PBSAC", "data_type")
    PBSAC_df <- data.frame(matrix(nrow = n_cell_type_combinations, ncol = length(PBSAC_df_colnames)))
    colnames(PBSAC_df) <- PBSAC_df_colnames
    
    PBP_df_colnames <- c("reference", "target", thresholds_colnames, "data_type")
    PBP_df <- data.frame(matrix(nrow = n_cell_type_combinations, ncol = length(PBP_df_colnames)))
    colnames(PBP_df) <- PBP_df_colnames
    
    EBSAC_df_colnames <- c("cell_types", "EBSAC", "data_type")
    EBSAC_df <- data.frame(matrix(nrow = n_cell_type_combinations, ncol = length(EBSAC_df_colnames)))
    colnames(EBSAC_df) <- EBSAC_df_colnames
    
    EBP_df_colnames <- c("cell_types", thresholds_colnames, "data_type")
    EBP_df <- data.frame(matrix(nrow = n_cell_type_combinations, ncol = length(EBP_df_colnames)))
    colnames(EBP_df) <- EBP_df_colnames
    
    
    # Add all to list:
    metric_df_list <- list(AMD = AMD_df,
                           MS = MS_df,
                           NMS = NMS_df,
                           ACIN = ACIN_df,
                           ANE = ANE_df,
                           ANC = ANC_df,
                           CK = CK_df,
                           CL = CL_df,
                           CG = CG_df,
                           FCO = FCO_df,
                           PBSAC = PBSAC_df,
                           PBP = PBP_df,
                           EBSAC = EBSAC_df,
                           EBP = EBP_df)
    
    return(metric_df_list)
  }
  
  metric_df_list <- create_empty_metric_df_list(
    cell_types,
    radii_colnames,
    thresholds_colnames
  )
  
  ### 3D analysis -----------------------------
  index <- n_cell_type_combinations * (1 - 1) + 1 
  
  minimum_distance_data <- calculate_minimum_distances_between_cell_types3D(data3D_df,
                                                                            cell_types,
                                                                            feature_colname = "Cell.Type",
                                                                            show_summary = F,
                                                                            plot_image = F)
  
  minimum_distance_data_summary <- summarise_distances_between_cell_types3D(minimum_distance_data)
  
  metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "reference"] <- minimum_distance_data_summary$reference
  metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "target"] <- minimum_distance_data_summary$target
  metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "AMD"] <- minimum_distance_data_summary$mean
  metric_df_list[["AMD"]][index:(index + n_cell_type_combinations - 1), "data_type"] <- data_type
  
  # Need a new index for gradient-based data which increments after each target cell type
  pair_index <- n_cell_type_combinations * (1 - 1) + 1 
  
  for (reference_cell_type in cell_types) {
    gradient_data <- calculate_all_gradient_cc_metrics3D(data3D_df,
                                                         reference_cell_type,
                                                         cell_types,
                                                         radii,
                                                         feature_colname = "Cell.Type")
    
    for (target_cell_type in cell_types) {
      print(paste(reference_cell_type, target_cell_type, sep = "/"))
      metric_df_list[["ANC"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["ACIN"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["CK"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["CL"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["FCO"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["CG"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["MS"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["NMS"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["ANE"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, 
                                                                                      paste(reference_cell_type, target_cell_type, sep = ","), data_type)
      
      
      if (is.null(gradient_data)) {
        metric_df_list[["ANC"]][pair_index, radii_colnames] <- NA
        metric_df_list[["CK"]][pair_index, radii_colnames] <- NA
        metric_df_list[["CL"]][pair_index, radii_colnames] <- NA
        metric_df_list[["FCO"]][pair_index, radii_colnames] <- NA
        metric_df_list[["CG"]][pair_index, radii_colnames] <- NA
        metric_df_list[["ACIN"]][pair_index, radii_colnames] <- NA
        metric_df_list[["MS"]][pair_index, radii_colnames] <- NA
        metric_df_list[["NMS"]][pair_index, radii_colnames] <- NA
        metric_df_list[["ANE"]][pair_index, radii_colnames] <- NA
      }
      else {
        metric_df_list[["ANC"]][pair_index, radii_colnames] <- gradient_data[["neighbourhood_counts"]][[target_cell_type]]
        metric_df_list[["FCO"]][pair_index, radii_colnames] <- gradient_data[["fast_co_occurrence"]][[target_cell_type]]
        metric_df_list[["CK"]][pair_index, radii_colnames] <- gradient_data[["cross_K"]][[target_cell_type]] - gradient_data[["cross_K"]][["expected"]]
        metric_df_list[["CL"]][pair_index, radii_colnames] <- gradient_data[["cross_L"]][[target_cell_type]] - gradient_data[["cross_L"]][["expected"]]
        metric_df_list[["CG"]][pair_index, radii_colnames] <- gradient_data[["cross_G"]][[target_cell_type]][["observed_cross_G"]] - gradient_data[["cross_G"]][[target_cell_type]][["expected_cross_G"]]
        
        if (reference_cell_type != target_cell_type) {
          metric_df_list[["ACIN"]][pair_index, radii_colnames] <- gradient_data[["cells_in_neighbourhood"]][[target_cell_type]]
          metric_df_list[["MS"]][pair_index, radii_colnames] <- gradient_data[["mixing_score"]][[target_cell_type]]$mixing_score
          metric_df_list[["NMS"]][pair_index, radii_colnames] <- gradient_data[["mixing_score"]][[target_cell_type]]$normalised_mixing_score
          metric_df_list[["ANE"]][pair_index, radii_colnames] <- gradient_data[["neighbourhood_entropy"]][[target_cell_type]]
        }
      }
      if (reference_cell_type == target_cell_type) {
        metric_df_list[["ACIN"]][pair_index, radii_colnames] <- Inf
        metric_df_list[["MS"]][pair_index, radii_colnames] <- Inf
        metric_df_list[["NMS"]][pair_index, radii_colnames] <- Inf
        metric_df_list[["ANE"]][pair_index, radii_colnames] <- Inf
      }
      
      # Spatial heterogeneity metrics
      metric_df_list[["PBSAC"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      metric_df_list[["PBP"]][pair_index, c("reference", "target", "data_type")] <- c(reference_cell_type, target_cell_type, data_type)
      
      metric_df_list[["EBSAC"]][pair_index, c("cell_types", "data_type")] <- c(paste(reference_cell_type, target_cell_type, sep = ","), data_type)
      metric_df_list[["EBP"]][pair_index, c("cell_types", "data_type")] <- c(paste(reference_cell_type, target_cell_type, sep = ","), data_type)
      
      if (reference_cell_type != target_cell_type) {
        proportion_grid_metrics <- calculate_cell_proportion_grid_metrics3D(data3D_df, 
                                                                            n_splits,
                                                                            reference_cell_type, 
                                                                            target_cell_type,
                                                                            feature_colname = "Cell.Type",
                                                                            plot_image = F)
        
        if (is.null(proportion_grid_metrics)) {
          metric_df_list[["PBSAC"]][pair_index, "PBSAC"] <- NA
          metric_df_list[["PBP"]][pair_index, thresholds_colnames] <- NA
        }
        else {
          PBSAC <- calculate_spatial_autocorrelation3D(proportion_grid_metrics, 
                                                       "proportion",
                                                       weight_method = "queen")
          
          PBP_df <- calculate_prevalence_gradient3D(proportion_grid_metrics,
                                                    "proportion",
                                                    show_AUC = F,
                                                    plot_image = F)
          
          
          metric_df_list[["PBSAC"]][pair_index, "PBSAC"] <- PBSAC
          metric_df_list[["PBP"]][pair_index, thresholds_colnames] <- PBP_df$prevalence
        } 
        
        entropy_grid_metrics <- calculate_entropy_grid_metrics3D(data3D_df, 
                                                                 n_splits,
                                                                 c(reference_cell_type, target_cell_type), 
                                                                 feature_colname = "Cell.Type",
                                                                 plot_image = F)
        
        if (is.null(entropy_grid_metrics)) {
          metric_df_list[["EBSAC"]][pair_index, "EBSAC"] <- NA
          metric_df_list[["EBP"]][pair_index, thresholds_colnames] <- NA
        }
        else {
          EBSAC <- calculate_spatial_autocorrelation3D(entropy_grid_metrics, 
                                                       "entropy",
                                                       weight_method = "queen")
          
          EBP_df <- calculate_prevalence_gradient3D(entropy_grid_metrics,
                                                    "entropy",
                                                    show_AUC = F,
                                                    plot_image = F)
          
          metric_df_list[["EBSAC"]][pair_index, "EBSAC"] <- EBSAC
          metric_df_list[["EBP"]][pair_index, thresholds_colnames] <- EBP_df$prevalence
        }    
      }
      else {
        metric_df_list[["PBSAC"]][pair_index, "PBSAC"] <- Inf
        metric_df_list[["PBP"]][pair_index, thresholds_colnames] <- Inf
        metric_df_list[["EBSAC"]][pair_index, "EBSAC"] <- Inf
        metric_df_list[["EBP"]][pair_index, thresholds_colnames] <- Inf
      }
      pair_index <- pair_index + 1
    }
  }
  
  
  ## Turn gradient metrics into AUC and add to metric_df list
  get_AUC_for_radii_gradient_metrics <- function(y) {
    x <- radii
    h <- diff(x)[1]
    n <- length(x)
    
    AUC <- (h / 2) * (y[1] + 2 * sum(y[2:(n - 1)]) + y[n])
    
    return(AUC)
  }
  add_AUC_for_radii_gradient_metrics_to_metric_df_list3D <- function(metric_df_list) {
    gradient_radii_metrics <- c("MS", "NMS", "ACIN", "ANE", "ANC", "FCO", "CK", "CL", "CG")
    
    for (metric in gradient_radii_metrics) {
      metric_AUC_name <- paste(metric, "AUC", sep = "_")
      
      if (metric %in% c("MS", "NMS", "ANC", "ACIN", "ANE", "FCO", "CK", "CL", "CG")) {
        subset_colnames <- c("data_type", "reference", "target", metric_AUC_name)
      }
      else {
        stop("Unknown metric?")
      }
      
      df <- metric_df_list[[metric]]
      df[[metric_AUC_name]] <- apply(df[ , radii_colnames], 1, get_AUC_for_radii_gradient_metrics)
      df <- df[ , subset_colnames]
      metric_df_list[[metric_AUC_name]] <- df
    }
    
    # PBP_AUC 3D
    PBP_df <- metric_df_list[["PBP"]]
    PBP_df$PBP_AUC <- apply(PBP_df[ , thresholds_colnames], 1, function(y) {
      sum(diff(thresholds) * (head(y, -1) + tail(y, -1)) / 2)
    })
    PBP_AUC_df <- PBP_df[ , c("data_type", "reference", "target", "PBP_AUC")]
    metric_df_list[["PBP_AUC"]] <- PBP_AUC_df
    
    
    # EBP_AUC 3D
    EBP_df <- metric_df_list[["EBP"]]
    EBP_df$EBP_AUC <- apply(EBP_df[ , thresholds_colnames], 1, function(y) {
      sum(diff(thresholds) * (head(y, -1) + tail(y, -1)) / 2)
    })
    EBP_AUC_df <- EBP_df[ , c("data_type", "cell_types", "EBP_AUC")]
    metric_df_list[["EBP_AUC"]] <- EBP_AUC_df
    
    return(metric_df_list)
  }
  
  metric_df_list <- add_AUC_for_radii_gradient_metrics_to_metric_df_list3D(metric_df_list)
  
  return(metric_df_list)
}

plot_percentage_difference_vs_metric_boxplots <- function(metric_df_list) {
  
  plot_df <- data.frame()
  for (metric in metrics) {
    metric_df <- metric_df_list[[metric]]
    
    # Add pair column
    if (metric %in% c("EBSAC", "EBP_AUC")) {
      # For EBSAC and EBP_AUC, assume pair is the same as cell_types for consistency
      metric_df$pair <- gsub(',', '/', metric_df$cell_types)
    }
    else if (metric %in% c("ANE_AUC")) {
      # For ANE_AUC, assume pair is the same as target_cell_type for consistency (as target is of form A,B already)
      metric_df$pair <- gsub(',', '/', metric_df$target)
    }
    else {
      # Add reference-target column
      metric_df$pair <- paste(metric_df$reference, metric_df$target, sep = "/")
    }
    
    # Update metric_df layout
    if (metric %in% c("EBSAC", "EBP_AUC")) {
      metric_df <- metric_df %>%
        pivot_wider(
          id_cols = c(cell_types, pair),
          names_from = data_type,
          values_from = metric
        )
    }
    else {
      metric_df <- metric_df %>%
        pivot_wider(
          id_cols = c(reference, target, pair),
          names_from = data_type,
          values_from = metric
        )  
    }
    metric_df <- data.frame(metric_df)
    metric_df$metric <- metric
    plot_df <- rbind(plot_df, metric_df[ , c("real", "sim", "metric", "pair")])
  }
  plot_df$percentage_difference <- (plot_df$sim - plot_df$real) / plot_df$real * 100
  
  fig <- ggplot(plot_df, aes(metric, percentage_difference)) +
    geom_boxplot() +
    coord_cartesian(ylim = c(-1000, 1000))
  
  methods::show(fig)
}

plot_sim_vs_real_scatterplots <- function(metric_df_list) {
  
  plot_df <- data.frame()
  for (metric in metrics) {
    metric_df <- metric_df_list[[metric]]
    
    # Add pair column
    if (metric %in% c("EBSAC", "EBP_AUC")) {
      # For EBSAC and EBP_AUC, assume pair is the same as cell_types for consistency
      metric_df$pair <- gsub(',', '/', metric_df$cell_types)
    }
    else if (metric %in% c("ANE_AUC")) {
      # For ANE_AUC, assume pair is the same as target_cell_type for consistency (as target is of form A,B already)
      metric_df$pair <- gsub(',', '/', metric_df$target)
    }
    else {
      # Add reference-target column
      metric_df$pair <- paste(metric_df$reference, metric_df$target, sep = "/")
    }
    
    # Update metric_df layout
    if (metric %in% c("EBSAC", "EBP_AUC")) {
      metric_df <- metric_df %>%
        pivot_wider(
          id_cols = c(cell_types, pair),
          names_from = data_type,
          values_from = metric
        )
    }
    else {
      metric_df <- metric_df %>%
        pivot_wider(
          id_cols = c(reference, target, pair),
          names_from = data_type,
          values_from = metric
        )  
    }
    metric_df <- data.frame(metric_df)
    metric_df$metric <- metric
    plot_df <- rbind(plot_df, metric_df[ , c("real", "sim", "metric", "pair")])
  }
  
  cor_df <- plot_df %>%
    group_by(metric) %>%
    filter(is.finite(real), is.finite(sim)) %>%
    summarise(
      r = cor(real, sim),
      x = Inf,
      y = -Inf,
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("r = %.2f", r))
  
  print(cor_df)
  
  fig <- ggplot(plot_df, aes(real, sim)) +
    geom_point() +
    geom_abline(intercept = 0, slope = 1,
                linetype = "dashed", color = "red") +
    facet_wrap(~ metric, scales = "free") +
    geom_text(
      data = cor_df,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      hjust = 1.1,
      vjust = -0.5
    )
  
  methods::show(fig)
}

### 1. Download, simulate and analyse mouse hypothalamus ----

# Original
setwd("/home/dle/R/data3D/merfish_squidpy")
mouse_hypothalamus_real_df <- read.csv("merfish_squidpy_df.csv")

mouse_hypothalamus_real_df$Cell.X.Position <- mouse_hypothalamus_real_df$Cell.X.Position * 1.8
mouse_hypothalamus_real_df$Cell.Y.Position <- mouse_hypothalamus_real_df$Cell.Y.Position * 1.8
mouse_hypothalamus_real_df$Cell.Z.Position <- ((as.integer(mouse_hypothalamus_real_df$Cell.Z.Position) + 29) / 100)

plot_cells3D(mouse_hypothalamus_real_df)

# using spaSim-3D
mouse_hypothalamus_md <- spe_metadata_background_template("random")
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "network", mouse_hypothalamus_md)
mouse_hypothalamus_md <- spe_metadata_cluster_template("regular", "ellipsoid", mouse_hypothalamus_md)


mouse_hypothalamus_md$background$n_cells <- 70000
mouse_hypothalamus_md$background$length <- 100
mouse_hypothalamus_md$background$width <- 100
mouse_hypothalamus_md$background$height <- 50
mouse_hypothalamus_md$background$minimum_distance_between_cells <- 0
mouse_hypothalamus_md$background$cell_types <- 
  c("Ambiguous", "Astrocyte", "Endothelial", 
    "Ependymal", "Excitatory", "Inhibitory")
mouse_hypothalamus_md$background$cell_proportions <-
  c(0.125, 0.125, 0,
    0, 0.25, 0.5)

mouse_hypothalamus_md$cluster_1$cluster_cell_types <- "Ependymal"
mouse_hypothalamus_md$cluster_1$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_1$radius <- 3
mouse_hypothalamus_md$cluster_1$start_loc <- c(10, 50, 47)
mouse_hypothalamus_md$cluster_1$end_loc <- c(100, 50, 47)

mouse_hypothalamus_md$cluster_2$cluster_cell_types <- "Ependymal"
mouse_hypothalamus_md$cluster_2$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_2$radius <- 3
mouse_hypothalamus_md$cluster_2$start_loc <- c(10, 50, 44)
mouse_hypothalamus_md$cluster_2$end_loc <- c(90, 50, 44)

mouse_hypothalamus_md$cluster_3$cluster_cell_types <- "Ependymal"
mouse_hypothalamus_md$cluster_3$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_3$radius <- 3
mouse_hypothalamus_md$cluster_3$start_loc <- c(10, 50, 41)
mouse_hypothalamus_md$cluster_3$end_loc <- c(90, 50, 41)

mouse_hypothalamus_md$cluster_4$cluster_cell_types <- "Ependymal"
mouse_hypothalamus_md$cluster_4$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_4$radius <- 3
mouse_hypothalamus_md$cluster_4$start_loc <- c(10, 50, 38)
mouse_hypothalamus_md$cluster_4$end_loc <- c(100, 50, 38)

mouse_hypothalamus_md$cluster_5$cluster_cell_types <- "Ependymal"
mouse_hypothalamus_md$cluster_5$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_5$radius <- 3
mouse_hypothalamus_md$cluster_5$start_loc <- c(10, 50, 35)
mouse_hypothalamus_md$cluster_5$end_loc <- c(90, 50, 35)

mouse_hypothalamus_md$cluster_6$cluster_cell_types <- "Ependymal"
mouse_hypothalamus_md$cluster_6$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_6$radius <- 3
mouse_hypothalamus_md$cluster_6$start_loc <- c(10, 50, 32)
mouse_hypothalamus_md$cluster_6$end_loc <- c(90, 50, 32)


mouse_hypothalamus_md$cluster_7$cluster_cell_types <- "Endothelial"
mouse_hypothalamus_md$cluster_7$cluster_cell_proportions <- 1
mouse_hypothalamus_md$cluster_7$n_edges <- 30
mouse_hypothalamus_md$cluster_7$width <- 6
mouse_hypothalamus_md$cluster_7$centre_loc <- c(80, 50, 0)
mouse_hypothalamus_md$cluster_7$radius <- 40

mouse_hypothalamus_md$cluster_8$cluster_cell_types <- 
  c("Ambiguous", "Astrocyte", "Endothelial", 
    "Ependymal", "Excitatory", "Inhibitory")
mouse_hypothalamus_md$cluster_8$cluster_cell_proportions <-
  c(0.125, 0, 0,
    0, 0.75, 0.125)

mouse_hypothalamus_md$cluster_8$radii <- c(20, 30, 20)
mouse_hypothalamus_md$cluster_8$centre_loc <- c(0, 50, 40)
mouse_hypothalamus_md$cluster_8$axes_rotation <- c(0, 0, 0)

mouse_hypothalamus_sim_spe <- simulate_spe_metadata3D(mouse_hypothalamus_md, plot_image = F)

# Update coords to match real data
SpatialExperiment::spatialCoords(mouse_hypothalamus_sim_spe)[ , "Cell.X.Position"] <- SpatialExperiment::spatialCoords(mouse_hypothalamus_sim_spe)[ , "Cell.X.Position"] * 1.8 / 100
SpatialExperiment::spatialCoords(mouse_hypothalamus_sim_spe)[ , "Cell.Y.Position"] <- SpatialExperiment::spatialCoords(mouse_hypothalamus_sim_spe)[ , "Cell.Y.Position"] * 1.8 / 100
SpatialExperiment::spatialCoords(mouse_hypothalamus_sim_spe)[ , "Cell.Z.Position"] <- SpatialExperiment::spatialCoords(mouse_hypothalamus_sim_spe)[ , "Cell.Z.Position"] / 100

mouse_hypothalamus_sim_df <- convert_spe_to_df(mouse_hypothalamus_sim_spe, feature_colname = "Cell.Type")
rm(mouse_hypothalamus_sim_spe)

plot_cells3D(mouse_hypothalamus_sim_df)


# Analysis
mouse_hypothalamus_real_df$Cell.Type[mouse_hypothalamus_real_df$Cell.Type %in% c("Endothelial 2")] <- "Endothelial"
mouse_hypothalamus_cell_types <- intersect(mouse_hypothalamus_real_df$Cell.Type, mouse_hypothalamus_sim_df$Cell.Type)

mouse_hypothalamus_metric_df_list <- 
  analyse_3D_data_real_and_sim(
    data3D_real_df = mouse_hypothalamus_real_df,
    data3D_sim_df = mouse_hypothalamus_sim_df,
    cell_types = mouse_hypothalamus_cell_types,
    radii = seq(0.2, 1, 0.1),
    n_splits = 10,
    thresholds = seq(0.01, 1, 0.01)
  )

saveRDS(mouse_hypothalamus_metric_df_list, "~/R/non_interactive_slurm/mouse_hypothalamus_metric_df_list")
mouse_hypothalamus_metric_df_list <- readRDS("~/R/non_interactive_slurm/mouse_hypothalamus_metric_df_list")

metrics <- c("AMD", "MS_AUC", "NMS_AUC", "CK_AUC", "CL_AUC", "CG_AUC", "FCO_AUC", "ANC_AUC", "ANE_AUC", "ACIN_AUC",
             "PBSAC", "PBP_AUC", "EBSAC", "EBP_AUC")

plot_sim_vs_real_scatterplots(mouse_hypothalamus_metric_df_list)
plot_percentage_difference_vs_metric_boxplots(mouse_hypothalamus_metric_df_list)


### 2. Download and simulate Drosphilia Egg (E16_18h) ----
# Original
setwd("/home/dle/R/data3D/stomics_fly")
drosphilia_egg_real_df <- read.csv("E16-18h_df.csv")
drosphilia_egg_real_df$Cell.X.Position <- drosphilia_egg_real_df$Cell.X.Position * 10 + 265
drosphilia_egg_real_df$Cell.Y.Position <- drosphilia_egg_real_df$Cell.Y.Position * 10 + 160
drosphilia_egg_real_df$Cell.Z.Position <- drosphilia_egg_real_df$Cell.Z.Position * 10


plot_cells3D(drosphilia_egg_real_df, 
             feature_colname = "Cell.Type",
             plot_cell_types = 
               c("salivary gland", "epidermis", "CNS", "carcass", "fat body",
                 "muscle", "trachea", "midgut", "hemolymph", "foregut"),
             plot_colours = c(
               "#33135b",
               "#73ec81",
               "#9437a8",
               "#b8db50",
               "#0062c5",
               "#f77e3b",
               "#48bbff",
               "#bb0036",
               "#4deeac",
               "#770026"
             ))


# using spasim_3D
egg_md <- spe_metadata_background_template("ordered")
egg_md <- spe_metadata_cluster_template("double ring", "ellipsoid", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "sphere", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "sphere", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "sphere", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "ellipsoid", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "ellipsoid", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "ellipsoid", egg_md)
egg_md <- spe_metadata_cluster_template("regular", "sphere", egg_md)

egg_md$background$n_cells <- 15000
egg_md$background$length <- 100
egg_md$background$width <- 70
egg_md$background$height <- 40
egg_md$background$jitter_proportion <- 0.1
egg_md$background$cell_types <- 
  c("salivary gland", "epidermis", "CNS", "carcass", "fat body",
    "muscle", "trachea", "midgut", "hemolymph", "foregut",
    "other")
egg_md$background$cell_proportions <-
  c(0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    1)

egg_md$cluster_1$cluster_cell_types <- "midgut"
egg_md$cluster_1$cluster_cell_proportions <- 1
egg_md$cluster_1$centre_loc <- c(50, 50, 25)
egg_md$cluster_1$radii <- c(34, 14, 8)
egg_md$cluster_1$axes_rotation <- c(0, 0, 0)
egg_md$cluster_1$inner_ring_cell_types <- "fat body"
egg_md$cluster_1$inner_ring_cell_proportions <- 1
egg_md$cluster_1$inner_ring_width <- 4
egg_md$cluster_1$outer_ring_cell_types <- c("epidermis", "carcass", "muscle")
egg_md$cluster_1$outer_ring_cell_proportions <- c(0.8, 0.1, 0.1)
egg_md$cluster_1$outer_ring_width <- 4

egg_md$cluster_2$cluster_cell_types <- "muscle"
egg_md$cluster_2$cluster_cell_proportions <- 1
egg_md$cluster_2$radius <- 14
egg_md$cluster_2$centre_loc <- c(30, 50, 25)

egg_md$cluster_3$cluster_cell_types <- "salivary gland"
egg_md$cluster_3$cluster_cell_proportions <- 1
egg_md$cluster_3$radius <- 10
egg_md$cluster_3$centre_loc <- c(30, 60, 25)

egg_md$cluster_4$cluster_cell_types <- "midgut"
egg_md$cluster_4$cluster_cell_proportions <- 1
egg_md$cluster_4$radius <- 8
egg_md$cluster_4$centre_loc <- c(70, 50, 40)

egg_md$cluster_5$cluster_cell_types <- "carcass"
egg_md$cluster_5$cluster_cell_proportions <- 1
egg_md$cluster_5$centre_loc <- c(50, 65, 25)
egg_md$cluster_5$radii <- c(32, 5, 8)
egg_md$cluster_5$axes_rotation <- c(0, 0, 0)

egg_md$cluster_6$cluster_cell_types <- "carcass"
egg_md$cluster_6$cluster_cell_proportions <- 1
egg_md$cluster_6$centre_loc <- c(50, 35, 25)
egg_md$cluster_6$radii <- c(32, 5, 8)
egg_md$cluster_6$axes_rotation <- c(0, 0, 0)

egg_md$cluster_7$cluster_cell_types <- c("trachea")
egg_md$cluster_7$cluster_cell_proportions <- c(1)
egg_md$cluster_7$centre_loc <- c(75, 60, 32)
egg_md$cluster_7$radii <- c(5, 12, 6)
egg_md$cluster_7$axes_rotation <- c(45, 0, 0)

egg_md$cluster_8$cluster_cell_types <- "foregut"
egg_md$cluster_8$cluster_cell_proportions <- 1
egg_md$cluster_8$radius <- 6
egg_md$cluster_8$centre_loc <- c(80, 50, 32)

drosphilia_egg_sim_spe <- simulate_spe_metadata3D(egg_md, plot_image = F)

# Update coords to match real data
SpatialExperiment::spatialCoords(drosphilia_egg_sim_spe)[ , "Cell.X.Position"] <- SpatialExperiment::spatialCoords(drosphilia_egg_sim_spe)[ , "Cell.X.Position"] * 5
SpatialExperiment::spatialCoords(drosphilia_egg_sim_spe)[ , "Cell.Y.Position"] <- SpatialExperiment::spatialCoords(drosphilia_egg_sim_spe)[ , "Cell.Y.Position"] * 4.5
SpatialExperiment::spatialCoords(drosphilia_egg_sim_spe)[ , "Cell.Z.Position"] <- SpatialExperiment::spatialCoords(drosphilia_egg_sim_spe)[ , "Cell.Z.Position"] * 2

drosphilia_egg_sim_df <- convert_spe_to_df(drosphilia_egg_sim_spe, feature_colname = "Cell.Type")

plot_cells3D(drosphilia_egg_sim_df, 
             feature_colname = "Cell.Type",
             plot_cell_types = 
               c("salivary gland", "epidermis", "CNS", "carcass", "fat body",
                 "muscle", "trachea", "midgut", "hemolymph", "foregut"),
             plot_colours = c(
               "#33135b",
               "#73ec81",
               "#9437a8",
               "#b8db50",
               "#0062c5",
               "#f77e3b",
               "#48bbff",
               "#bb0036",
               "#4deeac",
               "#770026"
             ))


# Analysis
drosphilia_egg_cell_types <- intersect(unique(drosphilia_egg_real_df$Cell.Type), 
                                       unique(drosphilia_egg_sim_df$Cell.Type))

drosphilia_egg_metric_df_list <- 
  analyse_3D_data_real_and_sim(
    data3D_real_df = drosphilia_egg_real_df,
    data3D_sim_df = drosphilia_egg_sim_df,
    cell_types = drosphilia_egg_cell_types,
    radii = seq(20, 100, 10),
    n_splits = 10,
    thresholds = seq(0.01, 1, 0.01)
  )


saveRDS(drosphilia_egg_metric_df_list, "~/R/non_interactive_slurm/drosphilia_egg_metric_df_list.RDS")
drosphilia_egg_metric_df_list <- readRDS("~/R/non_interactive_slurm/drosphilia_egg_metric_df_list.RDS")

metrics <- c("AMD", "MS_AUC", "NMS_AUC", "CK_AUC", "CL_AUC", "CG_AUC", "FCO_AUC", "ANC_AUC", "ANE_AUC", "ACIN_AUC",
             "PBSAC", "PBP_AUC", "EBSAC", "EBP_AUC")

plot_sim_vs_real_scatterplots(drosphilia_egg_metric_df_list)
plot_percentage_difference_vs_metric_boxplots(drosphilia_egg_metric_df_list)


### 3. Download and simulate Mouse embryo (E11.5h) ----
# Original
setwd("/home/dle/R/data3D/spateo")
mouse_embryo_real_df <- read.csv("mouse_E11.5_embryo.csv")
mouse_embryo_real_df$Cell.Type[mouse_embryo_real_df$Cell.Type == ""] <- "Blank"
mouse_embryo_cells <- names(sort(table(mouse_embryo_real_df$Cell.Type), decreasing = TRUE))[1:12]

mouse_embryo_real_df$Cell.X.Position <- mouse_embryo_real_df$Cell.X.Position - 580
mouse_embryo_real_df$Cell.Y.Position <- mouse_embryo_real_df$Cell.Y.Position - 38
mouse_embryo_real_df$Cell.Z.Position <- mouse_embryo_real_df$Cell.Z.Position - 305

plot_cells3D(mouse_embryo_real_df[sample.int(nrow(mouse_embryo_real_df), size = 10000, replace = TRUE), ], 
             feature_colname = "Cell.Type",
             plot_cell_types = mouse_embryo_cells,
             plot_colours = c(
               "#33135b",
               "#73ec81",
               "#9437a8",
               "#b8db50",
               "#0062c5",
               "#f77e3b",
               "#48bbff",
               "#bb0036",
               "#4deeac",
               "#770026",
               "#007128",
               "#d99dff"
             ))


# using spaSim-3D
mouse_md <- spe_metadata_background_template("random")
mouse_md <- spe_metadata_cluster_template("regular", "sphere", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "ellipsoid", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "ellipsoid", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "sphere", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "sphere", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "ellipsoid", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "ellipsoid", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_md)
mouse_md <- spe_metadata_cluster_template("regular", "cylinder", mouse_md)


mouse_md$background$n_cells <- 7000000
mouse_md$background$length <- 100
mouse_md$background$width <- 100
mouse_md$background$height <- 50
mouse_md$background$minimum_distance_between_cells <- 0
mouse_md$background$cell_types <- "other"
mouse_md$background$cell_proportions <- 1

mouse_md$cluster_1$cluster_cell_types <- c("Glutamatergic neurons", "Cranial mesenchyme", "Cranial mesoderm")
mouse_md$cluster_1$cluster_cell_proportions <- c(0.3, 0.4, 0.3)
mouse_md$cluster_1$radius <- 25
mouse_md$cluster_1$centre_loc <- c(25, 25, 25)

mouse_md$cluster_2$cluster_cell_types <- c("Sclerotome", "Fibroblasts", "Glutamatergic neurons", "Lateral plate and intermediate mesoderm")
mouse_md$cluster_2$cluster_cell_proportions <- c(0.4, 0.3, 0.2, 0.1)
mouse_md$cluster_2$centre_loc <- c(60, 45, 25)
mouse_md$cluster_2$radii <- c(45, 20, 20)
mouse_md$cluster_2$axes_rotation <- c(-10, 0, 0)

mouse_md$cluster_3$cluster_cell_types <- c("Sclerotome", "Fibroblasts", "Glutamatergic neurons", "Lateral plate and intermediate mesoderm")
mouse_md$cluster_3$cluster_cell_proportions <- c(0.6, 0.20, 0.15, 0.05)
mouse_md$cluster_3$centre_loc <- c(80, 20, 25)
mouse_md$cluster_3$radii <- c(25, 15, 20)
mouse_md$cluster_3$axes_rotation <- c(38, 0, 0)

mouse_md$cluster_4$cluster_cell_types <- c("Limb progenitors and lateral plate mesenchyme")
mouse_md$cluster_4$cluster_cell_proportions <- c(1)
mouse_md$cluster_4$radius <- 9
mouse_md$cluster_4$centre_loc <- c(60, 45, 40)

mouse_md$cluster_5$cluster_cell_types <- c("Limb progenitors and lateral plate mesenchyme")
mouse_md$cluster_5$cluster_cell_proportions <- c(1)
mouse_md$cluster_5$radius <- 10
mouse_md$cluster_5$centre_loc <- c(75, 15, 40)

mouse_md$cluster_6$cluster_cell_types <- c("Facial mesenchyme")
mouse_md$cluster_6$cluster_cell_proportions <- c(1)
mouse_md$cluster_6$centre_loc <- c(35, 25, 30)
mouse_md$cluster_6$radii <- c(10, 18, 15)
mouse_md$cluster_6$axes_rotation <- c(0, 0, 0)

mouse_md$cluster_7$cluster_cell_types <- c("Telencephalon neuroectoderm")
mouse_md$cluster_7$cluster_cell_proportions <- c(1)
mouse_md$cluster_7$centre_loc <- c(25, 10, 25)
mouse_md$cluster_7$radii <- c(18, 10, 15)
mouse_md$cluster_7$axes_rotation <- c(-60, 0, 0)

mouse_md$cluster_8$cluster_cell_types <- c("Spinal cord neuroectoderm")
mouse_md$cluster_8$cluster_cell_proportions <- c(1)
mouse_md$cluster_8$radius <- 5
mouse_md$cluster_8$start_loc <- c(20, 60, 25)
mouse_md$cluster_8$end_loc <- c(65, 64, 25)


mouse_md$cluster_9$cluster_cell_types <- c("Spinal cord neuroectoderm")
mouse_md$cluster_9$cluster_cell_proportions <- c(1)
mouse_md$cluster_9$radius <- 5
mouse_md$cluster_9$start_loc <- c(65, 64, 25)
mouse_md$cluster_9$end_loc <- c(100, 42, 25)

mouse_md$cluster_10$cluster_cell_types <- c("Spinal cord neuroectoderm")
mouse_md$cluster_10$cluster_cell_proportions <- c(1)
mouse_md$cluster_10$radius <- 5
mouse_md$cluster_10$start_loc <- c(100, 40, 25)
mouse_md$cluster_10$end_loc <- c(100, 25, 25)

mouse_embryo_sim_spe <- simulate_spe_metadata3D(mouse_md, plot_image = F)
mouse_embryo_sim_spe <- mouse_embryo_sim_spe[ , mouse_embryo_sim_spe$Cell.Type != "other"]

SpatialExperiment::spatialCoords(mouse_embryo_sim_spe)[ , "Cell.X.Position"] <- SpatialExperiment::spatialCoords(mouse_embryo_sim_spe)[ , "Cell.X.Position"] * 13
SpatialExperiment::spatialCoords(mouse_embryo_sim_spe)[ , "Cell.Y.Position"] <- SpatialExperiment::spatialCoords(mouse_embryo_sim_spe)[ , "Cell.Y.Position"] * 16
SpatialExperiment::spatialCoords(mouse_embryo_sim_spe)[ , "Cell.Z.Position"] <- SpatialExperiment::spatialCoords(mouse_embryo_sim_spe)[ , "Cell.Z.Position"] * 10

mouse_embryo_sim_df <- convert_spe_to_df(mouse_embryo_sim_spe, feature_colname = "Cell.Type")
rm(mouse_embryo_sim_spe)

plot_cells3D(mouse_embryo_sim_df[sample.int(nrow(mouse_embryo_sim_df), size = 10000, replace = TRUE), ],
             feature_colname = "Cell.Type",
             plot_cell_types = mouse_embryo_cells,
             plot_colours = c(
               "#33135b",
               "#73ec81",
               "#9437a8",
               "#b8db50",
               "#0062c5",
               "#f77e3b",
               "#48bbff",
               "#bb0036",
               "#4deeac",
               "#770026",
               "#007128",
               "#d99dff"
             ))


# Analysis
mouse_embryo_cell_types <- c("Spinal cord neuroectoderm",
                             "Telencephalon neuroectoderm",
                             "Fibroblasts",
                             "Lateral plate and intermediate mesoderm",
                             "Limb progenitors and lateral plate mesenchyme",
                             "Cranial mesenchyme",
                             "Facial mesenchyme")

rm(mouse_embryo_real_df)


mouse_embryo_sim_metric_df_list <- 
  analyse_3D_data(
    data = mouse_embryo_sim_df,
    cell_types = mouse_embryo_cell_types,
    radii = seq(20, 200, 10),
    n_splits = 10,
    thresholds = seq(0.01, 1, 0.01)
  )

rm(mouse_embryo_sim_df)


saveRDS(mouse_embryo_sim_metric_df_list, "~/R/non_interactive_slurm/mouse_embryo_sim_metric_df_list.RDS")

setwd("/home/dle/R/data3D/spateo")
mouse_embryo_real_df <- read.csv("mouse_E11.5_embryo.csv")
mouse_embryo_real_df$Cell.Type[mouse_embryo_real_df$Cell.Type == ""] <- "Blank"
mouse_embryo_cells <- names(sort(table(mouse_embryo_real_df$Cell.Type), decreasing = TRUE))[1:12]

mouse_embryo_real_df$Cell.X.Position <- mouse_embryo_real_df$Cell.X.Position - 580
mouse_embryo_real_df$Cell.Y.Position <- mouse_embryo_real_df$Cell.Y.Position - 38
mouse_embryo_real_df$Cell.Z.Position <- mouse_embryo_real_df$Cell.Z.Position - 305

mouse_embryo_real_metric_df_list <- 
  analyse_3D_data(
    data = mouse_embryo_real_df,
    cell_types = mouse_embryo_cell_types,
    radii = seq(20, 200, 10),
    n_splits = 10,
    thresholds = seq(0.01, 1, 0.01)
  )


saveRDS(mouse_embryo_real_metric_df_list, "~/R/non_interactive_slurm/mouse_embryo_real_metric_df_list.RDS")


# Combine real and sim mouse embryo metric df lists


### 4. Analysis combining all 3 datasets ----
mouse_hypothalamus_metric_df_list <- readRDS("~/R/non_interactive_slurm/mouse_hypothalamus_metric_df_list")
drosphilia_egg_metric_df_list <- readRDS("~/R/non_interactive_slurm/drosphilia_egg_metric_df_list.RDS")
mouse_embryo_metric_df_list <- readRDS("~/R/non_interactive_slurm/mouse_embryo_metric_df_list.RDS")


metric_df_lists <- list(
  "mouse_hypothalamus" = mouse_hypothalamus_metric_df_list,
  "drosphilia_egg" = drosphilia_egg_metric_df_list,
  "mouse_embryo" = mouse_embryo_metric_df_list
)

metrics <- c("AMD",
             "ANC_AUC", "ACIN_AUC", "ANE_AUC",
             "MS_AUC", "NMS_AUC",
             "CK_AUC", "CL_AUC", "CG_AUC",
             "FCO_AUC",
             "PBP_AUC", "EBP_AUC", "PBSAC", "EBSAC")

plot_df <- data.frame()
for (metric in metrics) {
  
  metric_df <- data.frame()
  
  for (dataset_name in names(metric_df_lists)) {
    
    metric_df_list <- metric_df_lists[[dataset_name]]
    
    metric_df_temp <- metric_df_list[[metric]]
    metric_df_temp$dataset <- dataset_name
    
    metric_df <- rbind(metric_df, metric_df_temp)
  }
  
  # Add pair column
  if (metric %in% c("EBSAC", "EBP_AUC")) {
    # For EBSAC and EBP_AUC, assume pair is the same as cell_types for consistency
    metric_df$pair <- gsub(',', '/', metric_df$cell_types)
  }
  else if (metric %in% c("ANE_AUC")) {
    # For ANE_AUC, assume pair is the same as target_cell_type for consistency (as target is of form A,B already)
    metric_df$pair <- gsub(',', '/', metric_df$target)
  }
  else {
    # Add reference-target column
    metric_df$pair <- paste(metric_df$reference, metric_df$target, sep = "/")
  }
  
  # Update metric_df layout
  if (metric %in% c("EBSAC", "EBP_AUC")) {
    metric_df <- metric_df %>%
      pivot_wider(
        id_cols = c(cell_types, pair, dataset),
        names_from = data_type,
        values_from = metric
      )
  }
  else {
    metric_df <- metric_df %>%
      pivot_wider(
        id_cols = c(reference, target, pair, dataset),
        names_from = data_type,
        values_from = metric
      )  
  }
  metric_df <- data.frame(metric_df)
  metric_df$metric <- metric
  metric_df$dataset <- as.character(metric_df$dataset)
  plot_df <- rbind(plot_df, metric_df[ , c("real", "sim", "metric", "pair", "dataset")])
}

cor_df <- plot_df %>%
  group_by(metric, dataset) %>%
  filter(is.finite(real), is.finite(sim)) %>%
  summarise(
    r = cor(real, sim, method = "pearson"),
    x = Inf,
    y = -Inf,
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("r = %.2f", r))

print(cor_df)


library(ggh4x)

dataset_naming <- c(
  "drosphilia_egg" = "Drosphilla egg",
  "mouse_hypothalamus" = "Mouse hypothalamus",
  "mouse_embryo" = "Mouse embryo"
)
metric_naming <- c(
  "AMD" = "AMD",
  "MS_AUC" = "MS",
  "NMS_AUC" = "NMS",
  "CK_AUC" = "CK",
  "CL_AUC"= "CL",
  "CG_AUC" = "CG",
  "FCO_AUC" = "FCO",
  "ANC_AUC" = "ANC",
  "ANE_AUC" = "ANE",
  "ACIN_AUC" = "ACIN",
  "PBSAC" = "PBSAC",
  "PBP_AUC" = "PBP",
  "EBSAC" = "EBSAC",
  "EBP_AUC" = "EBP"
)

plot_df$dataset <- factor(
  plot_df$dataset,
  levels = c("mouse_hypothalamus", "drosphilia_egg", "mouse_embryo")
)

cor_df$dataset <- factor(
  cor_df$dataset,
  levels = c("mouse_hypothalamus", "drosphilia_egg", "mouse_embryo")
)

plot_df$metric <- factor(
  plot_df$metric,
  levels = metrics
)

cor_df$metric <- factor(
  cor_df$metric,
  levels = metrics
)


fig <- ggplot(plot_df, aes(real, sim)) +
  geom_point() +
  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed", color = "red"
  ) +
  facet_grid2(
    metric ~ dataset,
    scales = "free",
    independent = "all",
    labeller = labeller(
      dataset = dataset_naming,
      metric = metric_naming
    )
  ) +
  geom_text(
    data = cor_df,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 1.1,
    vjust = -0.5
  ) +
  theme_minimal() +
  labs(x = "Real tissue data", y = "Simulated tissue data")

methods::show(fig)


setwd("~/R/reproduce_all_code_plots")
pdf("real_vs_simulated_tissue_analysis.pdf", width = 7, height = 20)
print(fig)
dev.off()
