# ==============================================================================
# File: functions/Lisa_sem_graph_v5_portrait_fxn.R
# Purpose: Portrait-proportioned SEM layout with vertical left-margin prey stack
# ==============================================================================
library(tidyverse)
library(lavaan)
library(tidySEM)
library(ggplot2)

build_master_layout_13 <- function(
    preyNCC_node   = "preyNCC",
    predNCC_node   = "predNCC",
    preyAK_node    = "preyAK",
    predAK_node    = "predAK",
    growth_node    = "X06_DFA_IGF_mu_smoltyr",
    abundance_node = "X07_cpue_IntSprJunHW_smoltyr",
    sar_node       = "X16_DFA_sar_UCsprCh_smoltyr",
    preyNCC_ind    = character(0),
    predNCC_ind    = character(0),
    preyAK_ind     = character(0),
    predAK_ind     = character(0)
) {
  # 10 rows x 9 cols portrait grid
  mat <- matrix("", nrow = 10, ncol = 9)
  
  # Locked 7-node structural core (shifted right to clear col 1 prey stack)
  mat[4, 3] <- preyNCC_node
  mat[3, 7] <- predNCC_node
  mat[5, 4] <- growth_node
  mat[5, 6] <- abundance_node
  mat[6, 5] <- sar_node
  mat[9, 4] <- preyAK_node   # Pink Salmon in M3 sits cleanly below & right of col 1
  mat[9, 7] <- predAK_node
  
  # Vertical left-margin stack for preyNCC indicators (Rows 1..7, Col 1)
  if (length(preyNCC_ind) > 0) {
    mat[seq_along(preyNCC_ind), 1] <- preyNCC_ind
  }
  
  # Top-right horizontal wing for predNCC indicators (Row 1, Cols 8..5)
  if (length(predNCC_ind) > 0) {
    mat[1, 9 - seq_along(predNCC_ind)] <- predNCC_ind
  }
  
  # Bottom-left wing for preyAK indicators if present (Row 10, Cols 2..5)
  if (length(preyAK_ind) > 0) {
    mat[10, seq_along(preyAK_ind) + 1] <- preyAK_ind
  }
  
  # Bottom-right horizontal wing for predAK indicators (Row 10, Cols 9..5)
  if (length(predAK_ind) > 0) {
    mat[10, 9 - seq_along(predAK_ind) + 1] <- predAK_ind
  }
  
  mat
}

Lisa_sem_graph_v5_portrait_fxn <- function(
    fit,
    layout,
    node_labels       = NULL,
    title             = NULL,
    r2_nodes          = c("X06_DFA_IGF_mu_smoltyr", "X07_cpue_IntSprJunHW_smoltyr", "X16_DFA_sar_UCsprCh_smoltyr"),
    growth_node       = "X06_DFA_IGF_mu_smoltyr",
    sar_node          = "X16_DFA_sar_UCsprCh_smoltyr",
    rect_width        = 1.55,
    rect_height       = 0.85,
    ellipses_width    = 2.15,
    ellipses_height   = 1.05,
    p_threshold       = 0.05,
    p_threshold2      = 0.1,
    font_family       = "serif",
    fill_c            = "grey96",
    save              = FALSE,
    savename          = "sem_plot.png",
    export_table_path = NULL,
    display           = TRUE,
    width             = 10.5,
    height            = 13.0,
    dpi               = 600
) {
  # 1. Build base graph
  g <- do.call(
    tidySEM::prepare_graph,
    list(
      model           = fit,
      layout          = layout,
      intercepts      = FALSE,
      rect_width      = rect_width,
      rect_height     = rect_height,
      ellipses_width  = ellipses_width,
      ellipses_height = ellipses_height
    )
  )
  
  # 2. Apply node labels + R²
  g$nodes$label <- g$nodes$name
  if (!is.null(node_labels)) {
    matches <- match(g$nodes$label, names(node_labels))
    g$nodes$label[!is.na(matches)] <- node_labels[matches[!is.na(matches)]]
  }
  
  if (!is.null(r2_nodes) && length(r2_nodes) > 0) {
    rsq <- tryCatch(inspect(fit, "r2"), error = function(e) NULL)
    if (!is.null(rsq)) {
      rsq_vals <- unlist(rsq[names(rsq) %in% r2_nodes])
      rsq_sub  <- setNames(sprintf("%.2f", rsq_vals), names(rsq_vals))
      r2_idx   <- match(names(rsq_sub), g$nodes$name)
      valid    <- !is.na(r2_idx)
      g$nodes$label[r2_idx[valid]] <- paste0(
        g$nodes$label[r2_idx[valid]], "\nR² = ", rsq_sub[valid]
      )
    }
  }
  
  g$nodes$label_family <- font_family
  g$nodes$fill         <- fill_c
  g$nodes$label_fill   <- "transparent"
  
  # 3. Remove self-variance circles & match standardized estimates
  g$edges <- g$edges[g$edges$from != g$edges$to, ]
  
  pe <- parameterEstimates(fit, standardized = TRUE, ci = TRUE)
  pe_sub <- pe[pe$op %in% c("~", "=~", "~~") & pe$lhs != pe$rhs, ]
  pe_sub$from_match <- ifelse(pe_sub$op == "~", pe_sub$rhs, pe_sub$lhs)
  pe_sub$to_match   <- ifelse(pe_sub$op == "~", pe_sub$lhs, pe_sub$rhs)
  
  edge_key <- paste(g$edges$from, g$edges$op, g$edges$to)
  pe_key1  <- paste(pe_sub$from_match, pe_sub$op, pe_sub$to_match)
  pe_key2  <- paste(pe_sub$to_match, pe_sub$op, pe_sub$from_match)
  
  m_idx <- match(edge_key, pe_key1)
  m_idx[is.na(m_idx)] <- match(edge_key[is.na(m_idx)], pe_key2)
  
  g$edges$std.all  <- pe_sub$std.all[m_idx]
  g$edges$pvalue   <- pe_sub$pvalue[m_idx]
  g$edges$linetype <- ifelse(
    !is.na(g$edges$pvalue) & g$edges$pvalue < p_threshold,  "solid",
    ifelse(!is.na(g$edges$pvalue) & g$edges$pvalue < p_threshold2, "dashed", "dotted")
  )
  g$edges$label        <- ifelse(is.na(g$edges$std.all), "", sprintf("%.2f", g$edges$std.all))
  g$edges$label_family <- font_family
  
  # 4. Route factor loadings: horizontal for left-column stack, vertical for top/bottom wings
  node_x     <- setNames(g$nodes$x, g$nodes$name)
  node_y     <- setNames(g$nodes$y, g$nodes$name)
  is_loading <- g$edges$op == "=~"
  from_x     <- node_x[g$edges$from]
  to_x       <- node_x[g$edges$to]
  from_y     <- node_y[g$edges$from]
  to_y       <- node_y[g$edges$to]
  
  # Ensure curvature column exists in g$edges
  if (!"curvature" %in% names(g$edges)) g$edges$curvature <- NA_real_
  
  # A. Left-margin vertical prey stack: exit left of preyNCC -> enter right of indicator boxes
  is_left_wing <- is_loading & (to_x < from_x - 1.5)
  g$edges$connect_from[is_left_wing] <- "left"
  g$edges$connect_to[is_left_wing]   <- "right"
  g$edges$curvature[is_left_wing]    <- 0
  
  # B. Top wing (NCC Fish Predators) & Bottom wing (AK Predators): all exit mid-top / mid-bottom
  is_vert_wing <- is_loading & !is_left_wing
  g$edges$connect_from[is_vert_wing & to_y > from_y] <- "top"
  g$edges$connect_to[is_vert_wing & to_y > from_y]   <- "bottom"
  g$edges$connect_from[is_vert_wing & to_y < from_y] <- "bottom"
  g$edges$connect_to[is_vert_wing & to_y < from_y]   <- "top"
  g$edges$curvature[is_vert_wing]                    <- 0
  
  # C. Structural regressions:
  is_prey_to_growth <- g$edges$op == "~" & g$edges$from == "preyNCC" & g$edges$to == growth_node
  if (any(is_prey_to_growth)) {
    g$edges$connect_from[is_prey_to_growth] <- "right"
    g$edges$connect_to[is_prey_to_growth]   <- "top"
    g$edges$curvature[is_prey_to_growth]    <- 0
  }
  
  is_pred_to_cpue <- g$edges$op == "~" & g$edges$from == "predNCC"
  if (any(is_pred_to_cpue)) {
    g$edges$connect_from[is_pred_to_cpue] <- "bottom"
    g$edges$connect_to[is_pred_to_cpue]   <- "top"
    g$edges$curvature[is_pred_to_cpue]    <- 0
  }
  
  is_growth_to_sar <- g$edges$op == "~" & g$edges$from == growth_node & g$edges$to == sar_node
  if (any(is_growth_to_sar)) {
    g$edges$connect_from[is_growth_to_sar] <- "bottom"
    g$edges$connect_to[is_growth_to_sar]   <- "top"
    g$edges$curvature[is_growth_to_sar]    <- 0
  }
  
  is_ak_to_sar <- g$edges$op == "~" &
    (g$edges$from == "predAK" | grepl("pinkSalmon", g$edges$from)) &
    g$edges$to == sar_node
  if (any(is_ak_to_sar)) {
    g$edges$connect_from[is_ak_to_sar] <- "top"
    g$edges$connect_to[is_ak_to_sar]   <- "bottom"
    g$edges$curvature[is_ak_to_sar]    <- 0
  }
  
  # D. Covariances:
  # - preyNCC ~~ predAK / Pink Salmon: exit bottom of preyNCC -> enter left of AK node, bowing OUTWARD (down-left)
  is_prey_ak_cov <- g$edges$op == "~~" &
    ((g$edges$from == "preyNCC" & (g$edges$to == "predAK" | grepl("pinkSalmon", g$edges$to))) |
       (g$edges$to   == "preyNCC" & (g$edges$from == "predAK" | grepl("pinkSalmon", g$edges$from))))
  if (any(is_prey_ak_cov)) {
    idx_f <- g$edges$from[is_prey_ak_cov] == "preyNCC"
    g$edges$connect_from[is_prey_ak_cov] <- ifelse(idx_f, "bottom", "left")
    g$edges$connect_to[is_prey_ak_cov]   <- ifelse(idx_f, "left", "bottom")
    # Positive curvature bows down/left when going from top-left (preyNCC) to bottom-right (predAK)
    g$edges$curvature[is_prey_ak_cov]    <- ifelse(idx_f, 45, -45)
  }
  
  # - predNCC ~~ predAK / Pink Salmon: exit right of predNCC -> enter right of AK node, bowing right
  is_pred_ak_cov <- g$edges$op == "~~" &
    ((g$edges$from == "predNCC" & (g$edges$to == "predAK" | grepl("pinkSalmon", g$edges$to))) |
       (g$edges$to   == "predNCC" & (g$edges$from == "predAK" | grepl("pinkSalmon", g$edges$from))))
  if (any(is_pred_ak_cov)) {
    idx_f <- g$edges$from[is_pred_ak_cov] == "predNCC"
    g$edges$connect_from[is_pred_ak_cov] <- "right"
    g$edges$connect_to[is_pred_ak_cov]   <- "right"
    g$edges$curvature[is_pred_ak_cov]    <- ifelse(idx_f, -45, 45)
  }
  
  # 5. Render ggplot object
  gg <- plot(g) +
    theme(
      text       = element_text(family = font_family),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
    )
  
  if (!is.null(title)) gg <- gg + labs(title = title)
  
  if (save) {
    ggsave(
      filename = savename,
      plot     = gg,
      width    = width,
      height   = height,
      units    = "in",
      dpi      = dpi,
      bg       = "white"
    )
  }
  
  # 6. Optional companion parameter table export
  if (!is.null(export_table_path)) {
    param_tbl <- pe_sub %>%
      filter(op %in% c("~", "=~")) %>%
      transmute(
        Path_Type = ifelse(op == "=~", "Factor Loading", "Structural Regression"),
        LHS       = lhs,
        Op        = op,
        RHS       = rhs,
        Std_Est   = round(std.all, 3),
        CI_Lower  = round(ci.lower, 3),
        CI_Upper  = round(ci.upper, 3),
        SE        = round(se, 3),
        P_Value   = round(pvalue, 4)
      )
    write_csv(param_tbl, export_table_path)
  }
  
  if (display) print(gg)
  invisible(gg)
}