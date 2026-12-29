if (basename(getwd()) == 'step8_figures_tables') setwd('..') # all paths are relative to simulations/

library(tidyverse)
library(stringr)
library(data.table)
library(latex2exp)


num_tissues <- 10
fdr_adjust <- FALSE
hjust_specific <- 0.5

true_causal_h2 <- 0.1
true_noncausal_h2 <- 0

get_p_vals_per_yyidx <- function(yy_idx, causalVE_idx, causalseVE_idx, noncausalVE_idx, noncausalseVE_idx, fdr_adjust = F, clean_h2 = F) {
  causal_ve <- as.numeric(y[yy_idx, causalVE_idx])
  causal_ve_jk <- as.numeric(y[yy_idx, causalseVE_idx])
  non_causal_ve <- as.numeric(y[yy_idx, noncausalVE_idx])
  non_causal_ve_jk <- as.numeric(y[yy_idx, noncausalseVE_idx])
  if (clean_h2) {
    if (causal_ve < 0) { causal_ve <- 0; causal_ve_jk <- 0 }
    if (causal_ve > 1) { causal_ve <- 1; causal_ve_jk <- 0 }
    non_causal_lower <- which(non_causal_ve < 0)
    non_causal_higher <- which(non_causal_ve > 1)
    non_causal_ve[non_causal_lower] <- 0
    non_causal_ve[non_causal_higher] <- 1
    non_causal_ve_jk[non_causal_lower] <- 0
    non_causal_ve_jk[non_causal_higher] <- 0
  }
  causal_p <- pnorm(0, mean = causal_ve, causal_ve_jk)
  noncausal_p <- pnorm(0, mean = non_causal_ve, non_causal_ve_jk)
  ps <- c(causal_p, noncausal_p)
  if (fdr_adjust) { ps <- p.adjust(ps, "fdr") }
  ve_vals <- list(causal_ve = causal_ve, causal_ve_jk = causal_ve_jk, non_causal_ve = non_causal_ve, non_causal_ve_jk = non_causal_ve_jk)
  return(list(p_causal = ps[1], p_noncausal = ps[2:(n_non_causal_tissues + 1)], ve_vals = ve_vals))
}

compute_performance_df <- function(yy, causalVE_idx, causalseVE_idx, noncausalVE_idx, noncausalseVE_idx, mode, fdr_adjust = F, clean_h2 = F) {
  mode <- tolower(mode)
  p_causals <- list(); p_non_causals <- list()
  ve_causals <- list(); ve_causals_se <- list()
  ve_noncausals <- list(); ve_noncausals_se <- list()
  counter <- 0
  for (yy_idx in yy) {
    counter <- counter + 1
    res <- get_p_vals_per_yyidx(yy_idx, causalVE, causalseVE, noncausalVE, noncausalseVE, fdr_adjust = fdr_adjust, clean_h2 = clean_h2)
    p_causals[[counter]] <- res$p_causal
    p_non_causals[[counter]] <- res$p_noncausal
    ve_causals[[counter]] <- res$ve_vals$causal_ve
    ve_causals_se[[counter]] <- res$ve_vals$ve_causals_se
    ve_noncausals[[counter]] <- res$ve_vals$non_causal_ve
    ve_noncausals_se[[counter]] <- res$ve_vals$non_causal_ve_jk
  }
  p_causals <- unlist(p_causals); p_non_causals <- unlist(p_non_causals)
  ve_causals <- unlist(ve_causals); ve_causals_se <- unlist(ve_causals_se)
  ve_noncausals <- unlist(ve_noncausals); ve_noncausals_se <- unlist(ve_noncausals_se)

  if (mode == "t1e") {
    p_thresh <- if (fdr_adjust) 0.1 else 0.05
    metric <- length(which(p_non_causals < p_thresh)) / length(p_non_causals) * 100
    metric_sd <- 100 * sqrt((metric / 100) * (1 - (metric / 100)) / length(p_non_causals))
    upper <- metric + 1.96 * metric_sd; lower <- metric - 1.96 * metric_sd
  } else if (mode == "power") {
    p_thresh <- if (fdr_adjust) 0.1 else 0.05
    metric <- length(which(p_causals < p_thresh)) / length(p_causals) * 100
    metric_sd <- 100 * sqrt((metric / 100) * (1 - (metric / 100)) / length(p_causals))
    upper <- metric + 1.96 * metric_sd; lower <- metric - 1.96 * metric_sd
  } else {
    stop("need valid mode")
  }
  return(list(metric = metric, metric_sd = metric_sd, lower = lower, upper = upper))
}

format_df <- function(df, ncta_nctb_pair, ncta, nctb) {
  df$nqtl <- factor(df$nqtl, levels = unique(as.character(df$nqtl)))
  df$ncta_nctb <- ncta_nctb_pair
  df$ncta <- ncta
  df$nctb <- nctb
  return(df)
}

get_raw_bias_df <- function(yy) {
  ve_causals <- as.numeric(y[yy, causalVE])
  ve_noncausals <- as.numeric(y[yy, noncausalVE])
  data.frame(
    bias = c(ve_causals - true_causal_h2, ve_noncausals - true_noncausal_h2),
    type = c(rep("Causal", length(ve_causals)), rep("Noncausal", length(ve_noncausals)))
  )
}

prep_labels <- function(plottit, y, x, samplesizes, nct_fixed) {
  y <- tolower(y); x <- tolower(x)
  if (y == "t1e") {
    ylab_obj <- ylab("Type 1 Error (%)")
  } else if (y == "power") {
    ylab_obj <- ylab("Power (%)")
  } else if (y == "bias") {
    ylab_obj <- ylab(TeX("Estimate of $h^{2}_{ge} (ct')$ $-$ true $h^{2}_{ge}$"))
  } else {
    stop("invalid y")
  }
  if (x == "noncausal") {
    xlab_obj <- xlab("non-causal cells/individual")
    title_txt <- paste0(plottit, " \n non causal ct sample size = ", samplesizes[2], " \n causal ct sample size = ", samplesizes[1], "\n causal cell/individual = ", paste0(nct_fixed))
  } else if (x == "causal") {
    xlab_obj <- xlab("causal cells/individual")
    title_txt <- paste0(plottit, " \n non causal ct sample size = ", samplesizes[2], " \n causal ct sample size = ", samplesizes[1], "\n noncausal cell/individual = ", paste0(nct_fixed))
  } else {
    stop("invalid x")
  }
  title_obj <- ggtitle(title_txt)
  return(list(ylab = ylab_obj, xlab = xlab_obj, title = title_obj))
}


build_result_dfs <- function(ncta_nctb_pairs,varying) {
  t1e_dfs <- list(); correct_rejection_dfs <- list()
  bias_dfs <- list()
  i_num <- 0
  
  if(varying == 'causal'){
    varying_mode = 'causal_varying'
  } else if (varying == 'noncausal') {
    varying_mode = 'noncausal_varying'
  } else{
    stop("invalid varying mode")
  }

  for (ncta_nctb_pair in ncta_nctb_pairs) {
    i_num <- i_num + 1
    ncta_nctb <- str_split(ncta_nctb_pair, pattern = "_")[[1]]
    ncta <- ncta_nctb[1]
    nctb <- ncta_nctb[2]
    sims <- c(1:100)
    sim_res_h2_bias <- NULL

    for (sim in sims) {
      tryCatch({
        sim_res_h2_bias <- rbind(sim_res_h2_bias, as.matrix(fread(paste0(
          "TCSC_varying/", n_causal_n_non_causal_pair, paste0("/",varying_mode,"/"), ncta_nctb_pair,
          "/Group1res_Dec_jumble_T", num_tissues, "_noadj/TCSC_JumblenQTL", tiss_comb,
          "_variance_T", num_tissues, "_sim", sim, "_vgene0.1_10000.txt"
        ), header = F)))
      }, error = function(cond) { message(paste("RerunJob: h2 ", ncta_nctb_pair, sim)) })
    }
    message(paste0(ncta_nctb_pair, ": ", sum(sim_res_h2_bias[, 1] == "Trait1"), " sims loaded"))

    y <<- sim_res_h2_bias
    yy <- which(y[, 1] == "Trait1")

    df_null_calib_jumbled <- data.frame()
    df_correct_rejections <- data.frame()

    for (j in 1:length(unique(samplesizes))) {
      t1e_res <- compute_performance_df(yy, causalVE, causalseVE, noncausalVE, noncausalseVE, "t1e", fdr_adjust = F)
      df_null_calib_jumbled <- rbind(df_null_calib_jumbled, c(unique(samplesizes)[j], t1e_res$metric, t1e_res$metric_sd, t1e_res$upper, t1e_res$lower, F))

      power_res <- compute_performance_df(yy, causalVE, causalseVE, noncausalVE, noncausalseVE, "power", fdr_adjust = F)
      df_correct_rejections <- rbind(df_correct_rejections, c(unique(samplesizes)[j], power_res$metric, power_res$metric_sd, power_res$upper, power_res$lower, F))

      t1e_res <- compute_performance_df(yy, causalVE, causalseVE, noncausalVE, noncausalseVE, "t1e", fdr_adjust = T)
      df_null_calib_jumbled <- rbind(df_null_calib_jumbled, c(unique(samplesizes)[j], t1e_res$metric, t1e_res$metric_sd, t1e_res$upper, t1e_res$lower, T))

      power_res <- compute_performance_df(yy, causalVE, causalseVE, noncausalVE, noncausalseVE, "power", fdr_adjust = T)
      df_correct_rejections <- rbind(df_correct_rejections, c(unique(samplesizes)[j], power_res$metric, power_res$metric_sd, power_res$upper, power_res$lower, T))


    }

    colnames(df_null_calib_jumbled) <- c("nqtl", "Power", "Power_sd", "Power_hi", "Power_lo", "fdr_corrected")
    colnames(df_correct_rejections) <- c("nqtl", "Power", "Power_sd", "Power_hi", "Power_lo", "fdr_corrected")


    t1e_dfs[[i_num]] <- format_df(df_null_calib_jumbled, ncta_nctb_pair, ncta, nctb)
    correct_rejection_dfs[[i_num]] <- format_df(df_correct_rejections, ncta_nctb_pair, ncta, nctb)
    bias_df <- get_raw_bias_df(yy)
    bias_df$ncta_nctb <- ncta_nctb_pair
    bias_df$ncta <- ncta
    bias_df$nctb <- nctb
    bias_dfs[[i_num]] <- bias_df
  }

  t1e_dfs <- do.call("rbind", t1e_dfs) %>% rename(T1E = Power, T1E_sd = Power_sd, T1E_hi = Power_hi, T1E_lo = Power_lo)
  correct_rejection_dfs <- do.call("rbind", correct_rejection_dfs)
  bias_dfs <- do.call("rbind", bias_dfs)
  bias_dfs$type <- as.factor(bias_dfs$type)

  list(t1e_dfs = t1e_dfs, correct_rejection_dfs = correct_rejection_dfs, bias_dfs = bias_dfs)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

make_figure <- function(ncta_nctb_pairs, x_var, out_name_suffix, t1e_ylim, power_ylim,varying, bias_ylim = c(-1.5,1.5)) {
  res <- build_result_dfs(ncta_nctb_pairs,varying)
  t1e_dfs <- res$t1e_dfs
  correct_rejection_dfs <- res$correct_rejection_dfs
  bias_dfs <- res$bias_dfs

  xvar_col <- if (x_var == "noncausal") "nctb" else "ncta"
  fixed_col <- if (x_var == "noncausal") "ncta" else "nctb"

  t1e_dfs[[xvar_col]] <- factor(t1e_dfs[[xvar_col]], levels = unique(t1e_dfs[[xvar_col]]))
  t1e_dfs$fdr_corrected <- factor(t1e_dfs$fdr_corrected, levels = unique(t1e_dfs$fdr_corrected))
  correct_rejection_dfs[[xvar_col]] <- factor(correct_rejection_dfs[[xvar_col]], levels = unique(correct_rejection_dfs[[xvar_col]]))
  correct_rejection_dfs$fdr_corrected <- factor(correct_rejection_dfs$fdr_corrected, levels = unique(correct_rejection_dfs$fdr_corrected))
  bias_dfs[[xvar_col]] <- factor(bias_dfs[[xvar_col]], levels = unique(bias_dfs[[xvar_col]]))

  plottit <- paste0("Single-trait TCSC (heritability) ", num_tissues, " cell types")

  plot_objs <- prep_labels(plottit, "t1e", x_var, samplesizes, unique(t1e_dfs[[fixed_col]]))
  t1e_plot <- ggplot(t1e_dfs, aes(x = .data[[xvar_col]], y = T1E, fill = fdr_corrected)) +
    geom_col(position = "dodge") +
    geom_errorbar(aes(ymin = T1E_lo, ymax = T1E_hi), width = 0.3, position = position_dodge(0.9), color = "black") +
    theme_bw() + theme_classic(base_size = 25) +
    geom_hline(yintercept = c(5), linetype = "dashed", color = c("black")) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, color = "black", size = 24), axis.text.y = element_text(color = "black", size = 24)) +
    plot_objs$ylab + plot_objs$xlab + theme(plot.title = element_text(hjust = hjust_specific)) +
    coord_cartesian(ylim = c(0, t1e_ylim)) +
    scale_y_continuous(breaks = seq(0, 12, by = 2.5)) +
    scale_fill_manual(values = c("mediumpurple3", "mediumpurple4"), name = "Significance Threshold", labels = c("Nominal p < 0.05", "10% FDR"))

  plot_objs <- prep_labels(plottit, "power", x_var, samplesizes, unique(t1e_dfs[[fixed_col]]))
  power_plot <- ggplot(correct_rejection_dfs, aes(x = .data[[xvar_col]], y = Power, fill = fdr_corrected)) +
    geom_col(position = "dodge") +
    geom_errorbar(aes(ymin = Power_lo, ymax = Power_hi), width = 0.3, position = position_dodge(0.9), color = "black") +
    theme_bw() + theme_classic(base_size = 25) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, color = "black", size = 24), axis.text.y = element_text(color = "black", size = 24)) +
    plot_objs$ylab + plot_objs$xlab + theme(plot.title = element_text(hjust = hjust_specific)) +
    coord_cartesian(ylim = c(0, power_ylim)) +
    scale_fill_manual(values = c("mediumpurple3", "mediumpurple4"), name = "Significance Threshold", labels = c("Nominal p < 0.05", "10% FDR"))

  plot_objs <- prep_labels(plottit, "bias", x_var, samplesizes, unique(t1e_dfs[[fixed_col]]))
  bias_plot <- ggplot(bias_dfs, aes(x = .data[[xvar_col]], y = bias, fill = type)) +
    geom_boxplot(position = position_dodge(0.9), outlier.size = 1.5, outlier.shape = 8, linewidth = 1.5) +
    stat_summary(fun = median, fun.min = median, fun.max = median, geom = "errorbar",
                 position = position_dodge(0.9), width = 0.75, linewidth = 1, color = "white") +
    theme_bw() + theme_classic(base_size = 35) +
    scale_fill_manual(values = c("mediumpurple3", "grey")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, color = "black", size = 24), axis.text.y = element_text(color = "black", size = 24)) +
    plot_objs$ylab + plot_objs$xlab + theme(legend.position = "right") +
    coord_cartesian(ylim = bias_ylim)

  dir.create("plots/T10", showWarnings = FALSE, recursive = TRUE)
  ggsave(paste0("plots/T10/t1e_", out_name_suffix, "_T10_samplesize", samplesizes[1], ".png"), t1e_plot, dpi = 300, width = 10, height = 10, units = "in")
  ggsave(paste0("plots/T10/power_", out_name_suffix, "_T10_samplesize", samplesizes[1], ".png"), power_plot, dpi = 300, width = 10, height = 10, units = "in")
  ggsave(paste0("plots/T10/median_bias_", out_name_suffix, "_T10_samplesize", samplesizes[1], ".png"), bias_plot, dpi = 300, width = 22.5, height = 10, units = "in")

  invisible(list(t1e_plot = t1e_plot, power_plot = power_plot, bias_plot = bias_plot, t1e_dfs = t1e_dfs, correct_rejection_dfs = correct_rejection_dfs))
}


causal_pairs <- c("5_10", "10_10", "15_10", "20_10", "25_10", "50_10", "100_10")
noncausal_pairs <- c("10_5", "10_10", "10_15", "10_20", "10_25", "10_50", "10_100")

for (ss in c(200, 900)) {
  n_causal <- ss
  n_non_causal <- ss
  n_causal_n_non_causal_pair <- paste0(n_causal, "_", n_non_causal)
  samplesizes <- c(as.integer(n_causal), rep(n_non_causal, num_tissues - 1))
  tiss_comb <- paste(samplesizes, collapse = "_")

  n_non_causal_tissues <- length(samplesizes) - 1
  causalVE <- 4
  noncausalVE <- causalVE + 1:n_non_causal_tissues
  causalseVE <- causalVE + n_non_causal_tissues + 1
  noncausalseVE <- causalseVE + 1:n_non_causal_tissues

  t1e_ylim <- 13; power_ylim <- if (ss == 200) 40 else 45

  message(paste0("### Plotting causal-varying figure (T10, samplesize", ss, ") ###"))
  make_figure(causal_pairs, x_var = "causal",varying = "causal", out_name_suffix = "causal_changing_sims",
              t1e_ylim = t1e_ylim, power_ylim = power_ylim)
  message(paste0("### Figures written to plots/T10/*causal_changing_sims*_samplesize",ss,".png ###"))
  message(paste0("### Plotting noncausal-varying figure (T10, samplesize", ss, ") ###"))
  make_figure(noncausal_pairs, x_var = "noncausal",varying = "noncausal", out_name_suffix = "noncausal_changing_sims",
              t1e_ylim = t1e_ylim, power_ylim = if (ss == 200) 30 else 45)
  message(paste0("### Figures written to plots/T10/*noncausal_changing_sims*_samplesize",ss,".png ###"))
}


