library(MASS)
# library(forecast)
library(sandwich)
library(tidyverse)
library(patchwork)

wk_holiday <- c(7:8, 58, 108:109, 163:164, 214)
wk_alert <- c(113:120)
wk_outbreak <- c(177:187)
wk_omicron <- c(225:238)
wk_coexist <- c(239:260)

myfourier <- function(t, period, order) {
  lapply(seq_len(order), \(k) {
    res <- cbind(sin(2 * pi * k * t / period),
                 cos(2 * pi * k * t / period))
    colnames(res) <- paste0(c("sin", "cos"), k)
    res
  }) |> do.call(what = cbind)
}

model_fit <- function(dat, outcome, mode = "glm") {
  
  dat <- dat |>
    arrange(week) |>
    mutate(yearweek2 = scales::rescale(yearweek, c(1, 52)),
           .by = year) |>
    mutate(week2 = yearweek2 + (year - min(year)) * 52,
           year_fct = factor(year),
           holiday = +(week %in% wk_holiday),
           alert = +(week %in% wk_alert),
           outbreak = +(week %in% wk_outbreak),
           omicron = +(week %in% wk_omicron),
           coexist = +(week %in% wk_coexist),
           interval = consecutive_id(paste(holiday, alert, outbreak, omicron, coexist)),
           across(c(alert, outbreak, omicron, coexist), ~ .x * (week - week[which.max(.x)]),
                  .names = "{.col}_trend")) |>
    slice_head(n = 260)
  
  if(mode == "glm") {
    
    grid_tuned <- expand.grid(
      c(list(1:8), rep(list(1:3), 4))
    )
    
    model_lst <- apply(grid_tuned, MARGIN = 1, \(k) {
      term_tuned <- sprintf(c("myfourier(week2, period = 52, order = %d)",
                              "poly(alert_trend, degree = %d)",
                              "poly(outbreak_trend, degree = %d)",
                              "poly(omicron_trend, degree = %d)",
                              "poly(coexist_trend, degree = %d)"), k)
      term_fixed <- c("week", "holiday", "alert", "outbreak", "omicron", "coexist")
      predictors <- c(term_fixed, term_tuned)
      
      if(outcome == 1) {
        glm.nb(reformulate(predictors, response = "n"),
               data = dat)
      } else if(outcome == 2) {
        glm(reformulate(predictors, response = "cbind(n, m-n)"),
            data = dat, family = binomial)
      }
    }, simplify = FALSE)
    
    which_optim <- which.min(sapply(model_lst, MuMIn::AICc))
    model <- model_lst[[which_optim]]
    print(grid_tuned[which_optim, ])
    dat$pred <- fitted(model)
    
  } else if(mode == "arima") {
    # dat_pre <- dat |>
    #   filter(year < 2020)
    # 
    # dat_post <- dat |>
    #   filter(year >= 2020)
    # 
    # if(outcome == 1) {
    #   model <- auto.arima(
    #     ts(log(dat_pre$n), frequency = 52),
    #     xreg = dat_pre$holiday,
    #     seasonal = TRUE, stepwise = FALSE, approximation = FALSE
    #   )
    #   trans_back <- exp
    # } else if(outcome == 2) {
    #   model <- auto.arima(
    #     ts(log(dat_pre$p / (1 - dat_pre$p)), frequency = 52),
    #     xreg = dat_pre$holiday,
    #     seasonal = TRUE, stepwise = FALSE, approximation = FALSE
    #   )
    #   trans_back <- plogis
    # }
    # 
    # ts_pred <- forecast(model, h = nrow(dat_post), xreg = dat_post$holiday)
    # dat$pred <- trans_back(c(ts_pred$fitted, ts_pred$mean))
  } 
  
  res <- list(data = dat, model = model, outcome = outcome, mode = mode)
  return(res)
}

model_infer <- function(x, conf.level = 0.95) {
  
  period_eval <- c("holiday", "alert", "outbreak", "omicron", "coexist")
  
  lapply(period_eval, \(period) {
    dat <- x$data |>
      filter(!!sym(period) == 1)
    
    dat_cf <- dat |>
      mutate(across(contains(period), ~ 0))
    
    dat_cf$pred_cf <- predict(x$model, newdata = dat_cf, type = "response")
    
    mu_f <- dat$pred
    mu_cf <- dat_cf$pred_cf
    
    A <- sum(mu_f)
    B <- sum(mu_cf)
    R <- A / B
    logR <- log(R)
    
    if(x$outcome == 1) {
      dg <- c(mu_f / A, (-1) * mu_cf / B)
    } else if(x$outcome == 2) {
      dg <- c(mu_f * (1 - mu_f) / A, (-1) * mu_cf * (1 - mu_cf) / B)
    }
    
    DM_f <- model.matrix(delete.response(terms(x$model)), dat)
    DM_cf <- model.matrix(delete.response(terms(x$model)), dat_cf)
    DM <- rbind(DM_f, DM_cf)
    
    cov_coef <- NeweyWest(x$model)[colnames(DM), colnames(DM), drop = FALSE]
    cov_link <- DM %*% cov_coef %*% t(DM)
    var_logR <- drop(t(dg) %*% cov_link %*% dg)
    
    if (var_logR < -1e-9) {
      stop("Negative variance: check covariance matrix.")
    }
    
    se_logR <- sqrt(max(0, var_logR))
    z_crit <- qnorm(1 - (1 - conf.level) / 2)
    CI <- exp(logR + c(-1, 1) * z_crit * se_logR)
    z_val <- logR / se_logR
    p_val <- 2 * pnorm(-abs(z_val))
    
    data.frame(period = period, R = R, CI_L = CI[1], CI_U = CI[2], p_val = p_val)
  }) |> do.call(what = rbind)
}

model_plot <- function(x, link_point = TRUE, log_scale = FALSE) {
  
  dat <- x$data
  dat_rect <- data.frame(
    l = c(c(7, 58, 108, 163, 214), min(wk_alert), min(wk_outbreak), min(wk_omicron), min(wk_coexist)),
    r = c(c(8, 58, 109, 164, 214), max(wk_alert), max(wk_outbreak), max(wk_omicron), max(wk_coexist)),
    b = if(log_scale) 0 else -Inf, t = Inf,
    label = fct_inorder(c(rep("Lunar New Year", 5),
                          "Initial pandemic alert", "Community outbreak",
                          "Omicron wave", "Coexistence transition"))
  )
  
  if(x$mode == "glm") {
    
    dat_cf <- dat |>
      filter(if_any(c(holiday, alert, outbreak, omicron, coexist), ~ .x == 1)) |>
      mutate(across(contains(c("holiday", "alert", "outbreak", "omicron", "coexist")), ~ 0))
    
    dat_cf$pred_cf <- predict(x$model, newdata = dat_cf, type = "response")
    
  } else if(x$mode == "arima") {
    # dat_cf <- dat |>
    #   filter(year >= 2020)
  }
  
  ggplot(dat, aes(x = week, y = switch(x$outcome, n, p))) +
    geom_rect(aes(x = NULL, y = NULL, xmin = l-0.5, xmax = r+0.5, ymin = b, ymax = t, fill = label), 
              data = dat_rect, alpha = 0.7) +
    geom_point(aes(y = pred), data = filter(dat, n() == 1, .by = interval),
               size = 0.25, colour = "dodgerblue2", alpha = 0.9) +
    geom_line(aes(y = pred, group = interval),
              linewidth = 0.5, lineend = "round", colour = "dodgerblue2", alpha = 0.9) +
    geom_point(aes(y = pred_cf), data = filter(dat_cf, n() == 1, .by = interval),
               size = 0.25, colour = "firebrick3", alpha = 0.9) +
    geom_line(aes(y = pred_cf, group = interval), data = dat_cf,
              linewidth = 0.5, lineend = "round", colour = "firebrick3", alpha = 0.9) +
    (if(link_point) geom_line(linewidth = 0.15)) +
    geom_point(shape = 21, fill = "white", size = 0.7, stroke = 0.3) +
    scale_x_continuous(breaks = dat$week[dat$yearweek == 1] - 0.5, labels = 2018:2022, expand = 0.01) +
    (if(log_scale) scale_y_log10(labels = if(x$outcome == 1) scales::label_comma()
                                 else if(x$outcome == 2) ~ paste0(round(.x * 100, 2), "%")) # don't use: scales::label_percent()
     else scale_y_continuous(labels = if(x$outcome == 1) scales::label_comma()
                             else if(x$outcome == 2) ~ paste0(round(.x * 100, 2), "%"))) +
    scale_fill_manual(name = NULL, values = c("#c7d2be", "#f9dde0", "#f5c9c9", "#eccda2", "#f4ebca")) +
    guides(fill = guide_legend(override.aes = list(alpha = 1, colour = 1, linewidth = 0.2))) +
    labs(x = "Calendar week (Mon-Sun), 2018-2022") +
    theme_bw()
}

ca_scrn <- c("Main1_breast", "Main2_cervical", "Main3_colorectal", "Main4_oral")
ca_nonscrn <- c("Suppl1_top16", "Suppl2_lung", "Suppl3_liver", "Suppl4_prostate", "Suppl5_corpus")

effect_size <- lapply(c(ca_scrn, ca_nonscrn), \(ca) {
  
  if(ca %in% ca_scrn) {
    scrn <- read.csv(file.path("data", ca, "scrn.csv"))
    scrn_pos <- read.csv(file.path("data", ca, "scrn_pos.csv"))
    # scrn_pos_diag <- read.csv(file.path("data", ca, "scrn_pos_diag.csv"))
    
    dat1 <- scrn
    dat2 <- scrn |>
      rename(m = n) |>
      left_join(scrn_pos, by = join_by(week, year, yearweek)) |>
      mutate(p = n / m)
    
    # dat3 <- scrn_pos |>
    #   rename(m = n) |>
    #   left_join(scrn_pos_diag, by = join_by(week, year, yearweek)) |>
    #   mutate(p = n / m)
    # dat4 <- scrn |>
    #   rename(m = n) |>
    #   left_join(scrn_pos_diag, by = join_by(week, year, yearweek)) |>
    #   mutate(p = n / m)
    
    fit1 <- model_fit(dat1, outcome = 1)
    fit2 <- model_fit(dat2, outcome = 2)
    # fit3 <- model_fit(dat3, outcome = 2)
    # fit4 <- model_fit(dat4, outcome = 2)
    
    ef1 <- cbind(index = "1_scrn", model_infer(fit1))
    ef2 <- cbind(index = "2_scrn_pos", model_infer(fit2))
    # ef3 <- cbind(index = "3_pos_diag", model_infer(fit3))
    # ef4 <- cbind(index = "4_scrn_diag", model_infer(fit4))
    
    p1 <- model_plot(fit1) +
      labs(y = "Number screened")
    
    p2 <- model_plot(fit2) +
      labs(y = "Screening positivity rate")
    
    # p3 <- model_plot(fit3) +
    #   labs(y = "Positive predictive value")
    
    # p4 <- model_plot(fit4) +
    #   labs(y = "Cancer detection rate")
  }
  
  diag <- read.csv(file.path("data", ca, "diag.csv"))
  diag_early <- read.csv(file.path("data", ca, "diag_early.csv"))
  diag_late <- read.csv(file.path("data", ca, "diag_late.csv"))
  diag_dead_all <- read.csv(file.path("data", ca, "diag_dead1y(all).csv"))
  diag_dead_cs <- read.csv(file.path("data", ca, "diag_dead1y(cs).csv"))
  
  dat5 <- diag
  dat6 <- diag |> select(-n) |> left_join(diag_late, by = join_by(week))
  dat7 <- diag |> select(-n) |> left_join(diag_dead_all, by = join_by(week))
  dat8 <- diag |> select(-n) |> left_join(diag_dead_cs, by = join_by(week))
  dat9 <- diag |> select(-n) |> left_join(select(diag_early, week, n), by = join_by(week))
  dat10 <- diag |> select(-n) |> left_join(select(diag_late, week, n), by = join_by(week))
  
  fit5 <- model_fit(dat5, outcome = 1)
  fit6 <- model_fit(dat6, outcome = 2)
  fit7 <- model_fit(dat7, outcome = 2)
  fit8 <- model_fit(dat8, outcome = 2)
  fit9 <- model_fit(dat9, outcome = 1)
  fit10 <- model_fit(dat10, outcome = 1)
  
  ef5 <- cbind(index = "5_diag", model_infer(fit5))
  ef6 <- cbind(index = "6_diag_late_p", model_infer(fit6))
  ef7 <- cbind(index = "7_diag_dead(all)", model_infer(fit7))
  ef8 <- cbind(index = "8_diag_dead(cs)", model_infer(fit8))
  ef9 <- cbind(index = "9_diag_early_n", model_infer(fit9))
  ef10 <- cbind(index = "10_diag_late_n", model_infer(fit10))
  
  p5 <- model_plot(fit5) +
    labs(y = "Number diagnosed")
  
  p6 <- model_plot(fit6) +
    labs(y = "Late-stage proportion")
  
  p7 <- model_plot(fit7) +
    labs(y = "One-year all-cause mortality")
  
  ef_all <- rbind(if(ca %in% ca_scrn) rbind(ef1, ef2), ef5, ef6, ef7, ef8, ef9, ef10)
  ef_all <- cbind(ca = ca, ef_all)
  
  p_all <- c(if(ca %in% ca_scrn) list(p1, p2), p5, p6, p7)
  
  p <- guide_area() + p_all +
    plot_layout(ncol = 1, axis_titles = "collect", guides = "collect",
                heights = unit(5, c("mm", rep("null", length(p_all))))) +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme(axis.title.y = element_text(size = 8, vjust = 0.5),
          axis.text = element_text(size = 7),
          legend.position = "top",
          legend.justification = c(1, 2),
          legend.key.size = unit(3, "mm"),
          plot.tag = element_text(size = 9),
          plot.tag.position = c(-0.02, 1),
          panel.grid.major.x = element_line(linewidth = 0.25, colour = "gray90"),
          panel.grid.minor.x = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.25, colour = "gray90"),
          panel.grid.minor.y = element_blank(),
          margins = margin(l = 10, t = 2, r = 2))
  
  ggsave(sprintf("Fig%s.tiff", ca), plot = p, path = "figure/",
         width = 7.5, height = if(ca %in% ca_scrn) 7.5 else 5,
         dpi = 600, compression = "lzw+p")
  
  return(ef_all)
})

effect_size <- effect_size |>
  bind_rows() |>
  mutate(ca = str_to_title(str_remove(ca, "^.+_")),
         p_star = cut(p_val, c(0, 0.001, 0.01, 0.05, 1), labels = c("***", "**", "*", ""), right = FALSE),
         r = sprintf("%.2f", R),
         label = sprintf("(%.2f－%.2f) %s", CI_L, CI_U, p_star))

table_effect <- effect_size |>
  pivot_wider(id_cols = c(ca, index), names_from = period, values_from = c(r, label), names_vary = "slowest") |>
  relocate(contains("holiday"), .after = last_col())

table_pval <- effect_size |>
  pivot_wider(id_cols = c(ca, index), names_from = period, values_from = p_val) |>
  relocate(contains("holiday"), .after = last_col())

# openxlsx::write.xlsx(table_effect, "table_effect.xlsx")
# openxlsx::write.xlsx(table_pval, "table_pval.xlsx")
