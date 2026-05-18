library(readxl)
library(reshape2)
library(tidyverse)
library(latex2exp)
library(patchwork)
library(e1071)

setwd("C:/Users/Jenő/Desktop/ELTE/2026 tavasz - GTK/Doktori/PPN_2026/Napi hozamok")

# Segédfüggvények ---------------------------------------------------------

safe_log_returns <- function(prices) {
  prices <- suppressWarnings(as.numeric(prices))
  n <- length(prices)
  
  if (n == 0) {
    return(numeric(0))
  }
  
  returns <- rep(NA_real_, n)
  
  if (n == 1) {
    return(returns)
  }
  
  for (i in 2:n) {
    p_t   <- prices[i]
    p_tm1 <- prices[i - 1]
    
    if (is.na(p_t) || is.na(p_tm1) || p_t <= 0 || p_tm1 <= 0) {
      returns[i] <- 0
    } else {
      returns[i] <- log(p_t / p_tm1)*100
    }
  }
  
  returns
}


fuzzy_entropy_alpha <- function(x, alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha)) {
    stop("Az alpha egyetlen numerikus érték kell legyen.")
  }
  
  if (any(!is.na(x) & (x < 0 | x > 1))) {
    stop("Az x értékeinek a [0,1] intervallumba kell esniük.")
  }
  
  4^alpha * x^alpha * (1 - x)^alpha
}

# Ellenőrzés
fuzzy_entropy_alpha(c(0, 0.25, 0.5, 0.75, 1), alpha = 1)


# Shannon-entrópia
fuzzy_entropy_Shannon <- function(x) {
  ifelse(
    x == 0 | x == 1,
    0,
    (-x * log(x) - (1 - x) * log(1 - x)) / log(2)
  )
}



fuzzy_entropy_based_risk_index <- function(returns, alpha, c) {
  returns <- as.numeric(returns)
  returns <- returns[!is.na(returns)]
  
  if (length(returns) < 2) return(NA_real_)
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha <= 0) {
    stop("Az alpha egyetlen pozitív numerikus érték kell legyen.")
  }
  if (!is.numeric(c) || length(c) != 1 || is.na(c) || c <= 0) {
    stop("A c egyetlen pozitív numerikus érték kell legyen.")
  }
  
  centered <- sort(returns - mean(returns))
  n <- length(centered)
  
  breaks <- sort(unique(c(-c, centered[centered >= -c & centered <= c], c)))
  
  if (length(breaks) < 2) return(NA_real_)
  
  total <- 0
  
  for (j in 1:(length(breaks) - 1)) {
    left <- breaks[j]
    right <- breaks[j + 1]
    
    if (right > left) {
      F_val <- sum(centered <= left) / n
      total <- total + (right - left) * fuzzy_entropy_alpha(F_val, alpha = alpha)
    }
  }
  
  total / (2 * c)
}


g_1 <- function(x){
  return((1 - x)/x)
}

g_1_inv <- function(x){
  return(1/(1 + x))
}


g_2 <- function(x) {
  return(-log(x))
}

g_2_inv <- function(x) {
  return(exp(-x))
}



g_3 <- function(x, alpha){
  return(((1 - x)/x)^alpha)
}

g_3_inv <- function(x, alpha){
  return(1/(1 + x^(1/alpha)))
}

# nem x = 1/2 maximumhelyű entrópia

eta_g_nu_x <- function(x, generator_name, nu){
  if(generator_name == "g_1"){
    g <- g_1
    g_inv <- g_1_inv
  } else if(generator_name == "g_2"){
    g <- g_2
    g_inv <- g_2_inv
  } else if(generator_name == "g_3"){
    if(is.null(alpha)) stop("Az 'alpha' paraméter kötelező a g_3 esetén.")
    g <- function(x) g_3(x, alpha)
    g_inv <- function(x) g_3_inv(x, alpha)
  } else {
    stop("Ismeretlen generátorfüggvény.")
  }
  return(g_inv((g(nu)^2)/g(x)))
}


Fuzzy_entropy_nu <- function(x, generator_name, alpha = NULL, nu = 0.5){
  if(generator_name == "g_1"){
    g <- g_1
    g_inv <- g_1_inv
  } else if(generator_name == "g_2"){
    g <- g_2
    g_inv <- g_2_inv
  } else if(generator_name == "g_3"){
    if(is.null(alpha)) stop("Az 'alpha' paraméter kötelező a g_3 esetén.")
    g <- function(x) g_3(x, alpha)
    g_inv <- function(x) g_3_inv(x, alpha)
  } else {
    stop("Ismeretlen generátorfüggvény.")
  }
  eta_nu_x <- eta_g_nu_x(x, generator_name, nu = nu)
  result <- (1/nu)*g_inv(0.5*(g(x) + g(eta_nu_x)))
  return(result)
}



# 6. ábra: Két alaki paraméterrel ellátott entrópia --------------------------------


f <- function(nu_1, x){
  eps <- 1e-10
  x <- pmin(pmax(x, eps), 1 - eps)
  value <- 1 / (1 + (1 - nu_1) * (1 - 2 * x) / (nu_1 * 2 * x))
  pmin(pmax(value, 0), 1)
}

g <- function(nu_2, x){
  eps <- 1e-10
  x <- pmin(pmax(x, eps), 1 - eps)
  value <- 1 / (1 + (1 - nu_2) * (2 * x - 1) / (nu_2 * 2 * (1 - x)))
  pmin(pmax(value, 0), 1)
}

h <- function(x, nu_1, nu_2) {
  a <- f(nu_1, x)
  b <- g(nu_2, x)
  value <- if (x <= 1/2) {a} else {b}
  return(value)
}



nu_1_a <- 0.99
nu_2_a <- 0.35
nu_1_b <- 0.95
nu_2_b <- 0.65
nu_1_c <- 0.90
nu_2_c <- 0.45
nu_1_d <- 0.85
nu_2_d <- 0.55


labels_vec <- c(
  "F_x_nu_1_nu_2_s_1" = paste0("$\\nu_{1}=", nu_1_a, ",\\ \\nu_{2}=", nu_2_a, "$"),
  "F_x_nu_1_nu_2_s_2" = paste0("$\\nu_{1}=", nu_1_b, ",\\ \\nu_{2}=", nu_2_b, "$"),
  "F_x_nu_1_nu_2_s_3" = paste0("$\\nu_{1}=", nu_1_c, ",\\ \\nu_{2}=", nu_2_c, "$"),
  "F_x_nu_1_nu_2_s_4" = paste0("$\\nu_{1}=", nu_1_d, ",\\ \\nu_{2}=", nu_2_d, "$")
)

x_s_2 <- seq(0,1, by = 0.01)
F_x_nu_1_nu_2_s_1 <- NULL
for(i in 1:length(x_s_2)) {
  F_x_nu_1_nu_2_s_1[i] <- h(x_s_2[i], nu_1 = nu_1_a, nu_2 = nu_2_a)
}
F_x_nu_1_nu_2_s_2 <- NULL
for(i in 1:length(x_s_2)) {
  F_x_nu_1_nu_2_s_2[i] <- h(x_s_2[i], nu_1 = nu_1_b, nu_2 = nu_2_b)
}
F_x_nu_1_nu_2_s_3 <- NULL
for(i in 1:length(x_s_2)) {
  F_x_nu_1_nu_2_s_3[i] <- h(x_s_2[i], nu_1 = nu_1_c, nu_2 = nu_2_c)
}
F_x_nu_1_nu_2_s_4 <- NULL
for(i in 1:length(x_s_2)) {
  F_x_nu_1_nu_2_s_4[i] <- h(x_s_2[i], nu_1 = nu_1_d, nu_2 = nu_2_d)
}


data_skewed <- as.data.frame(cbind(x_s_2, F_x_nu_1_nu_2_s_1, F_x_nu_1_nu_2_s_2, F_x_nu_1_nu_2_s_3, F_x_nu_1_nu_2_s_4))

data_skewed_long <- data_skewed %>% melt(id.vars = "x_s_2")

data_skewed_long %>% ggplot(aes(x_s_2, value, color = variable)) + geom_line(lwd = 1.2) + 
  labs(x = TeX("$\\x$"), y = TeX("$\\E_{nu_1,nu_2}(x)$"), color = "Jelmagyarázat") + 
  scale_color_manual(
    values = c(
      "F_x_nu_1_nu_2_s_1" = "red", 
      "F_x_nu_1_nu_2_s_2" = "green",
      "F_x_nu_1_nu_2_s_3" = "blue",
      "F_x_nu_1_nu_2_s_4" = "orange"
    ),
    labels = TeX(labels_vec)
  ) +
  theme(
    axis.title.x = element_text(size = 20), # X tengely cím
    axis.title.y = element_text(size = 20), # Y tengely cím
    axis.text.x = element_text(size = 18),                # X tengely feliratok
    axis.text.y = element_text(size = 18),                # Y tengely feliratok
    legend.title = element_text(size = 18),# Legenda cím
    legend.text = element_text(size = 18),                # Legenda
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(color = "black", linewidth = 1.2, arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )




# Adatok beolvasása és előkészítése ---------------------------------------


data_0 <- read_excel("C:/Users/Jenő/Desktop/ELTE/2026 tavasz - GTK/Doktori/PPN_2026/Napi hozamok/Merged.xlsx")

data_1 <- data_0 %>% select(-Quantity)

data_2 <- data_1 %>% spread(Name, Close) %>% filter(Date != "2026.03.27.")

summary(data_2)

# Kivesszük azokat, ahol 2-nél több NA van
data_3 <- data_2 %>% select(-c(VIG, SPLUS, MBHJB, BIF))

summary(data_3)


data_4 <- data_3 %>%
  mutate(
    across(
      .cols = -Date,
      .fns  = safe_log_returns,
      .names = "{.col}_return"
    )
  )

# Most ki kellene nyerni a kiszélesedő dataframe-ből az átlagos hozamokat, 
# hisz ezeknek az együttmozgását vizsgáljuk majd a kockázatossági értékekkel.




data_5 <- data_4[,c(1,21:39)] %>% filter(Date != "2025.03.26.")



# Leíró statisztikák ------------------------------------------------------


mean_returns <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ mean(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)


standard_deviations <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ sd(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)


skewness_values <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ skewness(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)


kurtosis_values <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ kurtosis(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)


min_values <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ min(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)


max_values <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ max(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)



summary_stats <- cbind(mean_returns, standard_deviations, skewness_values, kurtosis_values, min_values, max_values)

#write.csv(summary_stats, "summary_stats.csv")


# 1. táblázathoz segédszámítások ------------------------------------------

# OTP

sd_OTP <- sd(data_5$OTP_return)
range_OTP <- max(data_5$OTP_return) - min(data_5$OTP_return)
IQR_OTP <- quantile(data_5$OTP_return, probs = 0.75) - quantile(data_5$OTP_return, probs = 0.25)
R_10_alpha_1_OTP <- fuzzy_entropy_based_risk_index(data_5$OTP_return, alpha = 1, c = 10)
R_10_alpha_half_OTP <- fuzzy_entropy_based_risk_index(data_5$OTP_return, alpha = 0.5, c = 10)
R_20_alpha_1_OTP <- fuzzy_entropy_based_risk_index(data_5$OTP_return, alpha = 1, c = 20)
R_20_alpha_half_OTP <- fuzzy_entropy_based_risk_index(data_5$OTP_return, alpha = 0.5, c = 20)

# MOL

sd_MOL <- sd(data_5$MOL_return)
range_MOL <- max(data_5$MOL_return) - min(data_5$MOL_return)
IQR_MOL <- quantile(data_5$MOL_return, probs = 0.75) - quantile(data_5$MOL_return, probs = 0.25)
R_10_alpha_1_MOL <- fuzzy_entropy_based_risk_index(data_5$MOL_return, alpha = 1, c = 10)
R_10_alpha_half_MOL <- fuzzy_entropy_based_risk_index(data_5$MOL_return, alpha = 0.5, c = 10)
R_20_alpha_1_MOL <- fuzzy_entropy_based_risk_index(data_5$MOL_return, alpha = 1, c = 20)
R_20_alpha_half_MOL <- fuzzy_entropy_based_risk_index(data_5$MOL_return, alpha = 0.5, c = 20)


# Összegzés
# MOL
MOL_values <- c(sd_MOL, range_MOL, IQR_MOL, R_10_alpha_1_MOL, R_10_alpha_half_MOL, R_20_alpha_1_MOL, R_20_alpha_half_MOL)
# OTP
OTP_values <- c(sd_OTP, range_OTP, IQR_OTP, R_10_alpha_1_OTP, R_10_alpha_half_OTP, R_20_alpha_1_OTP, R_20_alpha_half_OTP)

summary_of_values <- as.data.frame(cbind(OTP_values, MOL_values))
names(summary_of_values) <- c("OTP", "MOL")
rownames(summary_of_values) <- c("SD", "Range", "IQR", "R_10_1", "R_10_0.5", "R_20_1", "R_20_0.5")

#write.csv(summary_of_values, file = "Summary.csv")


# 1. ábra a alpha paraméter és a mutató kapcsolatáról -------------------------

alphas <- NULL
riskiness_values_A <- NULL
riskiness_values_B <- NULL

for (i in 1:500) {
  alphas[i] <- i/100*2
  riskiness_values_A[i] <- fuzzy_entropy_based_risk_index(data_5$OTP_return, alphas[i], c = 10)
  riskiness_values_B[i] <- fuzzy_entropy_based_risk_index(data_5$MOL_return, alphas[i], c = 10)
}



data_figure_1 <- as.data.frame(cbind(alphas, riskiness_values_A, riskiness_values_B))
data_figure_1_long <- data_figure_1 %>% melt(id.vars = "alphas")

data_figure_1_long %>% ggplot(aes(alphas, value, color = variable)) + geom_line(lwd = 0.5) + 
  labs(x = TeX("$\\alpha$"), y = TeX("$\\R_{10, F_{\\alpha}}$"), color = "Jelmagyarázat") + 
  scale_color_manual(
    values = c(
      "riskiness_values_A" = "red", 
      "riskiness_values_B" = "green"
    ),
    labels = TeX(c(
      "riskiness_values_A" = "OTP",
      "riskiness_values_B" = "MOL"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20), # X tengely cím
    axis.title.y = element_text(size = 20), # Y tengely cím
    axis.text.x = element_text(size = 18),                # X tengely feliratok
    axis.text.y = element_text(size = 18),                # Y tengely feliratok
    legend.title = element_text(size = 14),# Legenda cím
    legend.text = element_text(size = 14),                # Legenda
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(color = "black", linewidth = 1.2, arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )



# 2. ábra a fuzzy-entrópia és az alpha kapcsolatáról ----------------------

x_values <- seq(0,1, by = 0.001)
F_alpha_values_1 <- fuzzy_entropy_alpha(x_values, alpha = 0.1)
F_alpha_values_2 <- fuzzy_entropy_alpha(x_values, alpha = 0.5)
F_alpha_values_3 <- fuzzy_entropy_alpha(x_values, alpha = 1)
F_alpha_values_4 <- fuzzy_entropy_alpha(x_values, alpha = 5)
F_alpha_values_5 <- fuzzy_entropy_alpha(x_values, alpha = 50)
F_alpha_values_6 <- fuzzy_entropy_Shannon(x_values)


data_figure_2 <- as.data.frame(cbind(x_values, F_alpha_values_1, F_alpha_values_2, F_alpha_values_3, 
                                     F_alpha_values_4, F_alpha_values_5, F_alpha_values_6))
data_figure_2_long <- data_figure_2 %>% melt(id.vars = "x_values")

data_figure_2_long %>% ggplot(aes(x_values, value, color = variable)) + geom_line(lwd = 0.9) + 
  labs(x = TeX("$\\x$"), y = TeX("$\\F_{\\alpha}(x)$"), color = "Jelmagyarázat") + 
  scale_color_manual(
    values = c(
      "F_alpha_values_1" = "red", 
      "F_alpha_values_2" = "green",
      "F_alpha_values_3" = "blue", 
      "F_alpha_values_4" = "orange",
      "F_alpha_values_5" = "purple",
      "F_alpha_values_6" = "black"
    ),
    labels = TeX(c(
      "F_alpha_values_1" = "$\\alpha = 0.1$", 
      "F_alpha_values_2" = "$\\alpha = 0.5$",
      "F_alpha_values_3" = "$\\alpha = 1$", 
      "F_alpha_values_4" = "$\\alpha = 5$",
      "F_alpha_values_5" = "$\\alpha = 50$",
      "F_alpha_values_6" = "Shannon$"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20), # X tengely cím
    axis.title.y = element_text(size = 20), # Y tengely cím
    axis.text.x = element_text(size = 18),                # X tengely feliratok
    axis.text.y = element_text(size = 18),                # Y tengely feliratok
    legend.title = element_text(size = 14),# Legenda cím
    legend.text = element_text(size = 14),                # Legenda
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(color = "black", linewidth = 1.2, arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )



# 3. ábra a c paraméter és a mutató kapcsolatáról -------------------------

c_values <- NULL
riskiness_values_A_c <- NULL
riskiness_values_B_c <- NULL

for (i in 1:500) {
  c_values[i] <- 1 + i/100*4
  riskiness_values_A_c[i] <- fuzzy_entropy_based_risk_index(data_5$OTP_return, alpha = 1, c = c_values[i])
  riskiness_values_B_c[i] <- fuzzy_entropy_based_risk_index(data_5$MOL_return, alpha = 1, c = c_values[i])
}



data_figure_3 <- as.data.frame(cbind(c_values, riskiness_values_A_c, riskiness_values_B_c))
data_figure_3_long <- data_figure_3 %>% melt(id.vars = "c_values")

data_figure_3_long %>% ggplot(aes(c_values, value, color = variable)) + geom_line(lwd = 0.5) + 
  labs(x = TeX("$\\c$"), y = TeX("$\\R_{c, F_{1}}$"), color = "Jelmagyarázat") + 
  scale_color_manual(
    values = c(
      "riskiness_values_A_c" = "red", 
      "riskiness_values_B_c" = "green"
    ),
    labels = TeX(c(
      "riskiness_values_A_c" = "OTP",
      "riskiness_values_B_c" = "MOL"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20), # X tengely cím
    axis.title.y = element_text(size = 20), # Y tengely cím
    axis.text.x = element_text(size = 18),                # X tengely feliratok
    axis.text.y = element_text(size = 18),                # Y tengely feliratok
    legend.title = element_text(size = 14),# Legenda cím
    legend.text = element_text(size = 14),                # Legenda
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(color = "black", linewidth = 1.2, arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )




# 5. ábra: Korrelációk vizsgálata alpha függvényében --------------------------------------------------


mean_returns <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ mean(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)

alphas_corr <- NULL
correlation_values <- NULL

for (i in 1:1000) {
  alphas_corr[i] <- i/100*2
  
  risk_values <- data_5 %>%
    summarise(
      across(
        -Date,
        ~ fuzzy_entropy_based_risk_index(.x, alpha = alphas_corr[i], c = 30)
      )
    ) %>%
    unlist(use.names = TRUE)
  
  
  correlation_values[i] <- cor(risk_values, mean_returns)
}

data_figure_5 <- as.data.frame(cbind(alphas_corr, 
                               correlation_values, 
                               c(rep(max(correlation_values), length(correlation_values))), 
                               c(rep(cor(standard_deviations, mean_returns), length(correlation_values)))))

names(data_figure_5) <- c("alpha", "r", "max_corr", "benchmark")
data_figure_5_long <- data_figure_5 %>% melt(id.vars = "alpha")

data_figure_5_long %>% ggplot(aes(alpha, value, color = variable)) + geom_line(lwd = 0.5) + 
  labs(x = TeX("$\\alpha$"), y = TeX("$\\r$"), color = "Jelmagyarázat") + 
  scale_color_manual(
    values = c(
      "r" = "red", 
      "max_corr" = "green",
      "benchmark" = "blue"
    ),
    labels = TeX(c(
      "r" = "$\\r$", 
      "max_corr" = "$\\r_{max}$",
      "benchmark" = "$\\r(SD, mean)$"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20), # X tengely cím
    axis.title.y = element_text(size = 20), # Y tengely cím
    axis.text.x = element_text(size = 18),                # X tengely feliratok
    axis.text.y = element_text(size = 18),                # Y tengely feliratok
    legend.title = element_text(size = 14),# Legenda cím
    legend.text = element_text(size = 14),                # Legenda
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(color = "black", linewidth = 1.2, arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )



# 4. ábra: kontúrplot -----------------------------------------------------

# 1. Átlaghozamok egyszer kiszámolva
mean_returns <- data_5 %>%
  summarise(
    across(
      -Date,
      ~ mean(.x, na.rm = TRUE)
    )
  ) %>%
  unlist(use.names = TRUE)

# 2. Benchmark korreláció egyszer kiszámolva
benchmark_corr <- cor(standard_deviations, mean_returns, use = "complete.obs")

# 3. Paraméterrács
alpha_grid <- seq(0.02, 20, by = 0.2)
c_grid <- seq(1, 30, by = 0.5)

param_grid <- expand.grid(
  alpha = alpha_grid,
  c = c_grid
)

# 4. Korrelációk kiszámítása minden (alpha, c) párra
param_grid$correlation <- NA_real_

for (k in 1:nrow(param_grid)) {
  
  current_alpha <- param_grid$alpha[k]
  current_c <- param_grid$c[k]
  
  risk_values <- data_5 %>%
    summarise(
      across(
        -Date,
        ~ fuzzy_entropy_based_risk_index(.x, alpha = current_alpha, c = current_c)
      )
    ) %>%
    unlist(use.names = TRUE)
  
  param_grid$correlation[k] <- cor(
    risk_values,
    mean_returns,
    use = "complete.obs"
  )
}



best_point <- param_grid[which.max(param_grid$correlation), ]

ggplot(param_grid, aes(x = alpha, y = c, z = correlation)) +
  geom_raster(aes(fill = correlation), interpolate = TRUE) +
  geom_contour(color = "black", linewidth = 0.3, bins = 12) +
  geom_point(
    data = best_point,
    aes(x = alpha, y = c),
    color = "red",
    size = 3,
    inherit.aes = FALSE
  ) +
  scale_fill_gradient2(
    low = "green",
    mid = "yellow",
    high = "red",
    midpoint = 0.3,
    name = TeX("$r$")
  ) +
  labs(
    x = TeX("$\\alpha$"),
    y = "c",
    fill = TeX("$r$")
  ) +
  theme(
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey90"),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )




# Korrelációk vizsgálata_nu_1 függvényében --------------------------------

skewed_entropy_based_risk_index <- function(returns, nu_1, nu_2, c) {
  returns <- as.numeric(returns)
  returns <- returns[!is.na(returns)]
  
  if (length(returns) < 2) return(NA_real_)
  if (!is.numeric(nu_1) || length(nu_1) != 1 || is.na(nu_1) || nu_1 <= 0 || nu_1 >= 1) {
    stop("A nu_1 egyetlen 0 és 1 közé eső numerikus érték kell legyen.")
  }
  if (!is.numeric(nu_2) || length(nu_2) != 1 || is.na(nu_2) || nu_2 <= 0 || nu_2 >= 1) {
    stop("A nu_2 egyetlen 0 és 1 közé eső numerikus érték kell legyen.")
  }
  if (!is.numeric(c) || length(c) != 1 || is.na(c) || c <= 0) {
    stop("A c egyetlen pozitív numerikus érték kell legyen.")
  }
  
  centered <- sort(returns - mean(returns))
  n <- length(centered)
  
  breaks <- sort(unique(c(-c, centered[centered >= -c & centered <= c], c)))
  
  if (length(breaks) < 2) return(NA_real_)
  
  total <- 0
  
  for (j in 1:(length(breaks) - 1)) {
    left <- breaks[j]
    right <- breaks[j + 1]
    F_val <- sum(centered <= left) / n
    total <- total + (right - left) * h(F_val, nu_1 = nu_1, nu_2 = nu_2)
  }
  
  total / (2 * c)
}



# 7. ábra - Két alaki paraméteres entrópia esetén a korrelációk vizsgálata -----------------------------------------------------------------

c_fixed <- 10

return_matrix <- data_5[, names(data_5) != "Date"]
mean_returns <- colMeans(return_matrix, na.rm = TRUE)

nu_1_values <- seq(0.1, 0.99, by = 0.01)

# A panel

nu_2_fixed_A <- 0.75

correlation_values_A <- rep(NA_real_, length(nu_1_values))

for (i in seq_along(nu_1_values)) {
  current_nu_1 <- nu_1_values[i]
  
  risk_values <- sapply(
    return_matrix,
    function(x) skewed_entropy_based_risk_index(
      x,
      nu_1 = current_nu_1,
      nu_2 = nu_2_fixed_A,
      c = c_fixed
    )
  )
  
  correlation_values_A[i] <- cor(
    risk_values,
    mean_returns,
    use = "complete.obs"
  )
}


data_figure_skew_A <- data.frame(
  nu_1 = nu_1_values,
  r = correlation_values_A,
  max_corr = rep(max(correlation_values_A, na.rm = TRUE), length(correlation_values_A)),
  benchmark = rep(cor(standard_deviations, mean_returns, use = "complete.obs"),
                  length(correlation_values_A))
)

data_figure_skew_long_A <- melt(data_figure_skew_A, id.vars = "nu_1")

plot_A <- ggplot(data_figure_skew_long_A, aes(nu_1, value, color = variable)) +
  geom_line(linewidth = 0.5) + ylim(0, 0.5) +
  labs(x = TeX("$\\nu_1$"), y = TeX("$\\r$"), color = "Jelmagyarázat", 
       title = TeX(paste0("$\\nu_2 = $", nu_2_fixed_A))) +
  scale_color_manual(
    values = c(
      "r" = "red",
      "max_corr" = "green",
      "benchmark" = "blue"
    ),
    labels = TeX(c(
      "r" = "$\\r$",
      "max_corr" = "$\\r_{max}$",
      "benchmark" = "$\\r(SD, mean)$"
    ))
  ) + theme(
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(
      color = "black",
      linewidth = 1.2,
      arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))
    ),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )


# B panel

nu_2_fixed_B <- 0.95

correlation_values_B <- rep(NA_real_, length(nu_1_values))

for (i in seq_along(nu_1_values)) {
  current_nu_1 <- nu_1_values[i]
  
  risk_values <- sapply(
    return_matrix,
    function(x) skewed_entropy_based_risk_index(
      x,
      nu_1 = current_nu_1,
      nu_2 = nu_2_fixed_B,
      c = c_fixed
    )
  )
  
  correlation_values_B[i] <- cor(
    risk_values,
    mean_returns,
    use = "complete.obs"
  )
}

data_figure_skew_B <- data.frame(
  nu_1 = nu_1_values,
  r = correlation_values_B,
  max_corr = rep(max(correlation_values_B, na.rm = TRUE), length(correlation_values_B)),
  benchmark = rep(cor(standard_deviations, mean_returns, use = "complete.obs"),
                  length(correlation_values_B))
)

data_figure_skew_long_B <- melt(data_figure_skew_B, id.vars = "nu_1")

plot_B <- ggplot(data_figure_skew_long_B, aes(nu_1, value, color = variable)) +
  geom_line(linewidth = 0.5) + ylim(0, 0.5) +
  labs(x = TeX("$\\nu_1$"), y = TeX("$r$"), color = "Jelmagyarázat",
       title = TeX(paste0("$\\nu_2 = $", nu_2_fixed_B))) +
  scale_color_manual(
    values = c(
      "r" = "red",
      "max_corr" = "green",
      "benchmark" = "blue"
    ),
    labels = TeX(c(
      "r" = "$r$",
      "max_corr" = "$r_{max}$",
      "benchmark" = "$r(SD, mean)$"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(
      color = "black",
      linewidth = 1.2,
      arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))
    ),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )


# C panel

nu_2_fixed_C <- 0.45

correlation_values_C <- rep(NA_real_, length(nu_1_values))

for (i in seq_along(nu_1_values)) {
  current_nu_1 <- nu_1_values[i]
  
  risk_values <- sapply(
    return_matrix,
    function(x) skewed_entropy_based_risk_index(
      x,
      nu_1 = current_nu_1,
      nu_2 = nu_2_fixed_C,
      c = c_fixed
    )
  )
  
  correlation_values_C[i] <- cor(
    risk_values,
    mean_returns,
    use = "complete.obs"
  )
}

data_figure_skew_C <- data.frame(
  nu_1 = nu_1_values,
  r = correlation_values_C,
  max_corr = rep(max(correlation_values_C, na.rm = TRUE), length(correlation_values_C)),
  benchmark = rep(cor(standard_deviations, mean_returns, use = "complete.obs"),
                  length(correlation_values_C))
)

data_figure_skew_long_C <- melt(data_figure_skew_C, id.vars = "nu_1")

plot_C <- ggplot(data_figure_skew_long_C, aes(nu_1, value, color = variable)) +
  geom_line(linewidth = 0.5) + ylim(0, 0.5) +
  labs(x = TeX("$\\nu_1$"), y = TeX("$r$"), color = "Jelmagyarázat",
       title = TeX(paste0("$\\nu_2 = $", nu_2_fixed_C))) +
  scale_color_manual(
    values = c(
      "r" = "red",
      "max_corr" = "green",
      "benchmark" = "blue"
    ),
    labels = TeX(c(
      "r" = "$r$",
      "max_corr" = "$r_{max}$",
      "benchmark" = "$r(SD, mean)$"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(
      color = "black",
      linewidth = 1.2,
      arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))
    ),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )


# D panel

nu_2_fixed_D <- 0.25

correlation_values_D <- rep(NA_real_, length(nu_1_values))

for (i in seq_along(nu_1_values)) {
  current_nu_1 <- nu_1_values[i]
  
  risk_values <- sapply(
    return_matrix,
    function(x) skewed_entropy_based_risk_index(
      x,
      nu_1 = current_nu_1,
      nu_2 = nu_2_fixed_D,
      c = c_fixed
    )
  )
  
  correlation_values_D[i] <- cor(
    risk_values,
    mean_returns,
    use = "complete.obs"
  )
}

data_figure_skew_D <- data.frame(
  nu_1 = nu_1_values,
  r = correlation_values_D,
  max_corr = rep(max(correlation_values_D, na.rm = TRUE), length(correlation_values_D)),
  benchmark = rep(cor(standard_deviations, mean_returns, use = "complete.obs"),
                  length(correlation_values_D))
)

data_figure_skew_long_D <- melt(data_figure_skew_D, id.vars = "nu_1")

plot_D <- ggplot(data_figure_skew_long_D, aes(nu_1, value, color = variable)) +
  geom_line(linewidth = 0.5) + ylim(0, 0.5) +
  labs(x = TeX("$\\nu_1$"), y = TeX("$r$"), color = "Jelmagyarázat", 
       title = TeX(paste0("$\\nu_2 = $", nu_2_fixed_D))) +
  scale_color_manual(
    values = c(
      "r" = "red",
      "max_corr" = "green",
      "benchmark" = "blue"
    ),
    labels = TeX(c(
      "r" = "$r$",
      "max_corr" = "$r_{max}$",
      "benchmark" = "$r(SD, mean)$"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(
      color = "black",
      linewidth = 1.2,
      arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))
    ),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )


(plot_A | plot_B) / (plot_C | plot_D) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")



# 8. ábra: nu-maximális vagueness entrópia --------------------------------


x_s_1 <- seq(0,1, by = 0.01)
F_x_nu_s_1 <- Fuzzy_entropy_nu(x_s_1, generator_name = "g_3", alpha = 1, nu = 0.5)
F_x_nu_s_2 <- Fuzzy_entropy_nu(x_s_1, generator_name = "g_3", alpha = 1, nu = 0.1)
F_x_nu_s_3 <- Fuzzy_entropy_nu(x_s_1, generator_name = "g_3", alpha = 1, nu = 0.9)


data_figure_8 <- as.data.frame(cbind(x_s_1, F_x_nu_s_1, F_x_nu_s_2, F_x_nu_s_3))

data_figure_8_long <- data_figure_8 %>% melt(id.vars = "x_s_1")

data_figure_8_long %>% ggplot(aes(x_s_1, value, color = variable)) + geom_line(lwd = 1.2) + 
  labs(x = TeX("$\\x$"), y = TeX("$\\F_{nu}(x)$"), color = "Jelmagyarázat") + 
  scale_color_manual(
    values = c(
      "F_x_nu_s_1" = "red", 
      "F_x_nu_s_2" = "green",
      "F_x_nu_s_3" = "blue"
    ),
    labels = TeX(c(
      "F_x_nu_s_1" = "\\nu = 0.5",
      "F_x_nu_s_2" = "\\nu = 0.1",
      "F_x_nu_s_3" = "\\nu = 0.9"
    ))
  ) +
  theme(
    axis.title.x = element_text(size = 20), # X tengely cím
    axis.title.y = element_text(size = 20), # Y tengely cím
    axis.text.x = element_text(size = 18),                # X tengely feliratok
    axis.text.y = element_text(size = 18),                # Y tengely feliratok
    legend.title = element_text(size = 18),# Legenda cím
    legend.text = element_text(size = 18),                # Legenda
    panel.background = element_rect(fill = "white"),
    panel.grid = element_line(color = "grey"),
    axis.line = element_line(color = "black", linewidth = 1.2, arrow = arrow(ends = "last", type = "closed", length = unit(0.1, "inches"))),
    legend.background = element_rect(linewidth = 1.2, colour = "black")
  )
