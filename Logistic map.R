# 113612037 方世燊
# 12/21 2025

library(rio)
library(lubridate)
library(dplyr)
library(gridExtra)
library(moments)

# setwd("C:/Users/sam08/Desktop/學校作業區/R 單峰映射")
# 遞迴數據模型生成 rx(1 - x)
n = 500
calculate_data <- function(n, r, x0){
  x <- numeric(n)
  x[1] <- x0
  for(i in 2:n){
    x[i] <- r * x[i-1] * (1 - x[i-1])
  }
  return(x)
}

# ===================================
# Part. 1 分支圖與Lyapunov 指數分析
# ===================================

r_seq <- seq(0, 4, 0.001)

# dataframe宣告
plot_df <- data.frame()
bif_df <- data.frame()
lyap_df <- data.frame()

for(r in r_seq){
  y <- calculate_data(n, r, 0.1)
  
  # 分支圖
  last <- tail(y, 50)
  temp_bif_df <- data.frame(r = r, y = last)
  bif_df <- rbind(bif_df, temp_bif_df)
  
  # Lyapunov Exponent Analysis
  stable <- tail(y, 50)
  derivative <- abs(r * (1 - 2 * stable))
  temp_lyap_df <- data.frame(r = r, lambda = mean(log(derivative)))
  lyap_df <- rbind(lyap_df, temp_lyap_df)
}

# 繪圖
library(ggplot2)
# Lyapunov 指數圖及與分支圖比較 分支圖 (r:0 ~ 4)
bif_diag <- ggplot(bif_df, aes(r, y))+
  geom_point(size = 0.2, alpha = 0.2)+
  coord_cartesian(xlim = c(0, 4))+
  labs(title = "Bifurcation Diagram r:0 ~ 4")+
  theme_bw()
bif_diag

# Bifurcation Diagram 分支圖 (r:3 ~ 4)
bif_diag34 <- ggplot(bif_df, aes(r, y))+
  geom_point(size = 0.2, alpha = 0.2)+
  coord_cartesian(xlim = c(3, 4))+
  labs(title = "Bifurcation Diagram r:3 ~ 4")+
  theme_bw()
bif_diag34

# Lyapunov Exponent Analysis (r:0 ~ 4)
lyap_diag <- ggplot(lyap_df, aes(x = r, y = lambda))+
  geom_line(size = 0.5) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed")+ 
  theme_bw()+
  labs(title = "Lyapunov Exponent Analysis",
       y = expression(lambda),
       x = "r")+
  coord_cartesian(ylim = c(-2, 1)) 
lyap_diag

# Lyapunov Exponent Analysis (r:3 ~ 4)
lyap_diag34 <- ggplot(lyap_df, aes(x = r, y = lambda))+
  geom_line(size = 0.5) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed")+ 
  theme_bw()+
  labs(title = "Lyapunov Exponent Analysis",
       y = expression(lambda),
       x = "r")+
  coord_cartesian(xlim = c(3, 4), ylim = c(-2, 1)) 
lyap_diag34

# ggsave("bif_diag.jpg", plot = bif_diag, width = 10, height = 5)
# ggsave("bif_diag34.jpg", plot = bif_diag34, width = 10, height = 5)
# ggsave("lyap_diag.jpg", plot = lyap_diag, width = 10, height = 5)
# ggsave("lyap_diag34.jpg", plot = lyap_diag34, width = 10, height = 5)

# ====================================
# Part. 2 計算分支數量與初值敏感性分析
# ====================================

# 計算分支數量
get_period_count <- function(r) {
  y <- calculate_data(5000, r, 0.1) 
  
  last_points <- tail(y, 100)
  rounded_points <- round(last_points, 4)
  
  unique_count <- length(unique(rounded_points))
  return(unique_count)
}

# 分支數量 vs. r dataframe
temp_period_df <- data.frame(
  r = r_seq,
  Detected_Period = sapply(r_seq, get_period_count)
)
period_df <- temp_period_df %>%
  filter(Detected_Period <= 32)

period_r_df <- temp_period_df %>%
  filter(Detected_Period <= 32 & r > 3.4)
print(period_r_df)
  
# 分支數量圖
period_count_diag <- ggplot(period_df, aes(x = r, y = Detected_Period))+
  geom_point(size = 2)+
  coord_cartesian(xlim = c(3.4, 4), ylim = c(0, 32))+
  labs(title = "period count diagram")+
  theme_bw()
period_count_diag

# =================================================

# 初值敏感度分析
r_chaos <- 4
delta <- 1e-10
sens_n <- 100
traj_A <- calculate_data(sens_n, r_chaos, 0.1)
traj_B <- calculate_data(sens_n, r_chaos, 0.1 + delta)

sens_df <- data.frame(n = 1:sens_n, A = traj_A, B = traj_B)

sens_diag <- ggplot(sens_df, aes(x = n))+
  geom_line(aes(y = A), color = "black", size = 0.6) +
  geom_line(aes(y = B), color = "red", linetype = "dashed", size = 0.6)+
  coord_cartesian(xlim = c(0, 80))+
  theme_bw()+
  labs(title = "Sensitivity Analysis", x = "n", y = "x")
sens_diag


# =======================================
# 機率密度分析
n_large <- 100000 

traj <- calculate_data(n_large, r_chaos, 0.1)
traj_stable <- tail(traj, n_large - 1000)

pda_df <- data.frame(x = traj_stable)

# 理論公式
theory_density <- function(x) {
  1 / (pi * sqrt(x * (1 - x)))
}

# 繪圖
pda_diag <- ggplot(pda_df, aes(x = x))+
  geom_histogram(aes(y = ..density..), 
                 bins = 100, 
                 fill = "skyblue", color = "white", alpha = 0.8)+

  geom_density(color = "blue", linetype = "dashed", size = 1) +
  
  stat_function(fun = theory_density, 
                color = "red", size = 1, 
                xlim = c(0.01, 0.99))+
  theme_bw()+
  labs(title = paste("Probability Density Analysis (r =", r_chaos, ")"),
       subtitle = "Blue: Numerical Simulation | Red: Theoretical Prediction",
       x = "x",
       y = "Probability Density")
pda_diag

# ggsave("period_count_diag.jpg", plot = period_count_diag, width = 10, height = 5)
# ggsave("sens_diag.jpg", plot = sens_diag, width = 10, height = 5)
# ggsave("pda_diag.jpg", plot = pda_diag, width = 10, height = 5)


# =============================
# -- extra：遞迴視覺動畫化
# =============================
# library(gganimate)
# r_seq <- seq(0, 4, 0.005)  #避免跑太久
# for(r in r_seq){
#   y <- calculate_data(n, r, 0.1)
#   temp_plot_df <- data.frame(x = 1:n, y = y, r = r)
#   plot_df <- rbind(plot_df, temp_plot_df)
# }
# 
# plot_diag <- ggplot(plot_df, aes(x, y))+
#    geom_point(size = 1)+
#    theme_bw()+
#    labs(title = "r = {frame_time}")+
#    transition_time(r)
# 
# print("要等他跑一下")
# animate(plot_diag, fps = 30, duration = 15)
