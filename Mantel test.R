# 第一部分：环境准备
#=====================================================================
# 加载必要的程序包
library(vegan)  # 用于进行Mantel检验和距离矩阵计算
library(ggplot2) # 用于创建基础图形
library(ggprism) # 用于美化图形样式
library(gridExtra) # 用于组合多个图形

# 设置工作目录（根据需要调整）
setwd("E:")
# 读取CSV数据文件
data <- read.csv("data1.csv")
# 由于只有一个组，直接使用所有数据
group_data <- data
# 创建时间距离矩阵（使用欧氏距离计算天数之间的距离）
time_matrix <- dist(group_data$day, method = "euclidean")
# 创建存储结果的数据框和图形列表
mantel_results <- data.frame(Variable = character(), 
                             R = numeric(), 
                             P_value = numeric(), 
                             stringsAsFactors = FALSE)
plot_list <- list()
# 定义各组分的颜色方案
component_colors <- c("PeakB" = "#1E88E5", "PeakT" = "#D81B60", 
                      "PeakA" = "#FFC107", "PeakM" = "#7CB342",
                      "PeakC" = "#7788E2", "FI" = "#623110", 
                      "FrI" = "#BBC107", "BIX" = "#156842",  "HIX" = "#86FA07",
                      "Overall" = "#673AB7")

# 第三部分：单个组分的Mantel检验分析
# 对每个变量(C1-C4)分别进行Mantel测试并创建图形

for (variable in c("PeakB", "PeakT", "PeakA", "PeakM","PeakC", "FI", "FrI", "BIX", "HIX")) {
  #-------------------------------------------------------------------
  # 步骤1：数据准备和Mantel检验
  #-------------------------------------------------------------------
  # 获取当前变量数据并计算Bray-Curtis距离
  var_data <- as.matrix(group_data[[variable]])
  dist_matrix <- vegdist(var_data, method = "bray")
  
  # 执行Mantel测试（使用Spearman相关系数和999次置换）
  mantel_result <- mantel(dist_matrix, time_matrix, method = "pearson", permutations = 999)
  
  # 提取并格式化结果（保留三位小数）
  mantel_r <- round(mantel_result$statistic, 3)
  mantel_p <- round(mantel_result$signif, 3)
  
  # 保存结果到结果数据框
  mantel_results <- rbind(mantel_results, 
                          data.frame(Variable = variable, 
                                     R = mantel_r, 
                                     P_value = mantel_p))
  
  #-------------------------------------------------------------------
  # 步骤2：创建单个组分的可视化图形
  #-------------------------------------------------------------------
  
  # 为可视化创建数据框
  plot_data <- data.frame(
    Distance = as.vector(as.dist(time_matrix)),
    Dissimilarity = as.vector(as.dist(dist_matrix))
  )
  
  # 创建散点图并添加趋势线
  p <- ggplot(plot_data, aes(x = Distance, y = Dissimilarity)) +
    # 添加散点，使用对应组分的颜色
    geom_point(color = component_colors[variable], alpha = 0.8, size = 3) +
    # 添加线性回归趋势线
    geom_smooth(method = "lm", se = FALSE, color = "darkgrey") +
    # 设置图形标题和坐标轴标签
    labs(title = paste0(variable, " (r = ", mantel_r, ", p = ", mantel_p, ")"),
         x = "Time Distance", y = "Dissimilarity") +
    # 设置X轴刻度
    scale_x_continuous(breaks = seq(0, max(plot_data$Distance), by = 5)) +
    # 应用ggprism主题
    theme_prism(border = TRUE) +
    # 防止图形内容被裁剪
    coord_cartesian(clip = "off") +
    # 调整标题文字样式
    theme(plot.title = element_text(size = 12, face = "bold"))
  
  # 存储图形以便稍后组合
  plot_list[[variable]] <- p
  
  #-------------------------------------------------------------------
  # 步骤3：保存单个组分的图形
  #-------------------------------------------------------------------
  
  # 保存为PDF格式
  ggsave(paste0("mantel_plot_", variable, ".pdf"), plot = p, width = 4, height = 3)
  # 同时保存为PNG格式（300dpi分辨率）
  ggsave(paste0("mantel_plot_", variable, ".png"), plot = p, width = 4, height = 3, dpi = 300)
}

#=====================================================================
# 第四部分：所有组分的总体Mantel检验分析
#=====================================================================

# 步骤1：总体Mantel检验
#-------------------------------------------------------------------
# 合并所有变量数据
all_vars_matrix <- as.matrix(group_data[, c("PeakB", "PeakT", "PeakA", "PeakM","PeakC", "FI", "FrI", "BIX", "HIX")])
# 计算总体的Bray-Curtis距离
dist_overall <- vegdist(all_vars_matrix, method = "bray")
# 执行总体Mantel检验
mantel_overall <- mantel(dist_overall, time_matrix, method = "pearson", permutations = 999)
# 提取总体结果
overall_r <- round(mantel_overall$statistic, 3)
overall_p <- round(mantel_overall$signif, 3)
# 保存总体结果到结果数据框
mantel_results <- rbind(mantel_results, 
                        data.frame(Variable = "Overall", 
                                   R = overall_r, 
                                   P_value = overall_p))
#-------------------------------------------------------------------
# 步骤2：创建总体组分的可视化图形
#-------------------------------------------------------------------
# 为总体结果创建可视化数据框
overall_data <- data.frame(
  Distance = as.vector(as.dist(time_matrix)),
  Dissimilarity = as.vector(as.dist(dist_overall))
)
# 创建总体图
p_overall <- ggplot(overall_data, aes(x = Distance, y = Dissimilarity)) +
  # 添加散点，使用总体组分的颜色
  geom_point(color = component_colors["Overall"], alpha = 0.8, size = 3) +
  # 添加线性回归趋势线
  geom_smooth(method = "lm", se = FALSE, color = "darkgrey") +
  # 设置图形标题和坐标轴标签
  labs(title = paste0("Overall Components (r = ", overall_r, ", p = ", overall_p, ")"),
       x = "Time Distance", y = "Dissimilarity") +
  # 设置X轴刻度
  scale_x_continuous(breaks = seq(0, max(overall_data$Distance), by = 5)) +
  # 应用ggprism主题
  theme_prism(border = TRUE) +
  # 防止图形内容被裁剪
  coord_cartesian(clip = "off") +
  # 调整标题文字样式
  theme(plot.title = element_text(size = 12, face = "plain"))


# 将总体图添加到图形列表
plot_list[["Overall"]] <- p_overall
# 保存总体组分图


ggsave("mantel_plot_Overall.pdf", plot = p_overall, width = 7, height = 6)
ggsave("mantel_plot_Overall.png", plot = p_overall, width = 7, height = 6, dpi = 300)
#=====================================================================
# 第五部分：结果导出与保存
#=====================================================================
# 保存Mantel检验结果到CSV
write.csv(mantel_results, "mantel_results.csv", row.names = FALSE)
# 组合所有图形并保存
final_plot <- do.call(grid.arrange, c(plot_list, list(ncol = 3)))
# 保存组合图形
ggsave("mantel_plots_all.pdf", plot = final_plot, width = 10, height = 8)
ggsave("mantel_plots_all.png", plot = final_plot, width = 10, height = 8, dpi = 300)

