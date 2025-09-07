# 加载包
library(picante)
library(vegan)
library(ape)
library(dplyr)
library(ggplot2)
library(reshape2)

setwd("E:/")

# 1. 准备数据
# 创建示例OTU表 (举例:20个样本，30个OTU，减少数量以加快计算速度,根据自己数据调整)
otu_table <- matrix(rpois(600, 10), nrow = 20, ncol = 30)
rownames(otu_table) <- paste("Sample", 1:20, sep = "_")
colnames(otu_table) <- paste("OTU", 1:30, sep = "_")

# 创建示例系统发育树（确保与OTU数量一致）
phylo_tree <- rtree(n = 30, tip.label = paste("OTU", 1:30, sep = "_"))

# 确保OTU表和系统发育树的OTU名称匹配
# 移除OTU表中可能为零的列
otu_table <- otu_table[, colSums(otu_table) > 0]
phylo_tree <- keep.tip(phylo_tree, colnames(otu_table))

# 2. 计算系统发育距离矩阵
phylo_dist <- cophenetic(phylo_tree)

# 3. 计算βMNTD (β-mean nearest taxon distance)
# 使用comdistnt函数计算每个样本对的βMNTD
beta_mntd <- comdistnt(otu_table, phylo_dist, abundance.weighted = TRUE)

# 4. 创建零模型并计算零分布
# 设置零模型重复次数（为了演示使用较少重复，实际分析应使用999+）
null_model_reps <- 99

# 初始化存储零模型结果的数组
null_beta_mntd <- array(NA, dim = c(nrow(otu_table), nrow(otu_table), null_model_reps))
dimnames(null_beta_mntd) <- list(rownames(otu_table), rownames(otu_table), 1:null_model_reps)

# 显示进度信息
cat("Running null model with", null_model_reps, "iterations...\n")

# 运行零模型 - 使用 taxa shuffle 方法
for (i in 1:null_model_reps) {
  # 显示进度
  if (i %% 10 == 0) cat("Iteration", i, "of", null_model_reps, "\n")
  
  # 随机化系统发育树尖端的标签
  null_tree <- phylo_tree
  null_tree$tip.label <- sample(null_tree$tip.label)
  
  # 计算随机化后的系统发育距离
  null_phylo_dist <- cophenetic(null_tree)
  
  # 计算零模型的βMNTD
  null_beta_mntd[, , i] <- as.matrix(comdistnt(otu_table, null_phylo_dist, abundance.weighted = TRUE))
}

# 5. 计算βNTI
# βNTI = (观测βMNTD - 零模型βMNTD均值) / 零模型βMNTD标准差

# 计算零模型的均值和标准差
null_mean <- apply(null_beta_mntd, c(1, 2), mean, na.rm = TRUE)
null_sd <- apply(null_beta_mntd, c(1, 2), sd, na.rm = TRUE)

# 计算βNTI
beta_nti <- (as.matrix(beta_mntd) - null_mean) / null_sd

# 将对角线设置为NA（自身比较无意义）
diag(beta_nti) <- NA

# 6. 结果可视化
# 将βNTI矩阵转换为长格式用于绘图
beta_nti_long <- as.data.frame(as.table(beta_nti))
colnames(beta_nti_long) <- c("Sample1", "Sample2", "betaNTI")
beta_nti_long <- beta_nti_long[!is.na(beta_nti_long$betaNTI), ]

# 绘制βNTI分布直方图
ggplot(beta_nti_long, aes(x = betaNTI)) +
  geom_histogram(bins = 30, fill = "lightblue", color = "black") +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed", color = "red") +
  labs(title = "βNTI Distribution",
       x = "βNTI",
       y = "Frequency") +
  theme_minimal()

# 7. 解释结果
# 根据βNTI值判断群落组装过程：
# |βNTI| > 2: 确定性过程主导
#   βNTI > 2: 同质选择
#   βNTI < -2: 异质选择
# |βNTI| < 2: 随机过程主导

# 计算各类过程的百分比
total_pairs <- nrow(beta_nti_long)
homogeneous_selection <- sum(beta_nti_long$betaNTI > 2, na.rm = TRUE) / total_pairs * 100
heterogeneous_selection <- sum(beta_nti_long$betaNTI < -2, na.rm = TRUE) / total_pairs * 100
stochastic_process <- 100 - homogeneous_selection - heterogeneous_selection

# 创建过程分类数据框
process_df <- data.frame(
  Process = c("Homogeneous Selection", "Heterogeneous Selection", "Stochastic Processes"),
  Percentage = c(homogeneous_selection, heterogeneous_selection, stochastic_process)
)

# 打印过程比例
print("Community Assembly Processes:")
print(process_df)

# 绘制过程比例饼图
ggplot(process_df, aes(x = "", y = Percentage, fill = Process)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) +
  labs(title = "Microbial Community Assembly Processes") +
  theme_void()

# 8. 保存结果
write.csv(as.matrix(beta_nti), "beta_nti_matrix.csv")
write.csv(process_df, "assembly_process_percentage.csv")

# 显示完成信息
cat("Analysis completed successfully!\n")
cat("Results saved to 'beta_nti_matrix.csv' and 'assembly_process_percentage.csv'\n")