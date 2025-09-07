# 加载包
library(vegan)

setwd("E:")

# 1. 读取微生物OTU表数据
otu_table <- read.csv("otu_table.csv", row.names = 1)

# 2. 计算Bray-Curtis差异矩阵
bray_curtis_dist <- vegdist(otu_table, method = "bray")

# 查看距离矩阵的前几行
print("Bray-Curtis距离矩阵")
print(as.matrix(bray_curtis_dist))

# 3. 进行主坐标分析(PCoA)
pcoa_result <- cmdscale(bray_curtis_dist, k = 3, eig = TRUE)

# 提取主坐标
pcoa_scores <- as.data.frame(pcoa_result$points)
colnames(pcoa_scores) <- c("PCoA1", "PCoA2", "PCoA3")

# 添加样本信息
pcoa_scores$Sample <- rownames(pcoa_scores)
pcoa_scores <- merge(pcoa_scores, group_info, by = "Sample")

# 4. 计算解释的方差比例
eigenvalues <- pcoa_result$eig
variance_explained <- eigenvalues / sum(eigenvalues) * 100

# 5. 可视化PCoA结果

# 使用基础图形绘制PCoA
plot(pcoa_scores$PCoA1, pcoa_scores$PCoA2,
     xlab = paste("PCoA1 (", round(variance_explained[1], 2), "%)", sep = ""),
     ylab = paste("PCoA2 (", round(variance_explained[2], 2), "%)", sep = ""),
     main = "PCoA based on Bray-Curtis dissimilarity",
     pch = 16, col = as.factor(pcoa_scores$Group),
     cex = 1.5)

# 添加图例
legend("topright", legend = levels(as.factor(pcoa_scores$Group)),
       pch = 16, col = 1:length(levels(as.factor(pcoa_scores$Group))))

# 添加样本标签
text(pcoa_scores$PCoA1, pcoa_scores$PCoA2, labels = pcoa_scores$Sample,
     pos = 3, cex = 0.7)

# 使用ggplot2绘制更美观的图形
ggplot(pcoa_scores, aes(x = PCoA1, y = PCoA2, color = Group, label = Sample)) +
  geom_point(size = 3) +
  geom_text(vjust = 1.5, size = 3) +
  stat_ellipse(level = 0.95) +  # 添加95%置信椭圆
  xlab(paste("PCoA1 (", round(variance_explained[1], 2), "%)", sep = "")) +
  ylab(paste("PCoA2 (", round(variance_explained[2], 2), "%)", sep = "")) +
  ggtitle("PCoA based on Bray-Curtis dissimilarity") +
  theme_minimal()

# 6. 可选：进行PERMANOVA分析检验组间差异是否显著
permanova_result <- adonis2(otu_table ~ Group, data = group_info, method = "bray")
print("PERMANOVA结果:")
print(permanova_result)

# 7. 可选：绘制Shepard图评估PCoA拟合优度
# 计算原始距离与PCoA距离的相关性
pcoa_dist <- dist(pcoa_result$points[, 1:2])  # 使用前两个主坐标
shepard <- data.frame(
  Original = as.vector(bray_curtis_dist),
  PCoA = as.vector(pcoa_dist)
)

# 计算相关系数
correlation <- cor(shepard$Original, shepard$PCoA)
print(paste("原始距离与PCoA距离的相关系数:", round(correlation, 4)))

# 绘制Shepard图
plot(shepard$Original, shepard$PCoA,
     xlab = "Original Bray-Curtis distance",
     ylab = "PCoA distance",
     main = paste("Shepard plot (r =", round(correlation, 3), ")"),
     pch = 16, col = rgb(0, 0, 1, 0.5))
abline(0, 1, col = "red", lty = 2)

# 8. 可选：保存结果
write.csv(as.matrix(bray_curtis_dist), "bray_curtis_distance_matrix.csv")
write.csv(pcoa_scores, "pcoa_scores.csv")

