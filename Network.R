# 清理环境
rm(list = ls())

# 设置工作目录
setwd("E:/")

# 读取 OTU 表
otu_table <- read.csv("E:/", header = TRUE, row.names = 1)  

# 计算相对丰度
rel_abundance <- apply(otu_table, 2, function(x) x / sum(x))  
write.csv(rel_abundance, 'non-GC_rel_abundance.csv') # 导出 OTU 相对丰度表

# 过滤 OTU
mean_rel_abundance <- rowMeans(rel_abundance)    
low_rel_abundance_otu <- rownames(otu_table)[mean_rel_abundance < 0.0001]  # < 0.01% OTU 删除
otu_table_filtered <- otu_table[!(rownames(otu_table) %in% low_rel_abundance_otu), ]  

# 计算 OTU 在样本中出现的频率
freq <- apply(otu_table_filtered, 1, function(x) sum(x > 0) / length(x))
otu_table_filt <- otu_table_filtered[freq >= 1/5, ] # 仅保留出现频率 ≥ 1/5 的 OTU

# 保存筛选后的 OTU 表
write.csv(otu_table_filt, 'non-GC_otu_table_filt.csv')  

otu <- otu_table_filt

library(WGCNA)
library(psych)
library(reshape2)
library(igraph)

# 计算 OTU 之间的 Spearman 相关系数和 p 值
cor_results <- corAndPvalue(t(otu), y = NULL, use = "pairwise.complete.obs", method = "spearman")
r <- cor_results$cor  # 相关系数
p <- cor_results$p    # p 值
p <- p.adjust(p, method = "BH")  # BH 校正 p 值

# 相关性筛选 (p > 0.001 或 |r| < 0.60 的设为 0)
r[p > 0.001 | abs(r) < 0.80] <- 0  

# 导出相关性矩阵
write.csv(data.frame(r, check.names = FALSE), 'corr.matrix.csv')

# 构建加权无向网络图
g <- graph_from_adjacency_matrix(r, mode = "undirected", weighted = TRUE, diag = FALSE)
g <- delete_vertices(g, names(degree(g)[degree(g) == 0]))  # 删除孤立节点

# 赋值边属性（正负相关性）
E(g)$corr <- E(g)$weight  # 相关性值
E(g)$weight <- abs(E(g)$weight)  # 取绝对值
E(g)$corr_sign <- ifelse(E(g)$corr > 0, "+1", "-1")  # 添加正负标记

# 读取 OTU 分类信息
tax <- read.csv("E:/", row.names = 1, header = TRUE)  
tax <- tax[as.character(V(g)$name), ]  

# 赋值节点分类信息
V(g)$Phylum <- tax$Phylum
V(g)$Class <- tax$Class
V(g)$Order <- tax$Order
V(g)$Family <- tax$Family
V(g)$Genus <- tax$Genus
V(g)$Species <- tax$Species

# 创建节点列表
node_list <- data.frame(
  label = names(V(g)),
  phylum = V(g)$Phylum,
  class = V(g)$Class,
  order = V(g)$Order,
  family = V(g)$Family,
  genus = V(g)$Genus,
  species = V(g)$Species
)
write.csv(node_list, 'network.node_list.csv', row.names = FALSE)

# 创建边列表并添加 `sign` 列
edge <- as.data.frame(as_edgelist(g))
edge_list <- data.frame(
  source = edge[[1]],
  target = edge[[2]],
  weight = E(g)$weight,
  correlation = E(g)$corr,
  sign = ifelse(E(g)$corr > 0, "+1", "-1")  # 新增正负相关标记
)
write.csv(edge_list, 'network.edge_list.csv', row.names = FALSE)

# 导出 GraphML 文件，Gephi 可直接使用
write_graph(g, 'network.graphml', format = 'graphml')

options(scipen = 999)  # scipen=999 表示禁用科学计数法
######计算网络常用的几种拓扑系数#####
nodes_num = length(V(g))                   #节点数
nodes_num

edges_num = length(E(g))                   #边数
edges_num

positive.cor_num = sum(E(g)$corr>0)        #正相关的数量
positive.cor_num

negative.cor_num = sum(E(g)$corr<0)        #负相关的数量
negative.cor_num

average_degree = mean(degree(g))           #平均度
average_degree

average_path_length = mean_distance(g, directed = FALSE)     #平均路径长度
average_path_length

network_diameter = diameter(g, directed = FALSE)                   #网络直径
network_diameter

network_density = edge_density(g)                                 #网络密度
network_density

clustering_coefficient = transitivity(g)                           #聚类系数
clustering_coefficient

# 新增的中心性指标
degree_centrality <- degree(g, mode = "all")              # 度中心性
betweenness_centrality <- betweenness(g, directed = FALSE) # 介数中心性
closeness_centrality <- closeness(g, mode = "all")        # 接近中心性
eigen_centrality <- eigen_centrality(g)$vector            # 特征向量中心性

# 计算中心性指标的平均值
average_degree_centrality <- mean(degree_centrality)             # 平均度中心性
average_betweenness_centrality <- mean(betweenness_centrality)   # 平均介数中心性
average_closeness_centrality <- mean(closeness_centrality)       # 平均接近中心性
average_eigen_centrality <- mean(eigen_centrality)               # 平均特征向量中心性

# 将中心性指标添加到节点属性中
V(g)$degree_centrality <- degree_centrality
V(g)$betweenness_centrality <- betweenness_centrality
V(g)$closeness_centrality <- closeness_centrality
V(g)$eigen_centrality <- eigen_centrality

# 创建节点中心性数据框
node_centrality <- data.frame(
  label = names(V(g)),
  degree_centrality = degree_centrality,
  betweenness_centrality = betweenness_centrality,
  closeness_centrality = closeness_centrality,
  eigen_centrality = eigen_centrality
)

# 输出中心性指标
head(node_centrality)
write.csv(node_centrality, 'node_centrality.csv')  # 将中心性指标写入CSV文件

# 创建网络参数数据框（包含中心性指标的平均值）
network_parameter <- data.frame(
  nodes_num = nodes_num,
  edges_num = edges_num,
  positive_cor_num = positive.cor_num,
  negative_cor_num = negative.cor_num,
  average_degree = average_degree,
  average_path_length = average_path_length,
  network_diameter = network_diameter,
  network_density = network_density,
  clustering_coefficient = clustering_coefficient,
  average_degree_centrality = average_degree_centrality,
  average_betweenness_centrality = average_betweenness_centrality,
  average_closeness_centrality = average_closeness_centrality,
  average_eigen_centrality = average_eigen_centrality
)

# 输出网络参数
network_parameter
write.csv(network_parameter, 'network_parameter.csv')  # 将网络参数写入CSV文件

# 生成邻接矩阵 (二值化)
otu_binary <- otu
otu_binary[otu_binary > 0] <- 1
write.csv(otu_binary, 'adjacent_matrix.csv', row.names = TRUE)

