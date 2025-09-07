# 加载包
library(vegan)
library(fossil)

setwd("E:/")

# 读取微生物OTU表数据
otu_table <- read.csv("otu_table.csv", row.names = 1)

# 计算Shannon-Wiener指数
shannon <- diversity(otu_data, index = "shannon")

# 计算Simpson指数
simpson <- diversity(otu_data, index = "simpson")

# 计算物种丰富度
richness <- specnumber(otu_data)

# 将结果合并为数据框
alpha_diversity <- data.frame(shannon = shannon, simpson = simpson, richness = richness)


# 计算α多样性指数
shannon_index <- diversity(otu_table, index = "shannon")   # 香农指数
simpson_index <- diversity(otu_table, index = "simpson")   # 辛普森指数
invsimpson_index <- diversity(otu_table, index = "invsimpson") # 逆辛普森指数
observed_otus <- rowSums(otu_table > 0)  # 观测OTU数（物种丰富度）
chao1_index <- estimateR(otu_table)["S.chao1", ]  # Chao1指数

# 计算Pielou均匀度指数 (J = H'/ln(S))
pielou_evenness <- shannon_index / log(observed_otus)

# 计算ACE指数 
diversity_indices <- estimateR(otu_table)
ace_index <- diversity_indices["S.ACE", ]

# 组合结果
alpha_diversity <- data.frame(
  Sample = rownames(otu_table),
  Observed_OTUs = observed_otus,  # Richness指数
  Shannon = shannon_index,
  Simpson = simpson_index,
  InvSimpson = invsimpson_index,
  Chao1 = chao1_index,
  ACE = ace_index,
  Pielou = pielou_evenness
)

# 显示结果
print("α多样性指数结果:")
print(alpha_diversity)

# 可选：保存结果到CSV文件
write.csv(alpha_diversity, "alpha_diversity_results.csv", row.names = FALSE)

