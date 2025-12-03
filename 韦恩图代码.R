# 加载必要的包
library(ggvenn)
library(eulerr)
library(scales)
library(dplyr)  

# 读取数据
data <- read.csv("30529-5281三组机器学习交集基因.csv")

# 提取两列基因作为集合
comgene <- list(
  'AD' = unique(data$Group1),
  'DN' = unique(data$Group2)
)


# 计算交集基因
com_genes <- intersect(comgene$Group1, comgene$Group2)
#保存为 CSV
{
write.csv(data.frame(Intersection_Genes = com_genes),
          "30529-5281机器学习交集基因.csv", row.names = FALSE)
}
# 查看所有颜色名称
colors()
# 使用颜色名称绘图
plot(1:10, col = "cadetblue3", pch = 19, cex = 2)
#普通韦恩图
p1 <- ggvenn(
  comgene,
  show_percentage = F,
  show_elements = FALSE,
  label_sep = ",",
  digits = 2,
  stroke_color = NA,  # 去除边框
  fill_color = c("cadetblue3", "seagreen3"), 
  set_name_color = c("cadetblue3", "seagreen3"),
  text_color = "black",  # 调整文字颜色
  text_size = 5          # 增大文字
)
print(p1)
dev.off()
# 绘制比例图
p2 <- euler(comgene)
plot(
  p2,
  labels = list(col = "black", font = 1, cex = 1.5),  # 调整字体大小和颜色
  edges = NULL,  # 去除边框
  fills = c("#C2E0F7", "#A4CBA8"),  
  alpha = 0.9,
  quantities = list(cex = 1.5, col = 'black')  # 设置数量文字更突出
)


# =======================
# 📦 加载必要的 R 包
# =======================
library(dplyr)  # 数据处理

# =======================
# 📂 读取数据
# =======================

# 1️⃣ 读取表达矩阵（假设为CSV文件）
expr_data <- read.csv("30122cel文件处理后1.csv", row.names = 1)
expr_data <- read.csv("122063全做.csv", row.names = 1)
#expr_data_t <- t(expr_data)
#write.csv(expr_data_t, "30529验证数据.csv")
# 2️⃣ 读取79个核心基因列表（CSV文件）
# 假设基因名在第一列
core_genes_data <- read.csv("四个基因.csv")

# 如果基因名在第一列，提取成向量
core_genes <- core_genes_data[[1]]

# ✅ 查看数据（可选）
head(expr_data)
head(core_genes)

# =======================
# 🔍 提取核心基因表达矩阵
# =======================

# 3️⃣ 提取79个核心基因的表达矩阵
core_expr_data <- expr_data[rownames(expr_data) %in% core_genes, ]


core_expr_data_t <- t(core_expr_data)
# ✅ 查看提取结果（可选）
dim(core_expr_data)  # 应为 79 × N
head(core_expr_data)

# =======================
# 💾 保存结果
# =======================

# 4️⃣ 保存提取结果为 CSV 文件
write.csv(core_expr_data_t, "GSE30122验证集.csv")

# 5️⃣ 保存提取结果为 TXT 文件（制表符分隔）
write.table(expr_data, file = "CXCR4箱图.txt",
            sep = "\t", quote = FALSE, col.names = NA)





library(ggvenn)
library(eulerr)
library(scales)
library(dplyr)

# 读取数据
data <- read.csv("30529三机器学习韦恩图输入.csv")
data <- read.csv("PPI前韦恩图.csv")
# 提取三列基因作为集合
comgene <- list(
  'SVM-RFE' = unique(data$Group1),
  'LASSO' = unique(data$Group2),
  'Random forest' = unique(data$Group3)
)


comgene <- list(
  '5281-LIMMA' = unique(data$Group1),
  '30529-WGCNA' = unique(data$Group2),
  '30529-LIMMA' = unique(data$Group3)
)
# 计算三组基因的交集
com_genes <- Reduce(intersect, comgene)

# 保存交集基因为 CSV 文件
write.csv(data.frame(Intersection_Genes = com_genes),
          "30529三组机器学习交集基因.csv", row.names = FALSE)

# 绘制三组普通韦恩图
p1 <- ggvenn(
  comgene,
  show_percentage = FALSE,
  show_elements = FALSE,
  label_sep = ",",
  digits = 2,
  stroke_color = NA,  # 去除边框
  fill_color = c("#C2E0F7", "#A4CBA8", "#F7C2C2"),  # 三组颜色
  set_name_color = c("#C2E0F7", "#A4CBA8", "#F7C2C2"),
  text_color = "black",  # 调整文字颜色
  text_size = 5          # 增大文字
)
print(p1)
p1 <- ggvenn(
  comgene,
  show_percentage = FALSE,
  show_elements = FALSE,
  label_sep = ",",
  digits = 2,
  # ▶▶▶ 边框增强参数 ▶▶▶
  stroke_color = "black",       # 改为黑色边框 [2,3](@ref)
  stroke_size = 1,           # 边框粗细增加
  stroke_linetype = "solid",   # 实线边框
  # ▶▶▶ 颜色参数统一 ▶▶▶
  fill_color = c("#C2E0F7", "#A4CBA8", "#F7C2C2"),  # 保持原有填充色
  set_name_color = "black",    # 组名强制设为黑色 [2](@ref)
  text_color = "black",         # 交集数字/文本黑色
  text_size = 5,               # 文字放大
  # ▶▶▶ 新增透明度控制 ▶▶▶
  fill_alpha = 0.7             # 适当降低填充色透明度（0-1）
)
print(p1)
