
#设置环境变量
library(tidyverse)
library(limma)
exp<-read.csv("30529cel文件处理后1.csv",row.names = 1)#读入表达矩阵文件
#exp<-read.csv("2个高表达数据集合并.csv",row.names = 1)#读入表达矩阵文件
##数据清洗###
##并非一定要运行，有需要再运行###

#如果表达值超过15，需要运行下面的代码------------------------------
#exp=log2(exp+1)  
#boxplot(exp, main = "Before Normalization", las = 2, col = "lightblue")
# exp = normalizeBetweenArrays(exp)
# exp <- as.data.frame(exp)
# exp <- log2(exp + 1)
# 
# # 均数不一致需标准化 ------------------------------
# # boxplot(exp,outline=FALSE, notch=F , las=2)
# exp=normalizeBetweenArrays(exp)
#boxplot(exp,outline=FALSE, notch=F , las=2)
#dev.off()
dim(exp)
##去除低表达的基因 ------------------------------

exp = exp[rowMeans(exp)>1,] #根据自己的需要去除低表达基因，也可以卡其它阈值
dim(exp)
#write.csv(exp, file = "48350WGCNA输入.csv", row.names = TRUE)
#读入分类文件------------------------------

fen<-read.csv("group30529.csv",row.names = 1)#读入表达矩阵表头的分类文件
#fen<-read.csv("2个570数据集合并分类.csv",row.names = 1)#读入表达矩阵表头的分类文件
##开始进行差异分析-----------------------------

group_list <- factor(fen$group,levels = c("Control","DN"))
#group_list <- factor(fen$group,levels = c("AD","control"))
design <- model.matrix(~group_list)
con <- lmFit(exp,design)
con2 <- eBayes(con)
DEG1 <- topTable(con2, coef = 2, number = Inf)
DEG2 = na.omit(DEG1) 


##导出差异分析结果-----------------------------

#write.csv(DEG2,"差异分析结果2.csv")


#筛选差异基因----------------------------

logFC_cut = 0.585 # 放宽到 1.5 倍变化（log2(1.5) ≈ 0.585）
p_cut = 0.1   # 放宽 P 值到 0.1
type1 = (DEG2$P.Value < p_cut) & (DEG2$logFC < -logFC_cut)
type2 = (DEG2$P.Value < p_cut) & (DEG2$logFC > logFC_cut)
DEG2$type = ifelse(type1, "Down", ifelse(type2, "Up", "NOT"))
table(DEG2$type)


# 提取 type 列中标记为 "Up" 的基因
up_genes <- DEG2[DEG2$type == "Up", ]
down_genes <- DEG2[DEG2$type == "Down", ]
#write.csv(up_genes, file = "30529显著上实验.csv", row.names = TRUE)
#write.csv(down_genes, file = "30529显著下实验.csv", row.names = TRUE)

# type1 = (DEG2$P.Value < p_cut)&(DEG2$logFC < -logFC_cut)
# type2 = (DEG2$P.Value < p_cut)&(DEG2$logFC > logFC_cut)
# 
# DEG2$type = ifelse(type1,"Down",ifelse(type2,"Up","NOT"))
# 
# head(DEG2)
# table(DEG2$type)

sum(DEG2$P.Value < p_cut)      # 检查显著 P 值的基因数
sum(DEG2$logFC > logFC_cut)    # 检查上调基因数
sum(DEG2$logFC < -logFC_cut)   # 检查下调基因数



table(group_list)
hist(DEG2$logFC, breaks = 50, main = "logFC 分布")
hist(DEG2$P.Value, breaks = 50, main = "P 值分布")
summary(DEG2$logFC)  # 查看 logFC 的分布
summary(DEG2$P.Value)  # 查看 P 值的分布
hist(DEG2$P.Value, breaks = 50, main = "P 值分布")



#write.csv(DEG2,"差异分析标注2.csv")


##绘制火山图-------------------带标记基因---------


# library(ggplot2)
# 
# 
# 
# 
# # 新增一列用于存储label信息，将需要显示的label列出即可：
# #DEG2$label <- NA
# #DEG2$label[rownames(DEG2) %in% c("HIST1H1E")] <- "HIST1H1E" # 如果HIST1H1E存在
# 
# ggplot(DEG2,aes(logFC, -log10(P.Value)))+
#   # 横向水平参考线：
#   geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#999999")+
#   # 纵向垂直参考线：
#   geom_vline(xintercept = c(-0,0), linetype = "dashed", color = "#999999")+
#   # 散点图:
#   geom_point(aes(size=-log10(P.Value), color= -log10(P.Value)))+
#   # 指定颜色渐变模式：
#   scale_color_gradientn(values = seq(0,1,0.2),
#                         colors = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25"))+
#   # 指定散点大小渐变模式：
#   scale_size_continuous(range = c(1,3))+
#   # 添加标签
#   #geom_text(aes(label = label), vjust = 1.5, hjust = 0.5) +
#   # 主题调整：
#   theme_bw()+
#   theme(panel.grid = element_blank())
# dev.off()
# library(ggplot2)
# library(ggrepel)  # 用于防止标签重叠
# 
# # 假设 DEG2 是你的数据框，并且有 logFC 和 P.Value 两列
# 
# # 新增一列用于存储标签，仅标记前 20 个基因名
# DEG2$label <- NA
# DEG2$label[1:10] <- rownames(DEG2)[1:10]  # 标记前 10 个基因的行名为标签
# 
# # 绘制火山图
# ggplot(DEG2, aes(logFC, -log10(P.Value))) +
#   # 横向水平参考线
#   geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#999999") +
#   # 纵向垂直参考线
#   geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#999999") +
#   # 散点图
#   geom_point(aes(size = -log10(P.Value), color = -log10(P.Value))) +
#   # 指定颜色渐变模式
#   scale_color_gradientn(
#     values = seq(0, 1, 0.2),
#     colors = c("#39489f", "#39bbec", "#f9ed36", "#f38466", "#b81f25")
#   ) +
#   # 指定散点大小渐变模式
#   scale_size_continuous(range = c(1, 3)) +
#   # 添加标签，仅对 label 不为 NA 的行进行标记
#   geom_text_repel(data = subset(DEG2, !is.na(label)), aes(label = label), size = 3, box.padding = 0.5, max.overlaps = 50) +
#   # 主题调整
#   theme_bw() +
#   theme(panel.grid = element_blank())
# dev.off()




# 加载必要的包
library(pheatmap)

# 根据logFC绝对值排序，筛选前50个差异基因
top50_genes <- DEG2[order(-abs(DEG2$logFC)), ] %>% head(50)

# 提取对应的表达矩阵（确保exp矩阵列名与分组信息顺序一致）
exp_top50 <- exp[rownames(top50_genes), ]

# 数据标准化（行Z-score标准化）
exp_top50_scaled <- t(scale(t(exp_top50)))

# 创建列注释信息（分组信息）
annotation_col <- data.frame(Group = group_list)
rownames(annotation_col) <- colnames(exp_top50_scaled)

# 设置颜色映射
annotation_colors <- list(
  Group = c(Control = "#1B9E77", DN = "#D95F02") # 可自定义颜色
)

# 绘制热图
pheatmap(exp_top50_scaled,
         color = colorRampPalette(c("blue", "white", "red"))(100), # 蓝白红渐变
         annotation_col = annotation_col,
         annotation_colors = annotation_colors,
         show_rownames = TRUE,    # 显示基因名
         show_colnames = FALSE,   # 隐藏样本名
         fontsize_row = 6,        # 行名字体大小
         cluster_cols = FALSE,    # 不聚类列（保持分组顺序）
         main = "Top 50 DEGs Heatmap",
         border_color = NA,       # 隐藏边框线
         clustering_distance_rows = "euclidean",
         clustering_method = "complete")


# 加载必要包
library(pheatmap)
library(viridis)  # 安装Nature推荐配色

# 生成PDF文件（调整页面尺寸以适应行名）
pdf("5281热图.pdf", width=100, height=140)

# 创建热图（关键参数调整）
pheatmap(exp_top50_scaled,
         color = viridis(100),        # 使用viridis色盲友好配色
         annotation_col = annotation_col,
         annotation_colors = list(
           Group = c(Control="#4B8FBE", AD="#E64B35")  # Nature风格颜色
         ),
         show_rownames = TRUE,
         show_colnames = FALSE,
         fontsize_row = 7,            # 优化字号
         row_names_side = "left",     # 基因名显示位置
         gaps_col = length(unique(group_list)),  # 添加分组间隔
         treeheight_row = 30,         # 控制行聚类树高度
         cellwidth = 12,             # 单元格宽度
         cellheight = 8,             # 单元格高度（关键参数）
         main = "Top 50 Differentially Expressed Genes",
         border_color = "gray90",
         clustering_distance_rows = "euclidean",
         clustering_method = "ward.D2")

# 关闭图形设备
dev.off()

# 加载必要包
library(pheatmap)
library(viridis)

# 转置矩阵（样本作为行，基因作为列）
exp_transposed <- t(exp_top50_scaled)

# 创建行注释（假设group_list顺序与样本顺序一致）
annotation_row <- data.frame(Group = group_list)
rownames(annotation_row) <- colnames(exp_top50_scaled)  # 原列名是样本名

# 生成PDF文件（纵向布局）
pdf("GSE5281_vertical_heatmap.pdf", width=25, height=50)

pheatmap(exp_transposed,
         color = viridis(100),
         annotation_row = annotation_row,
         annotation_colors = list(
           Group = c(Control="#4B8FBE", AD="#E64B35")
         ),
         show_rownames = TRUE,    # 显示样本名
         show_colnames = TRUE,     # 显示基因名
         fontsize_row = 4,         # 样本名字体大小
         fontsize_col = 8,         # 基因名字体大小
         cellwidth = 12,           # 基因列宽度
         cellheight = 0.8,         # 样本行高度（关键调整）
         cluster_rows = FALSE,     # 关闭样本聚类保持原始顺序
         cluster_cols = TRUE,      # 保持基因聚类
         gaps_row = sum(group_list == "Control"),  # 分组间隔
         main = "Top 50 DEGs - Vertical Layout",
         border_color = "gray90",
         clustering_method = "ward.D2")

# 关闭图形设备
dev.off()






# ...前面的代码保持不变...

# 生成标签（仅标记前10个最显著的基因）
DEG2$label <- NA
DEG2$label[1:10] <- rownames(DEG2)[1:10]  # 标记前10个最显著基因

# 绘制火山图
ggplot(DEG2, aes(logFC, -log10(P.Value), color = type)) +
  # 横向水平参考线
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed", color = "grey50") +
  # 纵向垂直参考线
  geom_vline(xintercept = c(-logFC_cut, logFC_cut), linetype = "dashed", color = "grey50") +
  # 散点图（颜色根据基因类型映射）
  geom_point(aes(size = -log10(P.Value))) +
  # 手动设置颜色映射
  scale_color_manual(
    name = "Expression",
    values = c("Up" = "#b81f25", "Down" = "#1B9E77", "NOT" = "black"),
    breaks = c("Up", "Down", "NOT")
  ) +
  # 设置点大小范围
  scale_size_continuous(range = c(1, 3)) +
  # 添加带方框的标签（使用geom_label_repel）
  geom_label_repel(
    data = subset(DEG2, !is.na(label)),
    aes(label = label),
    size = 3,
    box.padding = 0.5,
    max.overlaps = Inf,  # 允许无限重叠解决
    min.segment.length = 0,  # 强制绘制所有连接线
    fill = "white",          # 填充颜色
    color = "black",         # 文字颜色
    segment.color = "grey50" # 连接线颜色
  ) +
  # 主题调整
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",  # 图例放在右侧
    legend.justification = "top"
  ) +
  # 坐标轴标签
  labs(
    x = expression(log[2](FoldChange)),
    y = expression(-log[10](P.Value))
  )

# 保存图形
#ggsave("volcano_plot.pdf", width = 8, height = 6)


# 设置Nature风格配色方案
nature_colors <- c(
  "Up" = "#2E5C8A",   # 深蓝（Nature常用主色）
  "Down" = "#DD6B4F",  # 暖橙（互补色）
  "NOT" = "#999999"    # 中性灰
)

# 生成高质量火山图
ggplot(DEG2, aes(logFC, -log10(P.Value), color = type)) +
  # 参考线设置
  geom_hline(yintercept = -log10(p_cut), 
             linetype = "dashed", 
             color = "#666666",
             linewidth = 0.3) +
  geom_vline(xintercept = c(-logFC_cut, logFC_cut), 
             linetype = "dashed",
             color = "#666666",
             linewidth = 0.3) +
  
  # 散点图层
  geom_point(
    aes(fill = type),  # 使用填充色
    shape = 21,        # 带边框的圆形
    color = "white",   # 边框颜色
    stroke = 0.2,      # 边框粗细
    size = 2.5,        # 点大小
    alpha = 0.8        # 透明度
  ) +
  
  # 颜色和填充设置
  scale_fill_manual(
    name = "Expression",
    values = nature_colors,
    breaks = c("Up", "Down", "NOT"),
    labels = c("Upregulated", "Downregulated", "Not significant")
  ) +
  
  # 标签优化
  ggrepel::geom_label_repel(
    data = subset(DEG2, !is.na(label)),
    aes(label = label, fill = type),
    size = 2.8,                # 字体大小
    label.padding = unit(0.15, "lines"),  # 标签内边距
    box.padding = 0.25,        # 标签外间距
    point.padding = 0.3,       # 点与标签间距
    min.segment.length = 0.2,  # 最短连接线长度
    segment.color = "grey40",  # 连接线颜色
    segment.size = 0.3,        # 连接线粗细
    color = "white",           # 文字颜色
    show.legend = FALSE        # 隐藏图例中的标签
  ) +
  
  # 坐标轴优化
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + # 顶部留白
  scale_x_continuous(expand = expansion(mult = 0.05)) +       # 左右对称留白
  
  # 主题设置
  theme_classic(base_size = 9) +  # 基础字号
  theme(
    text = element_text(family = "Arial"),  # 推荐使用Arial字体
    legend.position = c(0.85, 0.9),         # 图例位置调整
    legend.key.size = unit(4, "mm"),        # 图例图标大小
    legend.background = element_blank(),    # 透明背景
    axis.line = element_line(linewidth = 0.3),  # 坐标轴粗细
    axis.ticks = element_line(linewidth = 0.3), # 刻度线粗细
    plot.title = element_text(face = "bold", hjust = 0.5) # 标题居中
  ) +
  
  # 标签文字
  labs(
    x = expression(log[2]("Fold Change")),
    y = expression(-log[10]("P-value")),
    title = "Volcano Plot of Differential Expression"
  )

# 保存为出版级质量PDF
ggsave("30529limma.pdf", 
       width = 85,          # 85 mm 单栏宽度
       height = 85*(6/8),   # 按比例缩放高度
       units = "mm",
       dpi = 600)
ggsave("30529limma.pdf",
       width = 85, 
       height = 63.75,  # 85*(6/8)=63.75mm
       units = "mm",
       device = cairo_pdf,  # 关键参数：使用Cairo设备
       useDingbats = FALSE,  # 禁用特殊符号字体
       dpi = 600)
